function [reconstruction, history] = reconstruct_image(object, measurement, detector_mask, psf, options)
%RECONSTRUCT_IMAGE Recover the extended-FOV image from truncated data.
%   This implements the iterative procedure in the supplied original
%   main_extended_FOV.m: accelerated gradient update, backtracking,
%   positivity projection, and conditional TV proximal regularisation.
%
%   The update order and the original acceptance condition for the TV
%   proximal result are intentionally retained for scientific fidelity.

    if nargin < 5, options = struct(); end
    options = set_default(options, 'iterations', 1000);
    options = set_default(options, 'gamma', 0.1);
    options = set_default(options, 'initial_step_factor', 0.01);
    options = set_default(options, 'minimum_step', 1e-30);
    options = set_default(options, 'plot_interval', 1);
    options = set_default(options, 'pause_duration', 0.5);
    options = set_default(options, 'show_plots', true);

    if ~isequal(size(object), size(measurement), size(detector_mask), size(psf))
        error('Object, measurement, detector mask, and PSF must have equal sizes.');
    end

    [m,n] = size(object);
    pad_rows = round(m/2);
    pad_cols = round(n/2);

    % Zero-pad all arrays to reduce circular-convolution boundary effects.
    reference = zeros(m + 2*pad_rows, n + 2*pad_cols);
    data = reference;
    mask = reference;
    padded_psf = reference;
    reference(pad_rows+1:pad_rows+m, pad_cols+1:pad_cols+n) = object;
    data(pad_rows+1:pad_rows+m, pad_cols+1:pad_cols+n) = measurement;
    mask(pad_rows+1:pad_rows+m, pad_cols+1:pad_cols+n) = detector_mask;
    padded_psf(pad_rows+1:pad_rows+m, pad_cols+1:pad_cols+n) = psf;

    % Initial estimate and algorithm parameters (same initialisation).
    estimate = data;
    previous_estimate = estimate;
    acceleration = 0;
    gamma = options.gamma;

    history.data_fidelity = zeros(options.iterations,1);
    history.mse = zeros(options.iterations,1);
    history.psnr = zeros(options.iterations,1);
    history.ssim = zeros(options.iterations,1);

    initial_maximum = max(estimate(:));
    if initial_maximum > 0
        normalized_estimate = estimate ./ initial_maximum;
    else
        normalized_estimate = estimate;
    end

    % SSIM window: Gaussian 11-by-11, sigma=1.5.
    coordinates = -5:5;
    [X,Y] = meshgrid(coordinates, coordinates);
    window = exp(-((X.^2 + Y.^2) ./ (2*1.5^2)));
    window = window ./ sum(window(:));

    if options.show_plots
        figure('Name','Extended-FOV reconstruction metrics');
        figure('Name','Extended-FOV reconstruction');
    end

    for iteration = 1:options.iterations
        previous_accelerated = estimate;
        accelerated = estimate + acceleration * (estimate - previous_estimate);

        % Backtracking gradient-descent step for data fidelity.
        step = options.initial_step_factor * norm(abs(accelerated), 'fro');
        accepted = false;
        while ~accepted && step > options.minimum_step
            predicted = convfft1(accelerated, padded_psf) .* mask;
            fidelity = norm(abs(data - predicted), 'fro')^2;

            gradient = -convfft2(data - predicted, padded_psf);
            gradient_norm = norm(gradient, 'fro');
            if gradient_norm == 0
                accepted = true;
                trial = accelerated;
                break;
            end
            gradient = gradient ./ gradient_norm;

            trial = accelerated - step * gradient;
            trial_prediction = convfft1(trial, padded_psf) .* mask;
            trial_fidelity = norm(abs(data - trial_prediction), 'fro')^2;

            if trial_fidelity < fidelity
                accepted = true;
            else
                step = step * 0.5;
            end
        end

        if ~accepted
            warning('Backtracking did not find an acceptable step at iteration %d. Stopping.', iteration);
            history = trim_history(history, iteration-1);
            break;
        end

        % Positivity constraint.
        trial = trial .* (trial > 0);

        % Conditional TV proximal update (original decision rule retained).
        change_before_tv = norm(abs(trial - previous_accelerated), 'fro');
        [tv_candidate, ~] = prox_tv(trial, gamma);
        change_due_to_tv = norm(abs(trial - tv_candidate), 'fro');
        if change_due_to_tv > 0.95 * change_before_tv
            gamma = 0.99 * gamma;
            trial = tv_candidate;
        end

        % Preserve the original acceleration update order.
        acceleration = iteration / (iteration + 3);
        previous_estimate = estimate;
        estimate = trial;

        % The original code normalizes the reconstruction by its maximum
        % before calculating full padded-domain image metrics.
        maximum_value = max(estimate(:));
        if maximum_value > 0
            normalized_estimate = estimate ./ maximum_value;
        else
            normalized_estimate = estimate;
        end

        history.data_fidelity(iteration) = fidelity;
        difference = reference - normalized_estimate;
        history.mse(iteration) = mean(difference(:).^2);
        history.psnr(iteration) = ImgPSNR(reference, normalized_estimate);
        [history.ssim(iteration), ~] = ssim_index(normalized_estimate, reference, ...
            [0.01 0.03], window, 1);

        if options.show_plots && mod(iteration, options.plot_interval) == 0
            figure(1);
            subplot(2,2,1); plot(1:iteration, history.data_fidelity(1:iteration));
            title('Data fidelity'); xlabel('Iteration'); grid on;
            subplot(2,2,2); plot(1:iteration, history.mse(1:iteration));
            title('MSE'); xlabel('Iteration'); grid on;
            subplot(2,2,3); plot(1:iteration, history.ssim(1:iteration));
            title('SSIM'); xlabel('Iteration'); grid on;
            subplot(2,2,4); plot(1:iteration, history.psnr(1:iteration));
            title('PSNR'); xlabel('Iteration'); grid on;

            figure(2);
            imagesc(normalized_estimate); axis image; colormap gray;
            title(sprintf('Reconstruction: iteration %d', iteration));
            drawnow;
            if options.pause_duration > 0
                pause(options.pause_duration);
            end
        end
    end

    reconstruction = normalized_estimate;
end

function options = set_default(options, field, value)
    if ~isfield(options, field) || isempty(options.(field))
        options.(field) = value;
    end
end

function history = trim_history(history, number_of_iterations)
    fields = fieldnames(history);
    for k = 1:numel(fields)
        history.(fields{k}) = history.(fields{k})(1:number_of_iterations);
    end
end
