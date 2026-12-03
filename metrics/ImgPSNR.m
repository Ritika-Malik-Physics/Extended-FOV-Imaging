function value = ImgPSNR(reference, estimate)
%IMGPSNR Peak signal-to-noise ratio using the reference-image peak value.
    if ~isequal(size(reference), size(estimate))
        error('The reference and estimate must have the same size.');
    end
    mse_value = mean((double(reference(:)) - double(estimate(:))).^2);
    peak_value = max(double(reference(:)));
    if mse_value == 0
        value = Inf;
    elseif peak_value <= 0
        value = NaN;
    else
        value = 10 * log10((peak_value^2) / mse_value);
    end
end
