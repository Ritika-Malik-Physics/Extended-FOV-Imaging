%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Extended Field-of-View Imaging
%
% MATLAB implementation of Algorithm 2:
% Alternating Minimization via Proximal
% Gradient Descent
%
% Based on:
% R. Malik, R. Elangovan and K. Khare,
% "Computational imaging with an extended
% field of view", Journal of Optics,
% 23(8), 085703 (2021).
%
% DOI: 10.1088/2040-8986/ac0ff6
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear;
close all;
clc;

%% 1. Set paths and simulation parameters
project_folder = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(project_folder, 'functions')));
addpath(genpath(fullfile(project_folder, 'metrics')));

image_file = fullfile(project_folder, 'data', '2phase.png');

image_size = 256;          % Object and PSF dimensions
number_of_impulses = 41;   % Fixed by the PSF coordinates in build_psf.m
gaussian_sigma = 0.5;      % Impulse broadening parameter
detector_size = 128;       % Active detector width and height
photon_scale = 1e5;        % Poisson-noise scaling used in the original code

reconstruction_options.iterations = 1000;
reconstruction_options.gamma = 0.1;
reconstruction_options.initial_step_factor = 0.01;
reconstruction_options.minimum_step = 1e-30;
reconstruction_options.plot_interval = 1;
reconstruction_options.pause_duration = 0.5;
reconstruction_options.show_plots = true;

%% 2. Load the object image

if ~exist(image_file, 'file')
    error('Input image not found: %s', image_file);
end

% Read input image
input_image = imread(image_file);

% Convert RGB image to grayscale
if ndims(input_image) == 3
    input_image = rgb2gray(input_image);
end

% Convert image intensity to double precision [0,1]
if isinteger(input_image)
    input_image = double(input_image) / double(intmax(class(input_image)));
else
    input_image = double(input_image);
end

% Resize image to match PSF dimensions
object = imresize(input_image, [image_size image_size], 'bicubic');

% Restrict interpolation values to the physical intensity range
object = min(max(object, 0), 1);

% Verify image dimensions
assert(isequal(size(object), [image_size image_size]), ...
    'Input image must be %d x %d.', image_size, image_size);

% Verify intensity range
fprintf('Object dimensions: %d x %d\n', size(object,1), size(object,2));
fprintf('Intensity range: %.6f to %.6f\n', min(object(:)), max(object(:)));


%% 3. Construct the engineered point-spread function
psf = build_psf(image_size, gaussian_sigma);

figure('Name','Engineered PSF');
imagesc(psf);
axis image;
colormap gray;
colorbar;
title(sprintf('Engineered PSF (%d impulses)', number_of_impulses));
xlabel('Pixel');
ylabel('Pixel');

%% 4. Generate the truncated detector measurement
[measurement, detector_mask, noiseless_detector_data] = ...
    simulate_measurement(object, psf, detector_size, photon_scale);

figure('Name','Forward-model measurement');
subplot(1,3,1);
imagesc(object); axis image; colormap gray; title('Object');
subplot(1,3,2);
imagesc(detector_mask); axis image; title('Detector mask');
subplot(1,3,3);
imagesc(measurement); axis image; title('Noisy detector data');

%% 5. Reconstruct the extended-FOV image
[reconstruction, history] = reconstruct_image( ...
    object, measurement, detector_mask, psf, reconstruction_options);

%% 6. Display and save the reconstruction
figure('Name','Final extended-FOV reconstruction');
imagesc(reconstruction);
axis image;
colormap gray;
colorbar;
title('Reconstructed extended-FOV image');
xlabel('Pixel');
ylabel('Pixel');

results_folder = fullfile(project_folder, 'results');
if ~exist(results_folder, 'dir')
    mkdir(results_folder);
end

save(fullfile(results_folder, 'extended_FOV_results.mat'), ...
    'object', 'psf', 'detector_mask', 'measurement', ...
    'noiseless_detector_data', 'reconstruction', 'history', ...
    'gaussian_sigma', 'detector_size', 'photon_scale', ...
    'reconstruction_options');

fprintf('\nSimulation finished. Results saved in:\n%s\n', results_folder);
if ~isempty(history.mse)
    fprintf('Final MSE  : %.6g\n', history.mse(end));
    fprintf('Final PSNR : %.4f dB\n', history.psnr(end));
    fprintf('Final SSIM : %.6f\n', history.ssim(end));
end
