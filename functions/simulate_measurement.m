function [measurement, detector_mask, noiseless_crop] = simulate_measurement(object, psf, detector_size, photon_scale)
%SIMULATE_MEASUREMENT Simulate the truncated, noisy detector measurement.
%   The object is convolved with the PSF using the same centred Fourier
%   convention as the original script. Only the central detector region is
%   retained. Poisson noise is generated in that region.
%
%   measurement is returned on the original object grid, with zeros outside
%   the detector. detector_mask identifies the active detector pixels.

    if nargin < 3 || isempty(detector_size), detector_size = 128; end
    if nargin < 4 || isempty(photon_scale), photon_scale = 1e5; end

    if ndims(object) ~= 2 || size(object,1) ~= size(object,2)
        error('The object must be a square, two-dimensional image.');
    end
    if ~isequal(size(object), size(psf))
        error('The object and PSF must have identical dimensions.');
    end
    if mod(detector_size,2) ~= 0 || detector_size > size(object,1)
        error('detector_size must be even and no larger than the object.');
    end
    if any(object(:) < 0)
        error('The object intensity must be nonnegative for Poisson noise.');
    end

    image_size = size(object,1);
    centre = image_size / 2 + 1;
    half_detector = detector_size / 2;
    rows = (centre-half_detector):(centre+half_detector-1);
    cols = rows;

    detector_mask = zeros(size(object));
    detector_mask(rows, cols) = 1;

    % Forward model: centred circular convolution in the Fourier domain.
    object_spectrum = fftshift(fft2(ifftshift(object)));
    psf_spectrum = fftshift(fft2(ifftshift(psf)));
    image_spectrum = object_spectrum .* psf_spectrum;
    image_after_psf = fftshift(ifft2(ifftshift(image_spectrum)));

    % Detector truncation.
    noiseless_crop = real(image_after_psf(rows, cols));
    mean_signal = mean(noiseless_crop(:));
    if mean_signal <= 0
        error('The mean detector signal is not positive; Poisson scaling is undefined.');
    end

    % Preserve the original noise model and scaling.
    normalized_signal = noiseless_crop ./ mean_signal;
    noisy_counts = poissrnd(normalized_signal .* photon_scale);
    noisy_crop = (noisy_counts ./ photon_scale) .* mean_signal;

    measurement = zeros(size(object));
    measurement(rows, cols) = noisy_crop;
    measurement = measurement .* detector_mask;
end
