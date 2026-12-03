function h = build_psf(image_size, sigma)
%BUILD_PSF Construct the 41-impulse engineered PSF used in the study.
%   h = BUILD_PSF(image_size, sigma) places the original 41 impulses on
%   an image_size-by-image_size grid, broadens them with a 5-by-5 Gaussian,
%   and normalizes the resulting PSF to unit sum.
%
%   The impulse coordinates and Gaussian broadening follow the supplied
%   original main_extended_FOV.m script.

    if nargin < 1 || isempty(image_size)
        image_size = 256;
    end
    if nargin < 2 || isempty(sigma)
        sigma = 0.5;
    end
    if numel(image_size) ~= 1 || image_size ~= 256
        error('The supplied impulse coordinates are defined for a 256-by-256 PSF.');
    end
    if sigma <= 0
        error('sigma must be positive.');
    end

    h = zeros(image_size, image_size);

    % Original 9-impulse arrangement.
    h(129,129) = 1;
    h(66,66) = 1;   h(65,128) = 1;  h(65,192) = 1;
    h(127,67) = 1;  h(129,191) = 1;
    h(190,66) = 1;  h(192,129) = 1; h(190,191) = 1;

    % Additional impulse groups: 13, 17, 21, ..., 41 MPIR.
    h(66,98) = 1;   h(66,162) = 1;
    h(192,164) = 1; h(190,97) = 1;

    h(97,66) = 1;   h(98,191) = 1;
    h(161,190) = 1; h(157,67) = 1;

    h(81,82) = 1;   h(82,177) = 1;
    h(176,177) = 1; h(175,82) = 1;

    h(82,113) = 1;  h(81,147) = 1;
    h(178,148) = 1; h(177,114) = 1;

    h(112,82) = 1;  h(113,177) = 1;
    h(144,177) = 1; h(143,82) = 1;

    h(95,98) = 1;   h(162,164) = 1;
    h(97,162) = 1;  h(165,97) = 1;

    h(95,129) = 1;  h(127,164) = 1;
    h(127,97) = 1;  h(165,130) = 1;

    h(112,114) = 1; h(145,145) = 1;
    h(113,146) = 1; h(144,110) = 1;

    % Normalize the impulse array before broadening, as in the original.
    h = h ./ sum(h(:));

    % Finite-width impulse model: 5-by-5 Gaussian kernel.
    coordinates = -2:2;
    [X, Y] = meshgrid(coordinates, coordinates);
    gaussian = exp(-((X.^2 + Y.^2) ./ (2 * sigma^2)));
    gaussian = gaussian ./ max(gaussian(:));

    h = conv2(h, gaussian, 'same');
    h = h ./ sum(h(:));
end
