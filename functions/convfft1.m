function z = convfft1(a, b)
%CONVFFT1 Centred two-dimensional circular convolution using FFTs.
    A = fftshift(fft2(ifftshift(a)));
    B = fftshift(fft2(ifftshift(b)));
    z = real(fftshift(ifft2(ifftshift(A .* B))));
end
