function z = convfft2(a, b)
%CONVFFT2 Centred FFT-domain correlation/adjoint operation.
    A = fftshift(fft2(ifftshift(a)));
    B = fftshift(fft2(ifftshift(b)));
    z = real(fftshift(ifft2(ifftshift(A .* conj(B)))));
end
