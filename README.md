# Extended-field-of-view computational imaging

This repository contains MATLAB code for simulating a single-shot computational imaging system that extends the recorded field of view beyond the physical boundary of a detector. The implementation follows the numerical workflow of Malik, Elangovan and Khare (2021).

The system uses an engineered **multiple-point impulse response (MPIR)**. Instead of mapping each object point to one image point, the engineered point-spread function (PSF) distributes its response over multiple locations. The detector records only the central region of the resulting intensity distribution. A computational reconstruction then estimates the larger object from this truncated measurement.

## Method overview

For an object intensity distribution \(x\) and engineered PSF \(h\), the simulated measurement is represented schematically as

\[
 y = M(x * h) + n,
\]

where \(*\) denotes the centred Fourier-domain convolution used in the code, \(M\) is the central detector mask, and \(n\) represents Poisson noise. The reconstruction estimates a nonnegative image by fitting the measured detector data while applying total-variation (TV) regularisation. In compact form, the intended reconstruction objective is

$$
\hat{x} = \arg\min_{x \geq 0} C(x)
= \arg\min_{x \geq 0}
\left[
\frac{1}{2}\left\|y-M(x*h)\right\|_2^2
+\lambda\|x\|_{\mathrm{TV}}
\right]
$$

The minimization is performed alternatively using an accelerated gradient-based scheme. The TV regularisation is handled through a proximal operator (prox_tv), while the non-negativity constraint is enforced during reconstruction.
## Repository structure

```text
Extended-FOV-Imaging/
├── main_extended_FOV.m
├── functions/
│   ├── build_psf.m
│   ├── simulate_measurement.m
│   ├── reconstruct_image.m
│   ├── convfft1.m
│   ├── convfft2.m
│   ├── prox_tv.m
│   ├── gradient_op.m
│   ├── div_op.m
│   └── norm_tv.m
├── metrics/
│   ├── ImgPSNR.m
│   └── ssim_index.m
├── data/
│   └── cameraman.tif
├── results/
├── CITATION.cff
├── THIRD_PARTY_NOTICES.md
└── README.md
```

## Run the simulation

1. Download or clone this repository.
2. Open MATLAB or GNU Octave.
3. Set the current working directory to the repository root.
4. Run:

```matlab
main_extended_FOV
```

The default input is `data/cameraman.tif`. The PSF coordinates in `build_psf.m` are defined on a 256-by-256 grid; the input object must therefore be 256-by-256 pixels. To use another image, place it in `data/` and update `image_file` in `main_extended_FOV.m`.

The script displays the engineered PSF, detector measurement and reconstruction, and saves the numerical outputs to `results/extended_FOV_results.mat`.

## Software requirements

- **MATLAB:** The simulation uses `poissrnd` for Poisson noise generation, which requires the Statistics and Machine Learning Toolbox. The code also requires MATLAB functions for image reading and numerical array operations. Confirm that `imread` is available in your MATLAB installation.
- **GNU Octave:** The script requires an Octave installation with `imread` and `poissrnd` available. These are commonly provided through the `image` and `statistics` packages, respectively. Install and load them if needed:

```matlab
pkg install -forge image
pkg install -forge statistics
pkg load image
pkg load statistics
```

The exact compatibility of package versions has not yet been established in a clean environment.

## Parameters

The principal simulation settings are defined near the top of `main_extended_FOV.m`:

- Object and PSF size: 256 × 256 pixels
- Number of impulses in the MPIR: 41
- Gaussian broadening parameter: 0.5 pixels
- Active detector size: 128 × 128 pixels
- Poisson-noise scaling: \(10^5\)
- Reconstruction iterations: 1000
- Initial TV parameter: 0.1

The 41 impulse coordinates and the 5-by-5 Gaussian broadening kernel are defined in `functions/build_psf.m`.

## Validation status

The repository has been reorganised from the supplied MATLAB source, but the complete project has **not yet been independently run and validated in a clean MATLAB or Octave installation**. Consequently, no reference PSNR, SSIM, or runtime is reported here. These values should be added only after running the repository and recording the software version, input image, parameter settings, and measured outputs.

## Reference

R. Malik, R. Elangovan, and K. Khare, “Computational imaging with an extended field of view,” *Journal of Optics*, **23**(8), 085703 (2021). https://doi.org/10.1088/2040-8986/ac0ff6

## Code and third-party notices

This repository contains a mixture of project code and third-party code. See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for the notices associated with the UNLOCBOX TV routines and the SSIM implementation. No single repository-wide licence is asserted for all files. Check the relevant notices and obtain any permissions required for your intended use or redistribution.
