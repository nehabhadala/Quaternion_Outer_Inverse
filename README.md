# Quaternion Generalized Inverses in MATLAB

MATLAB code accompanying *Structure-preserving algorithms for quaternion outer inverses with applications*. The repository includes direct quaternion and complex-representation algorithms, numerical comparisons, color image restoration, and a Lorenz-system example.

To reproduce **Table 7 and Figure 5**, use the four `Modified_*_example.m` scripts listed under [Image restoration](#image-restoration).

## Requirements

- MATLAB (reported experiments used R2024b)
- Quaternion Toolbox for MATLAB (QTFM)
- Image Processing Toolbox for image restoration

Keep the supplied `.m` files together, set their directory as MATLAB's Current Folder, and make sure QTFM is on the MATLAB path. Place the input images in the `Input_images/` subfolder.

## Methods

| Algorithm | Outer inverse | Pseudoinverse | Image results label |
| --- | --- | --- | --- |
| 1. QTFM SVD | `QTFM_X_compute` | `QTFM_pinv_compute` | `QTFM_SVD` |
| 2. Complex SVD | `Complex_X_compute` | `Complex_pinv_compute` | `Complex_SVD` |
| 3. QTFM full-rank factorization | `QTFM_X2L_compute` | `QTFM_pinv_compute_FR` | `QTFM_FR` |
| 4. Complex full-rank factorization | `Complex_X2L_compute` | `Complex_pinv_compute_FR` | `Complex_FR` |

The SVD constructions use `K = L = M = 0`. QTFM's `pinv` provides the toolbox baseline. The image experiments also include zero-order Tikhonov regularization as an independent deblurring method.

## Run numerical examples

Run each script separately in MATLAB. The commands use the original filenames, including the spelling of `Comparision`.

```matlab
Example_Right_Outer_Comparision
Example_Left_Outer_Comparison
Example_Pinv_Comparision
```

| Example | Values of k | Seed | Output folder |
| --- | --- | --- | --- |
| Right outer inverse | `5:5:100` | 42 | `Example_Right_Outer_Comparision_output/` |
| Left outer inverse | `5:5:100` | 321 | `Example_Left_Outer_Comparison_output/` |
| Pseudoinverse | `20:20:100` | 111 | `Example_Pseudoinverse_Comparison_output/` |

These matrix experiments use `m = 3*k`, `n = 2*k`, and 50 repeated evaluations on the same inputs per size. Outputs include elapsed times, residuals, rank diagnostics, numerical data, and PNG/EPS plots.

## Tolerance policy

For an `a`-by-`b` quaternion matrix `M`, the cutoffs are

```text
SVD       max(a,b) * eps * sigma_max(M)
Pivot     max(a,b) * eps * max_ij |M_ij|
Reduced   r * eps * sigma_max(R)
```

Here `eps` is the double-precision spacing at one, and `r` is the quaternion dimension of the reduced matrix `R`. Singular values and pivot magnitudes must strictly exceed their respective cutoffs.

- Algorithms 1 and 2 share the SVD cutoff for `W`. In the pseudoinverse experiments, `W = A'*A*A'`. Its singular values are the cubes of those of `A`, so its numerical rank can be smaller.
- Algorithms 3 and 4 share the pivot cutoff. Each applies its own reduced-matrix invertibility check without further singular-value truncation. With a positive threshold, the accepted pivot count can differ from the exact rank.
- QTFM `pinv` receives the SVD cutoff for `A`.

## Image restoration

### Run the four experiments

Place the original RGB PNG files in `Input_images/` beside the scripts. Each script generates its own blurred observation. Run the command in the matching row.

| RGB input | Height × width | (p, q) | MATLAB command | Output folder |
| --- | --- | --- | --- | --- |
| `parrot512.png` | 512 × 512 | (32, 16) | `Modified_Parrot_example` | `Modified_Parrot_example_Results/` |
| `ship7.png` | 512 × 768 | (32, 16) | `Modified_Ship_example` | `Modified_Ship_example_Results/` |
| `scenery.png` | 2400 × 2400 | (75, 32) | `Modified_Scenery_example` | `Modified_Scenery_example_Results/` |
| `elephant.png` | 2482 × 3374 | (34, 73) | `Modified_Elephant_example` | `Modified_Elephant_example_Results/` |

For a first run, try the Ship example in MATLAB.

```matlab
Modified_Ship_example
```

The scripts clear workspace variables and close figures. Each creates its output folder beside the script. Rerunning a script replaces files with the same names. Scenery and Elephant require substantially more time and memory than the smaller images.

### Shared observation and Tikhonov baseline

Each script represents the RGB image as a pure quaternion matrix `Xq`. It constructs the blur with `sigma = r = s = 3` and the image-specific dimensions above. All six methods use the same noise-free observation `Bq = Aq*Xq`, including its scalar component. The blurred PNG is a clipped RGB preview only.

Each script includes a local `tikhonov_operator` function. It minimizes the squared Frobenius data error plus a penalty on the squared Frobenius norm of the reconstruction. The quaternion SVD implementation uses

```text
alpha = 1e-10
lambda = alpha * sigma_max(Aq)^2
inverse coefficient for singular value d = d / (d^2 + lambda)
```

The same relative penalty is used for all four images. Tikhonov regularization has no hard singular-value cutoff.

### Reproduce Table 7

For each image, read `<Image>_results.csv` for the four performance measures and `<Image>_results.txt` for ranks, pivot counts, cutoffs, regularization parameters, and any failures. For example, the Ship files are `Ship_results.csv` and `Ship_results.txt`.

| Measure | Computation |
| --- | --- |
| Elapsed time (s) | One timed run per method in fixed order, without warm-up. Includes constructing the restoration operator and multiplying it by the observation. |
| PSNR (dB) | Pooled RGB mean squared error after clipping to [0, 1], with peak value 1. |
| SSIM | Mean of the three channel-wise SSIM values after clipping, with dynamic range 1. |
| RR | Frobenius norm of the RGB reconstruction error divided by that of the original RGB image, before clipping. |

The timed Tikhonov computation includes a fresh quaternion SVD. Input generation, external rank diagnostics, cutoff and parameter preparation, metric evaluation, and file output are excluded. Timings depend on the hardware and MATLAB environment.

The following counts were obtained in the reported experiments. For the Table 7 Rank/pivots column, use the corresponding diagnostic below. A dash applies to Tikhonov.

| Image | Algorithms 1 and 2, rank(W) | Algorithm 3, accepted pivots | Algorithm 4, accepted pivots | QTFM pinv, rank(A) |
| --- | ---: | ---: | ---: | ---: |
| Parrot | 477 | 480 | 480 | 480 |
| Ship | 477 | 480 | 480 | 480 |
| Scenery | 2173 | 2175 | 2175 | 2175 |
| Elephant | 2409 | 2414 | 2414 | 2414 |

The `<Image>_results.mat` files contain the numerical results, full observation components, raw and clipped RGB reconstructions, and method status. Parrot, Scenery, and Elephant also write `<Image>_progress.csv` after each method.

### Reproduce Figure 5

Use the individual PNGs in each results folder. The rows are Parrot, Ship, Scenery, and Elephant. Replace `<Image>` with the corresponding name, preserving capitalization.

| Column | Panel | Filename |
| --- | --- | --- |
| 1 | Original | `<Image>_original.png` |
| 2 | Blurred RGB preview | `<Image>_blur.png` |
| 3 | Algorithm 1 | `<Image>_QSVD.png` |
| 4 | Algorithm 2 | `<Image>_CSVD.png` |
| 5 | Algorithm 3 | `<Image>_QFR.png` |
| 6 | Algorithm 4 | `<Image>_CFR.png` |
| 7 | QTFM pinv | `<Image>_pinv.png` |
| 8 | Tikhonov | `<Image>_Tikhonov.png` |

Each script also saves `<Image>_comparison.png` as a combined preview.

## Lorenz example

Run `lorentz_final` to fit noisy Lorenz-system data. The script uses seed 321 for reproducible Gaussian noise.
