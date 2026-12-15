# Run an inversion

Start Julia with `julia --project=. --threads=auto` from the repository root.
Use a `Float64` matrix of finite intensities whose rows and
columns follow the detector image. One `pbasex` call processes one image.
The default quadrant geometry requires a square image. Half-plane
geometry also accepts rectangular images. Convert other image types explicitly
with `Float64.(image)`. For `pbasex_counts`, each pixel must also contain
a finite, nonnegative whole number of detected electrons.

```julia
using PBASEX, DelimitedFiles

image = readdlm("examples/image.txt", Float64)
basis_path = joinpath(mkpath("data"), "gaussian_r512_k128_l4.h5")
result = pbasex(image; basis=basis_path, center=(512, 512), make_images=false)
```

The required `basis` keyword takes a file path or a loaded `BASISData`
object. Relative paths start from
the Julia working directory. PBASEX reads an existing file or creates one
at a new path whose parent directory exists. Set `make_images=true` to
include the fitted detector projection and Abel-inverted central slice.
[Basis selection](bases.md#select-a-basis)

| Geometry | Detector symmetry used | Default orders for a new basis |
| --- | --- | --- |
| `:quadrant` | Left–right and up–down reflection | `0, 2, 4` |
| `:half_plane` | Left–right reflection about the vertical physical axis | `0, 1, 2, 3, 4` |

## Set the image center and quadrants

`center` is a one-based integer tuple `(column, row)`. By default, Julia uses
`(div(size(image, 2), 2) + 1, div(size(image, 1), 2) + 1)`. Supply the measured
center when it differs from this default. Convert a NumPy zero-based
`[row, column]` pair by reversing its order and adding one to both coordinates.
For example, `[473, 476]` becomes `(477, 474)`.

### Align the polarization axis

The angular basis uses the vertical detector coordinate to calculate
`cos(theta)`. Supply an image with its polarization axis vertical. For a
horizontal axis, rotate the image 90° counterclockwise with `rotl90` and
transform its measured center using the original image width.

```julia
# For a horizontal-polarization image with NumPy center [473, 476].
column, row = 477, 474
aligned_image = rotl90(image)
aligned_center = (row, size(image, 2) + 1 - column)
result = pbasex(aligned_image; basis=basis_path, center=aligned_center, make_images=false)
```

For a 1024 × 1024 image, this gives `(474, 548)` in one-based
`(column, row)` coordinates. A transpose gives `(474, 477)` because it
swaps axes without reversing the new row axis. With all four quadrants
and even Legendre orders, the transposed and rotated images give
equivalent fits. With odd orders, the choice reverses the positive
direction in this example and therefore the odd beta signs. Quadrant
selection refers to the transformed image.

### Fit forward–backward asymmetry

Use `geometry=:half_plane` for a cylindrically symmetric image whose
vertical hemispheres can differ. Align the physical axis vertically and
orient its positive direction toward the top of the image. Pass a separate
basis filename for this geometry.

```julia
signed_basis = joinpath(mkpath("data"), "gaussian-half-plane-r512-l4.h5")
result = pbasex(aligned_image; basis=signed_basis, center=aligned_center,
                geometry=:half_plane, l=0:4, make_images=false)
result.legendre_orders[2:end]  # The order of the beta columns
```

Half-plane mode averages the selected left and right pixels at each signed
axial coordinate. The axis column contributes once. Reconstructions mirror
only the columns. Flipping the image top to bottom and updating its center
reverses odd beta signs. The angle-integrated spectrum still comes from
order zero. Both geometries fit in detector-pixel intensity units.

The selected quadrants must include at least one from each hemisphere.
Where only one selected side has a pixel, the fit uses that measurement.
The half-plane fit excludes folded positions with no measured pixel.
Reuse the same detector coverage when reopening a named half-plane basis.
[Theory and analytic example](forward-backward-asymmetry.md)

### Select quadrants

`quadrant_filter` takes a four-element integer vector of zeros and ones in
CPBASEX order.

| Index | Quadrant |
| --- | --- |
| 1 | Top-right |
| 2 | Top-left |
| 3 | Bottom-left |
| 4 | Bottom-right |

Use `[1, 1, 1, 1]` for all quadrants. In quadrant mode, `[1, 0, 0, 0]`
selects only the top-right. The quadrant fit averages the selected quadrants.
It infers the full distribution using the assumed reflection symmetries.
In half-plane mode, `[1, 0, 0, 1]`
selects the right side in both hemispheres.

In quadrant mode, the folded quadrant starts at the center and extends as far as the selected
quadrants have pixels in common. Julia crops or zero-pads each dimension to
the basis size. With all quadrants selected, the last radius with complete
detector coverage is the shortest distance from the center to any image edge.
For the aligned 1024 × 1024 example centered at `(474, 548)`, this radius
is 473 px.
Bins at larger radii depend on a fit to incomplete detector coverage.

## Set the energy scale and fit

| Keyword | Default | Meaning |
| --- | --- | --- |
| `alpha` | `1.0` | Positive calibration factor in `E = alpha * r^2`. With the default, the axis is in pixel². |
| `reg` | `0.0` | Nonnegative Tikhonov regularization. With positive `reg`, the solver uses `s / (s^2 + reg)` for singular value `s`. At zero it takes a pseudoinverse with a numerical cutoff. |
| `nonnegative` | `:none` | Set to `:spectrum` for a nonnegative sampled energy spectrum or `:density` for a nonnegative sampled density in `pbasex` or `pbasex_shots`. |
| `constraint_angles` | `0:5:180` in density mode | Polar angles in degrees, from the positive symmetry axis, used with `nonnegative=:density`. |
| `make_images` | `true` | Return the fitted projection and inverted slice. Set to `false` to skip generating or reading the central-slice matrix. |

### Choose a fit mode

Use `nonnegative=:none` as the baseline for quantitative comparisons. Set
`:spectrum` if you need nonnegative angle-integrated yield at the native
energy samples. Use `:density` if you also need a nonnegative reconstructed
density at the selected radius–angle points.

When comparing the modes, use the same data, basis, detector alignment,
calibration, `reg`, and energy windows. Compare the fitted peak yields
and betas. Compare detector residuals when the input and reconstructed
images share a center and size. Positivity can change a weak feature's
yield even when the bright peaks look similar. [Weak-line injection tests](model-experiment.md#weak-line-injection-above-the-doublet)

Use `pbasex_counts` for analytic Poisson errors on the linear fit. With a
corrected event checkpoint, `pbasex_shots` can estimate uncertainties for
any of the three modes. [Compare modes with matched bootstrap draws](shot-uncertainties.md#compare-fit-modes-using-the-same-draws)

### Fit a nonnegative spectrum

```julia
fit = pbasex(aligned_image; basis=basis_path, center=(column, row),
             reg=10.0, nonnegative=:spectrum)
```

This option fits the detector pixels by minimizing the same sum of squared
residuals and Tikhonov penalty as the default fit, subject to
$I(E_j) \geq 0$ at each sampled energy $E_j$. At `reg=0`, it uses the
retained singular modes of the ordinary pseudoinverse. If the ordinary
spectrum already meets the constraint, `pbasex` returns that fit directly.
Otherwise the constraint can change the coefficients, both reconstructed
images and the anisotropies. Betas are undefined where the resulting spectrum
is zero.

Near zero, the fit checks the numerical precision of the radial sum at
each energy. A positive sample that does not bind the constraint keeps
its fitted value, even beside a much brighter peak. Its beta can still
have a large statistical uncertainty when the isotropic yield is weak.

The constraint covers the angle-integrated spectrum on the native grid.
The angular distribution, the reconstructed slice and the continuous radial
basis between sampled energies are unconstrained. Compare peak yields and
detector residuals when assessing its effect on experimental data.

Pass the same option to `pbasex_shots` to obtain [bootstrap error bars
from constrained refits](shot-uncertainties.md#bootstrap-a-nonnegative-spectrum).
`pbasex_shot_yields` reports additive contributions from the linear fit.

### Fit a nonnegative density on a polar grid

```julia
fit = pbasex(aligned_image; basis=basis_path, center=(column, row),
             reg=10.0, nonnegative=:density, constraint_angles=0:5:180)
```

At each basis radius $r_j$, the solver evaluates the fitted density using
the radial functions $g_k$ from the basis file and the Legendre polynomials
of the fit:

$$
f(r_j,\theta_m) =
\frac{1}{4\pi}\sum_{k,\ell} c_{k\ell}\,g_k(r_j)P_\ell(\cos\theta_m).
$$

The fit minimizes the same detector residual plus regularization penalty
subject to $f(r_j,\theta_m)\geq 0$ at each selected pair. The isotropic
component is also constrained at every radius, so the sampled spectrum
is nonnegative even for a sparse custom angle grid. At the origin the
polar angle is undefined and the fit constrains only the isotropic term,
consistent with the central-slice convention.

The returned spectrum, betas, projection and slice all come from the
refitted coefficients. The solver checks feasibility on the sampled grid
and checks the constraints that determine the optimum in their local
density units. When the solver identifies a zero isotropic yield, it
returns zero spectrum and `NaN` for beta. A zero at a single polar angle
can still have positive angle-integrated yield.

If several constraints together force the yield to zero, the solver can
leave a tiny positive remainder. Dividing an angular moment by that
remainder can produce a finite, physically meaningless beta. Interpret
beta only where the isotropic yield is resolved. A weak but resolved peak
can still have a meaningful beta with a large uncertainty.
[Example with identical shots](shot-uncertainties.md#interpret-constrained-intervals-near-zero-yield)

Roundoff can leave a small negative residual at a binding constraint.
Values between constrained radii or angles, including Cartesian
slice pixels between polar grid points, can still be negative. Use a finer
`constraint_angles` grid to constrain more directions. Half-plane fits
with odd orders use both hemispheres, with 0° along the positive symmetry
axis and 180° along the negative axis.

[Bootstrap the density constraint](shot-uncertainties.md#bootstrap-a-nonnegative-density)
with `pbasex_shots`.

### Physical units and peak yields

For a histogram of detected electrons on a unit-pixel grid, both geometries
return the following quantities. Any prior rescaling of the input intensity
carries through to the spectrum and both images.

- `IE` samples the angle-integrated yield density $dN/dE$. Its units are
  electrons/eV when $E$ is calibrated in eV, or electrons/px² at `alpha=1`.
  The fitted electron yield in a peak is $\int_{E_a}^{E_b} I(E)\,dE$.
  Integrate with the actual spacing of `result.E`, interpolating at the
  window edges. The factor $r/(2\alpha)$ in `IE` already accounts for the
  change of variable $E=\alpha r^2$. The least-squares fit does not impose
  exact count conservation.
- `reconstructed_image` gives the fitted detector projection in electrons
  per detector pixel. Each pixel samples the line-of-sight integral of the
  fitted 3D density. `residuals` uses the same units.
- `inverted_image` samples that 3D density in the central plane, in
  electrons/px³ for velocity coordinates expressed in detector pixels.
  A count in a finite slab requires integrating the density over the slab
  volume. Summing the 2D slice alone omits its depth.

For raw detector counts, `pbasex_counts` performs one inversion and propagates
counting errors through the fit. Choose the energy intervals for the observable
you want to report.

| Observable | What to pass | Where to read the values and errors |
| --- | --- | --- |
| [Spectrum and betas at each native energy](counting-errors.md#spectrum-and-betas-on-the-native-grid) | Omit `windows` | `analysis.result.IE` and `analysis.spectrum_se`, or `analysis.result.betas` and `analysis.beta_se` |
| [Integrated yield and betas for selected peaks](counting-errors.md#integrated-yield-and-betas-for-selected-peaks) | One `(low, high)` pair per interval in `windows` | `analysis.windows[i]` contains `yield`, `yield_se`, `betas`, and `beta_se` |
| [Bin-averaged spectrum and betas on a uniform grid](counting-errors.md#yield-preserving-spectrum-and-betas-on-a-uniform-energy-grid) | Adjacent, equal-width intervals in `windows` | Read each bin's `spectrum` and `spectrum_se`. Use its betas and beta errors directly. |

## Read and save the results

For a corrected event checkpoint with shot IDs, use `pbasex_shots` to
estimate uncertainty from the spread across whole shots. It accepts an
existing basis and any collection of energy windows.

Both `pbasex_counts` and `pbasex_shots` take `center=(column, row)` in
one-based bins of the original histogram. For horizontal polarization,
`rotation=90` turns the detector's right edge toward the top of the fit
image. Use `rotation=-90` to turn its left edge toward the top instead.
This choice sets the positive axial direction for odd Legendre orders.
The default is zero degrees. Multiples of 90° preserve the pixel counts
exactly. Both functions transform the center along with the data.

[Shot-resolved example and output fields](counting-errors.md#shot-resolved-uncertainties-from-a-corrected-checkpoint)

For a uniform spectrum, the [side-by-side Julia example](shot-uncertainties.md#a-uniform-spectrum-from-either-input)
uses the same window definitions and plotting fields for both inputs.
The [step-by-step mathematical derivation](uncertainty-derivation.md) explains
why the fitted yields agree and how each function calculates an error bar.

The following fields belong to the ordinary inversion result. Access them
directly after `pbasex`, or through `analysis.result` after `pbasex_counts`.

| Field | Shape and meaning |
| --- | --- |
| `E` | Vector of `length(x)` energy samples on the basis grid. |
| `IE` | Vector of `length(x)` samples of $dN/dE$. |
| `betas` | Matrix with one row per energy and one column per nonzero Legendre order, in basis order. Each value is the corresponding angular component divided by `IE`. At zero `IE`, entries are `NaN`. |
| `legendre_orders` | Legendre orders in coefficient-column order, including zero. `legendre_orders[2:end]` labels the beta columns. |
| `coefficients` | Matrix with `length(k)` radial centers as rows and `length(l)` Legendre orders as columns. |
| `reconstructed_image` | Fitted detector projection, or `nothing` with `make_images=false`. |
| `inverted_image` | Abel-inverted central slice, or `nothing` with `make_images=false`. |
| `residuals` | Input minus reconstructed projection when both grids have the same size and center. Otherwise `nothing`. |

An image reconstructed from a basis of length `nx` has side length
`2 * nx - 1` and center `(nx, nx)`. This makes the output grid independent of
the input image size and measured center.

Beta values can be sensitive to small fit differences where the intensity
is weak. For a basis comparison, report the intensity range used to
compare the beta curves. [Worked comparison](matlab-migration.md#circularized-image-with-aligned-polarization)

Save the spectrum and anisotropies from the example above using HDF5.

```julia
using HDF5

h5open("results.h5", "w") do file
    write(file, "E", result.E)
    write(file, "IE", result.IE)
    write(file, "betas", result.betas)
end
```

For a sequence of images, loop over matrices and pass the same named basis
when they share a grid and detector coverage. The same basis file can be used with
different values of `alpha` and `reg`.

## Live spectra from single-shot images

HGCM.jl can send each finalized centroid directly to PBASEX as it processes
a raw frame. PBASEX accumulates the linear spectrum using a precomputed
response for each folded pixel. The same setup can fit successive frames
without building a centroid histogram for each shot. [HGCM.jl repository](https://github.com/jakiesumrain/HGCM.jl)

### Set up the packages and basis

Use Julia 1.12 or later in the Julia 1 series. The serial example requires
HGCM with the `overlap_method` option and PBASEX with
`CentroidSpectrumAccumulator`. Use checkouts that include these changes.
[HGCM PR #6](https://github.com/jakiesumrain/HGCM.jl/pull/6) ·
[PBASEX PR #20](https://github.com/jakiesumrain/PBASEX-Julia/pull/20)

Run the clone commands for any checkout you still need.
The example expects the repositories in sibling directories.

```sh
git clone https://github.com/jakiesumrain/PBASEX-Julia.git
git clone https://github.com/jakiesumrain/HGCM.jl.git
cd PBASEX-Julia
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

The script below adds the sibling HGCM project to Julia's load path. Run
the setup and the script from `PBASEX-Julia` so their relative paths resolve.

The callback fit requires a square frame and an unweighted quadrant basis.
It assumes reflection symmetry about both detector axes. Reuse an existing
basis or create one before acquisition.
For example, start Julia with `julia --project=. --threads=auto` and build a
Gaussian basis with 512 radial samples, 256 centers, and Legendre orders 0,
2, and 4. Choose a grid that covers the radii of interest for your detector.
[Basis settings and file reuse](bases.md#select-a-basis)

```julia
using PBASEX

basis_path = joinpath(mkpath("data"), "live_r512_k256_l4_sigma1p6.h5")
BASISData(basis_path; x=0:511, k=0.5:2:510.5, l=0:2:4,
          params=[1.6], make_images=false)
```

### Pass each HGCM detection to the fit as it is finalized

Package precompilation covers the PBASEX accumulation and reduction steps.
Before timing a run, load your basis, build the response table, and process
one representative frame to compile the HGCM-specific callback.

Save the example as `live_spectrum.jl`. It reads one `UInt16` frame from
`raw/data`, a three-dimensional HDF5 dataset with axes `(x, y, shot)` in
Julia. For another storage layout, change the frame read to match it.
If your acquisition already supplies a matrix in that order, use it
directly as `frame`.

Set `center` to the one-based `(column, row)` detector center **before**
rotation. Set `rotation` to a counterclockwise multiple of 90° that aligns
the physical symmetry axis vertically. The example maps `(477, 474)` to
`(474, 548)` on a 1024 × 1024 detector. PBASEX applies the rotation to a
lookup table during setup, while HGCM reads the original frame. The
centroiding settings shown are for one detector run. The example selects
gradient splitting explicitly. Choose the threshold, area limits, and merge
radius for your data. [HGCM parameter selection](https://github.com/jakiesumrain/HGCM.jl/blob/main/docs/parameter-selection.md)

```julia
pushfirst!(LOAD_PATH, abspath("..", "HGCM.jl"))

using HDF5: h5open
using HGCM: Settings, Workspace, clipped_background!, foreach_detection!
using PBASEX

raw_path, basis_path, shot, output_path = ARGS
shot_index = parse(Int, shot)
frame = h5open(raw_path, "r") do file
    file["raw/data"][:, :, shot_index]
end

# HGCM uses frame[x, y]. PBASEX expects (rows, columns).
columns, rows = size(frame)
isfile(basis_path) || error("Basis file not found at $basis_path")
fit = let basis = BASISData(basis_path; make_images=false)
    PrecomputedCentroidSpectrum(basis, (rows, columns);
        center=(477, 474), rotation=90, alpha=1.0, reg=10.0)
end
workspace = Workspace(labeling=:tiled)
settings = Settings(threshold=28, min_area=2, overlap_area=200,
                    overlap_method=:gradient, merge_radius=1.5)
accumulator = CentroidSpectrumAccumulator(fit)

function spectrum_from_frame!(accumulator, workspace, frame, settings)
    PBASEX.reset!(accumulator)
    background = clipped_background!(workspace, frame)
    foreach_detection!(accumulator, workspace, frame, settings; background)
    return PBASEX.spectrum(accumulator)
end

spectrum = spectrum_from_frame!(accumulator, workspace, frame, settings)
open(output_path, "w") do io
    println(io, "E,IE")
    for (energy, density) in zip(spectrum.E, spectrum.IE)
        println(io, energy, ',', density)
    end
end
```

Pass the raw file, existing basis, one-based shot number, and output CSV.

```sh
julia --project=. --threads=8 live_spectrum.jl raw_shots.h5 data/live_r512_k256_l4_sigma1p6.h5 1 shot_1.csv
```

With `alpha=1.0`, `E` is the native (r^2) grid in px² and `IE` is the
fitted electron yield density in electrons per px². Set `alpha` to your
energy calibration in eV per px² to obtain `E` in eV and `IE` in electrons
per eV. The fit keeps all Legendre orders in the basis and returns the
angle-integrated spectrum.

With fixed binning and fit settings, summing the linear shot spectra agrees
with fitting the pooled centroid histogram to floating-point precision.

For later frames with the same shape and settings, reuse the workspace,
fit, and accumulator. Call `spectrum_from_frame!` once per frame. It clears
the accumulator before processing, including after an interrupted shot.
Frames processed concurrently can share the fit and each need their own
HGCM workspace and PBASEX accumulator. Prepare the fit and run a
representative frame before acquisition to account for setup and compilation.
The response table uses eight bytes per radial center per folded pixel,
or 512 MiB for 256 centers on a 512 × 512 grid. Rebuild it if you change
the basis, frame shape, center, rotation, quadrant selection, calibration,
or regularization.

### Fit flash profiles with private tallies

Use an HGCM checkout with `ParallelWorkspace` and `foreach_detection_parallel!`
and a PBASEX checkout with `spectrum(tallies)`.
[HGCM PR #7](https://github.com/jakiesumrain/HGCM.jl/pull/7) ·
[PBASEX PR #22](https://github.com/jakiesumrain/PBASEX-Julia/pull/22)

Start Julia with multiple compute threads. Reuse the prepared `fit` from the
example above and prepare a measured `profile` with the
[HGCM flash calibration guide](https://github.com/jakiesumrain/HGCM.jl/blob/main/docs/flash-fit-calibration.md).

```julia
using HGCM: FlashFit, ParallelWorkspace, foreach_detection_parallel!

flash_fit = FlashFit(profile; min_amplitude)
settings = Settings(; threshold, min_area, overlap_area, overlap_method=:profile, flash_fit)
workers = Threads.nthreads()
workspace = ParallelWorkspace(; workers)
tallies = [CentroidSpectrumAccumulator(fit) for _ in 1:workers]

function profile_spectrum_from_frame!(tallies, workspace, frame, settings)
    foreach(PBASEX.reset!, tallies)
    background = clipped_background!(workspace, frame)
    foreach_detection_parallel!(tallies, workspace, frame, settings; background)
    return PBASEX.spectrum(tallies)
end

spectrum = profile_spectrum_from_frame!(tallies, workspace, frame, settings)
```

Set `min_amplitude`, `threshold`, `min_area`, and `overlap_area` from your
detector calibration. Use a different workspace and set of tallies for each
concurrent frame. All tallies share the prepared fit. The function waits for
every worker before evaluating the combined spectrum. The sum can differ
from the inline callback by floating-point roundoff.

### Fit a prepared centroid histogram

Load the factors once, then call `pbasex` with the same basis for each
frame. Orient each histogram so the physical symmetry axis is vertical.
The center uses one-based `(column, row)` coordinates in the oriented
histogram.

```julia
basis = BASISData("data/live_r512_k256_l4_sigma1p6.h5"; make_images=false)

# Repeat for each Float64 centroid histogram.
oriented_histogram = rotl90(count_histogram)
spectrum = pbasex(oriented_histogram; basis, center=(474, 548), reg=10.0,
                  spectrum_only=true, projection=:auto)
energy, intensity = spectrum.E, spectrum.IE
```

`spectrum_only=true` returns the native energy grid and energy density.
The calculation keeps the full angular basis in the inversion and
evaluates only the isotropic spectrum for an ordinary linear fit.
The default `projection=:dense` uses dense multiplication.
With `projection=:auto`, eligible sparse fits accumulate only the
nonzero folded detector pixels. Signed values contribute with their
original sign. The automatic path uses sparse projection up to 1/32
occupancy of the folded basis grid and uses dense multiplication above
that. Use `projection=:sparse` to force sparse projection on an unweighted
quadrant fit with image reconstruction and constraints off.

### Fit HGCM detections directly

For an unweighted quadrant fit, prepare a `CentroidSpectrum` once using
the original frame shape and center. Pass the existing detections from
HGCM's `centroid!` directly to the prepared fit.

```julia
fit = CentroidSpectrum(basis, (1024, 1024);
    center=(477, 474), rotation=90, reg=10.0)

# Repeat after centroiding each frame.
E, IE = fit(detections)
```

Each detection contributes one count at `(floor(Int, y), floor(Int, x))`
in the original detector grid. HGCM's brightness weight does not enter
the count spectrum. The fit applies the same rotation, quadrant folding,
and averaging as the histogram workflow. It builds no full detector image
and reuses the mapping for each frame.

### Precompute the response for a fixed setup

For repeated acquisitions with the same fit settings, prepare a
`PrecomputedCentroidSpectrum` and pass it the detection list for each frame.

```julia
fit = PrecomputedCentroidSpectrum(basis, (1024, 1024);
    center=(477, 474), rotation=90, reg=10.0)

E, IE = fit(detections)
```

Use `PrecomputedCentroidSpectrum(sparse_fit)` to reuse the settings of an
existing `CentroidSpectrum`. The constructor precomputes each folded pixel's
response in the isotropic radial coefficients. Each detection adds one
weighted response column. The fit then evaluates the coefficients on the
native energy grid. With the same fit settings, results agree with the
sparse fit to floating-point precision.
