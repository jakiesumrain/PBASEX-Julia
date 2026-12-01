# Migrate from MATLAB CPBASEX

Start with the same detector image orientation, center, basis, energy
calibration, and regularization used in MATLAB. A shared basis isolates
differences between the solvers and preserves the original radial sampling.
[Align the polarization axis](usage.md#align-the-polarization-axis)

## Reuse a MATLAB basis in Julia

Pass a CPBASEX HDF5 basis containing `Up` to `pbasex`. Julia reads its grid
and handles the CPBASEX matrix orientations in the default
`geometry=:quadrant` mode. Julia's half-plane mode uses a native Julia
basis file with a signed vertical axis. Generate it under a separate
filename for odd-order fits. [Half-plane workflow](usage.md#fit-forwardbackward-asymmetry)

```julia
using PBASEX, DelimitedFiles

image = readdlm("examples/image.txt", Float64)
matlab_basis = "data/pbasex-matlab/examples/G_r512_k256_l10.h5"
isfile(matlab_basis) || error("Set matlab_basis to an existing CPBASEX HDF5 file.")
result = pbasex(image; basis=matlab_basis, center=(512, 512),
                alpha=1.0, reg=0.0, make_images=false)
writedlm("energy-spectrum.txt", hcat(result.E, result.IE), '\t')
```

Set `matlab_basis` to the path of your CPBASEX file. The guard ensures a
mistyped path stops the script before PBASEX tries to generate a new basis.
Leave the basis settings to the file, which may lack metadata such as the
original Gaussian width. Pass the `alpha` from your MATLAB analysis
explicitly to preserve its energy scale.

| MATLAB CPBASEX | Julia |
| --- | --- |
| `resizeFolded(foldQuadrant(image,x0,y0,filter),nx)` | Pass the original image with `center=(x0,y0)`, `quadrant_filter=filter`, and the basis file. The same one-based column and row coordinates apply. |
| `loadG(filename, makeImages)` | Pass `basis=filename` and `make_images=makeImages` with a Julia Boolean. |
| `regularization` | `reg` |
| `out.E`, `out.betas` | Same scale as `result.E`, `result.betas`. |
| `out.IE / 4`, `out.c / 4` | Same scale as `result.IE`, `vec(result.coefficients)`. |
| `out.recon`, `out.inv / (4*pi)` | Same scale as `result.reconstructed_image`, `result.inverted_image`. |

These conversions assume the standard MATLAB four-quadrant sum and apply
also to saved outputs from the earlier Julia quadrant convention. The current
Julia fit averages the selected quadrants and returns the same physical units
in both geometries. Existing basis files can be reused directly. For an image
stack, loop over its slices in Julia. See the
[usage guide](usage.md#set-the-image-center-and-quadrants) for geometry.

## Export a Julia basis for MATLAB

The following example generates a basis with the same grid, centers,
Gaussian width, and angular orders as the 512-radius comparison. It writes a
CPBASEX-compatible HDF5 file in a separate output directory.

```julia
using PBASEX, HDF5

x = collect(0:511)
k = collect(1.5:4:509.5)
l = collect(0:2:10)
basis = BASISData{Float64}(; x, k, l, params=[2.8])

output = joinpath(mkpath("data/julia-basis"), "G_r512_k128_l10.h5")
h5open(output, "w") do file
    write(file, "x", reshape(Float64.(x), :, 1))
    write(file, "k", reshape(k, 1, :))
    write(file, "l", reshape(Float64.(l), 1, :))
    write(file, "nk", fill(Float64(length(k)), 1, 1))
    write(file, "nl", fill(Float64(length(l)), 1, 1))
    write(file, "Up", basis.U)
    write(file, "S", reshape(basis.S, 1, :))
    write(file, "V", permutedims(basis.V))
    write(file, "frk", basis.frk)
    write(file, "Ginv", permutedims(basis.Ginv))
end
```

With CPBASEX on the MATLAB path, load the file with
`loadG('data/julia-basis/G_r512_k128_l10.h5', 1)`. This export uses a
quadrant basis and includes the central-slice matrix. Half-plane
files use a different row layout and slice normalization, so use them
with the Julia half-plane workflow.

## Validation results

Use the default linear fit (`nonnegative=:none`) for comparisons with the
MATLAB results below. [Optional fit modes in Julia](usage.md#choose-a-fit-mode)

These historical quadrant-mode comparisons used the earlier Julia intensity
convention, Julia 1.11.3 and MATLAB R2024b with all four quadrants selected.
The peak heights below are on that earlier scale. Relative L2 difference is the norm of the
elementwise difference divided by the norm of the reference output.

### Bundled example image

| Image and comparison | Result |
| --- | --- |
| Bundled 1023 × 1023 image, both solvers using the same basis | At most `8.0e-13` relative L2 error across the two shared-basis runs for all compared outputs, including spectra, coefficients, anisotropies, and reconstructed images. |
| Bundled image, independently generated bases | Relative L2 error of `1.50e-6` for the energy spectrum and `1.61e-6` for the inverted slice. |

MATLAB CPBASEX uses trapezoidal integration for the forward basis, while
Julia uses adaptive Gauss–Kronrod integration. Independently generated
Gaussian bases can therefore differ even when the input parameters agree.
[Bundled-image validation in PR #2](https://github.com/jakiesumrain/PBASEX-Julia/pull/2)

### Circularized image with aligned polarization

The separate 1024 × 1024 circularized image had a horizontal polarization
axis. The comparison used a 90° counterclockwise rotation and the transformed
one-based center `(474, 548)`. All three fits used `x=0:511`,
`k=1.5:4:509.5`, `l=0:2:10`, `alpha=1`, and `reg=0`. The Gaussian width
was 2.8 px and the spline knot spacing was 4 px.

| Energy spectrum comparison | Relative L2 difference through radius 473 px |
| --- | ---: |
| Julia and MATLAB using the same Gaussian basis file | `1.37e-14` |
| Julia and MATLAB using independently generated Gaussian bases | `8.44e-7` |
| Julia cubic B-spline vs. MATLAB Gaussian | 2.96% |

The 473 px limit is the last radius with complete detector coverage.
All fits placed the dominant peak at 189 px. The spline and MATLAB
Gaussian peak intensities were 537.3681 and 531.8590, respectively.
The fitted $\beta_2$ at that peak was +0.24100 with the spline and +0.24163
with either Gaussian fit. Across the 336 fully covered bins where all
three fits had at least 1% of their respective peak intensities, the
largest spline–Gaussian beta differences occurred at radii 13–22 px.
