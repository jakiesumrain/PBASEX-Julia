module CentroidSpectra

using ..PBASEXTypes: BASISData
using ..Inversion: inverse_filter, project_occupied_pixels, sparse_projection_limit,
                   validate_angular_orders, validate_detector_rows
using ..ImageProcessing: rotation_turns, rotated_grid
using ..ShotUncertainties: fold_lookup

export CentroidSpectrum, PrecomputedCentroidSpectrum, CentroidSpectrumAccumulator

"""
    CentroidSpectrum(basis, shape; center, rotation=0, quadrant_filter=[1,1,1,1], alpha=1.0, reg=0.0)

Prepare a linear spectrum fit for repeated calls with sparse centroid lists.
Call the returned object as `fit(detections)` with HGCM `Detection` records
or another iterable of records with real `x` and `y` fields. Each centroid
adds one count to pixel `(floor(Int, y), floor(Int, x))`.

# Arguments
- `basis` is a loaded, unweighted quadrant `BASISData{Float64}`.
- `shape` is the original image size in (rows, columns) order.
- `center` is the original one-based (column, row) center.
- `rotation` is the counterclockwise rotation in degrees, in multiples of 90.
- `quadrant_filter`, `alpha`, and `reg` follow `pbasex`.

# Returns
A callable fit that returns `(; E, IE)` for one frame, with the same
spectrum as binning, orienting, and fitting a count image with
`pbasex(...; spectrum_only=true)`.
"""
struct CentroidSpectrum
    basis::BASISData{Float64}
    folded_rows::Matrix{Int}
    multiplicity::Matrix{UInt8}
    quadrant_count::Int
    filter::Vector{Float64}
    energy::Vector{Float64}
    jacobian::Vector{Float64}
end

function CentroidSpectrum(basis::BASISData{Float64}, shape::Tuple{Int,Int};
                          center, rotation=0, quadrant_filter=[1,1,1,1], alpha=1.0, reg=0.0)
    basis.geometry === :quadrant && isnothing(basis.weights) ||
        throw(ArgumentError("Centroid spectra require an unweighted quadrant basis"))
    validate_detector_rows(basis, length(basis.x)^2)
    validate_angular_orders(basis.l, basis.geometry)
    length(quadrant_filter) == 4 && all(in((0,1)), quadrant_filter) && any(isone, quadrant_filter) ||
        throw(ArgumentError("Select at least one of four quadrants with a binary filter"))
    alpha, reg = Float64(alpha), Float64(reg)
    isfinite(alpha) && alpha > 0 || throw(ArgumentError("alpha must be finite and positive"))
    isfinite(reg) && reg >= 0 || throw(ArgumentError("reg must be finite and nonnegative"))
    turns = rotation_turns(rotation)
    oriented = rotated_grid(shape, center, turns)
    filter = collect(Int, quadrant_filter)
    quadrant_count = sum(filter)
    folded_rows, fraction, _ = fold_lookup(oriented.shape, oriented.center, length(basis.x), :quadrant, filter)
    # Restore each pixel's integer contribution to the quadrant sum, then
    # divide the accumulated counts once, as in the histogram fit.
    multiplicity = round.(UInt8, fraction .* quadrant_count)
    if !iszero(turns)
        folded_rows = rotr90(folded_rows, turns)
        multiplicity = rotr90(multiplicity, turns)
    end
    singular_filter = inverse_filter(basis.S, reg, size(basis.U, 1), size(basis.V, 1))
    radii = Float64.(basis.x)
    return CentroidSpectrum(basis, folded_rows, multiplicity, quadrant_count,
                            singular_filter, alpha .* radii.^2, radii ./ (2 * alpha))
end

@inline function centroid_pixel(hit, rows, columns)
    x, y = hit.x, hit.y
    1 <= x < columns + 1 && 1 <= y < rows + 1 ||
        throw(ArgumentError("Centroid is outside the original histogram"))
    return CartesianIndex(floor(Int, y), floor(Int, x))
end

function (fit::CentroidSpectrum)(detections)
    counts = Dict{Int,Int}()
    rows, columns = size(fit.folded_rows)
    for hit in detections
        pixel = centroid_pixel(hit, rows, columns)
        index = fit.folded_rows[pixel]
        iszero(index) && continue
        counts[index] = get(counts, index, 0) + fit.multiplicity[pixel]
    end

    basis = fit.basis
    pixels = size(basis.U, 1)
    projected = if length(counts) <= sparse_projection_limit(pixels)
        # Match the histogram path's order within each column of U.
        occupied = sort!(collect(keys(counts)))
        values = [counts[index] / fit.quadrant_count for index in occupied]
        project_occupied_pixels(basis.U, occupied, values)
    else
        folded = zeros(pixels)
        for (index, count) in counts
            folded[index] = count / fit.quadrant_count
        end
        basis.U' * folded
    end
    coordinates = fit.filter .* projected
    coefficients = view(basis.V, 1:length(basis.k), :) * coordinates
    return (; E=copy(fit.energy), IE=fit.jacobian .* (basis.frk' * coefficients))
end

"""
    PrecomputedCentroidSpectrum(basis, shape; center, rotation=0, quadrant_filter=[1,1,1,1], alpha=1.0, reg=0.0)
    PrecomputedCentroidSpectrum(fit::CentroidSpectrum)

Prepare a linear spectrum fit that computes the isotropic coefficient response
of every folded detector pixel once. Each frame sums those responses directly
from its individual centroid detections.

# Arguments
- `basis`, `shape` and keyword options follow `CentroidSpectrum`.
- `fit` reuses the geometry and regularization of an existing sparse fit.

The response table uses eight bytes per radial center per folded detector
pixel. Prepare a new fit after changing the basis or any fit setting.

# Returns
A callable fit that returns `(; E, IE)` for one frame. Its spectrum agrees
with `CentroidSpectrum` to floating-point precision.
"""
struct PrecomputedCentroidSpectrum
    folded_rows::Matrix{Int}
    multiplicity::Matrix{UInt8}
    quadrant_count::Int
    response::Matrix{Float64}
    radial_values::Matrix{Float64}
    energy::Vector{Float64}
    jacobian::Vector{Float64}
end

function PrecomputedCentroidSpectrum(basis::BASISData{Float64}, shape::Tuple{Int,Int}; options...)
    return PrecomputedCentroidSpectrum(CentroidSpectrum(basis, shape; options...))
end

function PrecomputedCentroidSpectrum(fit::CentroidSpectrum)
    basis = fit.basis
    radial_count = length(basis.k)
    # Apply the singular-value filter to the isotropic rows of V before
    # projecting them back to pixels. Each response column is contiguous.
    filtered_isotropic = view(basis.V, 1:radial_count, :) .* transpose(fit.filter)
    response = filtered_isotropic * basis.U'
    return PrecomputedCentroidSpectrum(fit.folded_rows, fit.multiplicity, fit.quadrant_count,
                                     response, basis.frk, fit.energy, fit.jacobian)
end

"""
    CentroidSpectrumAccumulator(fit::PrecomputedCentroidSpectrum)

Accumulate the spectrum of one frame a detection at a time. Call
`accumulator(hit)` for each detection, then call `PBASEX.spectrum(accumulator)`
to get the result. Use `PBASEX.reset!(accumulator)` before each frame.

# Arguments
- `fit` supplies the folded pixel lookup and the precomputed response table.
  Accumulators can share a fit. Use a separate accumulator for each concurrent
  frame.

# Returns
A callable accumulator initialized with zero coefficients.
"""
struct CentroidSpectrumAccumulator
    fit::PrecomputedCentroidSpectrum
    coefficients::Vector{Float64}

    function CentroidSpectrumAccumulator(fit::PrecomputedCentroidSpectrum)
        return new(fit, zeros(size(fit.response, 1)))
    end
end

@inline function (accumulator::CentroidSpectrumAccumulator)(hit)
    fit = accumulator.fit
    rows, columns = size(fit.folded_rows)
    pixel = centroid_pixel(hit, rows, columns)
    index = fit.folded_rows[pixel]
    iszero(index) && return nothing
    weight = fit.multiplicity[pixel] / fit.quadrant_count
    column = view(fit.response, :, index)
    coefficients = accumulator.coefficients
    @inbounds @simd for k in eachindex(coefficients, column)
        coefficients[k] += weight * column[k]
    end
    return nothing
end

"""
    reset!(accumulator::CentroidSpectrumAccumulator)

Clear the accumulated coefficients and return the accumulator.
"""
function reset!(accumulator::CentroidSpectrumAccumulator)
    fill!(accumulator.coefficients, 0.0)
    return accumulator
end

"""
    spectrum(accumulator::CentroidSpectrumAccumulator)

Return `(; E, IE)` for the detections accumulated so far. The returned arrays
belong to this result and can be kept across resets.
"""
function spectrum(accumulator::CentroidSpectrumAccumulator)
    return evaluate_spectrum(accumulator.fit, accumulator.coefficients)
end

"""
    spectrum(accumulators::AbstractVector{CentroidSpectrumAccumulator})

Combine the private accumulators of one frame after their workers finish.

# Arguments
- `accumulators` is a nonempty vector. All accumulators share the same prepared fit.
  This call leaves their coefficients intact.

# Returns
The combined `(; E, IE)`. The spectrum can differ from the serial sum by roundoff.
"""
function spectrum(accumulators::AbstractVector{CentroidSpectrumAccumulator})
    isempty(accumulators) && throw(ArgumentError("provide at least one spectrum accumulator"))
    first_accumulator = first(accumulators)
    length(accumulators) == 1 && return spectrum(first_accumulator)

    fit = first_accumulator.fit
    coefficients = copy(first_accumulator.coefficients)
    for accumulator in Iterators.drop(accumulators, 1)
        accumulator.fit === fit || throw(ArgumentError("accumulators must share the same prepared fit"))
        coefficients .+= accumulator.coefficients
    end
    return evaluate_spectrum(fit, coefficients)
end

function evaluate_spectrum(fit, coefficients)
    return (; E=copy(fit.energy), IE=fit.jacobian .* (fit.radial_values' * coefficients))
end

function (fit::PrecomputedCentroidSpectrum)(detections)
    accumulator = CentroidSpectrumAccumulator(fit)
    foreach(accumulator, detections)
    return spectrum(accumulator)
end

end
