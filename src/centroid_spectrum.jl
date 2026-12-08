module CentroidSpectra

using ..PBASEXTypes: BASISData
using ..Inversion: inverse_filter, project_occupied_pixels, sparse_projection_limit,
                   validate_angular_orders, validate_detector_rows
using ..ImageProcessing: rotation_turns, rotated_grid
using ..ShotUncertainties: fold_lookup

export CentroidSpectrum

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

function (fit::CentroidSpectrum)(detections)
    counts = Dict{Int,Int}()
    rows, columns = size(fit.folded_rows)
    for hit in detections
        x, y = hit.x, hit.y
        1 <= x < columns + 1 && 1 <= y < rows + 1 ||
            throw(ArgumentError("Centroid is outside the original histogram"))
        col, row = floor(Int, x), floor(Int, y)
        index = fit.folded_rows[row, col]
        iszero(index) && continue
        counts[index] = get(counts, index, 0) + fit.multiplicity[row, col]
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

end
