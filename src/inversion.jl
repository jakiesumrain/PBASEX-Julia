module Inversion

using LinearAlgebra

using ..PBASEXTypes: BASISData, PBASEXResult, basis_grid
using ..ImageProcessing: fold_quadrants, resize_folded_quadrant, unfold_quadrant,
                         fold_half_plane, unfold_half_plane, quadrant_sum, rotation_turns, rotated_grid
using ..CountingErrors: summarize_counting_errors
using ..AngularDistributions: requested_angles
using ..SpectrumConstraints: spectrum_constraint, requires_spectrum_constraint,
                             nonnegative_coefficients, clean_spectrum_boundary!, spectrum_roundoff
using ..DensityConstraints: density_constraint_angles, density_grid, density_adjustment_plan,
                            nonnegative_density_coefficients
using ..MathUtils: detector_dimensions, axial_coordinates

export pbasex, pbasex_counts

"""
    pbasex(image; basis, spectrum_only=false, geometry, nonnegative=:none, options...)

Invert a floating-point detector image with a vertical physical symmetry
axis. The default `geometry=:quadrant` folds about both image axes and fits
even Legendre orders. Set `geometry=:half_plane` to retain both axial
hemispheres and fit odd orders as well. In half-plane mode, positive axial
coordinates point toward the top of the image.

Pass a Julia or MATLAB CPBASEX HDF5 file path as `basis`. An existing
file supplies the grid and matrices. A new path creates a file using
the requested basis settings. Select `radial_basis=:cubic_bspline` to
build a compact radial basis. The default is Gaussian. Pass
`make_images=false` to calculate only spectra, anisotropies, and coefficients.
Pass `spectrum_only=true` to calculate and return just the native energy
grid and spectrum. This also skips image reconstruction.

# Arguments
- `image` holds measured detector intensities in an `AbstractMatrix{Float64}`.
- `basis` is an HDF5 file path or a loaded `BASISData{Float64}`. Load with
  `BASISData(path; make_images=false)` to reuse the factors without opening
  the file on each call. A loaded basis supplies its geometry and grid.
  Image reconstruction defaults to off when the loaded basis lacks `Ginv`.
- `projection=:dense` uses dense multiplication and is the default.
  Use `projection=:auto` to select sparse projection for sufficiently
  sparse unweighted quadrant images when reconstruction is off and
  `nonnegative=:none`. Use `projection=:sparse` to request that path explicitly.
- `geometry` selects quadrant or half-plane fitting and must match the basis file.
- `center=(column, row)` and `quadrant_filter` select the detector pixels.
- `nonnegative=:spectrum` constrains the angle-integrated spectrum at the
  native energy samples. `nonnegative=:density` constrains the reconstructed
  density at every native radius and each angle in `constraint_angles`
  (degrees from the positive axis, default `0:5:180`). The default `:none`
  uses the ordinary linear fit.

# Returns
A `PBASEXResult` with the fitted spectrum, anisotropies and their Legendre
orders, coefficients, and optional reconstructed images. With
`spectrum_only=true`, returns a named tuple with just `E` and `IE`.
"""
function pbasex(image::AbstractMatrix{Float64};
                basis::Union{AbstractString,BASISData{Float64}},
                geometry=basis isa BASISData ? basis.geometry : :quadrant,
                spectrum_only::Bool=false,
                make_images::Bool=!spectrum_only && (basis isa AbstractString || !isnothing(basis.Ginv)),
                projection::Symbol=:dense,
                nonnegative=:none,
                constraint_angles=nothing,
                options...)
    density_angles = density_constraint_angles(nonnegative, constraint_angles)
    projection in (:auto, :dense, :sparse) ||
        throw(ArgumentError("projection must be :auto, :dense, or :sparse"))
    spectrum_only && make_images &&
        throw(ArgumentError("spectrum_only=true requires make_images=false"))
    return fit_projection(image, basis, geometry, (; options..., make_images), nothing;
                          nonnegative, density_angles, spectrum_only, projection)
end

"""
    pbasex_counts(image; basis, geometry=:quadrant, windows=(), angles=nothing, options...)

Fit raw detector counts and propagate independent Poisson counting noise.

# Arguments
- `image` is an `AbstractMatrix{Float64}` of finite, nonnegative, whole-number counts.
- `center=(column, row)` uses one-based bins on the original histogram.
  The default uses its midpoint (the higher index at an even dimension).
- `rotation` is in degrees counterclockwise, in multiples of 90. The image
  and its center rotate together before quadrant selection.
- Omit `windows` for native-grid values and errors. Supply `(low, high)`
  pairs in the units of `result.E` for integrated results. Adjacent equal-width
  pairs give uniform bins. One inversion serves all requested windows.
- Set `native_errors=false` to compute uncertainty only for the requested
  windows. The returned `spectrum_se` and `beta_se` fields are then `nothing`.
- In `angles`, use `PolarBin(low, high)` for solid-angle means of the fitted
  slice. The result retains the bin edges alongside any point angles.
- With energy windows, pass `angles` in degrees from 0 to 180, measured from
  the positive symmetry axis after rotation. Set `normalize_angular=true`
  to also estimate the unit-integral angular density.
- `basis`, `geometry` and fit options follow `pbasex`. Use a fixed center and
  the original counts before interpolation, subtraction or intensity scaling.
  Analytic counting errors require `nonnegative=:none`.

# Returns
A named tuple with the ordinary fit (`result`), pointwise one-standard-error
bars for the spectrum (`spectrum_se`) and anisotropies (`beta_se`), and
one summary per window (`windows`). The matrix `beta_se` has the same shape
and order as `result.betas` and is available without peak windows. Each summary
contains `window`, `yield`, `yield_se`, `spectrum`, `spectrum_se`, `betas`, and
`beta_se`. Spectrum and its error are per unit energy. Beta columns follow
`legendre_orders[2:end]`. The older `peak_windows` keyword and `peaks` field
remain available. A yield within one standard error
of zero or below gives undefined symmetric beta error bars (`NaN`).
When angles are requested, each window also has `angular.angles`,
`angular.dN_dΩ` and `angular.se`. The latter two are the fitted electrons
per steradian and their pointwise standard errors. If requested,
`angular.normalized` contains the unit-integral `density` and its `se`.
"""
function pbasex_counts(image::AbstractMatrix{Float64}; basis::AbstractString,
                       geometry=:quadrant, windows=nothing, peak_windows=nothing,
                       center=nothing, rotation=0, native_errors::Bool=true,
                       angles=nothing, normalize_angular::Bool=false,
                       nonnegative=:none, options...)
    nonnegative === :none ||
        throw(ArgumentError("pbasex_counts supports only nonnegative=:none because its errors assume a linear inverse"))
    all(n -> isfinite(n) && n >= 0 && isinteger(n), image) ||
        throw(ArgumentError("Counting errors require finite nonnegative raw integer counts"))
    isnothing(get(options, :weights, nothing)) ||
        throw(ArgumentError("Counting errors require the raw unweighted detector histogram"))
    !isnothing(windows) && !isnothing(peak_windows) &&
        throw(ArgumentError("Specify only one of windows and peak_windows"))
    limits = collect(something(windows, peak_windows, ()))
    polar_angles = requested_angles(angles, limits, normalize_angular)
    rows, cols = size(image)
    original_center = something(center, (cols ÷ 2 + 1, rows ÷ 2 + 1))
    turns = rotation_turns(rotation)
    grid = rotated_grid(size(image), original_center, turns)
    oriented_counts = iszero(turns) ? image : rotl90(image, turns)
    return fit_projection(oriented_counts, basis, geometry, (; options..., grid.center), limits;
                          native_errors, polar_angles, normalize_angular)
end

function pbasex(image::AbstractMatrix; kwargs...)
    throw(ArgumentError("pbasex requires a Float64 image, received $(eltype(image)). Convert with Float64.(image)."))
end

function pbasex_counts(image::AbstractMatrix; kwargs...)
    throw(ArgumentError("pbasex_counts requires a Float64 count image, received $(eltype(image)). Convert with Float64.(image)."))
end

function fit_projection(image::AbstractMatrix{T}, basis, geometry, options, windows;
                        native_errors=true, polar_angles=nothing, normalize_angular=false,
                        nonnegative=:none, density_angles=nothing,
                        spectrum_only=false, projection=:dense) where T
    fit_input = pre_process_image(image, basis, options, geometry; counting=!isnothing(windows))
    basis_data = fit_basis(basis, fit_input)
    detector_coordinates, radial_centers, legendre_orders = basis_data.x, basis_data.k, basis_data.l
    validate_angular_orders(legendre_orders, geometry)
    detector_side = length(detector_coordinates)
    radial_count = length(radial_centers)
    angular_count = length(legendre_orders)

    U, S, V = basis_data.U, basis_data.S, basis_data.V
    singular_value_filter = inverse_filter(S, fit_input.regularization, size(U, 1), size(V, 1))
    sparse_eligible = geometry === :quadrant && !fit_input.make_images &&
                      isnothing(basis_data.weights) && nonnegative === :none
    projection === :sparse && !sparse_eligible &&
        throw(ArgumentError("Sparse projection requires an unweighted quadrant fit with make_images=false and nonnegative=:none"))
    pixels = vec(fit_input.fit_pixels)
    projected = sparse_eligible && projection !== :dense ?
        project_folded_pixels(U, pixels, projection) : U' * pixels
    coordinates = singular_value_filter .* projected
    # Spectrum-only fits still use all fitted orders in the inverse. Only
    # the isotropic rows of V are needed to evaluate the linear spectrum.
    isotropic_only = spectrum_only && nonnegative === :none
    coefficient_rows = isotropic_only ? view(V, 1:radial_count, :) : V
    coefficient_vector = coefficient_rows * coordinates
    radii_pixels = T.(detector_coordinates)
    energy = fit_input.energy_scale .* radii_pixels.^2
    # Convert each velocity-space profile to a density per unit energy.
    # The radial measure r² dr and E = alpha * r² give r / (2 * alpha).
    energy_jacobian = radii_pixels ./ (2 * fit_input.energy_scale)
    if isotropic_only
        return (; E=energy, IE=energy_jacobian .* (basis_data.frk' * coefficient_vector))
    end
    polar_coefficients = reshape(coefficient_vector, radial_count, angular_count)
    energy_profiles = energy_jacobian .* (basis_data.frk' * polar_coefficients)
    energy_spectrum = energy_profiles[:, 1]
    if nonnegative === :spectrum && requires_spectrum_constraint(energy_spectrum)
        energy_basis = basis_data.frk .* transpose(energy_jacobian)
        constraint = spectrum_constraint(S, V, energy_basis, singular_value_filter, fit_input.regularization;
                                         use_active_set=true)
        binding = falses(length(energy_spectrum))
        coefficient_vector = nonnegative_coefficients(coefficient_vector, energy_spectrum, constraint; binding)
        polar_coefficients = reshape(coefficient_vector, radial_count, angular_count)
        energy_profiles = energy_jacobian .* (basis_data.frk' * polar_coefficients)
        energy_spectrum = clean_spectrum_boundary!(energy_profiles[:, 1], energy_spectrum; binding,
                                                   roundoff=spectrum_roundoff(constraint, coefficient_vector))
    elseif nonnegative === :density
        grid = density_grid(basis_data.frk, radii_pixels, legendre_orders, density_angles)
        plan = density_adjustment_plan(S, V, singular_value_filter, fit_input.regularization, grid)
        zero_isotropic = falses(length(energy))
        coefficient_vector = nonnegative_density_coefficients(coefficient_vector, grid, plan; zero_isotropic)
        polar_coefficients = reshape(coefficient_vector, radial_count, angular_count)
        energy_profiles = energy_jacobian .* (basis_data.frk' * polar_coefficients)
        # The density solve has already checked the isotropic term at all
        # radii. Round any negative round-off at the zero boundary.
        energy_spectrum = max.(zero(T), energy_profiles[:, 1])
        energy_spectrum[zero_isotropic] .= zero(T)
    end
    spectrum_only && return (; E=energy, IE=energy_spectrum)
    # Normalize each anisotropic component by the isotropic spectrum.
    anisotropy_parameters = energy_profiles[:, 2:end] ./ energy_spectrum
    anisotropy_parameters[iszero.(energy_spectrum), :] .= T(NaN)

    reconstructed_image = inverted_image = residuals = nothing
    if fit_input.make_images
        projected_pixels = U * (S .* (V' * coefficient_vector))
        if !isnothing(basis_data.weights)
            projected_pixels ./= replace(vec(basis_data.weights), zero(T) => T(NaN))
        end
        grid_size = detector_dimensions(detector_side, geometry)
        unfold = geometry === :half_plane ? unfold_half_plane : mirror_quadrant
        reconstructed_image = unfold(reshape(projected_pixels, grid_size))
        slice_pixels = (basis_data.Ginv::Matrix{T}) * coefficient_vector
        # CPBASEX quadrant slice matrices omit the angular density factor.
        if geometry === :quadrant
            slice_pixels ./= 4 * T(π)
        end
        inverted_image = unfold(reshape(slice_pixels, grid_size))
        if size(reconstructed_image) == size(image) && fit_input.center == (detector_side, detector_side)
            residuals = image .- reconstructed_image
        else
            @warn "Residuals require the input and reconstructed detector grids to have the same size and center."
        end
    end
    result = PBASEXResult{T}(energy, energy_spectrum, anisotropy_parameters,
                           reconstructed_image, inverted_image, residuals, polar_coefficients,
                           legendre_orders)
    isnothing(windows) && return result
    return summarize_counting_errors(result, basis_data, singular_value_filter,
                                     fit_input.count_variance, fit_input.energy_scale, windows;
                                     native_errors, polar_angles, normalize_angular)
end

fit_basis(path::AbstractString, input) =
    BASISData{Float64}(path; input.basis_options..., input.make_images)

function fit_basis(basis::BASISData{Float64}, input)
    basis.geometry === input.basis_options[:geometry] ||
        throw(ArgumentError("Requested geometry differs from the loaded basis geometry"))
    validate_detector_rows(basis, length(input.fit_pixels))
    isequal(basis.weights, input.basis_options[:weights]) ||
        throw(ArgumentError("Folded detector weights differ from the loaded basis weights"))
    input.make_images && isnothing(basis.Ginv) &&
        throw(ArgumentError("Image reconstruction requires a basis loaded with make_images=true"))
    return basis
end

function validate_detector_rows(basis::BASISData, expected_rows)
    actual_rows = size(basis.U, 1)
    actual_rows == expected_rows ||
        throw(DimensionMismatch("Basis U has $actual_rows detector rows, expected $expected_rows"))
    return nothing
end

function project_folded_pixels(U, pixels, projection)
    if projection === :auto && count(!iszero, pixels) > sparse_projection_limit(length(pixels))
        return U' * pixels
    end
    occupied = findall(!iszero, pixels)
    return project_occupied_pixels(U, occupied, pixels[occupied])
end

# A conservative crossover measured with the 512-radius basis.
sparse_projection_limit(pixels) = pixels ÷ 32

function project_occupied_pixels(U, occupied, values)
    result = zeros(eltype(U), size(U, 2))
    isempty(occupied) && return result
    # U is column-major. Visit occupied rows in order within each column.
    @inbounds for col in axes(U, 2)
        total = zero(eltype(U))
        for i in eachindex(occupied)
            total += U[occupied[i], col] * values[i]
        end
        result[col] = total
    end
    return result
end

mirror_quadrant(pixels) = unfold_quadrant(pixels; quadrant_count=1)

function inverse_filter(S::Vector{T}, reg, pixels, coefficients) where T
    iszero(reg) || return S ./ (S.^2 .+ reg)
    cutoff = min(pixels, coefficients) * eps(T) * maximum(S)
    return map(s -> s > cutoff ? inv(s) : zero(T), S)
end

function validate_angular_orders(legendre_orders, geometry)
    !isempty(legendre_orders) && first(legendre_orders) == 0 &&
        allunique(legendre_orders) && all(>=(0), legendre_orders) ||
        throw(ArgumentError("Image inversion requires distinct, nonnegative Legendre orders starting with zero"))
    geometry === :quadrant && any(isodd, legendre_orders) &&
        throw(ArgumentError("Odd Legendre orders require geometry=:half_plane"))
end

function pre_process_image(image::AbstractMatrix{T}, basis_file, options, geometry=:quadrant;
                           counting=false) where T
    image_rows, image_columns = size(image)
    detector_dimensions(1, geometry)
    @assert geometry === :half_plane || image_rows == image_columns "Input image must be square, got dimensions ($image_rows, $image_columns)"
    basis_keys = (:x, :k, :l, :radial_basis, :params, :rBF, :zIP, :cache_key)
    processing_keys = (:weights, :make_images, :reg, :center, :quadrant_filter, :alpha)
    unknown_options = setdiff(keys(options), (basis_keys..., processing_keys...))
    isempty(unknown_options) || @warn "Ignoring unknown keyword arguments" unknown=unknown_options

    make_images = get(options, :make_images, true)::Bool
    regularization = T(get(options, :reg, zero(T)))
    energy_scale = T(get(options, :alpha, one(T)))
    center = get(options, :center, (div(image_columns, 2) + 1, div(image_rows, 2) + 1))::Tuple{Int,Int}
    quadrant_filter = get(options, :quadrant_filter, [1, 1, 1, 1])::Vector{Int}
    weights = get(options, :weights, nothing)::Union{AbstractMatrix{T},Nothing}
    @assert isfinite(regularization) && regularization >= 0 "Regularization must be finite and nonnegative"
    @assert isfinite(energy_scale) && energy_scale > 0 "Energy scaling must be finite and positive"
    if !isnothing(weights)
        @assert size(weights) == size(image) "Input weights must match the image size"
        @assert all(isfinite, weights) "Input weights must be finite"
    end
    haskey(options, :l) && validate_angular_orders(options[:l], geometry)

    detector_coordinates = if basis_file isa BASISData
        isempty(intersect(keys(options), basis_keys)) ||
            throw(ArgumentError("Basis construction options cannot be used with a loaded BASISData"))
        basis_file.x
    elseif haskey(options, :x)
        collect(Int, options[:x])
    elseif isfile(basis_file)
        basis_grid(basis_file)
    else
        collect(0:511)
    end
    detector_side = length(detector_coordinates)
    count_variance = nothing
    if geometry === :half_plane
        detector_side > 0 || throw(ArgumentError("x must contain at least one grid point"))
        axial_coordinates(detector_coordinates, geometry)
        counting && (count_variance = zeros(T, 2 * detector_side - 1, detector_side))
        fit_pixels, fit_weights = fold_half_plane(image, center, detector_side, quadrant_filter, weights;
                                                count_variance)
    else
        folded_projection = fold_quadrants(image, center...; quadrant_filter=quadrant_filter)
        selected_count = sum(quadrant_filter)
        fit_pixels = resize_folded_quadrant(folded_projection, detector_side) ./ T(selected_count)
        if counting
            variance_sum = quadrant_sum(image, center..., quadrant_filter, true)
            count_variance = resize_folded_quadrant(variance_sum, detector_side) ./ T(selected_count^2)
        end
        fit_weights = if isnothing(weights)
            nothing
        else
            folded_pixel_weights = fold_quadrants(weights, center...; quadrant_filter=quadrant_filter)
            # Preserve the forward-operator scale recorded in existing basis files.
            resize_folded_quadrant(folded_pixel_weights, detector_side) .* (T(4) / selected_count)
        end
    end
    # Weight the measured projection consistently with the forward operator.
    if !isnothing(fit_weights)
        fit_pixels .*= fit_weights
    end

    basis_options = Dict{Symbol,Any}(key => options[key] for key in basis_keys if haskey(options, key))
    basis_options[:x] = detector_coordinates
    basis_options[:weights] = fit_weights
    basis_options[:geometry] = geometry
    return (; fit_pixels, basis_options, make_images, regularization, energy_scale, center, count_variance)
end

end # module Inversion
