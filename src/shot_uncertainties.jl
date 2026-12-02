module ShotUncertainties

using HDF5
using LinearAlgebra: mul!
using Random: AbstractRNG, default_rng, Xoshiro
using SparseArrays: sparse
using Statistics: std, quantile
using ..Inversion: inverse_filter, validate_angular_orders
using ..CountingErrors: window_integrals
using ..AngularDistributions: requested_angles, angular_grid
using ..MathUtils: detector_dimensions, axial_coordinates
using ..ImageProcessing: fold_quadrants, rotation_turns, rotated_grid
using ..SpectrumConstraints: spectrum_constraint, requires_spectrum_constraint,
                             nonnegative_coefficients, clean_spectrum_boundary!, spectrum_roundoff
using ..DensityConstraints: density_constraint_angles, density_grid, density_adjustment_plan,
                            nonnegative_density_coefficients

# For each physical pixel, store its unique folded row and its contribution
# to that row. Multiple occurrences at quadrant axes add before averaging.
function fold_lookup(shape, center, side, geometry, filter)
    grid = detector_dimensions(side, geometry)
    index = zeros(Int, shape)
    fraction = zeros(Float64, shape)
    covered = falses(grid)
    cx, cy = center
    top_right, top_left, bottom_left, bottom_right = isone.(filter)
    directions = ((1,-1), (-1,-1), (-1,1), (1,1))
    selected = findall(isone, filter)
    if geometry === :quadrant
        shape[1] == shape[2] || throw(ArgumentError("Quadrant geometry requires a square image"))
        extent = size(fold_quadrants(zeros(UInt8, shape), cx, cy; quadrant_filter=filter))
        for q in selected, col in 1:min(side,extent[2]), row in 1:min(side,extent[1])
            pixel = CartesianIndex(cy + directions[q][2]*(row-1), cx + directions[q][1]*(col-1))
            index[pixel] = row + (col-1)*side
            fraction[pixel] += 1/length(selected)
        end
        return index, fraction, nothing
    end
    (top_left || top_right) && (bottom_left || bottom_right) ||
        throw(ArgumentError("Select at least one quadrant in each hemisphere"))
    for row in axes(covered,1), col in axes(covered,2)
        y = cy + row - side
        left = row == side ? top_left || bottom_left : (row < side ? top_left : bottom_left)
        right = row == side ? top_right || bottom_right : (row < side ? top_right : bottom_right)
        xl, xr = cx-col+1, cx+col-1
        left &= checkbounds(Bool, index, y, xl)
        right &= checkbounds(Bool, index, y, xr)
        left &= !(col == 1 && right)
        count = left + right
        count == 0 && continue
        covered[row,col] = true
        for (use, x) in ((left,xl),(right,xr))
            use || continue
            index[y,x] = row + (col-1)*grid[1]
            fraction[y,x] = 1/count
        end
    end
    return index, fraction, all(covered) ? nothing : covered
end

function pixel_bin(edges, x)
    first(edges) <= x <= last(edges) || throw(ArgumentError("Event or center outside histogram edges"))
    return min(searchsortedlast(edges, x), length(edges)-1)
end

function checkpoint_layout(file, turns, center)
    read_attribute(file, "schema_version") == 1 || throw(ArgumentError("Expected checkpoint schema 1"))
    geom = file["geometry"]
    read_attribute(geom,"x_direction") == "right" && read_attribute(geom,"y_direction") == "down" &&
        read_attribute(geom,"coordinate_units") == "detector_pixel" ||
        throw(ArgumentError("Expected detector pixels with x right and y down"))
    xe, ye = read(geom,"x_edges"), read(geom,"y_edges")
    resolution = Float64(read_attribute(geom,"resolution_factor"))
    isfinite(resolution) && resolution > 0 || throw(ArgumentError("Invalid histogram resolution"))
    for edges in (xe, ye)
        length(edges) >= 2 && all(d -> d ≈ inv(resolution), diff(edges)) ||
            throw(ArgumentError("Expected uniform edges in detector pixels"))
    end
    nx, ny = length(xe)-1, length(ye)-1
    if isnothing(center)
        x,y = read_attribute(geom,"center_xy")
        cx,cy = pixel_bin(xe,x),pixel_bin(ye,y)
        center = (cx,cy)
    end
    grid = rotated_grid((ny,nx), center, turns)
    return (; xe,ye,resolution,grid...)
end

function scan_folded_events(consume, file, layout, shot_index, weights, lookup, fraction, chunk)
    events = file["events"]
    shots,x,y = (events[key] for key in ("shot_id","x_corrected","y_corrected"))
    size(shots) == size(x) == size(y) && ndims(x) == 1 && eltype(shots)<:Integer ||
        throw(ArgumentError("Expected aligned event columns and integer shot IDs"))
    for start in 1:chunk:length(x)
        rows = start:min(length(x),start+chunk-1)
        frames,xs,ys = shots[rows],x[rows],y[rows]
        for i in eachindex(frames)
            s = get(shot_index, frames[i], 0)
            s > 0 || throw(ArgumentError("Event references unknown shot"))
            p = CartesianIndex(pixel_bin(layout.ye,ys[i]),pixel_bin(layout.xe,xs[i]))
            row = lookup[p]
            row == 0 && continue
            consume(s, row, weights[s]*fraction[p])
        end
    end
    return nothing
end

function shot_totals(file, layout, ids, shot_index, weights, lookup, fraction, responses, chunk)
    totals = zeros(size(responses,2), length(ids))
    scan_folded_events(file, layout, shot_index, weights, lookup, fraction, chunk) do shot, row, scale
        @inbounds for j in axes(totals,1)
            totals[j,shot] += scale*responses[row,j]
        end
    end
    return totals
end

function folded_events(file, layout, ids, shot_index, weights, lookup, fraction, chunk)
    by_shot = [Tuple{Int,Float64}[] for _ in ids]
    scan_folded_events(file, layout, shot_index, weights, lookup, fraction, chunk) do shot, row, scale
        push!(by_shot[shot], (row, scale))
    end
    return by_shot
end

function project_shot_coordinates(U, columns, file, layout, ids, shot_index, weights, lookup, fraction, chunk)
    rows, shots, scales = Int[], Int[], Float64[]
    scan_folded_events(file, layout, shot_index, weights, lookup, fraction, chunk) do shot, row, scale
        iszero(scale) && return
        push!(rows, row)
        push!(shots, shot)
        push!(scales, scale)
    end
    # Repeated events at the same folded pixel add within a shot. Empty
    # shots retain zero rows in the projected matrix and stay in the roster.
    by_shot = transpose(sparse(rows, shots, scales, size(U, 1), length(ids)))
    rank = size(U, 2)
    columns >= rank && return by_shot * read(U)
    projected = Matrix{promote_type(Float64, eltype(U))}(undef, length(ids), rank)
    for start in 1:columns:rank
        cols = start:min(rank, start + columns - 1)
        mul!(view(projected, :, cols), by_shot, U[:, cols])
    end
    return projected
end

function shot_totals(events, responses)
    totals = Matrix{Float64}(undef, size(responses,2), length(events))
    # Read one detector response column at a time. Each shot retains its event order.
    for j in axes(responses,2), shot in eachindex(events)
        value = 0.0
        @inbounds for (row, scale) in events[shot]
            value += scale*responses[row,j]
        end
        totals[j,shot] = value
    end
    return totals
end

function draw_multiplicity!(multiplicity, rng, runs, block)
    fill!(multiplicity,0)
    for run in runs
        remaining = length(run)
        while remaining > 0
            start = rand(rng,first(run):last(run)-block+1)
            take = min(block,remaining)
            @views multiplicity[start:start+take-1] .+= 1
            remaining -= take
        end
    end
end

function resample_totals(totals, runs, block, draws, seed)
    rng = Xoshiro(seed)
    samples = zeros(size(totals,1),draws)
    multiplicity = zeros(size(totals,2))
    for draw in 1:draws
        draw_multiplicity!(multiplicity, rng, runs, block)
        mul!(view(samples,:,draw),totals,multiplicity)
    end
    return samples
end

function bootstrap_draws(shots, runs, block, draws, seed)
    rng = Xoshiro(seed)
    multiplicities = Matrix{Float64}(undef, shots, draws)
    for draw in eachcol(multiplicities)
        draw_multiplicity!(draw, rng, runs, block)
    end
    return multiplicities
end

function shot_memory_modes(resident_u, reuse_shot_work, budget, work, full_basis, basis_chunk, cache)
    available = budget - work
    # An explicit cache request takes precedence over automatic residency.
    resident = something(resident_u, full_basis <= available - (reuse_shot_work === true ? cache : 0))
    available -= resident ? full_basis : basis_chunk
    return resident, something(reuse_shot_work, cache <= available)
end

const ANGLE_BATCH_SIZE = 32

function shot_angular_summary(grid, pooled, samples, yield_samples, valid, interval,
                              normalize, resolved_yield)
    density = transpose(grid.projection) * pooled
    se = similar(density)
    ci = Vector{Tuple{Float64,Float64}}(undef, length(density))
    normalized = if normalize
        (; density=fill(NaN, length(density)), se=fill(NaN, length(density)),
           ci=fill((NaN, NaN), length(density)))
    else
        nothing
    end
    valid_draws = normalize && resolved_yield ? findall(valid) : Int[]
    shape_draws = Vector{Float64}(undef, length(valid_draws))
    if !isempty(valid_draws)
        normalized.density .= density ./ first(pooled)
    end
    # Keep only one angle batch of draws in memory for the current window.
    for first_angle in 1:ANGLE_BATCH_SIZE:length(density)
        angles = first_angle:min(first_angle + ANGLE_BATCH_SIZE - 1, length(density))
        draws = transpose(samples) * view(grid.projection, :, angles)
        for (column, index) in enumerate(angles)
            angle_draws = view(draws, :, column)
            se[index] = std(angle_draws)
            ci[index] = interval(angle_draws)
            if !isempty(valid_draws)
                for (i, draw) in enumerate(valid_draws)
                    shape_draws[i] = angle_draws[draw] / yield_samples[draw]
                end
                normalized.se[index] = std(shape_draws)
                normalized.ci[index] = interval(shape_draws)
            end
        end
    end
    return (; grid.angles, dN_dΩ=density, se, ci, normalized)
end

function window_summary(window, pooled, samples, confidence, keep; grid=nothing, normalize_angular=false)
    yield_samples = samples[1,:]
    valid = yield_samples .> 0
    tail = (1-confidence)/2
    interval(v) = Tuple(quantile(v,[tail,1-tail]))
    yield_ci = interval(yield_samples)
    betas = pooled[2:end] ./ (pooled[1] > 0 ? pooled[1] : NaN)
    beta_draws = samples[2:end,:] ./ transpose(yield_samples)
    beta_draws[:,.!valid] .= NaN
    beta_se = fill(NaN,length(betas))
    beta_ci = fill((NaN,NaN),length(betas))
    resolved_yield = pooled[1] > 0 && yield_ci[1] > 0 && count(valid) >= 2
    if resolved_yield
        for j in eachindex(betas)
            ratios = beta_draws[j,valid]
            beta_se[j] = std(ratios)
            beta_ci[j] = interval(ratios)
        end
    end
    width = window[2]-window[1]
    yield_se = std(yield_samples)
    replicates = keep ? (; yield=yield_samples,betas=beta_draws) : nothing
    summary = (; window,yield=pooled[1],yield_se,yield_ci,spectrum=pooled[1]/width,
               spectrum_se=yield_se/width,betas,beta_se,beta_ci,valid_replicates=count(valid),
               invalid_fraction=count(!,valid)/length(valid),replicates)
    isnothing(grid) && return summary
    angular = shot_angular_summary(grid, pooled, samples, yield_samples, valid, interval,
                                   normalize_angular, resolved_yield)
    return (; summary..., angular)
end

function shot_analysis_settings(windows, alpha, reg, quadrant_filter, rotation, quarter_turns)
    isfinite(alpha) && alpha > 0 && isfinite(reg) && reg >= 0 || throw(ArgumentError("Invalid alpha or reg"))
    filter = collect(Int,quadrant_filter)
    length(filter)==4 && all(in((0,1)),filter) && sum(filter)>0 || throw(ArgumentError("Invalid quadrant filter"))
    limits = collect(windows)
    isempty(limits) && throw(ArgumentError("Supply at least one energy interval"))
    isnothing(rotation) || isnothing(quarter_turns) ||
        throw(ArgumentError("Specify only one of rotation and quarter_turns"))
    turns = isnothing(quarter_turns) ? rotation_turns(something(rotation, 0)) : mod(quarter_turns, 4)
    return limits, filter, turns
end

function shot_roster(file, shot_weights, minimum_shots)
    ids = read(file,"shots/id")
    ndims(ids)==1 && eltype(ids)<:Integer && length(ids)>=minimum_shots && allunique(ids) ||
        throw(ArgumentError(minimum_shots == 1 ? "Expected distinct shots in acquisition order" :
                            "Expected at least two distinct shots in acquisition order"))
    index = Dict(id=>i for (i,id) in enumerate(ids))
    weights = isnothing(shot_weights) ? ones(length(ids)) : collect(Float64,shot_weights)
    length(weights)==length(ids) && all(w -> isfinite(w) && w>=0,weights) ||
        throw(ArgumentError("Invalid fixed shot weights"))
    return ids, index, weights
end

function shot_basis_setup(f, layout, filter, turns, geometry, alpha, reg)
    basis_geometry = haskey(f,"geometry") ? Symbol(read(f,"geometry")) : :quadrant
    isnothing(geometry) || geometry === basis_geometry ||
        throw(ArgumentError("Requested geometry $geometry differs from basis geometry $basis_geometry"))
    matlab = !haskey(f,"U") && haskey(f,"Up")
    matlab && basis_geometry !== :quadrant &&
        throw(ArgumentError("MATLAB basis files require quadrant geometry"))
    U = f[matlab ? "Up" : "U"]
    S = vec(Float64.(read(f,"S")))
    V = Float64.(read(f,"V"))
    matlab && (V=permutedims(V))
    x = vec(Float64.(read(f,"x")))
    axial_coordinates(x,basis_geometry)
    orders = vec(Int.(read(f,"l")))
    validate_angular_orders(orders,basis_geometry)
    frk = Float64.(read(f,"frk"))
    scale = alpha/layout.resolution^2
    energy = scale .* x.^2
    all(>(0),diff(energy)) || throw(ArgumentError("Expected increasing energy grid"))
    nk = length(f["k"])
    nl = length(orders)
    pixels = prod(detector_dimensions(length(x),basis_geometry))
    size(frk) == (nk,length(x)) && 0 < length(S) <= min(pixels,nk*nl) &&
        size(U) == (pixels,length(S)) && size(V) == (nk*nl,length(S)) ||
        throw(ArgumentError("Inconsistent basis dimensions"))
    energy_jacobian = x ./ (2scale)
    radial = frk .* transpose(energy_jacobian)
    lookup,fraction,coverage = fold_lookup(layout.shape,layout.center,length(x),basis_geometry,filter)
    lookup,fraction = rotr90(lookup,turns),rotr90(fraction,turns)
    saved_mask = haskey(f,"weights") ? read(f,"weights") : nothing
    isequal(coverage,saved_mask) || throw(ArgumentError("Basis coverage differs from shot geometry"))
    h = inverse_filter(S,reg,pixels,nk*nl)
    return (; U, S, V, nk, orders, pixels, radial, frk, x, energy, energy_jacobian,
             lookup, fraction, h, geometry=basis_geometry)
end

function shot_window_coordinates(fit, windows, order_count)
    (; V, h, radial, energy, nk) = fit
    coordinates = zeros(length(h), order_count * length(windows))
    for (i, window) in enumerate(windows)
        _, integrals = window_integrals(energy, window)
        q = radial * integrals
        for j in 1:order_count
            rows = (j-1)*nk+1:j*nk
            coordinates[:, (i-1)*order_count+j] .= h .* (view(V,rows,:)' * q)
        end
    end
    return coordinates
end

function shot_detector_responses(U, columns, resident, coordinates)
    responses = zeros(size(U,1), size(coordinates,2))
    if isnothing(resident)
        for start in 1:columns:size(U,2)
            cols = start:min(size(U,2),start+columns-1)
            mul!(responses,U[:,cols],view(coordinates,cols,:),1.0,1.0)
        end
    else
        mul!(responses,resident,coordinates)
    end
    return responses
end

function fit_nonnegative_spectrum!(profile, coefficients, radial, nk, constraint)
    # Per-shot yields only need the isotropic profile. Bootstrap summaries
    # also use the anisotropic profiles from the same constrained fit.
    orders = axes(profile, 2)
    mul!(profile, radial', view(reshape(coefficients, nk, :), :, orders))
    spectrum = view(profile, :, 1)
    if requires_spectrum_constraint(spectrum)
        reference = copy(spectrum)
        binding = falses(length(reference))
        coefficients = nonnegative_coefficients(coefficients, reference, constraint; binding)
        mul!(profile, radial', view(reshape(coefficients, nk, :), :, orders))
        clean_spectrum_boundary!(spectrum, reference; binding, roundoff=spectrum_roundoff(constraint, coefficients))
    end
    return profile
end

function constrained_shot_profiles(fit, projected, draws, runs, block, replicates, seed, reg, density_angles)
    (; S, V, nk, radial, energy, h, orders) = fit
    grid = isnothing(density_angles) ? nothing : density_grid(fit.frk, fit.x, orders, density_angles)
    constraint = isnothing(grid) ? spectrum_constraint(S, V, radial, h, reg; use_active_set=true) :
        density_adjustment_plan(S, V, h, reg, grid; dense_solver=true)
    coordinate_totals = transpose(projected)
    pooled = vec(sum(coordinate_totals; dims=2))
    samples = isnothing(draws) ?
        resample_totals(coordinate_totals, runs, block, replicates, seed) : coordinate_totals * draws
    profiles = Matrix{Float64}(undef, length(energy) * length(orders), replicates + 1)
    zero_isotropic = isnothing(grid) ? nothing : falses(length(energy))
    for draw in 0:replicates
        coordinates = iszero(draw) ? pooled : view(samples, :, draw)
        coefficients = V * (h .* coordinates)
        profile = reshape(view(profiles, :, draw + 1), length(energy), length(orders))
        if !isnothing(grid)
            coefficients = nonnegative_density_coefficients(coefficients, grid, constraint; zero_isotropic)
            mul!(profile, fit.frk', reshape(coefficients, nk, :))
            profile .*= fit.energy_jacobian
            # The solver checked the isotropic term before the energy conversion.
            spectrum = view(profile, :, 1)
            spectrum .= max.(0.0, spectrum)
            spectrum[zero_isotropic] .= 0.0
        else
            fit_nonnegative_spectrum!(profile, coefficients, radial, nk, constraint)
        end
    end
    return profiles
end

function shot_window_profiles(profiles, energy, windows, order_count)
    components = zeros(order_count * length(windows), size(profiles, 2))
    for (i, window) in enumerate(windows)
        _, integrals = window_integrals(energy, window)
        for order in 1:order_count
            source = (order - 1) * length(energy) .+ (1:length(energy))
            target = (i - 1) * order_count + order
            mul!(view(components, target:target, :), transpose(integrals), view(profiles, source, :))
        end
    end
    return view(components, :, 1), view(components, :, 2:size(components, 2))
end

function nonnegative_shot_yields!(yields, fit, projected, integrals, reg)
    (; S, V, nk, radial, h) = fit
    constraint = spectrum_constraint(S, V, radial, h, reg; use_active_set=true)
    profile = zeros(size(radial, 2), 1)
    for shot in axes(projected, 1)
        coordinates = view(projected, shot, :)
        coefficients = V * (h .* coordinates)
        fit_nonnegative_spectrum!(profile, coefficients, radial, nk, constraint)
        mul!(view(yields, shot, :), integrals', vec(profile))
    end
    return yields
end

"""
    pbasex_shot_yields(checkpoint; basis, windows, nonnegative=:none, options...)

Calculate each recorded shot's fitted isotropic yield in the requested energy
windows. Use the same basis, center, rotation, calibration, and regularization
as the pooled analysis. By default, yields are signed contributions from the
linear inversion and sum to the fitted pooled yield.

# Arguments
- `checkpoint` names a schema-1 shot checkpoint and `basis` names its HDF5 basis.
- `windows` contains `(low, high)` energy intervals in the units defined by
  `alpha`. Use the same units and geometry options as for `pbasex_shots`.
- `shot_weights` optionally scales shot contributions in acquisition order.
- `nonnegative=:spectrum` fits each shot with a nonnegative native spectrum
  before integrating the requested windows. The sum of these independent
  fits can differ from the yield of a constrained fit to the pooled image.
- `window_batch` batches windows in the linear fit. `basis_chunk_bytes` and
  `event_chunk` control read sizes.
  `resident_u=true` reads the full U matrix. `project_shots=true` computes and
  reuses each shot's basis coordinates across batches. The constrained mode
  always projects the shots.

# Returns
A named tuple with `shot_ids` in acquisition order, `windows` in input order,
`geometry`, and a `yields` matrix indexed as `[shot, window]`. Empty shots retain
zero rows.
"""
function pbasex_shot_yields(checkpoint; basis, windows, geometry=nothing, center=nothing,
        rotation=nothing, quarter_turns::Union{Int,Nothing}=nothing, alpha=1.0, reg=0.0,
        quadrant_filter=[1,1,1,1], shot_weights=nothing, window_batch::Int=8,
        basis_chunk_bytes::Int=64*1024^2, event_chunk::Int=65536,
        resident_u::Bool=false, project_shots::Bool=false, nonnegative=:none)
    (nonnegative === :none || nonnegative === :spectrum) ||
        throw(ArgumentError("pbasex_shot_yields supports nonnegative=:none or :spectrum"))
    constrained = nonnegative === :spectrum
    project_basis = project_shots || constrained
    min(window_batch,basis_chunk_bytes,event_chunk)>0 || throw(ArgumentError("Invalid chunk settings"))
    limits, filter, turns = shot_analysis_settings(windows, alpha, reg, quadrant_filter, rotation, quarter_turns)
    h5open(checkpoint,"r") do file
        layout = checkpoint_layout(file,turns,center)
        ids, index, weights = shot_roster(file, shot_weights, 1)
        h5open(basis,"r") do f
            fit = shot_basis_setup(f, layout, filter, turns, geometry, alpha, reg)
            (; U, pixels, lookup, fraction) = fit
            columns = max(1,basis_chunk_bytes ÷ (8*pixels))
            integrals = constrained ? stack(last(window_integrals(fit.energy, window)) for window in limits) : nothing
            resident = resident_u && !project_basis ? read(U) : nothing
            projected = project_basis ? project_shot_coordinates(U,resident_u ? size(U,2) : columns,
                file,layout,ids,index,weights,lookup,fraction,event_chunk) : nothing
            yields = Matrix{Float64}(undef,length(ids),length(limits))
            if constrained
                nonnegative_shot_yields!(yields, fit, projected, integrals, reg)
            else
                for first in 1:window_batch:length(limits)
                    indices = first:min(length(limits),first+window_batch-1)
                    coordinates = shot_window_coordinates(fit, view(limits,indices), 1)
                    totals = if isnothing(projected)
                        responses = shot_detector_responses(U, columns, resident, coordinates)
                        shot_totals(file,layout,ids,index,weights,lookup,fraction,responses,event_chunk)
                    else
                        transpose(coordinates) * transpose(projected)
                    end
                    yields[:,indices] .= transpose(totals)
                end
            end
            return (; shot_ids=ids, windows=Tuple.(limits), yields, geometry=fit.geometry)
        end
    end
end

"""
    pbasex_shots(checkpoint; basis, windows, angles=nothing, nonnegative=:none, options...)

Estimate integrated electron yields and anisotropies from a schema-1 corrected
event checkpoint with a whole-shot bootstrap.

# Arguments
- `basis` is an existing HDF5 basis. Its geometry selects the folding convention.
  Supply `geometry` to require a matching basis.
- `windows` gives energy intervals with E = alpha × squared detector radius.
- `angles` gives polar angles in degrees from 0 to 180 after rotation.
  Set `normalize_angular=true` to also estimate the unit-integral angular density.
- `center` optionally overrides the stored center in unrotated one-based bins.
- `rotation` rotates the histogram and center counterclockwise before folding,
  in degrees divisible by 90. The earlier `quarter_turns` keyword is also supported.
- `shot_weights` gives fixed multipliers in roster order. `run_ids` identifies
  consecutive runs. Set `block_length` for within-run moving-block resampling.
- `replicates`, `confidence`, and `rng` control bootstrap inference.
- `nonnegative=:spectrum` refits the pooled data and each bootstrap draw
  subject to the sampled spectrum constraint in `pbasex`. It projects the
  shots into the SVD basis once and reuses each refit across all windows.
  The default `:none` uses the linear fit.
- `nonnegative=:density` enforces density nonnegativity at each native radius
  and each angle in `constraint_angles` (degrees, default `0:5:180`) in
  the pooled fit and every draw. Use `angles` separately for output.
- `window_batch`, `basis_chunk_bytes`, and `event_chunk` bound read/work batches.
- `resident_u=true` reads the complete left singular-vector matrix once.
  `reuse_shot_work=true` folds events once and caches bootstrap draws.
  Set either to `false` to stream that input's work. The default of `nothing`
  selects each option automatically for multiple batches when memory permits.
- `project_shots=true` folds the checkpoint into sparse shot histograms and
  projects each shot into the existing basis once. This keeps one value per
  shot and singular vector across window batches. When enabled,
  `reuse_shot_work` controls caching the bootstrap multiplicities.
- `memory_budget_bytes` overrides the automatic budget of two-thirds of
  available memory, measured after input setup. It guides automatic choices
  using estimates for batch buffers and caches. Explicit Boolean choices
  take precedence.
- Optional `replicate_sink(index, draws)` consumes one window's aligned draws
  at a time, for example to write them to disk.

# Returns
Shot count, Legendre orders, bootstrap settings and a summary per window.
Set `keep_replicates=true` to retain aligned yield and beta draws for contrasts.
When angles are requested, each window's `angular` includes `angles`,
`dN_dΩ`, pointwise standard errors (`se`) and percentile intervals (`ci`).
If requested, `angular.normalized` contains `density`, `se` and `ci`.
"""
function pbasex_shots(checkpoint; basis, windows, geometry=nothing, center=nothing, rotation=nothing, quarter_turns::Union{Int,Nothing}=nothing,
        alpha=1.0, reg=0.0, quadrant_filter=[1,1,1,1], shot_weights=nothing,
        run_ids=nothing, block_length::Int=1, replicates::Int=1000, confidence=0.95,
        rng::AbstractRNG=default_rng(), keep_replicates=false, replicate_sink=nothing, window_batch::Int=1,
        basis_chunk_bytes::Int=64*1024^2, event_chunk::Int=65536,
        resident_u::Union{Bool,Nothing}=nothing, reuse_shot_work::Union{Bool,Nothing}=nothing,
        memory_budget_bytes::Union{Int,Nothing}=nothing, project_shots::Bool=false,
        angles=nothing, normalize_angular::Bool=false, nonnegative=:none, constraint_angles=nothing)
    density_angles = density_constraint_angles(nonnegative, constraint_angles)
    constrained = nonnegative !== :none
    project_basis = project_shots || constrained
    replicates >= 2 && 0 < confidence < 1 && min(block_length,window_batch,basis_chunk_bytes,event_chunk)>0 ||
        throw(ArgumentError("Invalid bootstrap or chunk settings"))
    isnothing(memory_budget_bytes) || memory_budget_bytes >= 0 ||
        throw(ArgumentError("memory_budget_bytes must be nonnegative"))
    limits, filter, turns = shot_analysis_settings(windows, alpha, reg, quadrant_filter, rotation, quarter_turns)
    polar_angles = requested_angles(angles, limits, normalize_angular)
    seed = rand(rng,UInt64)
    h5open(checkpoint,"r") do file
        layout = checkpoint_layout(file,turns,center)
        ids, index, weights = shot_roster(file, shot_weights, 2)
        starts = [1]
        if !isnothing(run_ids)
            length(run_ids)==length(ids) || throw(ArgumentError("Missing run IDs"))
            append!(starts,(i for i in 2:length(ids) if run_ids[i]!=run_ids[i-1]))
        end
        push!(starts,length(ids)+1)
        runs = [starts[i]:starts[i+1]-1 for i in 1:length(starts)-1]
        all(r -> length(r)>=block_length,runs) || throw(ArgumentError("Block longer than run"))
        any(r -> length(r)>block_length,runs) ||
            throw(ArgumentError("Every run has only one possible block; the bootstrap cannot estimate uncertainty"))
        h5open(basis,"r") do f
            fit = shot_basis_setup(f, layout, filter, turns, geometry, alpha, reg)
            (; U, S, orders, pixels, lookup, fraction) = fit
            basis_geometry = fit.geometry
            nl = length(orders)
            grid = angular_grid(polar_angles, orders, Float64)
            # Julia pixel rows are contiguous in native and CPBASEX files.
            columns = max(1,basis_chunk_bytes ÷ (8*pixels))
            load_u, cache_shots = if length(limits) > window_batch &&
                                      (isnothing(resident_u) || isnothing(reuse_shot_work))
                # Use wide arithmetic for estimates before any optional allocation.
                event_ids = file["events/shot_id"]
                event_count = length(event_ids)
                close(event_ids)
                shots = length(ids)
                column_bytes = Int128(pixels) * sizeof(eltype(U))
                batch_terms = Int128(window_batch) * nl
                # Allow two batches of work in memory and estimate vector capacity
                # for the event cache from the full, unfiltered event count.
                response_rows = project_basis ? 0 : pixels
                work = 16 * batch_terms * (Int128(response_rows) + length(S) + shots + replicates) +
                       32 * Int128(min(event_count, event_chunk))
                cache = 8 * Int128(shots) * replicates
                if project_basis
                    work += 96 * Int128(event_count) + 8 * Int128(shots) * length(S)
                else
                    cache += 32 * Int128(event_count) + 128 * Int128(shots)
                end
                if constrained
                    work += 8 * (Int128(replicates) + 1) * (length(S) + length(fit.energy) * nl)
                end
                if !isnothing(density_angles)
                    # The whitening map and sampled radial responses can
                    # include all coefficient directions at positive reg.
                    coefficients = Int128(size(fit.V, 1))
                    work += 8 * coefficients * (coefficients + length(fit.energy) * nl)
                end
                if keep_replicates
                    work += 8 * Int128(replicates) * nl * length(limits)
                end
                if !isnothing(grid)
                    angle_count = Int128(length(grid.angles))
                    output_values = normalize_angular ? 8 : 4
                    work += 8 * (output_values * angle_count * length(limits) +
                                 Int128(replicates) * (min(angle_count, ANGLE_BATCH_SIZE) + 4))
                end
                budget = isnothing(memory_budget_bytes) ? 2 * Int128(Sys.free_memory()) ÷ 3 : memory_budget_bytes
                shot_memory_modes(resident_u, reuse_shot_work, budget, work, column_bytes * length(S),
                                  2 * column_bytes * min(columns, length(S)), cache)
            else
                something(resident_u, false), something(reuse_shot_work, false)
            end
            resident = load_u && !project_basis ? read(U) : nothing
            projected = project_basis ? project_shot_coordinates(U,load_u ? length(S) : columns,
                file,layout,ids,index,weights,lookup,fraction,event_chunk) : nothing
            events = cache_shots && !project_basis ?
                folded_events(file,layout,ids,index,weights,lookup,fraction,event_chunk) : nothing
            draws = cache_shots ? bootstrap_draws(length(ids),runs,block_length,replicates,seed) : nothing
            profiles = constrained ?
                constrained_shot_profiles(fit, projected, draws, runs, block_length, replicates, seed, reg,
                                          density_angles) : nothing
            summaries = NamedTuple[]
            for first_window in 1:window_batch:length(limits)
                batch = limits[first_window:min(end,first_window+window_batch-1)]
                pooled, samples = if constrained
                    shot_window_profiles(profiles, fit.energy, batch, nl)
                else
                    coordinates = shot_window_coordinates(fit, batch, nl)
                    totals = if isnothing(projected)
                        responses = shot_detector_responses(U, columns, resident, coordinates)
                        isnothing(events) ?
                            shot_totals(file,layout,ids,index,weights,lookup,fraction,responses,event_chunk) :
                            shot_totals(events,responses)
                    else
                        transpose(coordinates) * transpose(projected)
                    end
                    samples = isnothing(draws) ?
                        resample_totals(totals,runs,block_length,replicates,seed) : totals * draws
                    vec(sum(totals;dims=2)), samples
                end
                for (i,w) in enumerate(batch)
                    rows = (i-1)*nl+1:i*nl
                    summary = window_summary(Tuple(w),view(pooled,rows),view(samples,rows,:),
                                             confidence,keep_replicates || !isnothing(replicate_sink);
                                             grid, normalize_angular)
                    if !isnothing(replicate_sink)
                        replicate_sink(first_window+i-1,summary.replicates)
                        keep_replicates || (summary=merge(summary,(replicates=nothing,)))
                    end
                    push!(summaries,summary)
                end
            end
            return (; windows=summaries,legendre_orders=orders,shots=length(ids),geometry=basis_geometry,
                    confidence,bootstrap_replicates=replicates,block_length)
        end
    end
end

end
