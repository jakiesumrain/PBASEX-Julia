module DensityConstraints

using LinearAlgebra: ColumnNorm, Symmetric, cholesky!, dot, issuccess, norm, qr

using ..MathUtils: leg
using ..SpectrumConstraints: coefficient_adjustment_map, active_set_adjustment, refine_projection_face,
                             projection_solver, solve_projection!

function density_constraint_angles(nonnegative, angles)
    (nonnegative === :none || nonnegative === :spectrum || nonnegative === :density) ||
        throw(ArgumentError("nonnegative must be :none, :spectrum, or :density"))
    if nonnegative !== :density
        isnothing(angles) || throw(ArgumentError("constraint_angles requires nonnegative=:density"))
        return nothing
    end
    grid = something(angles, 0:5:180)
    grid isa Union{AbstractVector,Tuple} && !isempty(grid) &&
        all(a -> a isa Real && isfinite(a) && 0 <= a <= 180, grid) ||
        throw(ArgumentError("constraint_angles must be a nonempty vector, range, or tuple of degrees in [0, 180]"))
    return unique(collect(Float64, grid))
end

function density_grid(radial_basis, radii, orders, angles)
    # Opposite hemispheres are identical when all fitted orders are even.
    grid = all(iseven, orders) ? unique(min.(angles, 180 .- angles)) : angles
    T = eltype(radial_basis)
    angular = hcat(T.(iszero.(orders)), [leg(order, T(cosd(a))) for order in orders, a in grid])
    # Equal radial columns have the same Legendre coefficients at their samples.
    radial_columns = eachcol(radial_basis)
    representatives = Dict{eltype(radial_columns),Int}()
    radial_indices = [get!(representatives, column, i) for (i, column) in enumerate(radial_columns)]
    return (; radial_basis, angular, abs_radial=abs.(radial_basis), abs_angular=abs.(angular),
            origin=findfirst(iszero, radii), radial_indices)
end

function sampled_density(coefficients, grid; absolute_terms=false)
    radial, angular = absolute_terms ? (grid.abs_radial, grid.abs_angular) : (grid.radial_basis, grid.angular)
    radial_profiles = radial' * reshape(coefficients, size(radial, 1), :)
    values = radial_profiles * angular
    if !isnothing(grid.origin)
        # The central slice uses only the isotropic term at the origin.
        values[grid.origin, :] .= radial_profiles[grid.origin, 1]
    end
    return values
end

function density_adjustment_plan(S, V, singular_filter, reg, grid; dense_solver=false)
    coefficient_map = coefficient_adjustment_map(S, V, singular_filter, reg)
    radial_basis = eltype(coefficient_map).(grid.radial_basis)
    nk = size(radial_basis, 1)
    radial_maps = [radial_basis' * view(coefficient_map, (order-1)*nk+1:order*nk, :)
                   for order in axes(grid.angular, 1)]
    return (; coefficient_map, radial_maps, dense_solver)
end

function selected_density_normals(plan, grid, points)
    rows = zeros(eltype(plan.coefficient_map), length(points), size(plan.coefficient_map, 2))
    for (i, point) in enumerate(points)
        radius, angle = Tuple(point)
        for (order, radial_map) in enumerate(plan.radial_maps)
            weight = radius == grid.origin ? grid.angular[order, 1] : grid.angular[order, angle]
            iszero(weight) && continue
            @views rows[i, :] .+= weight .* radial_map[radius, :]
        end
    end
    return rows
end

function positive_step(values, direction, fraction)
    step = one(eltype(values))
    for i in eachindex(values, direction)
        if direction[i] < 0
            step = min(step, -fraction * values[i] / direction[i])
        end
    end
    return step
end

function dense_projection_adjustment(baseline, normals, gram; tolerance=1e-10, binding=nothing,
                                     row_errors=zeros(eltype(baseline), length(baseline)))
    # In the dual, minimize (λ' * gram * λ)/2 + baseline' * λ for λ ≥ 0.
    # The primal correction is normals' * λ. A predictor–corrector step
    # only needs one positive-definite dense factorization per iteration.
    multipliers = ones(eltype(baseline), length(baseline))
    modeled_slack = baseline + gram * multipliers
    slack = max.(modeled_slack, one(eltype(baseline)))
    hessian = similar(gram)
    for _ in 1:32
        if all(>=(0), multipliers) && minimum(modeled_slack) >= -tolerance &&
           dot(multipliers, abs.(modeled_slack)) <= tolerance
            correction = normals' * multipliers
            actual_slack = baseline + normals * correction
            if minimum(actual_slack) >= -tolerance &&
               dot(multipliers, abs.(actual_slack)) <= tolerance * (1 + sum(abs2, correction))
                return refine_projection_face(normals, baseline, multipliers, tolerance, row_errors, binding; gram)
            end
        end

        residual = slack - modeled_slack
        barrier = dot(multipliers, slack) / length(slack)
        ratios = slack ./ multipliers
        all(isfinite, ratios) && isfinite(barrier) && barrier > 0 || return nothing
        copyto!(hessian, gram)
        for i in axes(hessian, 1)
            hessian[i, i] += ratios[i]
        end
        factor = cholesky!(Symmetric(hessian); check=false)
        issuccess(factor) || return nothing

        affine_multiplier = factor \ (-modeled_slack)
        affine_slack = gram * affine_multiplier - residual
        affine_dual_step = positive_step(multipliers, affine_multiplier, 1)
        affine_primal_step = positive_step(slack, affine_slack, 1)
        affine_barrier = dot(multipliers + affine_dual_step * affine_multiplier,
                             slack + affine_primal_step * affine_slack) / length(slack)
        centering = clamp(affine_barrier / barrier, 0, 1)^3 * barrier
        multiplier_step = factor \ (-modeled_slack +
            (centering .- affine_multiplier .* affine_slack) ./ multipliers)
        slack_step = gram * multiplier_step - residual
        all(isfinite, multiplier_step) && all(isfinite, slack_step) || return nothing
        multipliers .+= positive_step(multipliers, multiplier_step, 0.995) .* multiplier_step
        slack .+= positive_step(slack, slack_step, 0.995) .* slack_step
        modeled_slack = baseline + gram * multipliers
    end
    return nothing
end

function selected_density_adjustment(plan, grid, points, baseline, physical_roundoff; tolerance=1e-10)
    normals = selected_density_normals(plan, grid, points)
    row_norms = norm.(eachrow(normals))
    all(>(0), row_norms) || error("No coefficient direction for a violated density constraint")
    normals ./= row_norms
    limits = baseline[points] ./ row_norms
    scale = -minimum(limits)
    limits ./= scale
    row_errors = physical_roundoff[points] ./ row_norms ./ scale
    gram = normals * normals'
    binding = falses(length(points))
    adjustment = active_set_adjustment(limits, normals, gram; tolerance, binding)
    if isnothing(adjustment) && plan.dense_solver
        adjustment = dense_projection_adjustment(limits, normals, gram; tolerance, binding, row_errors)
    end
    if isnothing(adjustment)
        (; solver, factor, dimensions, constraint_rows) = projection_solver(normals; tolerance)
        reduced = solve_projection!(solver, constraint_rows, limits; tolerance, binding, row_errors)
        coordinates = zeros(eltype(normals), size(normals, 2))
        coordinates[1:dimensions] .= reduced
        adjustment = factor.Q * coordinates
    end
    return adjustment .* scale, points[binding]
end

function mark_zero_isotropic!(mask, binding, grid, values, tolerance)
    angular_faces = Dict{Int,Vector{Int}}()
    for point in binding
        radius, angle = Tuple(point)
        abs(values[radius,1]) <= tolerance[radius,1] || continue
        index = grid.radial_indices[radius]
        if angle == 1 || radius == grid.origin
            mask[index] = true
        elseif !mask[index]
            push!(get!(Vector{Int}, angular_faces, index), angle)
        end
    end
    # A single angular node can vanish in a shell with positive yield.
    # Mark the yield as zero only if the active equalities imply its zero.
    isotropic = view(grid.angular, :, 1)
    for (index, angles) in angular_faces
        mask[index] && continue
        directions = grid.angular[:, angles]
        weights = qr(directions, ColumnNorm()) \ isotropic
        mask[index] = norm(directions * weights - isotropic, Inf) <= 32eps(eltype(values))
    end
    mask .= mask[grid.radial_indices]
end

function nonnegative_density_coefficients(coefficients, grid, plan; zero_isotropic=nothing)
    isnothing(zero_isotropic) || fill!(zero_isotropic, false)
    baseline = sampled_density(coefficients, grid)
    all(isfinite, baseline) || throw(ArgumentError("Density constraints require a finite unconstrained fit"))
    minimum(baseline) >= 0 && return coefficients

    T = eltype(coefficients)
    # Each inequality has its own scale. The sum of absolute radial and
    # angular terms bounds cancellation in its evaluation. Keep the local
    # starting scale when a sizable correction takes a row down to zero.
    baseline_terms = sampled_density(abs.(coefficients), grid; absolute_terms=true)
    tolerance = 32eps(T) .* baseline_terms
    values = baseline
    points = CartesianIndex{2}[]
    binding = CartesianIndex{2}[]
    candidate = coefficients
    enforced = falses(size(baseline))
    solver_tolerance = 1e-10
    refinements = 0
    local adjustment
    while true
        excess = values .+ tolerance
        worst = argmin(excess)
        if excess[worst] >= 0 && all(p -> abs(values[p]) <= tolerance[p], binding)
            if !isnothing(zero_isotropic)
                mark_zero_isotropic!(zero_isotropic, binding, grid, values, tolerance)
            end
            return candidate
        end
        previous_count = length(points)
        # Add the most negative unchecked angle at each radius. A feasible
        # minimizer of this subset also minimizes the full constrained fit.
        excess[enforced] .= Inf
        for radius in axes(values, 1)
            angle = argmin(view(excess, radius, :))
            point = CartesianIndex(radius, angle)
            if excess[point] < 0
                push!(points, point)
                enforced[point] = true
            end
        end
        if length(points) == previous_count && solver_tolerance <= 1e-13
            # Mapping the correction back through the singular vectors can
            # lose digits at a weak sample. Refine the certified face using
            # the residual evaluated from the actual output coefficients.
            refinements += 1
            refinements <= 4 || error("Density refit failed to resolve the physical boundary at $worst")
            face = union(binding, findall(values .< .-tolerance))
            normals = selected_density_normals(plan, grid, face)
            lengths = norm.(eachrow(normals))
            step = qr(normals ./ lengths, ColumnNorm()) \ (-values[face] ./ lengths)
            # In these coordinates the objective increase is proportional to
            # the squared adjustment norm. Limit refinement to roundoff repair.
            norm(step) <= sqrt(eps(T)) * norm(adjustment) ||
                error("Density boundary refinement would change the fitted objective at $worst")
            candidate = candidate + plan.coefficient_map * step
        else
            length(points) == previous_count && (solver_tolerance = 1e-13)
            adjustment, binding = selected_density_adjustment(plan, grid, points, baseline, tolerance;
                                                               tolerance=solver_tolerance)
            candidate = coefficients + plan.coefficient_map * adjustment
            refinements = 0
        end
        values = sampled_density(candidate, grid)
        all(isfinite, values) || error("Density refit returned nonfinite sampled values")
        candidate_terms = sampled_density(abs.(candidate), grid; absolute_terms=true)
        tolerance = 32eps(T) .* (baseline_terms .+ candidate_terms) .+ T(1e-9) .* abs.(baseline)
    end
end

end # module DensityConstraints
