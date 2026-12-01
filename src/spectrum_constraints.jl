module SpectrumConstraints

import Clarabel
using LinearAlgebra: ColumnNorm, I, Symmetric, cholesky!, dot, issuccess, mul!, norm, nullspace, qr
using LinearAlgebra: RowMaximum, UpperTriangular
using SparseArrays: sparse, spdiagm

function coefficient_adjustment_map(S, V, singular_filter, regularization)

    # At reg=0 use the same retained subspace as the numerical pseudoinverse.
    retained = iszero(regularization) ? findall(!iszero, singular_filter) : eachindex(S)
    W = promote_type(Float64, eltype(V))
    # In the scaled coordinates, an adjustment costs its squared Euclidean
    # norm in the original regularized detector objective.
    scale = sqrt.(W.(S[retained]).^2 .+ W(regularization))
    vectors = W.(V[:, retained])
    coefficient_map = vectors ./ transpose(scale)
    if regularization > 0 && size(V, 2) < size(V, 1)
        # A thin SVD of a wide forward matrix omits its remaining null modes.
        # They cost only the regularization term and can help meet constraints.
        coefficient_map = hcat(coefficient_map,
                               nullspace(transpose(vectors)) ./ sqrt(W(regularization)))
    end
    return coefficient_map
end

function projection_solver(normals::AbstractMatrix{W}; tolerance=1e-10) where W
    # Only adjustments in the span of the constraint normals can improve the
    # solution. QR gives orthonormal coordinates there and a small QP.
    factor = qr(transpose(normals))
    constraint_rows = Matrix(transpose(factor.R))
    constraint_matrix = -sparse(constraint_rows)
    dimensions = size(constraint_matrix, 2)
    solver = Clarabel.Solver{W}()
    settings = Clarabel.Settings{W}(verbose=false, tol_feas=W(tolerance),
                                   tol_gap_abs=W(tolerance), tol_gap_rel=W(tolerance),
                                   presolve_enable=false)
    Clarabel.setup!(solver, spdiagm(0 => ones(W, dimensions)), zeros(W, dimensions),
                    constraint_matrix, zeros(W, size(normals, 1)),
                    [Clarabel.NonnegativeConeT(size(normals, 1))], settings)
    return (; solver, factor, constraint_rows, dimensions)
end

# One dual coordinate step projects onto a single half-space. Starting from
# the QP multipliers keeps the correction stationary (d = A'λ) while we
# resolve slack and complementary slackness in each row's own units.
function polish_projection(normals, baseline, dual, tolerance; binding=nothing)
    multipliers = max.(zero(eltype(dual)), dual)
    squared_norms = vec(sum(abs2, normals; dims=2))
    for _ in 1:256
        correction = normals' * multipliers
        all(isfinite, correction) || return nothing
        converged = true
        for i in eachindex(baseline)
            row = view(normals, i, :)
            slack = baseline[i] + dot(row, correction)
            scale = abs(baseline[i]) + sum(j -> abs(row[j] * correction[j]), eachindex(row))
            limit = tolerance * abs(baseline[i]) + 32eps(eltype(dual)) * scale
            if slack < -limit || (multipliers[i] > 0 &&
                    (slack > limit || slack >= multipliers[i] * squared_norms[i]))
                updated = max(zero(eltype(dual)), multipliers[i] - slack / squared_norms[i])
                correction .+= (updated - multipliers[i]) .* row
                multipliers[i] = updated
                converged = false
            end
        end
        if converged
            isnothing(binding) || (binding .= multipliers .> 0)
            return correction
        end
    end
    return nothing
end

# The barrier solution predicts the binding planes. Solve their equalities
# directly in the whitened objective, where stationarity is d = A'λ.
# Pivoted QR selects independent normals even at coincident angles or radii.
function refine_projection_face(normals, baseline, dual, tolerance, row_errors, binding; gram=nothing)
    slack = baseline + normals * (normals' * dual)
    active = dual .> max.(slack, 0)
    weights = max.(zero(eltype(dual)), dual)
    weights[.!active] .= 0
    absolute_normals = abs.(normals)
    for _ in 1:(2length(baseline) + 1)
        any(active) || (active[argmin(baseline)] = true)
        rows = findall(active)
        if isnothing(gram)
            factor = qr(transpose(normals[rows, :]), ColumnNorm())
            R = factor.R
            cutoff = max(size(R)...) * eps(eltype(R)) * abs(R[1,1])
            rank = count(i -> abs(R[i,i]) > cutoff, 1:min(size(R)...))
        else
            # The bootstrap already has this Gram matrix. Verify the
            # resulting correction against the original normals below.
            factor = cholesky!(Symmetric(gram[rows, rows]), RowMaximum(); check=false)
            R = factor.U
            rank = factor.rank
        end
        iszero(rank) && return nothing
        rows = rows[factor.p]
        independent = view(rows, 1:rank)
        dependent = view(rows, rank+1:length(rows))
        triangular = UpperTriangular(view(R, 1:rank, 1:rank))
        # Coincident planes can share a positive multiplier. Preserve the
        # barrier solver's distribution along these redundant directions.
        coordinates = triangular' \ (-baseline[independent])
        multipliers = triangular \ (coordinates - view(R, 1:rank, rank+1:length(rows)) * weights[dependent])
        all(isfinite, multipliers) || return nothing
        if any(<(0), multipliers)
            # Move until the first multiplier reaches zero, then release
            # that plane. Removing all negative targets at once can cycle.
            current = weights[independent]
            step, drop = findmin([t < 0 ? w / (w-t) : Inf for (w,t) in zip(current,multipliers)])
            weights[independent] .= max.(0, current .+ step .* (multipliers .- current))
            active[independent[drop]] = false
            weights[independent[drop]] = 0
            continue
        end
        weights[independent] .= multipliers
        correction = normals' * weights
        slack = baseline + normals * correction
        limit = row_errors .+ tolerance .* abs.(baseline) .+
                32eps(eltype(normals)) .* (absolute_normals * abs.(correction))
        all(abs.(slack[rows]) .<= limit[rows]) || return nothing
        violated = slack .< .-limit
        if !any(violated)
            if !isnothing(binding)
                fill!(binding, false)
                binding[rows] .= weights[rows] .> 0
            end
            return correction
        end
        active[argmin(ifelse.(violated, slack, Inf))] = true
    end
    return nothing
end

function solve_projection!(solver, normals, baseline; binding=nothing, tolerance=1e-10,
                           row_errors=nothing)
    Clarabel.update_b!(solver, baseline)
    solution = Clarabel.solve!(solver)
    solution.status in (Clarabel.SOLVED, Clarabel.ALMOST_SOLVED) ||
        error("Nonnegative fit did not converge ($(solution.status))")
    polished = isnothing(row_errors) ? nothing :
        refine_projection_face(normals, baseline, solution.z, tolerance, row_errors, binding)
    if isnothing(polished)
        polished = polish_projection(normals, baseline, solution.z, tolerance; binding)
    end
    if isnothing(polished)
        # Nearly parallel inequalities can exchange dual weight very slowly.
        # Start at the tightest violated plane and solve the binding equations
        # together, adding further planes only when the candidate violates them.
        active = falses(length(baseline))
        active[argmin(baseline)] = true
        polished = active_set_adjustment(baseline, normals, normals * normals';
                                         binding, tolerance, active)
    end
    isnothing(polished) && error("Nonnegative fit could not certify its active constraints ($(solution.status))")
    return polished
end

function solve_spectrum_projection(constraint, baseline, binding)
    (; solver, normals) = constraint
    # Solve only violated rows first. This keeps far-away positive bins
    # out of the solver RHS even for corrections near machine precision.
    # A feasible minimizer of the relaxed problem also solves the full QP.
    selected = baseline .< 0
    while !all(selected)
        subset = projection_solver(normals[selected, :])
        d = solve_projection!(subset.solver, subset.constraint_rows, baseline[selected];
                              binding=view(binding, selected))
        correction = zeros(eltype(d), size(normals, 2))
        correction[1:length(d)] .= d
        correction = subset.factor.Q * correction
        violated = .!selected .& (baseline .+ normals * correction .< 0)
        any(violated) || return correction
        selected .|= violated
    end
    return solve_projection!(solver, normals, baseline; binding)
end

function spectrum_constraint(S, V, energy_basis, singular_filter, regularization;
                             use_active_set=false)
    radial_count = size(energy_basis, 1)
    coefficient_map = coefficient_adjustment_map(S, V, singular_filter, regularization)
    W = eltype(coefficient_map)
    constraints = W.(energy_basis)' * view(coefficient_map, 1:radial_count, :)
    row_norms = norm.(eachrow(constraints))
    rows = findall(>(0), row_norms)
    isempty(rows) && return nothing
    normals = constraints[rows, :] ./ row_norms[rows]
    (; solver, factor, constraint_rows, dimensions) = projection_solver(normals)
    reduced_map = coefficient_map * (factor.Q * Matrix{W}(I, size(coefficient_map, 2), dimensions))
    gram = use_active_set ? constraint_rows * constraint_rows' : nothing
    return (; solver, normals=constraint_rows, rows, row_norms=row_norms[rows], reduced_map,
            energy_basis, abs_basis=abs.(energy_basis), gram)
end

function active_set_adjustment(baseline, normals, gram; binding=nothing, tolerance=1e-10,
                               active=baseline .< 0)
    # Project zero onto {d : baseline + normals*d ≥ 0}. The binding
    # constraints determine the correction, and their Gram matrix is fixed.
    slack = similar(baseline)
    slack_tolerance = tolerance .* min.(one(eltype(baseline)), abs.(baseline))
    for _ in 1:16
        rows = findall(active)
        isempty(rows) && return nothing
        factor = cholesky!(Symmetric(gram[rows, rows]); check=false)
        issuccess(factor) || return nothing
        multipliers = factor \ (-baseline[rows])
        all(isfinite, multipliers) || return nothing
        if any(<(0), multipliers)
            active[rows[multipliers .< 0]] .= false
            continue
        end

        # Stationarity follows from d = normals' * multipliers (with zero
        # multipliers off the active set). Check feasibility for every row
        # and complementary slackness before accepting the refit.
        correction = normals[rows, :]' * multipliers
        copyto!(slack, baseline)
        mul!(slack, normals, correction, 1, 1)
        all(isfinite, slack) || return nothing
        binding_slack = view(slack, rows)
        maximum(abs, binding_slack) <= tolerance || return nothing
        violated = slack .< .-slack_tolerance
        if !any(violated)
            abs(dot(multipliers, binding_slack)) <= tolerance * (1 + sum(abs2, correction)) ||
                return nothing
            if !isnothing(binding)
                fill!(binding, false)
                binding[rows] .= multipliers .> 0
            end
            return correction
        end
        all(active[violated]) && return nothing
        active .|= violated
    end
    # A singular, ill-conditioned, or cycling working set uses the full QP.
    return nothing
end

function requires_spectrum_constraint(spectrum)
    all(isfinite, spectrum) ||
        throw(ArgumentError("Spectrum constraints require a finite unconstrained fit"))
    return minimum(spectrum) < 0
end

function spectrum_roundoff(constraint, coefficients)
    basis = constraint.abs_basis
    local_scale = basis' * abs.(view(coefficients, axes(basis, 1)))
    return (32eps(eltype(coefficients))) .* local_scale
end

spectrum_tolerance(reference, roundoff) =
    roundoff .+ max(32eps(eltype(reference)), eltype(reference)(1e-9)) .* abs.(reference)

function nonnegative_coefficients(coefficients, spectrum, constraint; binding=falses(length(spectrum)))
    isnothing(constraint) && error("No coefficient directions are available for the spectrum constraint")
    (; rows, row_norms, reduced_map, normals, gram) = constraint
    # Cancellation in the local radial sum may already explain a negative
    # sign. Never use another radius's intensity to make this decision.
    any(spectrum .< .-spectrum_roundoff(constraint, coefficients)) || return coefficients
    baseline = spectrum[rows] ./ row_norms
    correction_scale = -minimum(baseline)
    baseline ./= correction_scale
    selected_binding = falses(length(rows))
    correction = isnothing(gram) ? nothing :
        active_set_adjustment(baseline, normals, gram; binding=selected_binding)
    if isnothing(correction)
        correction = solve_spectrum_projection(constraint, baseline, selected_binding)
    end
    binding[rows] .= selected_binding
    T = eltype(coefficients)
    fitted = T.(coefficients + reduced_map * (correction .* correction_scale))
    # Mapping a correction through the singular vectors can lose digits at
    # a weak binding radius. Refine that face using the reconstructed spectrum.
    basis = constraint.energy_basis
    active = findall(selected_binding)
    if !isempty(active)
        samples = rows[active]
        radial = view(basis, :, samples)
        for _ in 1:3
            isotropic = view(fitted, axes(basis, 1))
            residual = radial' * isotropic
            roundoff = 32eps(T) .* (view(constraint.abs_basis, :, samples)' * abs.(isotropic))
            limit = spectrum_tolerance(spectrum[samples], roundoff)
            all(abs.(residual) .<= limit) && break
            # Duplicate binding rows can describe the same face.
            shift = qr(normals[active, :], ColumnNorm()) \ (-residual ./ row_norms[active])
            fitted .+= reduced_map * shift
        end
    end
    return fitted
end

function clean_spectrum_boundary!(spectrum, reference; binding=falses(length(spectrum)), roundoff=0)
    tolerance = spectrum_tolerance(reference, roundoff)
    all(isfinite, spectrum) && all(spectrum .>= .-tolerance) ||
        error("Nonnegative spectrum fit returned an infeasible spectrum")
    all(i -> !binding[i] || spectrum[i] <= tolerance[i], eachindex(spectrum)) ||
        error("Nonnegative spectrum fit did not resolve a binding radius")
    # Preserve every positive nonbinding bin, including its beta denominator.
    spectrum[(spectrum .< 0) .| binding] .= zero(eltype(spectrum))
    return spectrum
end

end # module SpectrumConstraints
