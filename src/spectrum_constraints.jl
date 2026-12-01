module SpectrumConstraints

import Clarabel
using LinearAlgebra: I, Symmetric, cholesky!, dot, issuccess, mul!, norm, nullspace, qr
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

function solve_projection!(solver, baseline; binding=nothing)
    Clarabel.update_b!(solver, baseline)
    solution = Clarabel.solve!(solver)
    solution.status == Clarabel.SOLVED ||
        error("Nonnegative fit did not converge ($(solution.status))")
    if !isnothing(binding)
        # A resolved positive dual multiplier identifies a binding inequality.
        # The caller also checks the residual in the original bin's units.
        binding .= solution.z .> max.(sqrt(eps(eltype(baseline))), solution.s)
    end
    return solution.x
end

function solve_spectrum_projection(constraint, baseline, binding)
    (; solver, normals) = constraint
    # Solve only violated rows first. This keeps far-away positive bins
    # out of the solver RHS even for corrections near machine precision.
    # A feasible minimizer of the relaxed problem also solves the full QP.
    selected = baseline .< 0
    while !all(selected)
        subset = projection_solver(normals[selected, :])
        d = solve_projection!(subset.solver, baseline[selected]; binding=view(binding, selected))
        correction = zeros(eltype(d), size(normals, 2))
        correction[1:length(d)] .= d
        correction = subset.factor.Q * correction
        violated = .!selected .& (baseline .+ normals * correction .< 0)
        any(violated) || return correction
        selected .|= violated
    end
    return solve_projection!(solver, baseline; binding)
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
            abs_basis=abs.(energy_basis), gram)
end

function active_set_adjustment(baseline, normals, gram; binding=nothing, tolerance=1e-10)
    # Project zero onto {d : baseline + normals*d ≥ 0}. The binding
    # constraints determine the correction, and their Gram matrix is fixed.
    active = baseline .< 0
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
            isnothing(binding) || (binding[rows] .= multipliers .> 0)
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
    return eltype(coefficients).(coefficients + reduced_map * (correction .* correction_scale))
end

function clean_spectrum_boundary!(spectrum, reference; binding=falses(length(spectrum)), roundoff=0)
    T = eltype(spectrum)
    tolerance = roundoff .+ max(32eps(T), T(1e-9)) .* abs.(reference)
    all(isfinite, spectrum) && all(spectrum .>= .-tolerance) ||
        error("Nonnegative spectrum fit returned an infeasible spectrum")
    # Preserve every positive nonbinding bin, including its beta denominator.
    spectrum[(spectrum .< 0) .| (binding .& (spectrum .<= tolerance))] .= zero(T)
    return spectrum
end

end # module SpectrumConstraints
