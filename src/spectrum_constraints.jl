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

function projection_solver(normals::AbstractMatrix{W}) where W
    # Only adjustments in the span of the constraint normals can improve the
    # solution. QR gives orthonormal coordinates there and a small QP.
    factor = qr(transpose(normals))
    constraint_rows = Matrix(transpose(factor.R))
    constraint_matrix = -sparse(constraint_rows)
    dimensions = size(constraint_matrix, 2)
    solver = Clarabel.Solver{W}()
    settings = Clarabel.Settings{W}(verbose=false, tol_feas=W(1e-10),
                                   tol_gap_abs=W(1e-10), tol_gap_rel=W(1e-10),
                                   presolve_enable=false)
    Clarabel.setup!(solver, spdiagm(0 => ones(W, dimensions)), zeros(W, dimensions),
                    constraint_matrix, zeros(W, size(normals, 1)),
                    [Clarabel.NonnegativeConeT(size(normals, 1))], settings)
    return (; solver, factor, constraint_rows, dimensions)
end

function solve_projection!(solver, baseline)
    Clarabel.update_b!(solver, baseline)
    solution = Clarabel.solve!(solver)
    solution.status == Clarabel.SOLVED ||
        error("Nonnegative fit did not converge ($(solution.status))")
    return solution.x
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
    active_set = use_active_set ? (; normals=constraint_rows, gram=constraint_rows * constraint_rows') : nothing
    return (; solver, rows, row_norms=row_norms[rows], reduced_map, active_set)
end

function active_set_adjustment(baseline, normals, gram)
    # Project zero onto {d : baseline + normals*d ≥ 0}. The binding
    # constraints determine the correction, and their Gram matrix is fixed.
    active = baseline .< 0
    slack = similar(baseline)
    tolerance = 1e-10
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
        if minimum(slack) >= -tolerance
            abs(dot(multipliers, binding_slack)) <= tolerance * (1 + sum(abs2, correction)) ||
                return nothing
            return correction
        end
        active .|= slack .< -tolerance
    end
    # A singular, ill-conditioned, or cycling working set uses the full QP.
    return nothing
end

function requires_spectrum_constraint(spectrum)
    all(isfinite, spectrum) ||
        throw(ArgumentError("Spectrum constraints require a finite unconstrained fit"))
    return minimum(spectrum) < 0
end

function nonnegative_coefficients(coefficients, spectrum, constraint)
    isnothing(constraint) && error("No coefficient directions are available for the spectrum constraint")
    (; solver, rows, row_norms, reduced_map, active_set) = constraint
    baseline = spectrum[rows] ./ row_norms
    correction_scale = -minimum(baseline)
    baseline ./= correction_scale
    correction = isnothing(active_set) ? nothing :
        active_set_adjustment(baseline, active_set.normals, active_set.gram)
    if isnothing(correction)
        correction = solve_projection!(solver, baseline)
    end

    return eltype(coefficients).(coefficients + reduced_map * (correction .* correction_scale))
end

function clean_spectrum_boundary!(spectrum, reference)
    T = eltype(spectrum)
    tolerance = max(32 * eps(T), T(1e-9)) * max(maximum(abs, reference), maximum(abs, spectrum))
    all(isfinite, spectrum) && minimum(spectrum) >= -tolerance ||
        error("Nonnegative spectrum fit returned an infeasible spectrum")
    # Round solver and floating-point residuals at the zero boundary. All
    # substantial changes come from the constrained coefficient solve.
    spectrum[abs.(spectrum) .<= tolerance] .= zero(T)
    return spectrum
end

end # module SpectrumConstraints
