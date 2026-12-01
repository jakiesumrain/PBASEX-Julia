using LinearAlgebra: I, svd

@testset "Optional spectrum nonnegativity" begin
    mktempdir() do dir
        # The basis has one positive-energy constraint, c₁+c₂ ≥ 0. The
        # origin contributes no constraint because its energy Jacobian is zero.
        x, k, l = 0:1, [0., 1.], [0]
        U = [1. 0.; 0. 1.; 0. 0.; 0. 0.]
        V = [1. 0.; 0. 1.]
        frk = [1. 1.; 0. 1.]
        image = unfold_quadrant([-4. 0.; 1. 0.]; quadrant_count=1)

        function write_basis(name, S)
            path = joinpath(dir, name)
            data = BASISData{Float64}(; x, k, l, U, S, V, frk, Ginv=U)
            @test PBASEX.PBASEXTypes.save_basis_data(data, path, nothing)
            return path
        end

        basis = write_basis("full-rank.h5", [2., 1.])
        regular = pbasex(image; basis, make_images=false)
        default = pbasex(image; basis, make_images=false, nonnegative=:none)
        @test regular.coefficients == default.coefficients == reshape([-2., 1.], :, 1)
        @test regular.IE == default.IE == [0., -0.5]
        for (reg, expected) in ((0., 1.8), (3., 9 / 11))
            constrained = pbasex(image; basis, reg, nonnegative=:spectrum)
            @test vec(constrained.coefficients) ≈ [-expected, expected] atol=1e-8
            @test constrained.IE == [0., 0.]
            @test constrained.reconstructed_image ≈ unfold_quadrant(
                [-2expected 0.; expected 0.]; quadrant_count=1) atol=1e-8
            @test constrained.residuals ≈ image - constrained.reconstructed_image
        end

        positive = pbasex(-image; basis, make_images=false, nonnegative=:spectrum)
        @test positive.IE == -regular.IE
        @test positive.coefficients == -regular.coefficients

        single = pbasex(Float32.(image); basis, nonnegative=:spectrum, make_images=false)
        @test single isa PBASEXResult{Float32}
        @test single.IE == [0f0, 0f0]
        @test vec(single.coefficients) ≈ Float32[-1.8, 1.8]

        singular_basis = write_basis("rank-deficient.h5", [2., 0.])
        singular = pbasex(image; basis=singular_basis, nonnegative=:spectrum, make_images=false)
        @test singular.IE == [0., 0.]
        @test iszero(singular.coefficients[2, 1])
        @test abs(singular.coefficients[1, 1]) < 1e-8

        # Thin SVD with an omitted detector-null coefficient. The optimal
        # regularized fit uses it to meet the constraint at a smaller cost.
        wide_basis = joinpath(dir, "wide.h5")
        pixel_vectors = [1. 0. 0. 0.; 0. 1. 0. 0.; 0. 0. 1. 0.; 0. 0. 0. 1.]
        wide_data = BASISData{Float64}(; x, k=collect(0.:4.), l, U=pixel_vectors,
            S=[2., 1., 1., 1.], V=[pixel_vectors; zeros(1, 4)],
            frk=[1. 1.; 0. 0.; 0. 0.; 0. 0.; 0. 1.], make_images=false)
        @test PBASEX.PBASEXTypes.save_basis_data(wide_data, wide_basis, nothing)
        wide = pbasex(image; basis=wide_basis, reg=3, nonnegative=:spectrum, make_images=false)
        @test vec(wide.coefficients) ≈ [-0.8, 0.25, 0., 0., 0.8] atol=1e-8
        @test wide.IE == [0., 0.]

        @test_throws ArgumentError pbasex(image; basis, nonnegative=:pixels)
        @test_throws ArgumentError pbasex_counts(abs.(image); basis, nonnegative=:spectrum)
    end
end

@testset "A bright shell does not set another bin's zero" begin
    mktempdir() do dir
        x, k, l = 0:3, collect(1.:3.), [0, 2]
        U = Matrix{Float64}(I, 16, 6)
        V = Matrix{Float64}(I, 6, 6)
        radial(r, center, _) = max(0., 1 - abs(r - center))
        frk = [radial(r, center, nothing) for center in k, r in x]
        Ginv = build_central_slice_basis(x, k, l, radial, [1.])
        basis = joinpath(dir, "shells.h5")
        data = BASISData{Float64}(; x, k, l, U, S=ones(6), V, frk, Ginv)
        @test PBASEX.PBASEXTypes.save_basis_data(data, basis, nothing)
        image(c) = unfold_quadrant(reshape(U*c, 4, 4); quadrant_count=1)

        for T in (Float32, Float64)
            # Each bin has its own coefficient. The negative value in the
            # first bin must leave the positive middle bin and its beta intact.
            weak = T === Float32 ? 1. : 1e-4
            spectrum = pbasex(T.(image([-1., weak, 1e6, 0., 0.5weak, 0.])); basis,
                              nonnegative=:spectrum, make_images=false)
            @test spectrum.IE[2] == 0
            @test spectrum.IE[3] ≈ weak
            @test spectrum.betas[3, 1] ≈ 0.5
            @test spectrum.IE[3] == spectrum.coefficients[2, 1]

            # At 90 degrees the condition is c₀ - c₂/2 ≥ 0. The orthogonal
            # projection of (1,4) on this boundary is (1.8,3.6).
            density = pbasex(T.(image([1., 1., 1e6, 4., 0., 0.])); basis, nonnegative=:density)
            @test density.coefficients[1, :] ≈ T[1.8, 3.6]
            @test density.betas[2, 1] ≈ T(2)
            @test minimum(density.inverted_image) >= -8eps(T)
        end
    end
end

@testset "Spectrum projection with a roundoff-size violation" begin
    sc = PBASEX.SpectrumConstraints
    # Duplicate binding rows exercise the QP fallback. The independent
    # positive row is seventeen orders of magnitude farther from zero.
    basis = [1. 1. 0. 0.; 0. 0. 1. 0.; 0. 0. 0. 1.]
    for fast in (true, false)
        plan = sc.spectrum_constraint(ones(3), Matrix{Float64}(I, 3, 3), basis, ones(3), 0.;
                                      use_active_set=fast)
        c = [-1e-17, 1., 1e-30]
        fitted = sc.nonnegative_coefficients(c, basis' * c, plan)
        @test abs(fitted[1]) < 1e-25
        @test fitted[2:end] == c[2:end]
    end
    mktempdir() do dir
        x = 0:15
        basis = joinpath(dir, "gaussians.h5")
        b = BASISData{Float64}(basis; x, k=Float64.(x), l=[0, 2], params=[0.6], make_images=false)
        for center in (4, 8, 12)
            c = zeros(length(x), 2)
            c[center, :] .= (1000., 400.)
            projected = b.U * (b.S .* (b.V' * vec(c)))
            image = unfold_quadrant(reshape(projected, length(x), :); quadrant_count=1)
            fit = pbasex(image; basis, nonnegative=:spectrum, make_images=false)
            @test minimum(fit.IE) >= 0
            @test fit.coefficients ≈ c rtol=1e-8
        end
    end
end

@testset "Independent bright and weak peaks retain their own binding constraints" begin
    mktempdir() do dir
        x = 0:5
        # Each two-pixel block measures (c₁ + c₂/2, c₂). With observations
        # (0, b) its constrained solution is exactly (0, 4b/5).
        forward = Matrix{Float64}(I, 36, 8)
        forward[1, 2] = forward[3, 4] = 0.5
        factors = svd(forward)
        frk = [0. 1. 1. 0. 0. 0.; 0. 0. 0. 1. 0. 0.;
               0. 0. 0. 0. 1. 0.; 0. 0. 0. 0. 0. 1.]
        basis = joinpath(dir, "independent-peaks.h5")
        data = BASISData{Float64}(; x, k=collect(1.:4.), l=[0, 2], frk,
            factors.U, factors.S, factors.V, make_images=false)
        @test PBASEX.PBASEXTypes.save_basis_data(data, basis, nothing)
        for bright in (1000., 1e6, 1e8)
            pixels = zeros(36)
            pixels[[2, 4, 7]] .= (bright, 1., 1.)
            image = unfold_quadrant(reshape(pixels, 6, 6); quadrant_count=1)
            fit = pbasex(image; basis, make_images=false, nonnegative=:spectrum)
            @test fit.IE[5] == 0
            @test isnan(fit.betas[5, 1])
            @test fit.coefficients[3:4, 1] ≈ [0., 0.8] atol=1e-10
        end
    end
end

@testset "Active constraints give the full optimum or trigger a full solve" begin
    module_api = PBASEX.SpectrumConstraints
    # Binding the first row also violates the initially feasible second row.
    normals = [1. 0.; -0.6 0.8]
    correction = module_api.active_set_adjustment([-1., 0.3], normals, normals * normals')
    @test correction ≈ [1., 0.375]

    # A separate unit violation must not hide the new violation in a
    # weak two-dimensional subspace.
    mixed = [1. 0. 0.; 0. 1. 0.; 0. -0.6 0.8]
    correction = module_api.active_set_adjustment([-1., -1e-15, 0.3e-15], mixed, mixed * mixed')
    @test correction[2:3] ≈ [1e-15, 0.375e-15]

    # The first row alone satisfies the second row, which was also violated.
    normals = [1. 0.; 0.6 0.8]
    correction = module_api.active_set_adjustment([-1., -0.2], normals, normals * normals')
    @test correction ≈ [1., 0.]

    # The binding rows can be linearly dependent. The full solver still
    # returns the minimum regularized adjustment in that case.
    normals = reshape([1., 1.], :, 1)
    @test isnothing(module_api.active_set_adjustment([-1., -1.], normals, normals * normals'))
    plan = module_api.spectrum_constraint([1.], reshape([1.], 1, 1), [1. 1.], [1.], 0.;
                                         use_active_set=true)
    @test module_api.nonnegative_coefficients([-1.], [-1., -1.], plan) ≈ [0.] atol=1e-8

    # With almost parallel normals, a slightly weaker second inequality can
    # have a positive barrier multiplier despite being inactive at the optimum.
    for angle in (0., 1e-7, 1e-4)
        normals = [1. 0.; cos(angle) sin(angle)]
        projection = module_api.projection_solver(normals)
        binding = trues(2)  # a later projection may release an earlier binding row
        correction = module_api.solve_projection!(projection.solver, projection.constraint_rows,
                                                  [-1., -1. + 1e-8]; binding)
        @test projection.factor.Q * correction ≈ [1., 0.] atol=1e-10
        @test binding == [true, false]
    end
end
