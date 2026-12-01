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

@testset "Active constraints give the full optimum or trigger a full solve" begin
    module_api = PBASEX.SpectrumConstraints
    # Binding the first row also violates the initially feasible second row.
    normals = [1. 0.; -0.6 0.8]
    correction = module_api.active_set_adjustment([-1., 0.3], normals, normals * normals')
    @test correction ≈ [1., 0.375]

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
end
