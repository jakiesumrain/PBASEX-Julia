@testset "Sampled density nonnegativity" begin
    mktempdir() do directory
        for (geometry, order, expected) in ((:quadrant, 2, [1.4, 2.8]), (:half_plane, 1, [2., 2.]))
            x, k, l = 0:1, [1.], [0, order]
            rows = geometry === :quadrant ? 2 : 3
            U = zeros(2rows, 2)
            U[1:2, :] .= [1. 0.; 0. 1.]
            V = [1. 0.; 0. 1.]
            frk = [1. 1.]
            Ginv = build_central_slice_basis(x, k, l, (r,k,params)->1., [1.]; geometry)
            data = BASISData{Float64}(; x, k, l, geometry, U, S=[1., 1.], V, frk, Ginv)
            basis = joinpath(directory, string(geometry) * ".h5")
            @test PBASEX.PBASEXTypes.save_basis_data(data, basis, nothing)
            folded = reshape(U * [1., 3.], rows, 2)
            unfold = geometry === :quadrant ? PBASEX.Inversion.mirror_quadrant :
                PBASEX.ImageProcessing.unfold_half_plane
            image = unfold(folded)
            original = pbasex(image; basis, geometry, make_images=false)
            spectrum = pbasex(image; basis, geometry, make_images=false, nonnegative=:spectrum)
            @test spectrum.coefficients == original.coefficients == [1. 3.]
            density = pbasex(image; basis, geometry, nonnegative=:density)
            @test vec(density.coefficients) ≈ expected atol=1e-8
            @test density.IE ≈ [0., expected[1] / 2]
            @test density.betas[2, 1] ≈ expected[2] / expected[1]
            @test minimum(density.inverted_image) >= -1e-9
            @test density.reconstructed_image ≈ unfold(reshape(U * expected, rows, 2))

            # The custom grid controls which directions enter the optimization.
            axial_only = pbasex(image; basis, geometry, make_images=false, nonnegative=:density,
                                constraint_angles=[0.])
            @test axial_only.coefficients == original.coefficients
            origin_image = unfold(reshape(U * [-1., 3.], rows, 2))
            origin = pbasex(origin_image; basis, geometry, make_images=false, nonnegative=:density,
                            constraint_angles=[0.])
            @test vec(origin.coefficients) ≈ [0., 3.] atol=1e-8
            @test_throws ArgumentError pbasex(image; basis, geometry, nonnegative=:density, constraint_angles=[NaN])
            @test_throws ArgumentError pbasex(image; basis, geometry, nonnegative=:density, constraint_angles=[])
            @test_throws ArgumentError pbasex(image; basis, geometry, constraint_angles=[90.])
            @test_throws ArgumentError pbasex_counts(image; basis, geometry, nonnegative=:density)
        end
    end
end

@testset "Dense projection with dependent density constraints" begin
    project = PBASEX.DensityConstraints.dense_projection_adjustment
    normals = [1. 0.; -0.6 0.8; -0.6 0.8]
    baseline = [-1., 0.3, 0.3]
    correction = project(baseline, normals, normals * normals')
    @test correction ≈ [1., 0.375] atol=1e-8
    @test minimum(baseline + normals * correction) >= -1e-10

    # A stricter constraint in the same direction can bind alone.
    normals = reshape([1., 1.], :, 1)
    correction = project([-1., -0.75], normals, normals * normals')
    @test correction ≈ [1.] atol=1e-8
end
