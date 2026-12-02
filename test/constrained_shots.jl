using LinearAlgebra: svd
using Random: Xoshiro
using Statistics: std, quantile
using LinearAlgebra: I, qr

@testset "Reconstruct a weak binding bin in physical units on every draw" begin
    # Equal singular values give the Euclidean projection max.(c, 0)
    # even when the right singular vectors mix the bright and weak bins.
    rng = Xoshiro(2)
    n = 8
    V = Matrix(qr(randn(rng, n, n)).Q)
    c = [-10., -1e-7, rand(rng, n-2)...]
    frk = hcat(zeros(n), Matrix{Float64}(I, n, n))
    x = 0:n
    fit = (; S=ones(n), V, nk=n, h=ones(n), frk, x, radial=frk .* (x ./ 2)',
           energy=x.^2, energy_jacobian=x ./ 2, orders=[0])
    projected = hcat(V' * c, V' * (2c))'
    draws = [2. 0.; 0. 2.]
    profiles = PBASEX.ShotUncertainties.constrained_shot_profiles(
        fit, projected, draws, [1:2], 1, 2, UInt64(1), 0., nothing)
    @test all(iszero, profiles[2:3, :])
    @test profiles ≈ (fit.radial' * max.(0., c)) * [3. 2. 4.]
end

@testset "Constrained draws preserve weak shells next to a bright peak" begin
    # Sufficient statistics for two shots in an orthonormal test basis.
    # Draws repeat each shot twice, so different inequalities can bind.
    x = 0:3
    frk = [0. 1. 0. 0.; 0. 0. 1. 0.; 0. 0. 0. 1.]
    jacobian = x ./ 2
    fit = (; S=ones(6), V=Matrix{Float64}(I, 6, 6), nk=3, h=ones(6), frk, x,
           radial=frk .* jacobian', energy=x.^2, energy_jacobian=jacobian, orders=[0,2])
    draws = [2. 0.; 0. 2.]
    for angles in (nothing, 0:5:180)
        projected = [-2. 1. 1e12 0. 0.5 0.; 1. 2. 1e12 4. 1. 0.]
        result = PBASEX.ShotUncertainties.constrained_shot_profiles(
            fit, projected, draws, [1:2], 1, 2, UInt64(1), 0., angles)
        profiles = reshape(result, length(x), 2, :)
        @test profiles[3, 1, :] ≈ [3., 2., 4.]
        @test profiles[3, 2, :] ./ profiles[3, 1, :] ≈ fill(0.5, 3)
        if isnothing(angles)
            @test profiles[2, 1, :] ≈ [0., 0., 1.]
        else
            # The second draw's weak shell has unconstrained beta₂ = 4.
            @test profiles[2, 2, 3] / profiles[2, 1, 3] ≈ 2.
        end
    end
end

function write_test_shots(checkpoint, images, ids)
    side = size(first(images), 1)
    shot_ids, xs, ys = Int[], Float64[], Float64[]
    for (shot, image) in zip(ids, images), pixel in CartesianIndices(image)
        for _ in 1:Int(image[pixel])
            push!(shot_ids, shot)
            push!(xs, pixel[2] - 0.5)
            push!(ys, pixel[1] - 0.5)
        end
    end
    h5open(checkpoint, "w") do file
        attributes(file)["schema_version"] = 1
        create_group(file, "shots")["id"] = collect(ids)
        events = create_group(file, "events")
        events["shot_id"], events["x_corrected"], events["y_corrected"] = shot_ids, xs, ys
        geometry = create_group(file, "geometry")
        geometry["x_edges"] = geometry["y_edges"] = collect(0.:side)
        metadata = attributes(geometry)
        metadata["resolution_factor"] = 1.0
        metadata["center_xy"] = [side/2, side/2]
        metadata["x_direction"] = "right"
        metadata["y_direction"] = "down"
        metadata["coordinate_units"] = "detector_pixel"
    end
end

@testset "Empty weak window in a pooled density fit and identical shots" begin
    mktempdir() do dir
        # Independent detector blocks (a + b/2, b) observe (0, B).
        # Their exact constrained fits are (0, 4B/5). The weak block
        # has B=1 per shot and a=0 at both ends of the energy window.
        forward = Matrix{Float64}(I, 49, 8)
        forward[1, 2] = forward[3, 4] = 0.5
        factors = svd(forward)
        frk = [0. 1. 1. 0. 0. 0. 0.; 0. 0. 0. 1. 0. 0. 0.;
               0. 0. 0. 0. 1. 1. 0.; 0. 0. 0. 0. 0. 0. 1.]
        basis = joinpath(dir, "blocks.h5")
        data = BASISData{Float64}(; x=0:6, k=collect(1.:4.), l=[0,2], frk,
                                  factors.U, factors.S, factors.V, make_images=false)
        @test PBASEX.PBASEXTypes.save_basis_data(data, basis, nothing)
        pixels = zeros(7,7)
        pixels[2,1], pixels[4,1] = 10_000, 1
        image = unfold_quadrant(pixels; quadrant_count=1)
        checkpoint = joinpath(dir, "shots.h5")
        write_test_shots(checkpoint, (image,image), 1:2)
        for mode in (:spectrum, :density)
            fit = pbasex(2image; basis, nonnegative=mode, make_images=false)
            @test fit.IE[5:6] == [0.,0.]
            @test all(isnan, fit.betas[5:6, 1])
            @test fit.IE[7] ≈ 4.8 atol=1e-10
            w = only(pbasex_shots(checkpoint; basis, nonnegative=mode, windows=[(16.,25.)],
                                  replicates=16, rng=Xoshiro(19), keep_replicates=true).windows)
            @test w.yield == 0 && w.yield_ci == (0.,0.)
            @test all(iszero, w.replicates.yield)
            @test all(isnan, w.betas) && all(isnan, w.replicates.betas)
        end
    end
end

@testset "Constrained shot bootstrap matches pooled and per-draw refits" begin
    mktempdir() do directory
        checkpoint = joinpath(directory, "shots.h5")
        images = [zeros(5, 5) for _ in 1:5]
        for (i, (axial_center, axial_neighbor)) in enumerate(((12, 0), (8, 2), (1, 3), (0, 1)))
            images[i][3, 3] = axial_center
            images[i][[2, 4], 3] .= axial_neighbor
            images[i][3, [2, 4]] .= i + 1
            images[i][3, [1, 5]] .= i
        end
        write_test_shots(checkpoint, images, 21:25)
        single = joinpath(directory, "single.h5")
        write_test_shots(single, images[1:1], 21:21)
        windows = [(0., 4.), (3.5, 4.), (0., 4.)]
        window_weights = ([0.5, 2., 1.5], [0., 1/24, 11/24], [0.5, 2., 1.5])
        angles = [0., 60., 90., 180.]
        for geometry in (:quadrant, :half_plane), nonnegative in (:spectrum, :density)
            sides = geometry === :quadrant ? 3 : 5
            central_row = geometry === :quadrant ? 1 : 3
            angular_order = geometry === :quadrant ? 2 : 1
            forward = zeros(3 * sides, 4)
            forward[central_row:central_row+1, 1:2] .= [3. 1.; 1. 2.]
            forward[central_row+sides, 3] = 1
            forward[central_row+2sides, 4] = 1
            factors = svd(forward)
            frk = [1. 1. 0.; 0. 0. 1.]
            basis = joinpath(directory, string(geometry, "_", nonnegative) * ".h5")
            basis_data = BASISData{Float64}(; x=0:2, k=[1., 2.], l=[0, angular_order], geometry,
                factors.U, factors.S, factors.V, frk, make_images=false)
            @test PBASEX.PBASEXTypes.save_basis_data(basis_data, basis, nothing)

            options = (; basis, geometry, reg=0.2, windows, angles, replicates=24, block_length=2,
                       keep_replicates=true, normalize_angular=true)
            if nonnegative === :spectrum
                settings = (; basis, geometry, reg=options.reg, windows)
                linear = pbasex_shot_yields(checkpoint; settings...)
                @test isequal(linear, pbasex_shot_yields(checkpoint; settings..., nonnegative=:none))
                @test minimum(linear.yields) < 0
                @test_throws ArgumentError pbasex_shot_yields(checkpoint; settings..., nonnegative=:density)
                @test_throws ArgumentError pbasex_shot_yields(checkpoint; settings..., nonnegative,
                                                            windows=[(0., 5.)])
                fitted = pbasex_shot_yields(checkpoint; settings..., nonnegative,
                                            basis_chunk_bytes=256, event_chunk=5)
                direct_spectra = [pbasex(image; basis, geometry, reg=options.reg, nonnegative,
                                         make_images=false).IE for image in images]
                expected = [sum(spectrum .* weights) for spectrum in direct_spectra, weights in window_weights]
                @test fitted.shot_ids == collect(21:25)
                @test fitted.windows == windows
                @test fitted.geometry == geometry
                @test fitted.yields ≈ expected atol=1e-10
                @test minimum(fitted.yields) >= 0
                @test all(iszero, fitted.yields[end, :])
                @test fitted.yields[:, 1] == fitted.yields[:, 3]
                @test any(fitted.yields .> max.(0., linear.yields) .+ 1e-6)

                weights = [2., 0., 0.5, 1., 1.]
                weighted = pbasex_shot_yields(checkpoint; settings..., nonnegative, shot_weights=weights,
                                              resident_u=true, project_shots=true, window_batch=1)
                @test weighted.yields ≈ weights .* expected atol=1e-10
                lone = pbasex_shot_yields(single; settings..., nonnegative, windows=windows[1:1])
                @test lone.shot_ids == [21]
                @test size(lone.yields) == (1, 1)
                @test only(lone.yields) ≈ expected[1, 1] atol=1e-10
            end
            ordinary = pbasex_shots(checkpoint; options..., rng=Xoshiro(53))
            explicit = pbasex_shots(checkpoint; options..., rng=Xoshiro(53), nonnegative=:none)
            @test isequal(ordinary, explicit)
            @test_throws ArgumentError pbasex_shots(checkpoint; options..., nonnegative=:pixels)
            result = pbasex_shots(checkpoint; options..., rng=Xoshiro(53), nonnegative,
                                  resident_u=false, reuse_shot_work=false, basis_chunk_bytes=256,
                                  event_chunk=5)
            retained = NamedTuple[]
            cached = pbasex_shots(checkpoint; options..., rng=Xoshiro(53), nonnegative,
                                  resident_u=true, reuse_shot_work=true, window_batch=3,
                                  keep_replicates=false, replicate_sink=(_, draws)->push!(retained, draws))
            @test all(w -> isnothing(w.replicates), cached.windows)

            rng = Xoshiro(rand(Xoshiro(53), UInt64))
            direct_yields = zeros(length(windows), options.replicates + 1)
            direct_betas = similar(direct_yields)
            angular_draws = zeros(length(angles), options.replicates + 1)
            pooled_image = sum(images)
            @test minimum(pbasex(pooled_image; basis, geometry, reg=options.reg, make_images=false).IE) < 0
            for trial in 0:options.replicates
                image = if iszero(trial)
                    pooled_image
                else
                    first, second, last = rand(rng, 1:4, 3)
                    images[first] + images[first+1] + images[second] + images[second+1] + images[last]
                end
                fit = pbasex(image; basis, geometry, reg=options.reg, make_images=false, nonnegative)
                if nonnegative === :density
                    radial = frk' * fit.coefficients
                    grid = [leg(l, cosd(a)) for l in [0,angular_order], a in 0:5:180]
                    @test minimum(radial[2:end,:] * grid) >= -1e-8
                    @test radial[1, 1] >= -1e-8
                end
                anisotropic = (frk' * fit.coefficients[:, 2]) .* [0., 0.5, 1.]
                for (i, weights) in enumerate(window_weights)
                    yield = sum(weights .* fit.IE)
                    moment = sum(weights .* anisotropic)
                    direct_yields[i, trial+1] = yield
                    direct_betas[i, trial+1] = yield > 0 ? moment / yield : NaN
                    if i == 1
                        angular_draws[:, trial+1] .=
                            (yield .+ moment .* leg.(angular_order, cosd.(angles))) ./ (4π)
                    end
                end
            end
            @test any(result.windows[1].replicates.yield .!= ordinary.windows[1].replicates.yield)
            for (i, window) in enumerate(result.windows)
                @test window.yield ≈ direct_yields[i, 1] atol=1e-9
                @test window.replicates.yield ≈ direct_yields[i, 2:end] atol=1e-9
                @test retained[i].yield ≈ window.replicates.yield atol=1e-9
                @test all(isapprox.(vec(window.replicates.betas), direct_betas[i, 2:end]; nans=true))
                @test window.yield_se ≈ std(direct_yields[i, 2:end]) atol=1e-9
                @test collect(window.yield_ci) ≈ quantile(direct_yields[i, 2:end], [0.025, 0.975]) atol=1e-9
                @test all(>=(0), window.replicates.yield)
            end
            @test result.windows[1].angular.dN_dΩ ≈ angular_draws[:, 1]
            @test result.windows[1].angular.se ≈ vec(std(angular_draws[:, 2:end]; dims=2))
        end
    end
end
