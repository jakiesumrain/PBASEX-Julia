using PrecompileTools: @setup_workload, @compile_workload

@setup_workload begin
    # Supply tiny synthetic factors so setup skips quadrature, SVD and progress output.
    image = zeros(15, 15)
    image[6, 10] = 1.0
    hits = [(x=10.2, y=6.1)]
    U = zeros(64, 2)
    U[19, 1] = U[20, 2] = 1.0
    basis = BASISData(; x=0:7, k=[2.5], l=[0, 2], U, S=[2.0, 1.0],
                      V=[1.0 0.0; 0.0 1.0], Ginv=copy(U))

    @compile_workload begin
        # Exercise the HDF5 reader with a private file, independent of user data.
        mktempdir() do dir
            path = joinpath(dir, "basis.h5")
            PBASEXTypes.save_basis_data(basis, path, nothing)
            BASISData(path; make_images=false)
            pbasex(image; basis=path, make_images=false)
        end
        pbasex(image; basis)
        pbasex(image; basis, projection=:sparse, spectrum_only=true)

        # Named tuples exercise the detection interface without depending on HGCM.
        fit = PrecomputedCentroidSpectrum(basis, size(image);
                                         center=(8, 8), rotation=90, alpha=1.0, reg=10.0)
        fit(hits)
        tallies = [CentroidSpectrumAccumulator(fit) for _ in 1:2]
        reset!(tallies[1])
        tallies[1](only(hits))
        spectrum(tallies[1])
        spectrum(tallies)
    end
end
