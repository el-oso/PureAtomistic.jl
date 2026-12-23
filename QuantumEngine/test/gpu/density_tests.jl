# The density and its derivatives on a device against the CPU evaluation.
@testmodule DeviceDensity begin
    using QuantumEngine: QuantumEngine, build_basis
    using QuantumEngine.Analysis: Analysis, CubeGrid, DensityFields, evaluate_density, gridpoint
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, ao_values, ao_gradient, ao_hessian, shell_extents
    using LinearAlgebra: qr
    using Random: Xoshiro

    # Density matrices without negative eigenvalues: `C n Cᵀ` with orthonormal columns.
    function matrices(::Type{T}, nao, N) where {T}
        C = Matrix(qr(2 .* rand(Xoshiro(5), nao, nao) .- 1).Q)
        return ntuple(s -> Matrix{T}(C[:, s:(s + 4)] * C[:, s:(s + 4)]'), N)
    end

    # The grid of `n³` points over the box of water widened by 2 bohr, and `n` random points of that box.
    const LOW, HIGH = [-2.0, -3.4, -2.9], [2.0, 3.4, 2.2]
    cube(::Type{T}, n) where {T} = CubeGrid{T}(T.(LOW), T.((HIGH .- LOW) ./ (n - 1)), (n, n, n))
    scattered(::Type{T}, n) where {T} = T.(LOW .+ (HIGH .- LOW) .* rand(Xoshiro(6), 3, n))
    positions(g::CubeGrid) = stack(i -> gridpoint(g, i), 1:length(g))
    positions(X::Matrix) = X

    # The tolerance of every field: `N eps(T)` times the sum of the absolute values of the terms, `Σ|P_μν ∂φ_μ ∂φ_ν|` with the factor of
    # the field. `N` is a rounding bound (b), twice the operation count of one evaluation (two nested sums over the `nφ` functions and a
    # factor, `2 nφ + 2`), plus the measured margin (c) of the orbitals on a device, 16 (`OrbitalCheck.BOUND`). The largest error over the CPU
    # backend and AMDGPU is 0.075 of the tolerance (2026-12-23).
    # The shells that the screening of the CPU leaves out add at most 0.05 of it on the grid of 20³ points (measured on the CPU, 2026-12-23).
    function tolerances(P::Matrix{T}, bs, X::Matrix{T}) where {T}
        n = size(X, 2)
        b = AOBatch{T}(bs.nao, n; derivatives = 2)
        evaluate_aos!(b, bs, X, 1:n, collect(eachindex(bs.shells)))
        Q = abs.(P[b.idx, b.idx])
        φ, g, h = abs.(ao_values(b)), [abs.(ao_gradient(b, c)) for c in 1:3], [abs.(ao_hessian(b, k)) for k in 1:6]
        form(u, v) = vec(sum(u .* (Q * v); dims = 1))
        u = (2 * (2 * bs.nao + 2) + 16) * eps(T)
        pairs = ((1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3))
        return (;
            rho = u .* form(φ, φ), grad = u .* 2 .* stack(c -> form(g[c], φ), 1:3; dims = 1),
            hess = u .* 2 .* stack(k -> form(h[k], φ) .+ form(g[pairs[k][2]], g[pairs[k][1]]), 1:6; dims = 1),
            tau = u ./ 2 .* sum(c -> form(g[c], g[c]), 1:3),
        )
    end

    # The largest error of each field in units of its tolerance, over the densities; a field that was not asked for must be empty.
    function worst(f::DensityFields, r::DensityFields, tols)
        ratio(a, b, t) = size(a) != size(b) ? Inf : isempty(a) ? 0.0 : Float64(maximum(abs.(a .- b) ./ t))
        field(name) = maximum(s -> ratio(getfield(f, name)[s], getfield(r, name)[s], getfield(tols[s], name)), eachindex(tols))
        return (rho = field(:rho), grad = field(:grad), hess = field(:hess), tau = field(:tau))
    end

    # The evaluation of `evaluate_density` as a job, whose device method tells how many blocks the CPU evaluated again.
    function job(Ps::NTuple{N, Matrix{T}}, bs, source, derivatives, tau) where {N, T}
        npts = Analysis._npoints(source)
        workers = [Analysis._DensityWorker{T}(bs, max(derivatives, Int(tau)))]
        return Analysis._DensityJob{T, N, typeof(source)}(bs, shell_extents(bs), Ps, source, tau, Analysis._density_fields(T, Val(N), npts, derivatives, tau), workers)
    end

    # The errors of one request on the device. No block may come from the CPU: its values would hide those of the device.
    function errors(Ps::NTuple{N, Matrix{T}}, bs, source, backend, derivatives, tau) where {N, T}
        tols = map(P -> tolerances(P, bs, positions(source)), Ps)
        j = job(Ps, bs, source, derivatives, tau)
        replaced = Analysis.density_on_device(backend, j, 2^31)
        iszero(replaced) || error("the CPU evaluated $replaced blocks again")
        r = evaluate_density(Ps, bs, source; derivatives, tau)
        return map(max, worst(j.fields, r, tols), worst(evaluate_density(Ps, bs, source; derivatives, tau, backend), r, tols))
    end
end

@testitem "gpu: density fields" tags = [:gpu] setup = [GPUBackend, DeviceDensity, Fixtures] begin
    using QuantumEngine: build_basis
    for T in precisions
        bs = build_basis(Fixtures.water(), "6-31g", T)
        e = DeviceDensity.errors(DeviceDensity.matrices(T, bs.nao, 1), bs, DeviceDensity.cube(T, 10), backend, 2, true)
        println("density errors in units of the tolerance, ", T, ": ", e)
        @test all(<=(1), e)
    end
end

@testitem "gpu: density fields, every request" tags = [:gpu] setup = [GPUBackend, DeviceDensity, Fixtures] begin
    using QuantumEngine: build_basis
    for T in precisions
        bs = build_basis(Fixtures.water(), "6-31g", T)
        for (name, source) in (("20³ points", DeviceDensity.cube(T, 20)), ("300 points", DeviceDensity.scattered(T, 300)))
            es = [
                DeviceDensity.errors(DeviceDensity.matrices(T, bs.nao, N), bs, source, backend, derivatives, tau)
                    for derivatives in 0:2, tau in (false, true), N in 1:2
            ]
            println("density errors in units of the tolerance, ", name, ", ", T, ": ", map(k -> maximum(e -> e[k], es), keys(first(es))))
            @test all(e -> all(<=(1), e), es)
        end
    end
end

@testitem "gpu: density laplacian" tags = [:gpu] setup = [GPUBackend, DeviceDensity, Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: Analysis, evaluate_density
    if Float64 in precisions
        mol = Fixtures.water()
        bs, scf = AnalysisRuns.rhf(:water, mol, "6-31g*")
        X = AnalysisRuns.points(mol, 20, 21)
        @test iszero(Analysis.density_on_device(backend, DeviceDensity.job(scf.density, bs, X, 2, false), 2^31))
        H = evaluate_density(scf, bs, X; derivatives = 2, backend).hess[1]
        laplacian = H[1, :] .+ H[4, :] .+ H[6, :]
        # Fourth-order central differences of the gradient of the device, with the step and the tolerance of "density: hessian fd".
        h = 1.0e-3
        gradient(c, s) = (Y = copy(X); Y[c, :] .+= s * h; evaluate_density(scf, bs, Y; derivatives = 1, backend).grad[1][c, :])
        fd = sum(c -> (8 .* (gradient(c, 1) .- gradient(c, -1)) .- (gradient(c, 2) .- gradient(c, -2))) ./ 12h, 1:3)
        worst = maximum(abs.(fd .- laplacian) ./ max.(abs.(laplacian), 1))
        println("laplacian against differences of the gradient: ", worst)
        @test worst <= 1.0e-8
    else
        @test_skip "the backend has no Float64"
    end
end

@testitem "gpu: density blocks and errors" tags = [:gpu] setup = [GPUBackend, DeviceDensity, Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Analysis: Analysis, DensityFields, evaluate_density
    using QuantumEngine.Errors: NumericalError
    ext = Base.get_extension(QuantumEngine, :QuantumEngineGPUExt)
    for T in precisions
        bs = build_basis(Fixtures.water(), "6-31g", T)
        # 1300 points, the blocks 3 and 4 of the CPU evaluation out of the reach of every shell.
        X = DeviceDensity.scattered(T, 1300)
        X[1, 513:1024] .+= 100
        Ps = DeviceDensity.matrices(T, bs.nao, 2)
        r = evaluate_density(Ps, bs, X; derivatives = 2, tau = true)
        tols = map(P -> DeviceDensity.tolerances(P, bs, X), Ps)
        near = [1:512; 1025:1300]
        part(f) = DensityFields(map(v -> v[near], f.rho), map(v -> v[:, near], f.grad), map(v -> v[:, near], f.hess), map(v -> v[near], f.tau))
        neartols = map(t -> (rho = t.rho[near], grad = t.grad[:, near], hess = t.hess[:, near], tau = t.tau[near]), tols)
        # Device blocks of one and of two blocks of the CPU, in one pass and in passes of two and of three blocks.
        for (max_points, pass_blocks) in ((256, 1024), (512, 2), (512, 3))
            j = DeviceDensity.job(Ps, bs, X, 2, true)
            @test iszero(Analysis.density_on_device(backend, j, 2^31; max_points, pass_blocks))
            @test all(<=(1), DeviceDensity.worst(part(j.fields), part(r), neartols))
            @test all(f -> all(iszero, f.rho[1][513:1024]) && all(iszero, f.hess[2][:, 513:1024]), (j.fields, r))
        end
        @test isempty(evaluate_density(Ps, bs, zeros(T, 3, 0); backend).rho[1])
        # The figure of the check is that of the arrays: one byte less is refused.
        h = ext._host_basis(bs)
        bytes = ext._density_bytes(h, DeviceDensity.job(Ps, bs, X, 2, true), 1300, 4096)
        arrays = ext.Launch.density_arrays(backend, h, DeviceDensity.job(Ps, bs, X, 2, true), 1300, 4096)
        size_of(A) = A isa AbstractArray ? sizeof(eltype(A)) * length(A) : A isa Tuple ? sum(size_of, A) : sum(k -> size_of(getfield(A, k)), fieldnames(typeof(A)))
        @test bytes == sum(size_of, values(arrays))
        @test_throws "gpu: the density needs $bytes bytes of device memory, above device_memory_limit_bytes = $(bytes - 1)" evaluate_density(Ps, bs, X; derivatives = 2, tau = true, backend, device_memory_limit_bytes = bytes - 1)
        # The errors of the CPU, with the number of the point.
        Y = copy(X)
        Y[2, 300] = NaN
        @test_throws ArgumentError("analysis: point 300 is not finite") evaluate_density(Ps, bs, Y; backend)
        negative = DeviceDensity.scattered(T, 300) .+ T[50, 0, 0]
        negative[:, 290] .= (0, 0, T(0.7))
        @test_throws NumericalError evaluate_density((-Ps[1],), bs, negative; backend)
        @test_throws "at grid point 290 is negative" evaluate_density((-Ps[1],), bs, negative; backend)
        # Halfway between the two atoms of H2 this matrix gives -8 eps φ², which is rounding: the CPU evaluates the block again and sets it to 0.
        h2 = build_basis(Fixtures.h2(), "sto-3g", T)
        middle = T.(sum(a -> a.position, Fixtures.h2().atoms) ./ 2)
        q = -(1 + 4 * eps(T))
        rounding = DeviceDensity.job((T[1 q; q 1],), h2, repeat(middle, 1, 3), 2, true)
        @test isone(Analysis.density_on_device(backend, rounding, 2^31))
        @test iszero(rounding.fields.rho[1])
    end
    @test_throws "gpu: Single has no Float64; build the basis set in Float32" evaluate_density((ones(2, 2),), build_basis(Fixtures.h2(), "sto-3g"), zeros(3, 1); backend = SingleBackend())
end

@testitem "gpu: analysis from an input" tags = [:gpu] setup = [GPUBackend, AnalysisInputs] begin
    using QuantumEngine.Analysis: analysis_from_input, read_cube
    if Float64 in precisions
        mktempdir() do dir
            path = AnalysisInputs.input(dir, "bader_method grid\nexport_cube true\n")
            run(name; kw...) = analysis_from_input(path; output = joinpath(dir, name * ".log"), resolution = 0.4, what = (:sum,), kw...)
            cpu, dev = run("cpu"), run("dev"; backend)
            # Two sums over the grid, each with a rounding error of at most one eps per term, of terms that are not negative.
            grid = only(cpu.analysis).partition.grid
            @test only(cpu.analysis).total ≈ only(dev.analysis).total rtol = 2 * eps() * length(grid)
            a, b = (read_cube(joinpath(dir, name * ".cube")).data for name in ("cpu", "dev"))
            # Six digits are printed, so rounding of the last one moves a value by at most 1e-5 of it.
            @test all(isapprox.(a, b; rtol = 1.0e-5))
            # Both places hand the backend on: a value that is none reaches the error of the density.
            for (what, line) in (((:sum,), ""), ((), "export_cube true\n"))
                file = AnalysisInputs.input(dir, "bader_method grid\n" * line; name = "wrong.inp")
                @test_throws "analysis: a device needs a KernelAbstractions backend" analysis_from_input(file; resolution = 0.4, what, backend = "x")
            end
        end
    else
        @test_skip "the backend has no Float64"
    end
end
