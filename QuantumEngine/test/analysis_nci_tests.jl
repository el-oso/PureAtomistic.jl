# The index of non-covalent interactions: closed forms, the hydrogen bond of the water dimer, the promolecular density, files.

@testmodule NCIModels begin
    using QuantumEngine.Analysis: CubeGrid, DensityFields, gridpoint
    using LinearAlgebra: norm

    # s = CS |∇ρ| / ρ^(4/3), with the constant of the paper.
    const CS = 1 / (2 * (3 * pi^2)^(1 / 3))

    # Fields from ρ, ∇ρ and the second derivatives (xx, xy, xz, yy, yz, zz) of every point, as `nspin` equal densities.
    function fields(T, ρ, ∇, H, nspin)
        part(x) = ntuple(_ -> T.(x ./ nspin), nspin)
        return DensityFields{T, nspin}(part(ρ), part(stack(∇)), part(stack(H)), ntuple(_ -> T[], nspin))
    end

    # Nine points on a line along z, one for each case, with ρ, s and λ₂. The eigenvalues of the second derivatives are -1, λ₂, 1.
    const GRID = CubeGrid([-1.0, 0.0, 0.5], [0.5, 0.4, 2.0], (1, 1, 9))
    const RHO = [1.0e-7, 0.02, 0.008, 0.008, 0.04, 0.04, 0.06, 0.01, 1.0e-4]
    const S = [0.1, 0.5, 0.25, 0.75, 0.125, 2.0, 0.5, 0.0, 0.5]
    const LAMBDA = [-0.5, -0.5, -0.5, 0.5, 0.5, 0.5, 0.5, 0.0, -0.5]
    line(T = Float64, nspin = 1) = fields(
        T, RHO, [s * r^(4 / 3) / CS .* [2, -1, 2] ./ 3 for (s, r) in zip(S, RHO)], [[0, 1, 0, 0, 0, λ] for λ in LAMBDA], nspin,
    )
end

@testitem "nci: exponential" setup = [NCIModels] begin
    using QuantumEngine.Analysis: CubeGrid, gridpoint, nci
    using LinearAlgebra: norm
    M = NCIModels
    ζ = 0.6
    g = CubeGrid([-3.03, -2.9, 0.4], [0.61, 0.57, 0.63], (11, 11, 9))
    R = [Float64.(gridpoint(g, i)) for i in 1:length(g)]
    r = norm.(R)
    ρ = 0.01 .* exp.(-2ζ .* r)
    H(x, r, ρ) = (A = 4ζ^2 + 2ζ / r; [A * x[a] * x[b] / r^2 - (a == b) * 2ζ / r for (a, b) in ((1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3))] .* ρ)
    s = 2ζ * M.CS ./ cbrt.(ρ)
    @test all(ρ .> 1.0e-6)
    limit = 2.5
    for T in (Float64, Float32), nspin in (1, 2)
        f = M.fields(T, ρ, -2ζ .* ρ .* R ./ r, H.(R, r, ρ), nspin)
        q = nci(f, g; s_max = limit)
        println("nci: exponential: ", T, " ", nspin, " s ", maximum(abs, q.s ./ s .- 1) / eps(T), " ρ ", maximum(abs, q.sign_rho ./ -ρ .- 1) / eps(T), " eps")
        @test maximum(abs, q.s ./ s .- 1) <= 8 * eps(T)
        # λ₂ = -2ζρ/r.
        @test maximum(abs, q.sign_rho ./ -ρ .- 1) <= 4 * eps(T)
        @test eltype(q.s) == eltype(q.sign_rho) == T
        @test q.selected == findall((s .<= limit) .& (ρ .>= 5.0e-4))
        @test 0 < length(q.selected) < length(g)
        c = only(q.classes)
        @test c.kind === :weak && c.points == q.selected
        @test c.population ≈ sum(ρ[q.selected]) * prod(g.step) rtol = 8 * eps(T)
    end
end

@testitem "nci: files" setup = [Fixtures, NCIModels] begin
    using QuantumEngine.Analysis: nci, read_cube, write_nci_files, write_cube
    M = NCIModels
    q = nci(M.line(), M.GRID)
    @test q.s ≈ [100; M.S[2:end]] rtol = 1.0e-14
    @test q.sign_rho == [0, -0.02, -0.008, 0.008, 0.04, 0.04, 0.06, 0.01, -1.0e-4]
    @test q.selected == [2, 3, 4, 5, 8]
    @test [c.kind for c in q.classes] == [:attractive, :weak, :repulsive]
    @test [c.points for c in q.classes] == [[2], [3, 4, 8], [5]]
    # The volume of a cell is 0.4.
    @test [c.volume for c in q.classes] ≈ [0.4, 1.2, 0.4]
    @test [c.population for c in q.classes] ≈ [0.008, 0.0104, 0.016]
    @test [c.mean for c in q.classes] ≈ [-0.02, 0.01 / 3, 0.04]
    @test [(c.minimum, c.maximum) for c in q.classes] == [(-0.02, -0.02), (-0.008, 0.01), (0.04, 0.04)]
    # The z of points 3, 4 and 8 are 4.5, 6.5 and 14.5.
    @test [c.center for c in q.classes] ≈ [[-1, 0, 2.5], [-1, 0, (8 * 4.5 + 8 * 6.5 + 10 * 14.5) / 26], [-1, 0, 8.5]]
    # Every limit belongs to the inside: ρ = 0.008 and 0.02, s of point 4, and -0.008 and 0.008 to the weak class.
    limits = nci(M.line(), M.GRID; rho_range = (0.008, 0.02), s_max = q.s[4], classes = 0.008)
    @test limits.selected == [2, 3, 4, 8]
    @test [c.points for c in limits.classes] == [[2], [3, 4], [8]]
    mol = Fixtures.h2()
    mktempdir() do dir
        write_nci_files(dir, q, mol)
        @test sort(readdir(dir)) == ["nci_rdg.cube", "nci_scatter.dat", "nci_sign_rho.cube"]
        # The oracle's format strings (nci.rs:144-153): `{:14.6e}` three times, then `{:10.4}` three times.
        @test split(read(joinpath(dir, "nci_scatter.dat"), String), '\n') == [
            "# NCIPLOT 2D Scatter Data",
            "# Columns: [1] sign(lambda2)*rho (a.u.)  [2] RDG s(r)  [3] rho(r)  [4] X (Ang)  [5] Y (Ang)  [6] Z (Ang)",
            "  -2.000000e-2    5.000000e-1    2.000000e-2    -0.5292     0.0000     1.3229",
            "  -8.000000e-3    2.500000e-1    8.000000e-3    -0.5292     0.0000     2.3813",
            "   8.000000e-3    7.500000e-1    8.000000e-3    -0.5292     0.0000     3.4397",
            "   4.000000e-2    1.250000e-1    4.000000e-2    -0.5292     0.0000     4.4980",
            "   1.000000e-2     0.000000e0    1.000000e-2    -0.5292     0.0000     7.6731",
            "",
        ]
        titles = (
            ("NCIPLOT: Reduced Density Gradient s(r)", "Values represent RDG = 1/(2*(3pi^2)^1/3) * |grad rho| / rho^(4/3)"),
            ("NCIPLOT: Signed Density sign(lambda2)*rho(r)", "Blue: sign(lambda2)*rho < -0.01 | Green: -0.01..0.01 | Red: > 0.01"),
        )
        for (name, data, (title, subtitle)) in zip(("nci_rdg.cube", "nci_sign_rho.cube"), (q.s, q.sign_rho), titles)
            @test read(joinpath(dir, name), String) == sprint(io -> write_cube(io, mol, q.grid, data; title, subtitle))
        end
    end
end

@testitem "nci: promolecular" setup = [Fixtures, DensityCheck] begin
    using QuantumEngine.Analysis: evaluate_density, promolecular_density
    using QuantumEngine.Integrals: overlap
    using QuantumEngine.SCF: atomic_densities
    using LinearAlgebra: tr
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    P = promolecular_density(mol, bs)
    @test tr(P[1] * overlap(bs)) ≈ 10 rtol = 1.0e-10
    # The bound of the item "density: electron count" at this level. Measured: 7.2e-7.
    err = DensityCheck.integrate(mol, bs, 1, P[1]) - 10
    println("nci: promolecular: level 1 ", err, ", trace ", tr(P[1] * overlap(bs)) - 10)
    @test abs(err) <= 1.0e-6
    # Neutral atoms, also in an ion; a ghost with basis functions adds nothing.
    @test promolecular_density(Molecule(mol.atoms; charge = 1, multiplicity = 2), bs) == P
    ghosted = Molecule([mol.atoms[1], Atom("H@", mol.atoms[2].position), mol.atoms[3]]; multiplicity = 2)
    b = build_basis(ghosted, "6-31g")
    G = promolecular_density(ghosted, b)[1]
    O, H1, H2 = 1:9, 10:11, 12:13
    @test b.nao == bs.nao == 13
    @test iszero(G[H1, :]) && iszero(G[:, H1])
    @test G[O, O] == P[1][O, O] == atomic_densities(mol, bs)[1]
    @test G[H2, H2] == P[1][H2, H2] && iszero(P[1][O, H2])
end

# The error on a molecular grid is that of its 302-point angular rule, 7.2e-7 at level 1 and also at level 3, where the
# converged density of water has 3.7e-7. With 770 points it is 4.6e-9.
@testitem "nci: promolecular on a fine grid" tags = [:checks] setup = [Fixtures, DensityCheck] begin
    using QuantumEngine.Analysis: promolecular_density
    using QuantumEngine.DFT: AtomicGridSpec
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    P = promolecular_density(mol, bs)[1]
    err = DensityCheck.integrate(mol, bs, 3, P) - 10
    println("nci: promolecular on a fine grid: level 3 ", err)
    @test abs(err) <= 1.0e-6
    @test abs(DensityCheck.integrate(mol, bs, AtomicGridSpec(150, 770), P) - 10) <= 1.0e-8
end

@testitem "nci: bcp" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: CubeGrid, critical_points, evaluate_density, nci
    mol = Fixtures.h2()
    bs, scf = AnalysisRuns.rhf(:h2, mol, "sto-3g")
    p = only(filter(p -> p.kind === :bcp, critical_points(scf, bs, mol; resolution = 0.3).points))
    g = CubeGrid(p.position, [0.1, 0.1, 0.1], (1, 1, 1))
    q = nci(evaluate_density(scf, bs, g; derivatives = 2), g)
    println("nci: bcp: s ", q.s[1], " sign(λ₂)ρ ", q.sign_rho[1])
    @test q.s[1] < 1.0e-6
    @test q.sign_rho[1] < 0
    @test q.sign_rho[1] ≈ -p.rho
end

@testitem "nci: dimer" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: cube_grid, critical_points, evaluate_density, gridpoint, nci, promolecular_density
    using LinearAlgebra: norm
    mol = Fixtures.water_dimer()
    bs, scf = AnalysisRuns.rhf(:water_dimer, mol, "sto-3g")
    h = argmin(p -> p.rho, filter(p -> p.kind === :bcp, critical_points(scf, bs, mol; resolution = 0.3).points))
    for resolution in (0.3, 0.2)
        g = cube_grid(mol; resolution, margin = 4.0)
        near = argmin(i -> norm(gridpoint(g, i) - h.position), 1:length(g))
        for P in (scf.density, promolecular_density(mol, bs))
            q = nci(evaluate_density(P, bs, g; derivatives = 2), g)
            println("nci: dimer: ", resolution, " ", [(c.kind, length(c.points), c.volume, c.population, c.mean, c.center) for c in q.classes])
            a = only(filter(c -> c.kind === :attractive, q.classes))
            @test near in a.points
            @test a.minimum <= a.mean <= a.maximum < -0.01
        end
    end
end

# `eigvals` of a static BigFloat matrix keeps at least half of its 512 bits.
@testitem "nci: middle eigenvalue" tags = [:checks] begin
    using QuantumEngine.Analysis: _middle_eigenvalue
    using LinearAlgebra: Symmetric, diagm, eigvals, norm, qr
    using Random: Xoshiro
    using StaticArrays: SMatrix, SVector
    elements(A) = (A[1, 1], A[1, 2], A[1, 3], A[2, 2], A[2, 3], A[3, 3])
    full(h) = SMatrix{3, 3}(h[1], h[2], h[3], h[2], h[4], h[5], h[3], h[5], h[6])
    function run(T, f)
        rng = Xoshiro(5)
        worst = Dict{String, Float64}()
        spectra = [
            "random" => () -> randn(rng, 3),
            "two equal" => () -> (a = randn(rng, 2); [a[1], a[1], a[2]]),
            "three equal" => () -> fill(randn(rng), 3),
            "nearly equal" => () -> (a = randn(rng, 2); [a[1], a[1] * (1 + 10.0^(-16 * rand(rng))), a[2]]),
            "all nearly equal" => () -> randn(rng) .* (1 .+ 10.0^(-16 * rand(rng)) .* randn(rng, 3)),
            "middle near 0" => () -> [-rand(rng), 10.0^(-16 * rand(rng)) * randn(rng), rand(rng)],
            "scales" => () -> 10.0 .^ (-8 .* rand(rng, 3)) .* randn(rng, 3),
        ]
        for (name, spectrum) in spectra, k in 1:2000
            Q = Matrix(qr(randn(rng, 3, 3)).Q)
            # Every fourth matrix is diagonal, in the order of the spectrum.
            A = iszero(k % 4) ? diagm(spectrum()) : Q * diagm(spectrum()) * Q'
            h = SVector{6, T}(elements(A))
            iszero(norm(h)) && continue
            exact = eigvals(Symmetric(big.(full(h))))[2]
            worst[name] = max(get(worst, name, 0.0), Float64(abs(f(h) - exact) / (eps(T) * norm(full(h)))))
        end
        return worst
    end
    setprecision(BigFloat, 512) do
        for T in (Float64, Float32)
            worst = run(T, _middle_eigenvalue)
            println("nci: middle eigenvalue: ", T, " ", worst)
            println("nci: middle eigenvalue: eigvals ", T, " ", run(T, h -> eigvals(Symmetric(full(h)))[2]))
            # Measured: 2.9 in Float64 and 2.1 in Float32.
            @test maximum(values(worst)) <= 4
            @test _middle_eigenvalue(zero(SVector{6, T})) == 0
            @test _middle_eigenvalue(SVector{6, T}(3, 0, 0, -1, 0, 2)) == 2
            @test _middle_eigenvalue(SVector{6, T}(2, 0, 0, 2, 0, 2)) == 2
        end
    end
end

@testitem "nci: errors" tags = [:checks] setup = [Fixtures, AnalysisRuns, NCIModels] begin
    using QuantumEngine: NumericalError
    using QuantumEngine.Analysis: CubeGrid, evaluate_density, nci
    M = NCIModels
    f, g = M.line(), M.GRID
    bs, scf = AnalysisRuns.rhf(:h2, Fixtures.h2(), "sto-3g")
    @test_throws "analysis: the NCI index needs the gradient and the second derivatives of the density (derivatives = 2)" nci(evaluate_density(scf, bs, g; derivatives = 1), g)
    @test_throws "analysis: the grid has 1 points but the density 9 values" nci(f, CubeGrid(zeros(3), ones(3), (1, 1, 1)))
    for range in ((0.05, 5.0e-4), (-0.1, 0.05), (0.0, Inf), (NaN, 0.05))
        @test_throws "analysis: the density range of the NCI index must be finite, ascending and not negative" nci(f, g; rho_range = range)
    end
    @test_throws "analysis: s_max must be finite and not negative, got -1.0" nci(f, g; s_max = -1)
    @test_throws "analysis: the class limit must be finite and not negative, got NaN" nci(f, g; classes = NaN)
    for part in (:rho, :grad, :hess)
        bad = M.line()
        getfield(bad, part)[1][end] = NaN
        @test_throws NumericalError nci(bad, g)
        @test_throws "analysis: the density or its derivatives at grid point 9 are not finite" nci(bad, g)
    end
    # Below the floor of the reduced gradient no point is selected, whatever the limits.
    q = nci(f, g; rho_range = (0, 1), s_max = 1000)
    @test q.selected == 2:9
    @test isempty(nci(f, g; s_max = 0, rho_range = (0.02, 0.05)).classes)
end

# The values stored are the two fields and the indices, and the writer allocates nothing per point.
@testitem "nci: memory" tags = [:checks] setup = [NCIModels] begin
    using QuantumEngine.Analysis: CubeGrid, _write_scatter, nci
    M = NCIModels
    function result(n)
        f = M.fields(Float64, fill(0.02, n), fill([1.0e-4, 0, 0], n), fill([0, 1, 0, 0, 0, -0.5], n), 1)
        return f, CubeGrid(zeros(3), ones(3), (1, 1, n))
    end
    analysis_bytes(f, g) = @allocated nci(f, g)
    writer_bytes(q) = @allocated _write_scatter(devnull, q)
    small, large = result(1000), result(200_000)
    a, b = nci(small...), nci(large...)
    @test length(b.selected) == 200_000
    analysis_bytes(small...); writer_bytes(a)
    @test writer_bytes(b) == writer_bytes(a)
    # Both vectors of indices of a point that is selected grow by doubling.
    println("nci: memory: ", analysis_bytes(large...) / 200_000, " bytes per point, all selected; result ", Base.summarysize(b) / 200_000)
    none = nci(large...; s_max = 0)
    println("nci: memory: none selected ", (@allocated nci(large...; s_max = 0)) / 200_000, ", result ", Base.summarysize(none) / 200_000)
    @test Base.summarysize(none) <= 16 * 200_000 + 1000
end
