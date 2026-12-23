# The independent gradient model based on the Hirshfeld partition: the definition of the erratum with its minus sign, the properties
# the authors state, the fragments, files.

@testmodule IGMHModel begin
    using QuantumEngine.Analysis: FreeAtoms, evaluate_density, gridpoint, hirshfeld_weights!
    using LinearAlgebra: norm

    # The two terms w ∇ρ and ρ ∇w of every atom at the grid point `r`, as columns.
    function terms(P, bs, mol, r)
        X = reshape(collect(r), 3, 1)
        f = evaluate_density(P, bs, X; derivatives = 1)
        ρ, ∇ρ = sum(only, f.rho), sum(vec, f.grad)
        n = length(mol.atoms)
        w, ∇w = zeros(n, 1), zeros(3, n, 1)
        hirshfeld_weights!(w, ∇w, FreeAtoms(mol, bs), X)
        return ∇ρ * w[:, 1]', ρ .* ∇w[:, :, 1]
    end
    # δg of the columns of `s`, grouped into `sets`.
    spread(s, sets) = sum(set -> norm(sum(a -> s[:, a], set)), sets) - norm(sum(a -> s[:, a], reduce(vcat, sets)))
end

# On the axis of a diatomic molecule (erratum, eqs. (5) and (6)): a = w ∂ρ and b = ρ ∂w of each atom. Where a₁ - b₁ and a₂ - b₂ have
# one sign (cases 1 and 2) δg is 0, elsewhere |a₁ - b₁| + |a₂ - b₂| - |∂ρ|. With a plus δg would not be 0 near the nuclei.
@testitem "igmh: diatomic" tags = [:checks] setup = [Fixtures, AnalysisRuns, IGMHModel] begin
    using QuantumEngine.Analysis: CubeGrid, gridpoint, igmh, write_igmh_files
    M = IGMHModel
    mol = Molecule([Atom("C", [0.0, 0, -1.2]), Atom("O", [0.0, 0, 0.9])])
    bs, scf = AnalysisRuns.rhf(:co, mol, "sto-3g")
    g = CubeGrid([0.0, 0, -3.45], [1.0, 1.0, 0.1], (1, 1, 70))
    r = igmh(scf, bs, mol, g, [[1], [2]])
    z = [gridpoint(g, i)[3] for i in 1:length(g)]
    zero_there, plus = Bool[], Float64[]
    for i in 1:length(g)
        A, B = M.terms(scf.density, bs, mol, gridpoint(g, i))
        a, b = A[3, :], B[3, :]
        slope = a - b
        eps_g = 64 * eps() * (sum(abs, a) + sum(abs, b))
        push!(zero_there, slope[1] * slope[2] >= 0)
        push!(plus, sum(abs, a + b) - abs(sum(a)))
        @test r.delta_g[i] ≈ (last(zero_there) ? 0 : sum(abs, slope) - abs(sum(a))) atol = eps_g
    end
    # No point is a nucleus, where ∇ρ jumps. Above 0.01 it is one stretch between the nuclei. The rest is weak: behind the carbon atom the slopes oppose each other too.
    window = z[r.delta_g .> 0.01]
    println("igmh: diatomic: δg > 0.01 from ", extrema(window), ", largest ", maximum(r.delta_g), " at ", z[argmax(r.delta_g)], "; with a plus at 0.2 bohr from C ", plus[argmin(abs.(z .+ 1))])
    @test count(zero_there) > length(g) ÷ 3
    @test length(window) == round(Int, (window[end] - window[1]) / 0.1) + 1
    @test -1.2 + 0.2 < window[1] < window[end] < 0.9 - 0.2
    # The other sign is above 0.01 at points where δg is 0 near each nucleus.
    @test all(((i = argmin(abs.(z .- x)); zero_there[i] && plus[i] > 0.01) for x in (-1.0, 0.7)))
    # The two atoms are the two fragments, and their pair index is the sum of δg.
    @test r.delta_g == r.delta_g_inter && all(iszero, r.delta_g_intra)
    @test r.atom_pairs ≈ [0 1; 1 0] .* sum(r.delta_g) .* 0.1 rtol = 1.0e-12
    @test mktempdir(dir -> (write_igmh_files(dir, r, mol); length(readdir(dir)))) == 4
    # The two atoms are bonded: by default they are one fragment.
    @test igmh(scf, bs, mol, g).fragments == [[1, 2]]
end

# Figs. 2(a) and 3 of the erratum for CO in B3LYP/cc-pVDZ, with C at -1.23 and O at 0.92 bohr: between the nuclei δg is positive from -0.59 to
# -0.05 bohr and has its largest value, 0.87, at the bond critical point at -0.52. These numbers are read off the figures, to about 0.01.
@testitem "igmh: CO of the erratum" tags = [:checks] setup = [AnalysisRuns] begin
    using QuantumEngine.Analysis: CubeGrid, gridpoint, igmh
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.SCF: run_scf, RestrictedReference, KohnSham, PackedJK, SCFOptions
    mol = Molecule([Atom("C", [0.0, 0, -1.23]), Atom("O", [0.0, 0, 0.92])])
    bs = build_basis(mol, "cc-pvdz")
    scf = run_scf(RestrictedReference(), mol, bs, KohnSham(resolve_functional(Val(:b3lyp), Float64), PackedJK()); options = SCFOptions(energy_tol = 1.0e-8))
    g = CubeGrid([0.0, 0, -2.2], [1.0, 1.0, 0.01], (1, 1, 421))
    r = igmh(scf, bs, mol, g, [[1], [2]])
    z = [gridpoint(g, i)[3] for i in 1:length(g)]
    inside = [z[i] for i in 1:length(g) if r.delta_g[i] > 1.0e-10 && -1.2 < z[i] < 0.9]
    i = argmax(r.delta_g)
    println("igmh: CO of the erratum: δg > 0 from ", extrema(inside), ", largest ", r.delta_g[i], " at ", z[i])
    @test inside[1] ≈ -0.59 atol = 0.03
    @test inside[end] ≈ -0.05 atol = 0.03
    @test z[i] ≈ -0.52 atol = 0.03
    @test r.delta_g[i] ≈ 0.87 atol = 0.03
    # Behind the atoms, away from the nuclei, where ∇ρ jumps.
    tail = maximum(r.delta_g[k] for k in 1:length(g) if z[k] < -1.28 || z[k] > 0.97)
    println("igmh: CO of the erratum: δg behind the atoms ", tail)
    @test tail < 0.005
end

# w ∇ρ + ρ ∇w is the gradient of w ρ, and `igmh` takes the difference of the two terms.
@testitem "igmh: definition" tags = [:checks] setup = [Fixtures, AnalysisRuns, IGMHModel] begin
    using QuantumEngine.Analysis: FreeAtoms, cube_grid, evaluate_density, gridpoint, hirshfeld_weights!, igmh
    using LinearAlgebra: norm
    M = IGMHModel
    mol = Fixtures.water()
    bs, scf = AnalysisRuns.rhf(:water, mol, "6-31g")
    free = FreeAtoms(mol, bs)
    X = AnalysisRuns.points(mol, 10, 3)
    ρw(Y) = evaluate_density(scf, bs, Y).rho[1]' .* hirshfeld_weights!(zeros(3, size(Y, 2)), free, Y)
    h = 1.0e-3
    for c in 1:3
        at(s) = ρw(X .+ s * h .* ((1:3) .== c))
        fd = (8 .* (at(1) .- at(-1)) .- (at(2) .- at(-2))) ./ 12h
        worst = 0.0
        for p in axes(X, 2)
            A, B = M.terms(scf.density, bs, mol, X[:, p])
            worst = max(worst, maximum(abs, A[c, :] + B[c, :] - fd[:, p]))
        end
        println("igmh: definition: ∇(wρ) against differences ", worst)
        # Rounding, eps / h = 2e-13, and h⁴; measured 1e-13.
        @test worst <= 1.0e-11
    end
    g = cube_grid(mol; resolution = 1.3)
    sets = [[1, 3], [2]]
    r = igmh(scf, bs, mol, g, sets)
    f = evaluate_density(scf, bs, g; derivatives = 2)
    pairs = zeros(3, 3)
    for i in 1:length(g)
        A, B = M.terms(scf.density, bs, mol, gridpoint(g, i))
        s = A - B
        # The blocks leave out functions below the screening threshold.
        scale = 1.0e-13 + 64 * eps() * (norm(A) + norm(B))
        @test r.delta_g[i] ≈ sum(a -> norm(s[:, a]), 1:3) - norm(f.grad[1][:, i]) atol = scale
        @test r.delta_g_inter[i] ≈ M.spread(s, sets) atol = scale
        @test r.delta_g_intra[i] == r.delta_g[i] - r.delta_g_inter[i] >= 0
        @test abs(r.sign_rho[i]) ≈ f.rho[1][i] atol = scale
        for j in 1:3, k in 1:3
            j == k || (pairs[j, k] += M.spread(s, [[j], [k]]))
        end
    end
    @test r.atom_pairs ≈ pairs .* prod(g.step) rtol = 1.0e-12
end

@testitem "igmh: fragments" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: critical_points, cube_grid, evaluate_density, gridpoint, igmh, nci
    using LinearAlgebra: cross, norm
    mol = Fixtures.water_dimer()
    bs, scf = AnalysisRuns.rhf(:water_dimer, mol, "sto-3g")
    g = cube_grid(mol; resolution = 0.3, margin = 4.0)
    r = igmh(scf, bs, mol, g)
    @test length(r.fragments) == 2 && sort(length.(r.fragments)) == [3, 3]
    # The largest δg between the molecules lies on the line of the hydrogen bond, within the spacing.
    o = [a for (a, x) in pairs(mol.atoms) if x.Z == 8]
    hs = [a for (a, x) in pairs(mol.atoms) if x.Z == 1]
    distance(a, b) = norm(mol.atoms[a].position - mol.atoms[b].position)
    apart(a, b) = !any(f -> a in f && b in f, r.fragments)
    H, O = argmin(((x, y),) -> distance(x, y), [(x, y) for x in hs for y in o if apart(x, y)])
    p, q = mol.atoms[H].position, mol.atoms[O].position
    top = gridpoint(g, argmax(r.delta_g_inter))
    t = sum((top - p) .* (q - p)) / sum(abs2, q - p)
    off = norm(cross(top - p, q - p)) / norm(q - p)
    println("igmh: fragments: dimer: largest δg_inter ", maximum(r.delta_g_inter), " at ", t, " of the H···O line, ", off, " bohr beside it; pairs ", r.atom_pairs[H, O])
    @test 0 < t < 1 && off <= 0.3
    # That pair has the largest index between the molecules.
    between = [(r.atom_pairs[a, b], a, b) for a in r.fragments[1] for b in r.fragments[2]]
    @test Set(maximum(between)[2:3]) == Set([H, O])
    @test all(>=(0), r.delta_g_intra)
    # `nci` gives 0 where the density is small.
    q = nci(evaluate_density(scf, bs, g; derivatives = 2), g).sign_rho
    signs = maximum(i -> iszero(q[i]) ? 0.0 : abs(r.sign_rho[i] - q[i]), eachindex(q))
    println("igmh: fragments: sign(λ₂)ρ within ", signs, " of nci")
    @test signs <= 1.0e-12
    # One fragment has nothing beside it. Both molecules in one, or only one of them named.
    @test all(iszero, igmh(scf, bs, mol, g, [collect(1:6)]).delta_g_inter)
    one = igmh(scf, bs, mol, g, [r.fragments[1]])
    @test all(iszero, one.delta_g_inter) && one.delta_g == r.delta_g == one.delta_g_intra && one.atom_pairs == r.atom_pairs
    # The same result for every number of workers.
    for n in 2:min(4, Threads.nthreads(:default))
        x = igmh(scf, bs, mol, g; nworkers = n)
        @test all(k -> getfield(x, k) == getfield(r, k), (:delta_g, :delta_g_inter, :delta_g_intra, :sign_rho, :atom_pairs))
    end
    # Two helium atoms: the interaction vanishes with the distance.
    top_of(d) = begin
        he = Molecule([Atom("He", [0.0, 0, 0]), Atom("He", [0.0, 0, d])])
        b, s = AnalysisRuns.rhf(Symbol(:he2_, d), he, "sto-3g")
        x = igmh(s, b, he, cube_grid(he; resolution = 0.25, margin = 3))
        @test x.fragments == [[1], [2]]
        maximum(x.delta_g_inter)
    end
    values = top_of.((4, 6, 9))
    println("igmh: fragments: He2 at 4, 6 and 9 bohr ", values)
    @test values[1] > 10 * values[2] > 1000 * values[3]
end

@testitem "igmh: open shells and ghosts" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: CubeGrid, cube_grid, igmh
    using QuantumEngine.SCF: HartreeFock, PackedJK, RestrictedReference, SCFOptions, run_scf
    mol = Fixtures.h2()
    bs, scf = AnalysisRuns.rhf(:h2, mol, "sto-3g")
    g = cube_grid(mol; resolution = 0.6)
    r = igmh(scf, bs, mol, g, [[1], [2]])
    u = igmh(AnalysisRuns.uhf(:h2, mol, "sto-3g")[2], bs, mol, g, [[1], [2]])
    println("igmh: open shells and ghosts: UHF - RHF ", maximum(abs, u.delta_g - r.delta_g))
    # The same density; measured 1.7e-16.
    @test maximum(abs, u.delta_g - r.delta_g) <= 1.0e-10
    # A ghost atom is in no fragment, and its slope is 0.
    ghosted = Molecule([mol.atoms; Atom("H@", [0.0, 0, 3])])
    b, s = AnalysisRuns.rhf(:h2_ghost, ghosted, "sto-3g")
    x = igmh(s, b, ghosted, g)
    @test x.fragments == [[1, 2]] && all(iszero, x.atom_pairs[3, :]) && x.atom_pairs[1, 2] > 0
    # Float32, and fragments as views.
    mol32 = Molecule([Atom("H", Float32.(a.position)) for a in mol.atoms])
    b32 = build_basis(mol32, "sto-3g", Float32)
    s32 = run_scf(RestrictedReference(), mol32, b32, HartreeFock(PackedJK()); options = SCFOptions{Float32}())
    y = igmh(s32, b32, mol32, CubeGrid{Float32}(g.origin, g.step, g.n), [view([1, 2], 1:1), view([1, 2], 2:2)])
    println("igmh: open shells and ghosts: Float32 - Float64 ", maximum(abs, y.delta_g .- r.delta_g))
    # Measured 3.4e-7, 3 eps(Float32).
    @test eltype(y.delta_g) == Float32 && maximum(abs, y.delta_g .- r.delta_g) <= 3.0e-6
end

@testitem "igmh: files" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine.Analysis: CubeGrid, IGMHResult, write_cube, write_igmh_files
    mol = Fixtures.h2()
    g = CubeGrid([0.0, 0, 0], [0.5, 0.5, 0.5], (1, 1, 4))
    r = IGMHResult{Float64, Float64}(g, [0.02, 0.005, 1.5, 0.3], [0.01, 0.004, 0, 0.3], [0.01, 0.001, 1.5, 0], [-0.25, 0.1, 12.5, 0], [[1], [2]], zeros(2, 2))
    mktempdir() do dir
        write_igmh_files(dir, r, mol)
        @test sort(readdir(dir)) == ["igmh_dg.cube", "igmh_dg_inter.cube", "igmh_scatter.dat", "igmh_sign_rho.cube"]
        # Only δg above 0.005, each number with its sign and Rust's exponent.
        @test read(joinpath(dir, "igmh_scatter.dat"), String) == """
            # IGMH 2D Scatter Data: sign(lambda2)*rho (a.u.) vs delta_g (a.u.)
            # Col 1: sign(lambda2)*rho (a.u.)  |  Col 2: delta_g (a.u.)  |  Col 3: delta_g_inter (a.u.)
            -2.500000e-1  +2.000000e-2  +1.000000e-2
            +1.250000e1  +1.500000e0  +0.000000e0
            +0.000000e0  +3.000000e-1  +3.000000e-1
            """
        for (name, data, title, subtitle) in (
                ("igmh_dg.cube", r.delta_g, "IGMH Total Gradient Difference delta_g(r)", "Independent Gradient Model based on Hirshfeld partition"),
                ("igmh_dg_inter.cube", r.delta_g_inter, "IGMH Inter-fragment Gradient Difference delta_g_inter(r)", "Non-covalent intermolecular interaction descriptor"),
                ("igmh_sign_rho.cube", r.sign_rho, "IGMH sign(lambda2)*rho(r) Color Density Field", "NCI / IGMH Interaction Character Coloring Field"),
            )
            @test read(joinpath(dir, name), String) == sprint(io -> write_cube(io, mol, g, data; title, subtitle))
        end
        # More lines than the text buffer holds.
        n = 3000
        long = IGMHResult{Float64, Float64}(CubeGrid([0.0, 0, 0], [0.5, 0.5, 0.5], (1, 1, n)), fill(0.5, n), zeros(n), zeros(n), fill(0.1, n), [[1]], zeros(2, 2))
        write_igmh_files(dir, long, mol)
        lines = readlines(joinpath(dir, "igmh_scatter.dat"))
        @test length(lines) == n + 2 && all(==("+1.000000e-1  +5.000000e-1  +0.000000e0"), lines[3:end])
    end
end

@testitem "igmh: errors" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: cube_grid, igmh
    mol = Fixtures.h2()
    bs, scf = AnalysisRuns.rhf(:h2, mol, "sto-3g")
    g = cube_grid(mol; resolution = 1)
    @test_throws "analysis: the gradient model needs at least one fragment" igmh(scf, bs, mol, g, Vector{Int}[])
    @test_throws "analysis: fragment 2 has no atom" igmh(scf, bs, mol, g, [[1], Int[]])
    @test_throws "analysis: fragment 1 names atom 3, but the molecule has 2" igmh(scf, bs, mol, g, [[1, 3]])
    @test_throws "analysis: atom 1 is in fragment 1 and again in fragment 2" igmh(scf, bs, mol, g, [[1], [2, 1]])
    @test_throws "analysis: nworkers must be at least 1, got 0" igmh(scf, bs, mol, g; nworkers = 0)
    need = 4 * length(g) * 8
    @test igmh(scf, bs, mol, g; memory_limit_bytes = need).delta_g isa Vector{Float64}
    @test_throws "need $need bytes, above memory_limit_bytes = $(need - 1)" igmh(scf, bs, mol, g; memory_limit_bytes = need - 1)
    @test_throws DimensionMismatch igmh(scf, build_basis(mol, "6-31g"), mol, g)
    @test_throws "the basis has functions on more" igmh(scf, bs, Molecule(mol.atoms[1:1]; multiplicity = 2), g)
end
