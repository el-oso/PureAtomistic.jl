# The two-layer ONIOM evaluator of `Embedding`: the links, the chain rule and the identities on analytic model evaluators, and
# runs with real methods.

@testmodule OniomModels begin
    using QuantumEngine
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using ..GeometryModels: MorsePairs

    export methanol, chain, HIGH, LOW, moved

    "The methanol of `bench/oracle_cases/methanol.xyz`; the model of the tests is O and its H, atoms 2 and 3."
    methanol() = Molecule(
        map(readlines(joinpath(pkgdir(QuantumEngine), "bench", "oracle_cases", "methanol.xyz"))[3:8]) do line
            f = split(line)
            Atom(String(f[1]), parse.(Float64, f[2:4]) .* ANGSTROM_TO_BOHR)
        end
    )

    """
    Four carbon atoms and an oxygen atom in Å: C1 is bonded to C3 and C4, C2 to C3, and O5 to C4. The model 1, 2 cuts three bonds:
    two of C1, and two that end at C3. With its three links the model is a doublet.
    """
    chain(::Type{T} = Float64) where {T} = Molecule(
        [
            Atom(s, T.(x .* ANGSTROM_TO_BOHR)) for (s, x) in (
                    ("C", [0.0, 0.0, 0.0]), ("C", [2.5, 0.1, 0.2]), ("C", [1.2, 0.8, -0.1]), ("C", [-1.1, 0.9, 0.3]), ("O", [-2.2, 0.1, -0.2]),
                )
        ]
    )

    "Two analytic evaluators `(mol) -> (E, G)`."
    const HIGH = MorsePairs{Float64}(0.15, 0.9, 2.6)
    const LOW = MorsePairs{Float64}(0.1, 0.7, 2.9)

    "`mol` with coordinate `k` of atom `a` moved by `s` bohr."
    moved(mol::Molecule{T}, a, k, s) where {T} = Molecule(
        [n == a ? Atom(x.symbol, [x.position[i] + (i == k ? T(s) : zero(T)) for i in 1:3]) : x for (n, x) in enumerate(mol.atoms)];
        mol.charge, mol.multiplicity, mol.point_charges,
    )
end

@testitem "oniom: links" setup = [GeometryModels, OniomModels] begin
    using QuantumEngine.Embedding: ONIOMPartition, model_molecule
    using QuantumEngine.System: PointCharge
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using QuantumEngine.IO: Logger
    using StaticArrays: SVector
    dist(a, b) = sqrt(sum(abs2, a.position - b.position)) / ANGSTROM_TO_BOHR
    mol = methanol()
    p = ONIOMPartition(mol, [2, 3])
    l = only(p.links)
    @test (l.host, l.model, l.real) == (1, 2, 1)
    # The radii of O, H and C are 0.66, 0.31 and 0.76 Å, and the C–O bond is 1.42 Å.
    @test l.g ≈ 0.97 / 1.42 rtol = 8 * eps()
    m = model_molecule(p, mol)
    @test [a.symbol for a in m.atoms] == ["O", "H", "H"]
    @test dist(m.atoms[1], m.atoms[3]) ≈ 0.97 rtol = 8 * eps()
    @test m.atoms !== mol.atoms && (m.charge, m.multiplicity) == (0, 1)
    # The links of the partition hold at another geometry, where the bond is 1.3 times longer and would not be found.
    c, o = mol.atoms[1], mol.atoms[2]
    stretched = Molecule([Atom("C", o.position + 1.3 * (c.position - o.position)); mol.atoms[2:end]])
    @test dist(model_molecule(p, stretched).atoms[1], model_molecule(p, stretched).atoms[3]) ≈ 1.3 * 0.97 rtol = 8 * eps()
    @test isempty(ONIOMPartition(stretched, [2, 3]; charge = -1).links)
    # Two cut bonds of one atom are two links and a warning that names the atoms.
    io = IOBuffer()
    p2 = ONIOMPartition(chain(), [1, 2]; multiplicity = 2, logger = Logger(io, devnull))
    @test [(q.host, q.model, q.real) for q in p2.links] == [(1, 1, 3), (1, 1, 4), (2, 2, 3)]
    @test occursin("Warning: embedding: the ONIOM model cuts 2 bonds of atom 1 (C), to atoms 3, 4", String(take!(io)))
    # A cut X–H bond has g = 1: the link is on the hydrogen it replaces.
    p3 = ONIOMPartition(mol, [2]; logger = Logger(io, devnull))
    q = p3.links[findfirst(q -> q.real == 3, p3.links)]
    @test q.g ≈ 1 rtol = 8 * eps()
    @test all(isapprox.(model_molecule(p3, mol).atoms[3].position, mol.atoms[3].position; atol = 8 * eps()))
    # No link to a ghost, none to a molecule that is not bonded; the charges stay.
    ghosted = Molecule([Atom("C@", c.position); mol.atoms[2:3]]; charge = -1, point_charges = [PointCharge(0.5, SVector(9.0, 0.0, 0.0))])
    pg = ONIOMPartition(ghosted, [2, 3])
    @test isempty(pg.links)
    @test model_molecule(pg, ghosted).point_charges === ghosted.point_charges
    h2h2 = Molecule([Atom("H", [x, 0.0, z]) for x in (0.0, 6.0) for z in (-0.7, 0.7)])
    @test isempty(ONIOMPartition(h2h2, [1, 2]).links)
end

# The gradient against the Richardson extrapolate of central differences of the energy, within 1e-9: the rounding of the differences is 2e-12
# for energies rounded to 1e-15. The energy does not change under a translation, so the columns sum to zero, class (b): sums of ten terms
# per component, within 64 eps Σ|G|.
@testitem "oniom: chain rule" setup = [GeometryModels, OniomModels, FDHessian] begin
    using QuantumEngine.Embedding: ONIOMPartition, ONIOMEvaluator, oniom_gradient!
    using .FDHessian: fd_reference
    using OffsetArrays: OffsetArray
    mol = chain()
    p = ONIOMPartition(mol, [2, 1]; multiplicity = 2)
    ev = ONIOMEvaluator(HIGH, LOW, LOW, p)
    E, G = ev(mol)
    h = 1.0e-3
    difference(a, k, s) = (ev(moved(mol, a, k, s))[1] - ev(moved(mol, a, k, -s))[1]) / 2s
    worst = maximum(Iterators.product(1:5, 1:3)) do (a, k)
        R, _ = fd_reference(difference(a, k, h), difference(a, k, 2h), difference(a, k, 4h), 1.0e-15, h)
        abs(R - G[k, a])
    end
    println("oniom: chain rule, largest deviation from finite differences $(worst), largest entry $(maximum(abs, G))")
    @test worst <= 1.0e-9
    @test maximum(abs, sum(G; dims = 2)) <= 64 * eps() * sum(abs, G)
    # Float32, and arrays of other axes.
    mol32 = chain(Float32)
    ev32 = ONIOMEvaluator(GeometryModels.MorsePairs{Float32}(0.15, 0.9, 2.6), GeometryModels.MorsePairs{Float32}(0.1, 0.7, 2.9), GeometryModels.MorsePairs{Float32}(0.1, 0.7, 2.9), ONIOMPartition(mol32, [2, 1]; multiplicity = 2))
    E32, G32 = ev32(mol32)
    @test E32 isa Float32 && G32 isa Matrix{Float32}
    # Class (c): measured 7.7 eps of the largest entry.
    println("oniom: chain rule, Float32 deviates by $(maximum(abs, G32 .- G) / (eps(Float32) * maximum(abs, G))) eps of the largest entry")
    @test all(abs.(G32 .- G) .<= 256 * eps(Float32) * maximum(abs, G))
    Gh, Gl = rand(3, 5), rand(3, 5)
    plain = oniom_gradient!(zeros(3, 5), p, Gh, Gl)
    shifted = oniom_gradient!(OffsetArray(zeros(3, 5), -1:1, 4:8), p, OffsetArray(Gh, 0:2, -2:2), OffsetArray(Gl, 2:4, 0:4))
    @test all(isapprox.(parent(shifted), plain; rtol = 8 * eps()))
    allocated(G, p, Gh, Gl) = @allocated oniom_gradient!(G, p, Gh, Gl)
    allocated(plain, p, Gh, Gl)
    @test iszero(allocated(plain, p, Gh, Gl))
end

# Class (b): the energy is a sum of three parts and an entry of the gradient of at most ten terms, 8 eps of the parts.
@testitem "oniom: identities" setup = [GeometryModels, OniomModels] begin
    using QuantumEngine.Embedding: ONIOMPartition, ONIOMEvaluator, model_molecule
    mol = chain()
    parts(ev) = sum(abs, ev.energies)
    close_to(a, b, scale) = all(abs.(a .- b) .<= 8 * eps() * scale)
    # Two equal levels give the whole molecule at that level.
    same = ONIOMEvaluator(LOW, LOW, LOW, ONIOMPartition(mol, [1, 2]; multiplicity = 2))
    E, G = same(mol)
    E_real, G_real = LOW(mol)
    @test close_to(E, E_real, parts(same))
    @test close_to(G, G_real, maximum(abs, G_real) + maximum(abs, LOW(model_molecule(same.partition, mol))[2]))
    # The whole molecule as the model gives the high level.
    whole = ONIOMEvaluator(HIGH, LOW, LOW, ONIOMPartition(mol, 1:5))
    E, G = whole(mol)
    E_high, G_high = HIGH(mol)
    @test isempty(whole.partition.links)
    @test close_to(E, E_high, parts(whole))
    @test close_to(G, G_high, maximum(abs, G_high) + maximum(abs, G_real))
    @test all(isapprox.(values(whole.energies), (E_high, E_real, E_real); rtol = 8 * eps()))
    # The order of the model atoms does not matter.
    a, b = map(m -> ONIOMEvaluator(HIGH, LOW, LOW, ONIOMPartition(mol, m; multiplicity = 2)), ([1, 2], [2, 1]))
    (Ea, Ga), (Eb, Gb) = a(mol), b(mol)
    @test close_to(Ea, Eb, parts(a))
    @test close_to(Ga, Gb, maximum(abs, Ga) + maximum(abs, G_real))
    # The molecule of the caller is not changed.
    before = [x.position for x in mol.atoms]
    a(mol)
    @test all(isapprox(x.position, y; rtol = 8 * eps()) for (x, y) in zip(mol.atoms, before))
end

@testitem "oniom: errors" setup = [GeometryModels, OniomModels] begin
    using QuantumEngine.Embedding: ONIOMPartition, ONIOMEvaluator, oniom_gradient!
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: WithSolvation, SolvationOptions, HartreeFock, PackedJK
    using OffsetArrays: OffsetArray
    mol = methanol()
    @test_throws "embedding: the ONIOM model has no atoms" ONIOMPartition(mol, Int[])
    @test_throws "embedding: the ONIOM model names atom 7 (counted from 1), the molecule has 6 atoms" ONIOMPartition(mol, [2, 7])
    @test_throws "embedding: the ONIOM model names atom 0" ONIOMPartition(mol, [0])
    @test_throws "embedding: the ONIOM model names atom 2 (counted from 1) twice" ONIOMPartition(mol, [2, 3, 2])
    @test_throws "embedding: the ONIOM model system has 10 electrons, which cannot have multiplicity 2" ONIOMPartition(mol, [2, 3]; multiplicity = 2)
    @test_throws "embedding: the ONIOM model system has 9 electrons, which cannot have multiplicity 1" ONIOMPartition(mol, [2, 3]; charge = 1)
    p = ONIOMPartition(mol, [2, 3])
    offset = Molecule(OffsetArray(mol.atoms, 0:5))
    @test_throws "offset arrays are not supported" ONIOMPartition(offset, [2, 3])
    @test_throws "offset arrays are not supported" ONIOMEvaluator(HIGH, LOW, LOW, p)(offset)
    solvated = Evaluator(WithSolvation(HartreeFock(PackedJK()), SolvationOptions(; model = :cpcm)), "sto-3g")
    @test_throws "an ONIOM calculation in a solvent is requested" ONIOMEvaluator(HIGH, LOW, solvated, p)
    @test_throws NotImplemented ONIOMEvaluator(solvated, LOW, LOW, p)
    ev = ONIOMEvaluator(HIGH, LOW, LOW, p)
    @test_throws "embedding: the ONIOM partition was made of a molecule with other atoms" ev(chain())
    @test_throws "embedding: G is 3 × 5, the molecule needs 3 × 6" oniom_gradient!(zeros(3, 5), p, zeros(3, 3), zeros(3, 3))
    @test_throws "embedding: the model gradients are 3 × 3 and 3 × 2, the model system needs 3 × 3" oniom_gradient!(zeros(3, 6), p, zeros(3, 3), zeros(3, 2))
    failing(mol) = throw(SCFNotConverged("no convergence"))
    @test_throws "the high level of the model system in ONIOM: no convergence" ONIOMEvaluator(failing, LOW, LOW, p)(mol)
    @test_throws "the low level of the whole molecule in ONIOM: no convergence" ONIOMEvaluator(HIGH, LOW, failing, p)(mol)
    @test_throws "the low level of the model system in ONIOM: no convergence" ONIOMEvaluator(HIGH, failing, LOW, p)(mol)
end

@testmodule OniomRuns begin
    using QuantumEngine
    using QuantumEngine.SCF: HartreeFock, KohnSham, PackedJK, SCFOptions
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Embedding: ONIOMPartition, ONIOMEvaluator
    using ..OniomModels: moved
    using ..FDHessian: fd_reference

    export hf, dft, check_gradient

    options(tol) = SCFOptions(; energy_tol = tol, max_iterations = 300)
    hf(basis; tol = 1.0e-11, dispersion = false) = Evaluator(HartreeFock(PackedJK()), basis; dispersion, scf_options = options(tol))
    dft(name, basis; tol = 1.0e-11, dispersion = false, grid = grid_level_spec(1)) = Evaluator(KohnSham(resolve_functional(Val(name), Float64), PackedJK(); grid), basis; dispersion, scf_options = options(tol))

    "The largest deviation of the gradient of `ev` from finite differences over `coordinates`, and the largest bound of the differences."
    function check_gradient(ev, mol, coordinates; h = 5.0e-3, δ = 2.0e-11)
        _, G = ev(mol)
        worst, bounds = 0.0, 0.0
        for (a, k) in coordinates
            D(s) = (ev(moved(mol, a, k, s))[1] - ev(moved(mol, a, k, -s))[1]) / 2s
            R, bound = fd_reference(D(h), D(2h), D(4h), δ, h)
            println("oniom: atom $(a), axis $(k): gradient $(G[k, a]), minus finite differences $(G[k, a] - R), bound $(bound)")
            worst, bounds = max(worst, abs(G[k, a] - R) / bound), max(bounds, bound)
        end
        return worst, bounds
    end
end

# Two hydrogen molecules 500 bohr apart, one of them the model: the energy is that of the model at the high level plus that of the other
# molecule at the low one. Five runs, each converged to 1e-10 Ha.
@testitem "oniom: size consistency" tags = [:checks] setup = [GeometryModels, OniomModels, FDHessian, OniomRuns] begin
    using QuantumEngine.Embedding: ONIOMPartition, ONIOMEvaluator
    A = [Atom("H", [0.0, 0.0, -0.7]), Atom("H", [0.0, 0.0, 0.7])]
    B = [Atom("H", [500.0, 0.0, -0.8]), Atom("H", [500.0, 0.0, 0.7])]
    mol = Molecule([A; B])
    ev = ONIOMEvaluator(dft(:pbe, "sto-3g"; tol = 1.0e-10), hf("sto-3g"; tol = 1.0e-10), hf("sto-3g"; tol = 1.0e-10), ONIOMPartition(mol, [1, 2]))
    E = ev(mol)[1]
    parts = dft(:pbe, "sto-3g"; tol = 1.0e-10)(Molecule(A))[1] + hf("sto-3g"; tol = 1.0e-10)(Molecule(B))[1]
    println("oniom: size consistency, E − (E_high(A) + E_low(B)) = $(E - parts)")
    @test abs(E - parts) <= 1.0e-9
end

# One coordinate on each of C, O and the H of the model, and the accuracy the spec asks for, 1e-6. Every layer has the D3 energy of its method,
# which moves the gradient by more than the bound of the differences.
@testitem "oniom: gradient" tags = [:checks] setup = [GeometryModels, OniomModels, FDHessian, OniomRuns] begin
    using QuantumEngine.Embedding: ONIOMPartition, ONIOMEvaluator
    using QuantumEngine.DFT: AtomicGridSpec
    mol = methanol()
    run(dispersion) = ONIOMEvaluator(dft(:pbe0, "sto-3g"; dispersion, grid = AtomicGridSpec(20, 50)), hf("sto-3g"; dispersion), hf("sto-3g"; dispersion), ONIOMPartition(mol, [2, 3]))
    ev = run(true)
    worst, bound = check_gradient(ev, mol, ((1, 1), (2, 1), (3, 2)))
    @test maximum(abs, ev(mol)[2] - run(false)(mol)[2]) > 10 * bound
    @test worst <= 1
    @test bound <= 1.0e-6
end

@testitem "oniom: mp2 layer" tags = [:checks] setup = [GeometryModels, OniomModels, FDHessian, OniomRuns] begin
    using QuantumEngine.Embedding: ONIOMPartition, ONIOMEvaluator
    using QuantumEngine.Correlation: MP2Evaluator
    mol = methanol()
    ev = ONIOMEvaluator(MP2Evaluator(hf("sto-3g"); aux_basis = "def2-universal-jkfit"), hf("sto-3g"), hf("sto-3g"), ONIOMPartition(mol, [2, 3]))
    worst, bound = check_gradient(ev, mol, ((1, 1), (2, 1), (3, 2)))
    @test worst <= 1
    @test bound <= 1.0e-6
end

# Each low-level evaluator restarts from its own last density: at the same geometry it takes the two iterations that every run takes at least, on the
# way no step takes more than the first run, and the last step, near the minimum, takes fewer.
@testitem "oniom: optimization" tags = [:checks] setup = [GeometryModels, OniomModels, FDHessian, OniomRuns] begin
    using QuantumEngine.Embedding: ONIOMPartition, ONIOMEvaluator
    using QuantumEngine.Geometry: optimize
    mol = methanol()
    high, low_model, low_real = dft(:pbe0, "sto-3g"; tol = 1.0e-9), hf("sto-3g"; tol = 1.0e-9), hf("sto-3g"; tol = 1.0e-9)
    ev = ONIOMEvaluator(high, low_model, low_real, ONIOMPartition(mol, [2, 3]))
    E0 = ev(mol)[1]
    cold = (low_model.iterations, low_real.iterations)
    warm = Tuple{Int, Int}[]
    recorded(m) = (r = ev(m); push!(warm, (low_model.iterations, low_real.iterations)); r)
    res = optimize(recorded, mol)
    println("oniom: optimization, $(length(warm)) evaluations, E $(E0) to $(res.energy), iterations cold $(cold), last $(warm[end])")
    @test res.converged
    @test res.energy < E0
    @test all(first(warm) .<= 2)
    @test all(w -> all(w .<= cold), warm)
    @test all(last(warm) .< cold)
end

# A cache entry with made-up values, in the form `oracle_gate.jl` writes: `capture_oniom!` finds the entry by the
# table's settings and stores its energy and gradient.
@testitem "harness: oniom energy and gradient from the cache" setup = [OracleHarness] begin
    module ONIOMCapture
    include(joinpath(@__DIR__, "oracle", "capture_gradients.jl"))
    end
    commit = "8"^40
    entry(threads, e) = """
    {"key":{"oracle_commit":"$commit","build":"release","case":"m","threads":$threads,"kernel":"oniom_total","basis":"6-31g","multiplicity":1,"scf_convergence":1.0E-10,"grid_level":1,"oniom_high":"b3lyp","oniom_low":"rhf","oniom_model":"1,2"},
     "lines":[{"arm":"oracle","nao":2},{"kernel":"oniom_total","count":0,"check":$e,"gradient":[[0.5,0,-0.5],[-0.5,0,0.25]]}]}
    """
    cache = mktempdir()
    write(joinpath(cache, "a.json"), entry(1, -1.25))
    write(joinpath(cache, "b.json"), entry(4, -2.25))
    t = Dict{String, Any}("xyz" => "m", "basis" => "6-31g", "high" => "b3lyp", "low" => "rhf", "model" => "1,2", "grid_level" => 1, "scf_convergence" => 1.0e-10)
    refs = Dict{String, Any}("oniom" => Dict{String, Any}("x" => t))
    ONIOMCapture.capture_oniom!(refs, "x", commit; cache)
    @test t["energy"] ≈ -1.25 && t["gradient"] ≈ [0.5, 0, -0.5, -0.5, 0, 0.25]
    @test occursin("[oniom.x]\nbasis = \"6-31g\"\nenergy = -1.25\n", sprint(OracleHarness.write_references, refs))
    t["model"] = "1"
    @test_throws "0 cache entries of oniom_total match oniom.x" ONIOMCapture.capture_oniom!(refs, "x", commit; cache)
end
