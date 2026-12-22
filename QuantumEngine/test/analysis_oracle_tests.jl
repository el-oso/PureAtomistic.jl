# The analysis against the oracle's reports (`test/oracle/captured`) and the full-precision results of its
# kernels (`bench/results/oracle_cache`). The basins of water are compared in the item "basins: oracle", the
# Fukui indices in "fukui: water".

@testmodule AnalysisOracle begin
    using QuantumEngine
    using QuantumEngine.Analysis: DensityAt, bond_paths, critical_points
    using QuantumEngine.IO: JSONValue, parse_json_value
    using LinearAlgebra: norm
    using ..Fixtures
    using ..AnalysisRuns: rhf
    using ..BasinRuns: water
    using ..OracleHarness: captured

    member(v::JSONValue, k) = v.items[findfirst(==(k), v.keys)]
    numbers(v::JSONValue) = [x.num for x in v.items]

    # The molecule, the basis and the converged result of an oracle case.
    function run(case)
        case == "water" && return (water(1), rhf(:water_xz1, water(1), "6-31g")...)
        case == "benzene" && return (Fixtures.benzene(), rhf(:benzene, Fixtures.benzene(), "sto-3g")...)
        return (Fixtures.water_dimer(), rhf(:water_dimer, Fixtures.water_dimer(), "sto-3g")...)
    end
    workers() = min(4, Threads.nthreads(:default))

    # The report file of `aimqb` with the extension `ext`.
    aimqb(case, ext) = read(captured((case == "water" ? "water_rhf_631g" : case * "_rhf_sto3g") * "_aimqb." * ext), String)

    # The results of the oracle kernel `kernel` for `case`: the last line of its record at one thread.
    function cell(kernel, case)
        dir = joinpath(pkgdir(QuantumEngine), "bench", "results", "oracle_cache")
        for file in readdir(dir; join = true)
            text = read(file, String)
            occursin("\"$kernel\"", text) || continue
            r = parse_json_value(text)
            key = member(r, "key")
            wanted = ("kernel" => kernel, "case" => case, "build" => "native")
            all(member(key, k).str == v for (k, v) in wanted) && member(key, "threads").int == 1 && return last(member(r, "lines").items)
        end
        error("no record of $kernel for $case")
    end

    # The critical points of a case and its bond paths, each found once per process.
    const POINTS = Dict{String, Any}()
    topology(case) = get!(POINTS, case) do
        mol, bs, scf = run(case)
        points = critical_points(scf, bs, mol; resolution = 0.3, nworkers = workers()).points
        (points, bond_paths(points, DensityAt(scf, bs), mol))
    end
    # The oracle's critical points, from `.sumviz`.
    oracle_points(case) = member(parse_json_value(aimqb(case, "sumviz")), "critical_points").items
    signature(p) = count(>(0), p.eigenvalues) - count(<(0), p.eigenvalues)
    nearest(points, x) = argmin(p -> norm(p.position - x), points)

    # The largest difference of two lists, relative to the second one with `rel`.
    gap(x, y) = maximum(abs, x .- y)
    relative_gap(x, y) = maximum(abs, (x .- y) ./ y)
end

@testitem "oracle: critical points" tags = [:checks] setup = [Fixtures, AnalysisRuns, BasinRuns, OracleHarness, AnalysisOracle] begin
    using LinearAlgebra: norm
    O = AnalysisOracle
    for case in ("water", "benzene", "water_dimer")
        points, _ = O.topology(case)
        reference = O.oracle_points(case)
        # The oracle's list lacks attractors at nuclei.
        for s in (-1, 1, 3)
            @test count(p -> O.signature(p) == s, points) == count(q -> O.member(q, "signature").int == s, reference)
        end
        found = map(reference) do q
            x = O.numbers(O.member(q, "position"))
            p = O.nearest(points, x)
            @test O.signature(p) == O.member(q, "signature").int
            ∇²ρ = sum(O.numbers(O.member(q, "hessian_eigenvalues")))
            (; p, d = [norm(p.position - x), abs(p.rho - O.member(q, "rho").num), abs(sum(p.eigenvalues) - ∇²ρ)])
        end
        @test allunique(f.p.position for f in found)
        for (kind, name) in ((true, "attractors"), (false, "other points"))
            d = [f.d for f in found if (f.p.kind === :nacp) == kind]
            isempty(d) && continue
            worst = reduce((a, b) -> max.(a, b), d)
            println("oracle: critical points: ", case, " ", length(d), " ", name, ": position, ρ, ∇²ρ within ", worst)
            @test worst[1] <= 1.0e-3
            @test worst[2] <= 1.0e-4
            @test worst[3] <= 1.0e-4
        end
    end
    # Abramov's G at the bond and ring points of benzene and the bond points of the dimer, the latter with the digits of `.ext`. "cp: water" has those of water.
    benzene = [
        (O.numbers(O.member(q, "position")), O.member(q, "g_abramov").num)
            for q in O.member(O.cell("qtaim_total", "benzene"), "critical_points").items if O.member(q, "signature").int > -3
    ]
    dimer = [
        (parse.(Float64, split(m[1], ',')), parse(Float64, m[2]))
            for m in eachmatch(r"Type: BCP.*?Position \(bohr\): \[(.*?)\].*?Kinetic Energy Density G\(r\): +(\S+)"s, O.aimqb("water_dimer", "ext"))
    ]
    for (case, reference, n) in (("benzene", benzene, 13), ("water_dimer", dimer, 5))
        points, _ = O.topology(case)
        @test length(reference) == n
        d = O.gap([O.nearest(points, x).G_abramov for (x, _) in reference], last.(reference))
        println("oracle: critical points: ", case, ": G_abramov within ", d)
        @test d <= 1.0e-6
    end
end

# The oracle follows ∇ρ by Euler steps of 0.07 bohr and ends a path within 0.35 bohr of a nucleus from any direction.
@testitem "oracle: path lengths" tags = [:checks] setup = [Fixtures, AnalysisRuns, BasinRuns, OracleHarness, AnalysisOracle] begin
    using QuantumEngine.Analysis: DensityAt
    using LinearAlgebra: Symmetric, eigen, norm
    O = AnalysisOracle
    # The length of the oracle's path from the bond point `x` (analysis/qtaim.rs:808-908) in the field `f`.
    function euler_length(f, mol, x)
        q = f(reshape(collect(x), 3, 1))
        h = q.hess[:, 1]
        v = eigen(Symmetric([h[1] h[2] h[3]; h[2] h[4] h[5]; h[3] h[5] h[6]])).vectors[:, 3]
        return sum((v, -v)) do u
            r, len = x + 0.03 * u, 0.03
            for _ in 1:120
                g = f(reshape(collect(r), 3, 1)).grad[:, 1]
                r, len = r + 0.07 * g / norm(g), len + 0.07
                d = minimum(a -> norm(a.position - r), mol.atoms)
                d < 0.35 && return len + d
            end
            error("no nucleus")
        end
    end
    # For water and benzene the length of the straight line between the atoms is outside the tolerance: 7.1e-5 and 4.04e-5 from the oracle's.
    for (case, tolerance) in (("water", 1.0e-5), ("benzene", 4.0e-5), ("water_dimer", 3.0e-4))
        mol, bs, scf = O.run(case)
        points, paths = O.topology(case)
        bonds = [p for p in points if p.kind === :bcp]
        f = DensityAt(scf, bs)
        rows = map(q for q in O.oracle_points(case) if O.member(q, "signature").int == -1) do q
            x = O.numbers(O.member(q, "position"))
            k = argmin(k -> norm(bonds[k].position - x), eachindex(bonds))
            @test collect(paths[k].bonded_atoms) == [n.int + 1 for n in O.member(q, "bonded_atoms").items]
            @test paths[k].distance ≈ O.member(q, "geometric_distance").num atol = 1.0e-8
            len = O.member(q, "bond_path_length").num
            (paths[k].path_length - len, euler_length(f, mol, bonds[k].position) - len)
        end
        println("oracle: path lengths: ", case, ": difference ", extrema(first.(rows)), ", with the oracle's steps ", extrema(last.(rows)))
        @test maximum(abs, first.(rows)) <= tolerance
        @test maximum(abs, last.(rows)) <= 1.0e-6
    end
end

# Symmetry planes of these molecules hold grid points, whose highest neighbor is decided by rounding. So only the sums over all
# basins are compared; they do not depend on the partition.
@testitem "oracle: basin totals" tags = [:checks] setup = [Fixtures, AnalysisRuns, BasinRuns, OracleHarness, AnalysisOracle] begin
    using QuantumEngine.Analysis: BasinPartition, basin_properties, basins, cube_grid, delocalization_indices, evaluate_density
    O, B = AnalysisOracle, BasinRuns
    for case in ("benzene", "water_dimer")
        mol, bs, scf = O.run(case)
        text = O.aimqb(case, "int")
        g = cube_grid(mol; resolution = 0.3)
        fields = evaluate_density(scf, bs, g; tau = true, nworkers = O.workers())
        ρ = fields.rho[1]
        p = basins(ρ, g, mol; method = :grid_bader)
        a = basin_properties(fields, p, mol, bs).atoms
        # N, q, V, V(0.001), E, λ, L, with the digits of the report.
        N, _, V, V001, E, _, L = parse.(Float64, split(match(r"Total Sum: (.*)", text)[1]))
        total(k) = sum(x -> getfield(x, k), a)
        lap = B.difference_laplacian(ρ, g)
        ours = (; N = total(:population), V = total(:volume), V001 = total(:volume_001), E = total(:energy), L = -sum(lap[p.labels .> 0]) / 4 * prod(g.step))
        d = map(-, ours, (; N, V, V001, E, L))
        println("oracle: basin totals: ", case, ": ", d)
        @test abs(d.N) <= 1.0e-5
        @test abs(d.V) <= 1.0e-4
        @test abs(d.V001) <= 1.0e-4
        @test abs(d.E) <= 1.0e-6
        @test abs(d.L) <= 1.0e-6
        # Σ λ(A) + ½ Σ δ(A, B) over the pairs is ½ Σ δ over the whole matrix. The oracle leaves out the points with ρ ≤ 1e-5.
        inner = BasinPartition{Float64}([x > 1.0e-5 ? l : Int32(0) for (l, x) in zip(p.labels, ρ)], g, p.method, p.natoms)
        r = delocalization_indices(scf, bs, inner)
        shared = sum(r.lambda) + sum(r.delta[i, j] for i in axes(r.delta, 1), j in axes(r.delta, 2) if i != j) / 2
        # The record of the kernel on benzene has all digits. The dimer has no record, and its report has five decimals.
        rows = match(r"3\. INTERATOMIC.*?-{80}\n.*?-{80}\n(.*?)\n\n"s, text)[1]
        printed = [x for l in split(rows, '\n') for x in parse.(Float64, split(l)[2:end])]
        @test length(printed) == p.natoms^2
        reference = sum(case == "benzene" ? O.numbers(O.member(O.cell("qtaim_total", case), "delta")) : printed) / 2
        println("oracle: basin totals: ", case, ": Σλ + ½Σδ ", shared, ", difference ", shared - reference)
        @test abs(shared - reference) <= 1.0e-5
    end
end

@testitem "oracle: density cube" tags = [:checks] setup = [Fixtures, AnalysisRuns, BasinRuns, OracleHarness, AnalysisOracle] begin
    using QuantumEngine.Analysis: cube_grid, evaluate_density, write_cube
    O = AnalysisOracle
    mol, bs, scf = O.run("water")
    g = cube_grid(mol, (40, 40, 40))
    ρ = evaluate_density(scf, bs, g; nworkers = O.workers()).rho[1]
    ours = split(OracleHarness.thin_cube(sprint(io -> write_cube(io, mol, g, ρ))), '\n')
    reference = split(read(OracleHarness.captured("water_rhf_631g_cube.cube"), String), '\n')
    @test length(ours) == length(reference)
    @test ours[1:9] == reference[1:9]
    x, y = (parse.(Float64, l[10:(end - 1)]) for l in (ours, reference))
    dense = y .> 1.0e-10
    println("oracle: density cube: ", count(dense), " of ", length(y), " values, printed within ", O.relative_gap(x[dense], y[dense]), ", computed within ", O.relative_gap(ρ[1:97:end][dense], y[dense]))
    @test O.relative_gap(x[dense], y[dense]) <= 1.0e-5
end

@testitem "oracle: nci" tags = [:checks] setup = [Fixtures, AnalysisRuns, BasinRuns, OracleHarness, AnalysisOracle] begin
    using QuantumEngine.Analysis: cube_grid, evaluate_density, nci
    using LinearAlgebra: norm
    O = AnalysisOracle
    for (case, h) in (("water", 0.15), ("water_dimer", 0.3), ("benzene", 0.3))
        mol, bs, scf = O.run(case)
        c = O.cell("nci_total", case)
        g = cube_grid(mol; resolution = h, margin = 4.0)
        q = nci(evaluate_density(scf, bs, g; derivatives = 2, nworkers = O.workers()), g)
        @test [n.int for n in O.member(c, "grid_n").items] == collect(g.n)
        @test length(q.selected) == O.member(c, "count").int
        classes = O.member(c, "classes").items
        @test [String(x.kind) for x in q.classes] == [O.member(y, "class").str for y in classes]
        for (x, y) in zip(q.classes, classes)
            value(k) = O.member(y, k).num
            d = (;
                volume = x.volume - value("volume"), population = x.population - value("population"), mean = x.mean - value("mean"),
                min = x.minimum - value("min"), max = x.maximum - value("max"), center = norm(x.center - O.numbers(O.member(y, "center"))),
            )
            println("oracle: nci: ", case, " ", x.kind, " ", length(x.points), " points, ", d)
            @test abs(d.volume) <= 1.0e-10
            @test all(v -> abs(v) <= 1.0e-6, d)
        end
        # Points are counted from 0 in the record.
        i = [n.int + 1 for n in O.member(c, "sample_index").items]
        s, l = O.numbers(O.member(c, "rdg_samples")), O.numbers(O.member(c, "sign_rho_samples"))
        println("oracle: nci: ", case, ": at ", length(i), " points s within ", O.gap(q.s[i], s), ", sign(λ₂)ρ within ", O.gap(q.sign_rho[i], l))
        @test O.gap(q.s[i], s) <= 1.0e-5
        @test O.gap(q.sign_rho[i], l) <= 1.0e-6
    end
end

@testitem "oracle: elf" tags = [:checks] setup = [Fixtures, AnalysisRuns, BasinRuns, OracleHarness, AnalysisOracle] begin
    using QuantumEngine.Analysis: cube_grid, elf, evaluate_density
    O = AnalysisOracle
    for (case, h) in (("water", 0.15), ("benzene", 0.3))
        mol, bs, scf = O.run(case)
        c = O.cell("elf_total", case)
        g = cube_grid(mol; resolution = h, margin = 4.0)
        f = elf(evaluate_density(scf, bs, g; derivatives = 1, tau = true, nworkers = O.workers()); damping = 0.002)
        @test [n.int for n in O.member(c, "grid_n").items] == collect(g.n)
        # Points are counted from 0 in the record.
        i = [n.int + 1 for n in O.member(c, "sample_index").items]
        e = O.numbers(O.member(c, "elf_samples"))
        println("oracle: elf: ", case, ": at ", length(i), " points within ", O.gap(f[i], e), ", sum × h³ within ", sum(f) * h^3 - O.member(c, "check").num)
        @test length(i) == 50
        @test O.gap(f[i], e) <= 1.0e-6
    end
end
