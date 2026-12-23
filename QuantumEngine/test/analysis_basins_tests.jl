# The partition of a grid into basins, the integrals over them and the localization indices.

@testmodule BasinRuns begin
    using QuantumEngine
    using QuantumEngine.Analysis: BasinPartition, CubeGrid, basins, cube_grid, evaluate_density, gridpoint
    using QuantumEngine.DFT: AOBatch, ao_values, evaluate_aos!
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using LinearAlgebra: I, norm, tr
    using ..AnalysisRuns: rhf

    # The rotation by `θ` about `u`, and the four orientations of the tests.
    function rotation(θ, u)
        a, b, c = u ./ norm(u)
        K = [0 -c b; c 0 -a; -b a 0]
        return I + sin(θ) * K + (1 - cos(θ)) * K * K
    end
    const ORIENTATIONS = [Matrix(1.0I, 3, 3), rotation(0.7, [1, 2, 3]), rotation(1.9, [-2, 1, 0.5]), rotation(2.6, [0.3, -1, 2])]

    # H3O+ of symmetry C3v, r(OH) = 0.98 Å and angle 111°, with its axis along z, in orientation `k`.
    function hydronium(k)
        c = cosd(111)
        s = sqrt(2 * (1 - c) / 3)
        sites = [[[0.0, 0, 0]]; [0.98 .* [s * cosd(120j), s * sind(120j), sqrt(1 - s^2)] for j in 0:2]]
        return Molecule([Atom(j == 1 ? "O" : "H", ORIENTATIONS[k] * x .* ANGSTROM_TO_BOHR) for (j, x) in enumerate(sites)]; charge = 1)
    end
    # The water of test/oracle/captured/water_rhf_631g_aimqb.int in orientation `k`.
    function water(k)
        x, z = 0.75701483610432152, 0.58593220669305246
        sites = ([0.0, 0, 0], [x, 0, z], [-x, 0, z])
        return Molecule([Atom(j == 1 ? "O" : "H", ORIENTATIONS[k] * r .* ANGSTROM_TO_BOHR) for (j, r) in enumerate(sites)])
    end

    workers() = min(4, Threads.nthreads(:default))
    # The grid and the density of a molecule, each evaluated once per process.
    const DENSITIES = Dict{Any, Any}()
    density(name, mol, basis, h) = get!(DENSITIES, (name, basis, h)) do
        bs, scf = rhf(name, mol, basis)
        g = cube_grid(mol; resolution = h)
        (g, evaluate_density(scf, bs, g; nworkers = workers()).rho[1])
    end
    # The charges of the atoms, summed here from the labels.
    function charges(name, mol, basis, h, method)
        g, ρ = density(name, mol, basis, h)
        p = basins(ρ, g, mol; method, nworkers = workers())
        return [mol.atoms[a].Z - sum(ρ[p.labels .== a]) * prod(g.step) for a in eachindex(mol.atoms)]
    end
    spread(x) = maximum(x) - minimum(x)

    # The AO overlaps over the points of each atom, from the AOs at all grid points at once.
    function overlaps(bs, p::BasinPartition)
        n = length(p.grid)
        X = stack(gridpoint(p.grid, i) for i in 1:n)
        b = AOBatch{Float64}(bs.nao, n; derivatives = 0)
        evaluate_aos!(b, bs, X, 1:n, collect(eachindex(bs.shells)))
        φ = zeros(bs.nao, n)
        φ[b.idx[1:b.nφ], :] = ao_values(b)
        return [φ[:, p.labels .== a] * φ[:, p.labels .== a]' .* prod(p.grid.step) for a in 1:p.natoms]
    end
    # The volume where ρ ≥ 0.002 and -∫ρ ln ρ over the points of each atom, `ρ` being the total density.
    function integrals(ρ, p::BasinPartition)
        dv = prod(p.grid.step)
        return [
            (v = ρ[p.labels .== a]; (count(>=(0.002), v) * dv, -sum(x -> x * log(x), v) * dv))
                for a in 1:p.natoms
        ]
    end
    # The oracle's Laplacian on a grid of equal steps, by second differences; 0 on the faces of the grid.
    function difference_laplacian(ρ, g)
        f, lap = reshape(ρ, reverse(g.n)), zeros(reverse(g.n))
        for I in CartesianIndices(map(n -> 2:(n - 1), size(f)))
            near = sum(f[I + d] + f[I - d] for d in (CartesianIndex(1, 0, 0), CartesianIndex(0, 1, 0), CartesianIndex(0, 0, 1)))
            lap[I] = (near - 6 * f[I]) / g.step[1]^2
        end
        return vec(lap)
    end
    # -¼ of the flux of ∇ρ through the face centers `X`, each with the area `A` and the outward normal ±e_a in `normal`.
    flux(P, bs, X, normal, A) = [-normal[m][1] * A[m] * x[normal[m][2]] / 4 for (m, x) in enumerate(eachcol(evaluate_density((P,), bs, X; derivatives = 1, nworkers = workers()).grad[1]))]
    # The Lagrangian of each label 1:natoms, from the six faces of the cell of every one of its points, those within a basin included
    # only where the neighbor has another label.
    function lagrangian(P, bs, p::BasinPartition)
        g = p.grid
        f = zeros(Int, g.n .+ 2)
        f[2:(end - 1), 2:(end - 1), 2:(end - 1)] = permutedims(reshape(p.labels, reverse(g.n)), (3, 2, 1))
        X, normal, A, atom = Vector{Float64}[], Tuple{Int, Int}[], Float64[], Int[]
        for I in CartesianIndices(f), a in 1:3, s in (-1, 1)
            f[I] == 0 && continue
            e = [s * (k == a) for k in 1:3]
            f[I + CartesianIndex(e...)] == f[I] && continue
            push!(X, g.origin .+ (collect(Tuple(I)) .- 2 .+ e ./ 2) .* g.step)
            push!(normal, (s, a))
            push!(A, prod(g.step) / g.step[a])
            push!(atom, f[I])
        end
        v = flux(P, bs, stack(X), normal, A)
        return [sum(v[atom .== a]) for a in 1:p.natoms]
    end
    # -¼ of the flux out of the box of the cells of a grid, from its faces alone.
    function box_flux(P, bs, g)
        X, normal, A = Vector{Float64}[], Tuple{Int, Int}[], Float64[]
        for a in 1:3, s in (-1, 1), c in CartesianIndices(ntuple(k -> k == a ? (1:1) : (1:g.n[k]), 3))
            x = [k == a ? (s == 1 ? g.n[a] - 0.5 : -0.5) : c[k] - 1 for k in 1:3]
            push!(X, g.origin .+ x .* g.step)
            push!(normal, (s, a))
            push!(A, prod(g.step) / g.step[a])
        end
        return sum(flux(P, bs, stack(X), normal, A))
    end
    # The partition with the points of no atom as one more region.
    whole(p::BasinPartition{T}) where {T} = BasinPartition{T}([l == 0 ? p.natoms + 1 : l for l in p.labels], p.grid, p.method, p.natoms + 1)

    # The delocalization matrix of a closed shell of density `P`.
    closed_shell(P, S) = [tr(P * A * P * B) for A in S, B in S]
    # Both sides of λ(A) + ½ Σ δ(A, B) = Σ_σ tr(P_σ S_A P_σ Σ_B S_B) over the atoms, for the raw indices `r` of the spin densities `Ps`, whose overlaps are `S`.
    row_sums(r) = [r.lambda[a] + sum(r.delta[a, b] for b in eachindex(r.lambda) if b != a) / 2 for a in eachindex(r.lambda)]
    traces(Ps, S) = [sum(tr(P * A * P * sum(S)) for P in Ps) for A in S]

    # The end of the ascent to the highest neighbor from point `(i, j, k)` of the array `f`, z fastest in a tie.
    function ascend(f, i, j, k)
        while true
            best = (i, j, k)
            for x in max(1, i - 1):min(size(f, 1), i + 1), y in max(1, j - 1):min(size(f, 2), j + 1), z in max(1, k - 1):min(size(f, 3), k + 1)
                f[x, y, z] > f[best...] && (best = (x, y, z))
            end
            best == (i, j, k) && return best
            i, j, k = best
        end
    end
    # An array over the axes (x, y, z) as a field on the grid, z fastest.
    field(f) = vec(permutedims(f, (3, 2, 1)))
    unit_grid(n) = CubeGrid(zeros(3), ones(3), n)
end

@testitem "basins: brute force" setup = [AnalysisRuns, BasinRuns] begin
    using QuantumEngine.Analysis: grid_partition, gridpoint
    using Random: Xoshiro
    B = BasinRuns
    rng = Xoshiro(5)
    # Waves of random directions and phases on 20³ points, and the same rounded to 0.1, which has many ties.
    waves = [(0.6 .* randn(rng, 3), 2pi * rand(rng)) for _ in 1:12]
    smooth = [sum(sin(k[1] * x + k[2] * y + k[3] * z + a) for (k, a) in waves) for x in 1:20, y in 1:20, z in 1:20]
    g = B.unit_grid((20, 20, 20))
    for f in (smooth, round.(smooth; digits = 1))
        inside = f .>= -1
        r = grid_partition(B.field(f), g, :grid_bader; mask = B.field(inside))
        different = Int[]
        for (i, label) in pairs(r.labels)
            x = Int.(gridpoint(g, i)) .+ 1
            top = inside[x...] ? B.ascend(f, x...) : (0, 0, 0)
            found = label == 0 ? (0, 0, 0) : Tuple(Int.(gridpoint(g, r.maxima[label])) .+ 1)
            top == found || push!(different, i)
        end
        @test isempty(different)
        @test length(r.maxima) > 10 && issorted(r.maxima)
    end
end

# Two equal Gaussians, whose dividing plane is perpendicular to the line between them. The grid is a plane of points.
@testitem "basins: plane" setup = [AnalysisRuns, BasinRuns] begin
    using QuantumEngine.Analysis: CubeGrid, grid_partition, gridpoint
    using LinearAlgebra: dot
    worst = Dict{Tuple{Symbol, Float64}, Float64}()
    # On the grid of unequal steps, 40° is far enough from its axes for an error in the direction to show.
    for (hy, ny, angle) in ((0.05, 121, 4), (0.05, 121, 11), (0.08, 76, 40)), method in (:near_grid, :grid_bader)
        g = CubeGrid([-3.0, -3.0, 0.0], [0.05, hy, 0.05], (121, ny, 1))
        u = [cosd(angle), sind(angle), 0]
        ρ = [exp(-sum(abs2, x - 1.5u)) + exp(-sum(abs2, x + 1.5u)) for x in (gridpoint(g, i) for i in 1:length(g))]
        r = grid_partition(ρ, g, method; mask = trues(length(g)))
        @test length(r.maxima) == 2
        side = [dot(gridpoint(g, i), u) for i in r.maxima]
        wrong = [abs(dot(gridpoint(g, i), u)) for i in 1:length(g) if dot(gridpoint(g, i), u) * side[r.labels[i]] < 0]
        worst[method, hy] = max(get(worst, (method, hy), 0.0), maximum(wrong; init = 0.0) / hy)
    end
    println("basins: plane: farthest wrong point in units of the larger spacing ", worst)
    # Only points next to the plane are on the wrong side; the ascent along the grid errs far from it.
    @test worst[:near_grid, 0.05] <= 1 && worst[:near_grid, 0.08] <= 1
    @test worst[:grid_bader, 0.05] > 2
    # A saddle point, where the gradient is 0: the values rise by 1 over a distance of 1 along x and by 1.5 over
    # 2 along y, so the ascent goes along x, where the slope is larger, to the first of the two maxima.
    f = [-1 -1 1.5 -1 -1; 3 1 0 1 3; -1 -1 1.5 -1 -1]
    r = grid_partition(vec(Float64.(f)), CubeGrid(zeros(3), [1.0, 2.0, 1.0], (5, 3, 1)), :near_grid; mask = trues(15))
    @test r.maxima[r.labels[8]] == 2
end

@testitem "basins: h2" setup = [Fixtures, AnalysisRuns, BasinRuns] begin
    using QuantumEngine.Analysis: BasinPartition, BasinProperties, basins, basin_properties, cube_grid, delocalization_indices, evaluate_density
    mol = Fixtures.h2()
    bs, scf = AnalysisRuns.rhf(:h2, mol, "sto-3g")
    # At this spacing the mirror plane lies between two planes of the grid.
    g = cube_grid(mol; resolution = 10.4 / 103)
    fields = evaluate_density(scf, bs, g; tau = true)
    p = basins(fields.rho[1], g, mol)
    @test p isa BasinPartition{Float64}
    @test p.method === :near_grid && sort!(unique(p.labels)) ⊆ 0:2
    a = basin_properties(fields, p, mol, bs).atoms
    @test a isa Vector{BasinProperties{Float64}}
    @test [x.population for x in a] ≈ [1, 1] atol = 1.0e-3
    @test all(x -> x.charge == 1 - x.population && x.energy == -x.kinetic, a)
    # The basins are mirror images.
    @test a[1].dipole[3] ≈ -a[2].dipole[3] atol = 1.0e-3
    @test abs(a[1].dipole[3]) > 0.01
    @test abs(a[1].quadrupole[1, 1] + a[1].quadrupole[2, 2] + a[1].quadrupole[3, 3]) < 1.0e-12
    r = delocalization_indices(scf, bs, p, [x.population for x in a])
    println("basins: h2: N ", [x.population for x in a], " delta ", r.delta[1, 2])
    @test r.delta[1, 2] ≈ 1 atol = 1.0e-3
    @test r.delta[1, 2] == r.delta[2, 1]
    @test r.delta[1, 1] ≈ 2 * r.lambda[1] atol = 1.0e-3
    @test r.lambda ≈ [0.5, 0.5] atol = 1.0e-3
    @test_throws "analysis: the overlaps of 2 AOs over 2 atoms need 640 bytes, above memory_limit_bytes = 639" delocalization_indices(scf, bs, p; raw = true, memory_limit_bytes = 639)
end

@testitem "basins: lagrangian" setup = [Fixtures, AnalysisRuns, BasinRuns] begin
    using QuantumEngine.Analysis: basin_lagrangian, basins, cube_grid, CubeGrid, evaluate_density
    B = BasinRuns
    mol = Fixtures.h2()
    bs, scf = AnalysisRuns.rhf(:h2, mol, "sto-3g")
    P = scf.density[1]
    # Steps of three sizes, a box that cuts the density, and points of no atom inside it.
    g = CubeGrid([-3.5, -3.0, -3.3], [0.31, 0.42, 0.37], (24, 19, 17))
    p = basins(evaluate_density(scf, bs, g).rho[1], g, mol)
    p.labels[1:40] .= 0
    L = basin_lagrangian(scf, bs, p)
    @test L isa Vector{Float64}
    @test L ≈ B.lagrangian(P, bs, p) rtol = 1.0e-12
    # All regions together have the surface of the box, by Gauss's theorem.
    all_regions = basin_lagrangian(scf, bs, B.whole(p))
    @test all_regions[1:2] == L
    box = B.box_flux(P, bs, g)
    println("basins: lagrangian: ", L, " box ", box, " sum minus box ", sum(all_regions) - box)
    @test sum(all_regions) ≈ box rtol = 1.0e-11
    @test abs(all_regions[3]) > 1.0e-9
    # Two spin densities are added, and the number of workers does not matter.
    @test basin_lagrangian((P / 2, P / 2), bs, p) == L
    @test all(n -> basin_lagrangian(scf, bs, p; nworkers = n) == L, 1:min(4, Threads.nthreads(:default)))
    need = (2 * 2^2 + 5 * 2 * 256) * 8
    @test basin_lagrangian(scf, bs, p; memory_limit_bytes = need) == L
    @test_throws "analysis: the flux of the density of 2 AOs on 1 workers needs $need bytes, above memory_limit_bytes = $(need - 1)" basin_lagrangian(scf, bs, p; memory_limit_bytes = need - 1)
    @test_throws "got 3" basin_lagrangian((P, P, P), bs, p)
    @test_throws "analysis: nworkers must be at least 1, got 0" basin_lagrangian(scf, bs, p; nworkers = 0)
    one = basins(evaluate_density(scf, bs, g).rho[1], g, Molecule(mol.atoms[1:1]))
    @test_throws "analysis: the partition has 1 atoms, but the basis has functions on more" basin_lagrangian(scf, bs, one)
end

# The expected Lagrangians are reference values, RHF/6-31G at 0.15 bohr.
@testitem "basins: lagrangian of water" tags = [:checks] setup = [AnalysisRuns, BasinRuns] begin
    using QuantumEngine.Analysis: basin_lagrangian, basins
    B = BasinRuns
    mol = B.water(1)
    bs, scf = AnalysisRuns.rhf(:water_xz1, mol, "6-31g")
    g, ρ = B.density(:water_xz1, mol, "6-31g", 0.15)
    box = B.box_flux(scf.density[1], bs, g)
    for (method, expected) in ((:near_grid, [-0.015029, 0.006913, 0.008718]), (:grid_bader, [0.111309, -0.05352, -0.057186]))
        p = basins(ρ, g, mol; method, nworkers = B.workers())
        L = basin_lagrangian(scf, bs, p; nworkers = B.workers())
        println("basins: lagrangian of water: ", method, " ", L, " difference ", maximum(abs, L .- expected))
        @test L ≈ B.lagrangian(scf.density[1], bs, p) atol = 1.0e-12
        @test L ≈ expected atol = 1.0e-6
        @test sum(basin_lagrangian(scf, bs, B.whole(p); nworkers = B.workers())) ≈ box atol = 1.0e-12
    end
end

# The dividing plane of N2 against the planes of a grid that moves along the axis. At shift 0 it is midway between two of them.
@testitem "basins: lagrangian of n2" tags = [:checks] setup = [Fixtures, AnalysisRuns, BasinRuns] begin
    using QuantumEngine.Analysis: CubeGrid, basin_lagrangian, basin_properties, basins, evaluate_density
    B = BasinRuns
    mol = Fixtures.n2()
    bs, scf = AnalysisRuns.rhf(:n2, mol, "6-31g")
    h, middle = 0.15, (mol.atoms[1].position + mol.atoms[2].position) / 2
    shifts = [-0.4, -0.2, 0.0, 0.2, 0.4]
    # Half the difference of the two atoms, which leaves out the flux through the box.
    D, dN = zeros(5), zeros(5)
    for (k, s) in enumerate(shifts)
        g = CubeGrid(middle - h * [29.5, 29.5, 39.5 - s], fill(h, 3), (60, 60, 80))
        fields = evaluate_density(scf, bs, g; tau = true, nworkers = B.workers())
        p = basins(fields.rho[1], g, mol; nworkers = B.workers())
        L = basin_lagrangian(scf, bs, p; nworkers = B.workers())
        N = [a.population for a in basin_properties(fields, p, mol, bs; nworkers = B.workers()).atoms]
        println("basins: lagrangian of n2: shift ", s, " h: L ", L, " N ", N)
        D[k], dN[k] = (L[1] - L[2]) / 2, (N[1] - N[2]) / 2
    end
    slope = sum(shifts .* D) / sum(abs2, shifts)
    println("basins: lagrangian of n2: slope ", slope, " per h, largest deviation ", maximum(abs, D .- slope .* shifts))
    @test abs(D[3]) < 1.0e-6
    @test abs(slope) > 0.02
    @test D ≈ slope .* shifts atol = 0.01 * abs(slope)
    # The electrons between the dividing plane and the border on the grid.
    x = -6:0.1:6
    plane = 0.1^2 * sum(evaluate_density(scf, bs, stack([middle + [a, b, 0] for a in x for b in x])).rho[1])
    println("basins: lagrangian of n2: populations ", dN, " electrons per bohr ", plane)
    @test dN ≈ shifts .* h .* plane atol = 5.0e-4
end

# A Ne atom, whose density next to the nucleus is known: the sum over the grid holds other than its 10 electrons.
@testitem "basins: corrected populations" setup = [AnalysisRuns] begin
    using QuantumEngine.Analysis: CubeGrid, basins, basin_properties, elf, elf_basins, evaluate_density
    mol = Molecule([Atom("Ne", [0.02, 0.05, -0.03]), Atom("He@", [0.0, 0, 1])])
    bs, scf = AnalysisRuns.rhf(:ne, mol, "sto-3g")
    g = CubeGrid(fill(-6.0, 3), fill(0.2, 3), (61, 61, 61))
    f = evaluate_density(scf, bs, g; derivatives = 1, tau = true)
    p = basins(f.rho[1], g, mol)
    r, raw = basin_properties(f, p, mol, bs), basin_properties(f, p, mol, bs; raw = true)
    println("basins: corrected populations: ", r.atoms[1].population, " raw ", raw.atoms[1].population, " total ", r.total, " raw ", raw.total)
    @test r.electrons == raw.electrons == 10
    @test raw.total == raw.grid_total == r.grid_total ≈ sum(f.rho[1]) * 0.2^3
    @test abs(raw.total - 10) > 0.1
    @test abs(r.total - 10) < 1.0e-3 && abs(r.atoms[1].population - 10) < 1.0e-3
    # The range of the free atom's density hardly matters.
    corrections = [QuantumEngine.Analysis._integration_errors(mol, bs, g, 1, c)[1] for c in (1.0, 1.5, 2.0)]
    println("basins: corrected populations: corrections ", corrections)
    @test corrections[2] ≈ r.total - raw.total atol = 1.0e-12
    @test all(x -> abs(x - corrections[2]) < 5.0e-4, corrections)
    @test r.atoms[1].charge == 10 - r.atoms[1].population && r.atoms[2].population == 0
    # Everything else is a sum over the grid.
    @test all(s -> getproperty(r.atoms[1], s) == getproperty(raw.atoms[1], s), (:volume, :volume_002, :dipole, :quadrupole, :kinetic, :entropy))
    # The oracle's partition stays as it is, unless asked for.
    q = basins(f.rho[1], g, mol; method = :grid_bader)
    @test basin_properties(f, q, mol, bs).total == raw.total
    @test basin_properties(f, q, mol, bs; raw = false, nworkers = 2).total == r.total
    # The correction of an ELF basin is that of the nucleus in it.
    e, e0 = elf_basins(elf(f), f, g, mol, bs, [0.5, 0]), elf_basins(elf(f), f, g, mol, bs, [0.5, 0]; raw = true)
    @test (e.total, e.grid_total, e.electrons) == (r.total, r.grid_total, 10)
    change = [a.population - b.population for (a, b) in zip(e.basins, e0.basins)]
    @test change ≈ [b.kind === :core ? r.total - raw.total : 0 for b in e.basins] atol = 1.0e-10
    @test count(b -> b.kind === :core, e.basins) == 1 && all(b -> 1 in b.synaptic, e.basins)
    # Too close to the edge of the grid.
    small = CubeGrid(fill(-3.0, 3), fill(0.5, 3), (13, 13, 13))
    f = evaluate_density(scf, bs, small; tau = true)
    @test_throws "analysis: the nucleus of atom 1 is closer than 3.75 bohr to the edge of the grid" basin_properties(f, basins(f.rho[1], small, mol), mol, bs)
end

# The error of the integration alone: the box is so large that no density is outside it.
@testitem "basins: corrected totals" tags = [:checks] setup = [AnalysisRuns, BasinRuns] begin
    using QuantumEngine.Analysis: basins, basin_properties, cube_grid, evaluate_density
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    B = BasinRuns
    # Each molecule with the spacings it is run at: HCl at both, which also tests that the charges do not depend on the spacing.
    molecules = (
        (:hcl, [("Cl", [0.0, 0, 0]), ("H", [0, 0, 1.27])], (0.15, 0.1)),
        (:nah, [("Na", [0.0, 0, 0]), ("H", [0, 0, 1.89])], (0.15,)), (:n2_bohr, [("N", [0.0, 0, 0]), ("N", [0, 0, 2.074 / ANGSTROM_TO_BOHR])], (0.15,)),
        (:water_plane, [("O", [0.0, 0, 0]), ("H", [0.757, 0, 0.586]), ("H", [-0.757, 0, 0.586])], (0.15,)),
    )
    charges = Dict{Symbol, Vector{Float64}}()
    for (name, atoms, hs) in molecules, h in hs
        mol = Molecule([Atom(a, x .* ANGSTROM_TO_BOHR) for (a, x) in atoms])
        bs, scf = AnalysisRuns.rhf(name, mol, "6-31g")
        g = cube_grid(mol; resolution = h, margin = 10)
        f = evaluate_density(scf, bs, g; tau = true, nworkers = B.workers())
        r = basin_properties(f, basins(f.rho[1], g, mol; nworkers = B.workers()), mol, bs; nworkers = B.workers())
        println("basins: corrected totals: ", name, " ", h, " error raw ", r.grid_total - r.electrons, " corrected ", r.total - r.electrons, " charges ", [x.charge for x in r.atoms])
        @test abs(r.total - r.electrons) < 0.01
        # The basins of the two N depend on where the bond midpoint lies in the grid.
        q = get!(charges, name, [x.charge for x in r.atoms])
        name === :n2_bohr || @test [x.charge for x in r.atoms] ≈ q atol = 0.02 norm = v -> maximum(abs, v)
        @test abs(r.grid_total - r.electrons) > 20 * abs(r.total - r.electrons)
    end
end

@testitem "basins: missing electrons" tags = [:checks] setup = [AnalysisRuns, BasinRuns] begin
    using QuantumEngine.Analysis: basins, basin_properties, core_radii, cube_grid, elf, elf_basins, evaluate_density
    using QuantumEngine.IO: Logger
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    nw = BasinRuns.workers()
    mol = Molecule([Atom("Na", [0.0, 0, 0]), Atom("Na", [0, 0, 3.08 * ANGSTROM_TO_BOHR])])
    bs, scf = AnalysisRuns.rhf(:na2, mol, "6-31g")
    # The result, the lines of the warning, and the electrons at the points of the grid.
    function run(margin; method = :near_grid)
        g = cube_grid(mol; resolution = 0.2, margin)
        f = evaluate_density(scf, bs, g; derivatives = 1, tau = true, nworkers = nw)
        out = IOBuffer()
        logger = Logger(out, devnull)
        r = basin_properties(f, basins(f.rho[1], g, mol; method, nworkers = nw), mol, bs; nworkers = nw, logger)
        warning = String(take!(out))
        method === :near_grid && elf_basins(elf(f), f, g, mol, bs, core_radii(mol, bs); nworkers = nw, logger)
        return r, warning, String(take!(out))
    end
    r, warning, elf_warning = run(4.5)
    missing_electrons = 22 - r.total
    println("basins: missing electrons: Na2, margin 4.5: ", missing_electrons, " populations ", [x.population for x in r.atoms])
    @test 0.3 < missing_electrons < 0.4
    held = "holds $(round(r.total; digits = 3)) of the 22 electrons: $(round(missing_electrons; digits = 3)) are missing"
    @test startswith(warning, "⚠ Warning: analysis: the grid $held outside it")
    @test occursin("keyword margin of cube_grid", warning) && count('\n', warning) == 1
    @test elf_warning == warning
    # The box of the oracle has the same margin.
    raw, warning, _ = run(4.5; method = :grid_bader)
    println("basins: missing electrons: Na2, margin 4.5, raw: ", 22 - raw.total)
    @test startswith(warning, "⚠ Warning: analysis: the raw sum over the grid holds $(round(raw.total; digits = 3)) of the 22 electrons: ")
    @test occursin("keyword margin of cube_grid", warning) && occursin("next to the nuclei", warning)
    wide, warning, elf_warning = run(8)
    println("basins: missing electrons: Na2, margin 8: ", 22 - wide.total)
    @test abs(22 - wide.total) < 0.05 && isempty(warning) && isempty(elf_warning)
end

@testitem "basins: orientation" tags = [:checks] setup = [AnalysisRuns, BasinRuns] begin
    B = BasinRuns
    for (k, near, grid) in ((1, 0.0091, 0.109), (2, 0.0054, 0.192))
        q = B.charges(Symbol(:hydronium, k), B.hydronium(k), "6-31g", 0.1, :near_grid)
        o = B.charges(Symbol(:hydronium, k), B.hydronium(k), "6-31g", 0.1, :grid_bader)
        println("basins: orientation ", k, ": near_grid ", round.(q; digits = 4), " spread ", round(B.spread(q[2:4]); digits = 4), "; grid_bader ", round.(o; digits = 4), " spread ", round(B.spread(o[2:4]); digits = 4))
        @test B.spread(q[2:4]) < 0.015
        @test B.spread(o[2:4]) > 0.04
        # Reference values, RHF/6-31G at 0.10 bohr.
        @test B.spread(q[2:4]) ≈ near atol = 1.0e-3
        @test B.spread(o[2:4]) ≈ grid atol = 1.0e-3
    end
end

@testitem "basins: more orientations" tags = [:checks] setup = [AnalysisRuns, BasinRuns] begin
    B = BasinRuns
    for (k, near, grid) in ((3, 0.0074, 0.081), (4, 0.0114, 0.053))
        q = B.charges(Symbol(:hydronium, k), B.hydronium(k), "6-31g", 0.1, :near_grid)
        o = B.charges(Symbol(:hydronium, k), B.hydronium(k), "6-31g", 0.1, :grid_bader)
        println("basins: orientation ", k, ": near_grid ", round.(q; digits = 4), " spread ", round(B.spread(q[2:4]); digits = 4), "; grid_bader ", round.(o; digits = 4), " spread ", round(B.spread(o[2:4]); digits = 4))
        @test B.spread(q[2:4]) < 0.015
        @test B.spread(o[2:4]) > 0.04
        @test B.spread(q[2:4]) ≈ near atol = 1.0e-3
        @test B.spread(o[2:4]) ≈ grid atol = 1.0e-3
    end
end

@testitem "basins: ion" tags = [:checks] setup = [AnalysisRuns, BasinRuns] begin
    B = BasinRuns
    q = sum(B.charges(:hydronium1, B.hydronium(1), "6-31g", 0.1, :near_grid))
    println("basins: ion: total charge ", q)
    @test q ≈ 1 atol = 0.03
end

@testitem "basins: water charges" tags = [:checks] setup = [AnalysisRuns, BasinRuns] begin
    B = BasinRuns
    for (k, h, method, q) in ((1, 0.1, :near_grid, -1.059), (1, 0.15, :near_grid, -1.036), (2, 0.1, :near_grid, -1.036), (1, 0.1, :grid_bader, -0.925))
        c = B.charges(Symbol(:water_xz, k), B.water(k), "6-31g", h, method)
        println("basins: water charges: orientation ", k, " spacing ", h, " ", method, " ", round.(c; digits = 4))
        @test c[1] ≈ q atol = 0.01
    end
end

# The populations and integrals of the oracle's report test/oracle/captured/water_rhf_631g_aimqb.int, with its digits.
@testitem "basins: oracle" tags = [:checks] setup = [AnalysisRuns, BasinRuns] begin
    using QuantumEngine.Analysis: BasinPartition, basin_lagrangian, basins, basin_properties, cube_grid, delocalization_indices, evaluate_density
    B = BasinRuns
    mol = B.water(1)
    bs, scf = AnalysisRuns.rhf(:water_xz1, mol, "6-31g")
    g = cube_grid(mol; resolution = 0.15)
    fields = evaluate_density(scf, bs, g; tau = true, nworkers = B.workers())
    p = basins(fields.rho[1], g, mol; method = :grid_bader)
    a = basin_properties(fields, p, mol, bs).atoms
    r = delocalization_indices(scf, bs, p)
    show_max(name, x, y) = println("basins: oracle: ", name, " largest difference ", maximum(abs, x .- y))
    N = [x.population for x in a]
    show_max("N", N, [8.93468, 0.5361, 0.54847])
    @test N ≈ [8.93468, 0.5361, 0.54847] atol = 1.0e-5
    @test [x.volume for x in a] ≈ [387.7504, 175.2503, 146.1308] atol = 1.0e-4
    @test [x.volume_001 for x in a] ≈ [121.1794, 26.1697, 25.9774] atol = 1.0e-4
    show_max("E", [x.energy for x in a], [-75.37341925, -0.46234421, -0.47288803])
    @test [x.energy for x in a] ≈ [-75.37341925, -0.46234421, -0.47288803] atol = 1.0e-5
    dipole = [-0.006342 0.000077 0.258796; -0.089615 0 -0.116953; 0.076473 0 -0.120543]
    show_max("dipole", reduce(hcat, x.dipole for x in a)', dipole)
    @test reduce(hcat, x.dipole for x in a)' ≈ dipole atol = 2.0e-6
    quadrupole = [1.136814 -1.897908 0.761093 0 -0.031525 0.000069; -0.050546 0.204806 -0.15426 0 0.283589 0; -0.081976 0.213798 -0.131822 0 -0.282613 0]
    Q = reduce(hcat, [x.quadrupole[c, d] for (c, d) in ((1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3))] for x in a)'
    show_max("quadrupole", Q, quadrupole)
    @test Q ≈ quadrupole atol = 5.0e-6
    # The oracle's Lagrangian, -¼∫∇²ρ from second differences of ρ on the grid, over the basins found here.
    lap = B.difference_laplacian(fields.rho[1], g)
    L = [-sum(lap[p.labels .== a]) / 4 * prod(g.step) for a in 1:3]
    show_max("L", L, [1.121608e-1, -5.374845e-2, -5.754705e-2])
    @test L ≈ [1.121608e-1, -5.374845e-2, -5.754705e-2] atol = 1.0e-6
    # The flux of the analytic gradient differs from it by the error of the differences.
    show_max("L by the flux", basin_lagrangian(scf, bs, p), L)
    @test basin_lagrangian(scf, bs, p) ≈ L atol = 1.0e-3 norm = v -> maximum(abs, v)
    # The oracle leaves the points with ρ ≤ 1e-5 out of the overlaps.
    inner = BasinPartition{Float64}([ρ > 1.0e-5 ? l : Int32(0) for (l, ρ) in zip(p.labels, fields.rho[1])], g, p.method, 3)
    show_max("lambda with every point", r.lambda, [8.1442, 0.12317, 0.1287])
    r = delocalization_indices(scf, bs, inner)
    show_max("lambda", r.lambda, [8.1442, 0.12317, 0.1287])
    @test r.lambda ≈ [8.1442, 0.12317, 0.1287] atol = 1.0e-5
    δ = [r.delta[1, 2], r.delta[1, 3], r.delta[2, 3]]
    show_max("delta", δ, [0.80193, 0.81578, 0.02325])
    @test δ ≈ [0.80193, 0.81578, 0.02325] atol = 1.0e-5
end

@testitem "basins: sums" tags = [:checks] setup = [AnalysisRuns, BasinRuns] begin
    using QuantumEngine.Analysis: basins, basin_properties, cube_grid, delocalization_indices, evaluate_density
    using LinearAlgebra: tr
    B = BasinRuns
    mol = B.water(1)
    bs, scf = AnalysisRuns.rhf(:water_xz1, mol, "6-31g")
    g = cube_grid(mol; resolution = 0.15)
    fields = evaluate_density(scf, bs, g; tau = true, nworkers = B.workers())
    ρ = fields.rho[1]
    p = basins(ρ, g, mol)
    @test (p.labels .> 0) == (ρ .>= 1.0e-6)
    a = basin_properties(fields, p, mol, bs; raw = true).atoms
    N = [x.population for x in a]
    expected = B.integrals(ρ, p)
    for (k, name) in enumerate((:volume_002, :entropy))
        x, y = getproperty.(a, name), getindex.(expected, k)
        println("basins: sums: ", name, " ", x, " difference ", maximum(abs, x .- y))
        @test x ≈ y rtol = 1.0e-10
    end
    @test all(x -> 0 < x.volume_002 < x.volume_001 < x.volume, a)
    @test sum(N) ≈ sum(ρ[p.labels .> 0]) * prod(g.step) rtol = 1.0e-12
    r = delocalization_indices(scf, bs, p; raw = true)
    S = B.overlaps(bs, p)
    P = scf.density[1] ./ 2
    left, right = B.row_sums(r), B.traces((P, P), S)
    println("basins: sums: identity ", maximum(abs.(left .- right) ./ right), " minus N ", left .- N)
    @test left ≈ right rtol = 1.0e-12
    @test r.delta ≈ B.closed_shell(scf.density[1], S) rtol = 1.0e-12
    # The population minus the integration error, which is that of the core for the oxygen atom.
    @test left[2:3] ≈ N[2:3] atol = 1.0e-4
    @test left[1] ≈ N[1] atol = 0.03
    # The integrals do not depend on the number of workers or on the run.
    for n in 1:min(4, Threads.nthreads(:default)), method in (:near_grid, :grid_bader)
        q = basins(ρ, g, mol; method, nworkers = n)
        @test q.labels == basins(ρ, g, mol; method).labels
        @test delocalization_indices(scf, bs, p; raw = true, nworkers = n) == r
    end
end

@testitem "basins: uhf" tags = [:checks] setup = [Fixtures, AnalysisRuns, BasinRuns] begin
    using QuantumEngine.Analysis: basins, basin_properties, cube_grid, delocalization_indices, evaluate_density
    B = BasinRuns
    # The spin densities of O2, each as half of a closed shell of density 2 P_σ.
    mol = Fixtures.o2_triplet()
    bs, scf = AnalysisRuns.uhf(:o2, mol, "6-31g")
    g = cube_grid(mol; resolution = 0.3)
    fields = evaluate_density(scf, bs, g; tau = true)
    p = basins(fields.rho[1] .+ fields.rho[2], g, mol)
    r = delocalization_indices(scf, bs, p; raw = true)
    S = B.overlaps(bs, p)
    expected = (B.closed_shell(2 .* scf.density[1], S) .+ B.closed_shell(2 .* scf.density[2], S)) ./ 2
    @test r.delta ≈ expected rtol = 1.0e-12
    @test r.lambda ≈ [expected[1, 1], expected[2, 2]] ./ 2 rtol = 1.0e-12
    # The total density alone gives another index.
    @test !isapprox(r.delta[1, 2], B.closed_shell(scf.density[1] .+ scf.density[2], S)[1, 2]; rtol = 1.0e-2)
    a = basin_properties(fields, p, mol, bs; raw = true).atoms
    expected = B.integrals(fields.rho[1] .+ fields.rho[2], p)
    @test [x.entropy for x in a] ≈ [x[2] for x in expected] rtol = 1.0e-10
    N = [x.population for x in a]
    @test N ≈ [sum((fields.rho[1] .+ fields.rho[2])[p.labels .== a]) * prod(g.step) for a in 1:2] rtol = 1.0e-12
    # A closed shell run as an open one.
    mol = Fixtures.h2()
    g = cube_grid(mol; resolution = 0.3)
    bs, closed = AnalysisRuns.rhf(:h2, mol, "sto-3g")
    _, open = AnalysisRuns.uhf(:h2, mol, "sto-3g")
    p = basins(evaluate_density(closed, bs, g).rho[1], g, mol)
    @test delocalization_indices(open, bs, p; raw = true).delta ≈ delocalization_indices(closed, bs, p; raw = true).delta atol = 1.0e-8
end

@testitem "basins: one determinant" tags = [:checks] setup = [Fixtures, AnalysisRuns, BasinRuns] begin
    using QuantumEngine.Analysis: basins, basin_properties, cube_grid, delocalization_indices, evaluate_density
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.SCF: HartreeFock, KohnSham, PackedJK, RestrictedReference, SCFOptions, UnrestrictedReference, run_scf
    B = BasinRuns
    o2, water = Fixtures.o2_triplet(), B.water(1)
    options = SCFOptions(energy_tol = 1.0e-10)
    pbe(mol, ref) = (bs = build_basis(mol, "6-31g"); (bs, run_scf(ref, mol, bs, KohnSham(resolve_functional(Val(:pbe), Float64), PackedJK()); options)))
    for (name, mol, (bs, scf)) in (
            ("rhf", water, AnalysisRuns.rhf(:water_xz1, water, "6-31g")), ("uhf", o2, AnalysisRuns.uhf(:o2, o2, "6-31g")),
            ("rohf", o2, AnalysisRuns.rohf(:o2, o2, "6-31g")), ("rks", water, pbe(water, RestrictedReference())), ("uks", o2, pbe(o2, UnrestrictedReference())),
        )
        g = cube_grid(mol; resolution = 0.3)
        fields = evaluate_density(scf, bs, g; tau = true)
        p = basins(reduce(+, fields.rho), g, mol)
        r = delocalization_indices(scf, bs, p; raw = true)
        Ps = length(scf.density) == 1 ? (scf.density[1] ./ 2, scf.density[1] ./ 2) : scf.density
        left, right = B.row_sums(r), B.traces(Ps, B.overlaps(bs, p))
        N = [x.population for x in basin_properties(fields, p, mol, bs).atoms]
        c = delocalization_indices(scf, bs, p, N)
        println("basins: one determinant: ", name, " identity ", maximum(abs.(left .- right)), " lambda raw ", r.lambda, " corrected ", c.lambda)
        @test left ≈ right atol = 1.0e-12 rtol = 0 norm = v -> maximum(abs, v)
        @test c.delta == r.delta
        @test B.row_sums(c) ≈ N atol = 1.0e-12 rtol = 0
    end
    # Fractional occupations are not those of one determinant.
    h2 = Fixtures.h2()
    bs = build_basis(h2, "sto-3g")
    scf = run_scf(RestrictedReference(), h2, bs, HartreeFock(PackedJK()); options = SCFOptions(smearing = :fermi_dirac, smearing_width = 0.2))
    p = basins(evaluate_density(scf, bs, cube_grid(h2; resolution = 0.3)).rho[1], cube_grid(h2; resolution = 0.3), h2)
    @test_throws "pass raw = true" delocalization_indices(scf, bs, p, [1.0, 1.0])
    @test all(>(0), delocalization_indices(scf, bs, p; raw = true).lambda)
end

@testitem "basins: localization index" tags = [:checks] setup = [AnalysisRuns, BasinRuns] begin
    using QuantumEngine.Analysis: basins, basin_properties, cube_grid, delocalization_indices, evaluate_density
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    n = BasinRuns.workers()
    s, c = 1.34 .* sincosd(46)
    # The raw index of the heavy atom is 71.5, 23.0 and 16.6 for Cl and 25.8, 16.0 and 14.7 for S.
    for (name, atoms, low, high, hs) in (
                (:hcl, [("Cl", [0.0, 0, 0]), ("H", [0, 0, 1.27])], 16.63, 16.65, (0.15, 0.1)),
                (:h2s, [("S", [0.0, 0, 0]), ("H", [s, 0, c]), ("H", [-s, 0, c])], 14.77, 14.78, (0.15,)),
            ), h in hs
        mol = Molecule([Atom(a, x .* ANGSTROM_TO_BOHR) for (a, x) in atoms])
        bs, scf = AnalysisRuns.rhf(name, mol, "6-31g")
        g = cube_grid(mol; resolution = h)
        fields = evaluate_density(scf, bs, g; tau = true, nworkers = n)
        p = basins(fields.rho[1], g, mol; nworkers = n)
        N = [x.population for x in basin_properties(fields, p, mol, bs; nworkers = n).atoms]
        r = delocalization_indices(scf, bs, p, N; nworkers = n)
        println("basins: localization index: ", name, " ", h, " lambda ", r.lambda, " delta ", r.delta[1, 2], " raw ", r.delta[1, 1] / 2, " N ", N)
        @test low <= round(r.lambda[1]; digits = 2) <= high
    end
end

@testitem "basins: any field" tags = [:checks] setup = [AnalysisRuns, BasinRuns] begin
    using QuantumEngine.Analysis: grid_partition
    B = BasinRuns
    n = (6, 5, 4)
    g = B.unit_grid(n)
    all_points = trues(length(g))
    for method in (:near_grid, :grid_bader)
        # A linear field climbs along the edges of the box to its corner; its negative to the opposite one.
        slope = B.field([x + 2.0y + 0.3z for x in 1:6, y in 1:5, z in 1:4])
        @test grid_partition(slope, g, method; mask = all_points).maxima == [length(g)]
        @test grid_partition(-slope, g, method; mask = all_points).maxima == [1]
        # A point outside the mask is a wall: the ascent ends below it.
        r = grid_partition(slope, g, method; mask = slope .<= 9)
        @test (r.labels .== 0) == (slope .> 9)
        @test all(i -> slope[i] <= 9, r.maxima)
        # Every point of a constant field is a maximum, and rounding errors end every ascent.
        @test grid_partition(fill(2.0, length(g)), g, method; mask = all_points).labels == 1:length(g)
        noise = [1.0 + (i * 7 % 5) * eps() for i in 1:length(g)]
        @test all(>(0), grid_partition(noise, g, method; mask = all_points).labels)
        # The near-grid method takes differences this small for equal values.
        method === :near_grid && @test grid_partition(noise, g, method; mask = all_points).labels == 1:length(g)
        # Values whose differences underflow or overflow.
        for scale in (1.0e-320, 1.0e308 / 20)
            @test grid_partition(slope .* scale, g, method; mask = all_points).maxima ⊇ [length(g)]
        end
        r = grid_partition(slope, g, method; mask = falses(length(g)))
        @test isempty(r.maxima) && all(iszero, r.labels)
        r = grid_partition(Float32.(slope), g, method; mask = all_points)
        @test r.labels isa Vector{Int32} && r.maxima == [length(g)]
        # A view of another array with the values.
        @test grid_partition(view([0.0; slope], 2:(length(g) + 1)), g, method; mask = all_points).maxima == [length(g)]
        @test_throws "analysis: the field has 3 entries, but the grid has 120 points" grid_partition(zeros(3), g, method; mask = all_points)
        @test_throws "analysis: the mask has 3 entries, but the grid has 120 points" grid_partition(slope, g, method; mask = trues(3))
        @test_throws "analysis: the field of a partition must be finite" grid_partition(fill(NaN, 120), g, method; mask = all_points)
        @test_throws "analysis: nworkers must be at least 1, got 0" grid_partition(slope, g, method; mask = all_points, nworkers = 0)
    end
    @test_throws "analysis: the partition method must be :near_grid or :grid_bader, got :weight" grid_partition(zeros(120), g, :weight; mask = all_points)
end

@testitem "basins: atoms without points" setup = [Fixtures, AnalysisRuns, BasinRuns] begin
    using QuantumEngine.SCF: SCFResult
    using QuantumEngine.Analysis: basins, basin_properties, cube_grid, delocalization_indices, evaluate_density
    h2 = Fixtures.h2()
    # A ghost at one nucleus, before it in the molecule, and an atom far outside the grid.
    mol = Molecule([Atom("H@", h2.atoms[1].position); h2.atoms; Atom("He", [0.0, 0, 40])])
    bs, scf = AnalysisRuns.rhf(:h2, h2, "sto-3g")
    g = cube_grid(h2; resolution = 0.3)
    fields = evaluate_density(scf, bs, g; tau = true)
    p = basins(fields.rho[1], g, mol)
    @test sort!(unique(p.labels)) == [0, 2, 3] || sort!(unique(p.labels)) == [2, 3]
    # The basis numbers the atoms of `h2`, so only the sums over the grid can be had for `mol`.
    a = basin_properties(fields, p, mol, bs; raw = true).atoms
    @test [x.population for x in a[[1, 4]]] == [0, 0] && [x.charge for x in a[[1, 4]]] == [0, 2]
    @test a[1].dipole == zeros(3) && a[4].entropy == 0
    raw = delocalization_indices(scf, bs, p; raw = true)
    q = basins(fields.rho[1], g, h2)
    N = [0; [x.population for x in basin_properties(fields, q, h2, bs).atoms]; 0]
    r = delocalization_indices(scf, bs, p, N)
    @test r.delta == raw.delta && raw.lambda == [raw.delta[k, k] / 2 for k in 1:4]
    @test r.lambda[[1, 4]] == raw.lambda[[1, 4]] == [0, 0] && all(iszero, r.delta[[1, 4], :])
    @test r.lambda[2:3] ≈ [N[2], N[3]] .- r.delta[2, 3] / 2 rtol = 1.0e-14
    @test r.lambda[2:3] ≈ [0.5, 0.5] atol = 0.1
    @test_throws "analysis: the localization index needs the corrected populations of basin_properties, one per atom, as the fourth argument, or raw = true" delocalization_indices(scf, bs, p)
    @test_throws "analysis: the raw localization index takes no populations" delocalization_indices(scf, bs, p, N; raw = true)
    @test_throws "analysis: the partition is one into 4 atoms, but there are 2 populations" delocalization_indices(scf, bs, p, N[2:3])
    @test_throws "but the density has 2 electrons" delocalization_indices(scf, bs, p, [x.charge for x in a] .* 2)
    # A box too small for the density leaves out electrons.
    @test delocalization_indices(scf, bs, p, 0.7 .* N).lambda[2:3] ≈ 0.7 .* N[2:3] .- r.delta[2, 3] / 2 rtol = 1.0e-14
    # Occupations `n`, `2 - n` of a closed shell: one determinant only as far as `n` is a rounding error.
    occupied(n) = SCFResult(
        scf.reference, scf.energy, scf.iterations, scf.density, scf.fock, scf.mo_coefficients, scf.mo_energies, ([2 - n, n],),
        scf.n_alpha, scf.n_beta, scf.energy_components, scf.history,
    )
    @test delocalization_indices(occupied(1.0e-9), bs, p, N) == r
    @test_throws "one holds 1.9 electrons of 2.0; pass raw = true" delocalization_indices(occupied(0.1), bs, p, N)
    @test delocalization_indices(occupied(0.1), bs, p; raw = true) == raw
    @test r.delta[2:3, 2:3] == delocalization_indices(scf, bs, q; raw = true).delta
    @test_throws "analysis: a partition into atoms needs a molecule with at least one nucleus" basins(fields.rho[1], g, Molecule([Atom("H@", [0.0, 0, 0])]))
    @test_throws "analysis: the partition is one into 4 atoms, but the molecule has 2" basin_properties(fields, p, h2, bs)
    @test_throws "tau = true" basin_properties(evaluate_density(scf, bs, g), q, h2, bs)
    other = cube_grid(h2; resolution = 0.35)
    @test_throws "but the partition has $(length(g))" basin_properties(evaluate_density(scf, bs, other; tau = true), q, h2, bs)
    @test_throws "is not the one that was partitioned" basin_properties(evaluate_density((scf.density[1] ./ 1.0e4,), bs, g; tau = true), q, h2, bs)
    one = basins(fields.rho[1], g, Molecule(h2.atoms[1:1]))
    @test_throws "analysis: the partition has 1 atoms, but the basis has functions on more" delocalization_indices(scf, bs, one; raw = true)
    @test_throws "analysis: a partition needs one label per grid point, got 2 for" typeof(q)(q.labels[1:2], g, :near_grid, 2)
end
