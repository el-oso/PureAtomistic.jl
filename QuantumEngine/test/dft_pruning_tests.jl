# Pruned atomic grids of `DFT`: the NWChem default schedule.

@testmodule PruningCheck begin
    using QuantumEngine

    const DIR = joinpath(pkgdir(QuantumEngine), "test", "reference", "dft", "outputs")

    # The "key value" lines of NWChem's `default_atom_<el>_pbe.shells` (the Lebedev index NWChem gave each
    # radial shell) and `.radial` (the shell radius in bohr), by shell number.
    function table(el, ext)
        out = Dict{Int, Float64}()
        for line in eachline(joinpath(DIR, "default_atom_$(el)_pbe.$ext"))
            a, b = split(line)
            out[parse(Int, a)] = parse(Float64, b)
        end
        return out
    end

    # (element, atomic number, NWChem's printed shell count, point count of its printed shell rules)
    const ATOMS = (("h", 1, 45, 10302), ("c", 6, 49, 9662), ("o", 8, 49, 9362))
end

@testitem "pruning: nwchem point counts" setup = [PruningCheck] begin
    using QuantumEngine.DFT: DFT, pruned_order, nwchem_default
    # NWChem 7.3.1's default grid (medium: 434 points at the valence shells) for a single atom, with
    # `print debug griddebug quadrature` (test/reference/dft/atoms.sh): the radial nodes and the Lebedev
    # index NWChem assigned to each radial shell. The schedule at NWChem's own radial nodes gives the
    # same rule on every shell, and so the same point count per atom.
    scheme = nwchem_default()
    for (el, Z, nshell, npoints) in PruningCheck.ATOMS
        idx = PruningCheck.table(el, "shells")
        r = PruningCheck.table(el, "radial")
        @test length(idx) == length(r) == nshell
        @test sum(DFT.NWCHEM_LEBEDEV[Int(idx[s])] for s in keys(idx)) == npoints
        bad_shells = [s for s in keys(idx) if pruned_order(scheme, Z, r[s], 434) != DFT.NWCHEM_LEBEDEV[Int(idx[s])]]
        @test isempty(bad_shells)
        @test sum(pruned_order(scheme, Z, r[s], 434) for s in keys(r)) == npoints
    end
end

@testitem "pruning: schedule" begin
    using QuantumEngine.DFT: DFT, AtomicGridSpec, pruned_order, nwchem_default
    scheme = nwchem_default()
    # One radius inside each of the five regions of an element of each series, in units of R.
    bad_regions = Tuple{Int,Int}[]
    bad_boundary = Tuple{Int,Int}[]
    for (Z, cuts) in (
            (1, (0.25, 0.5, 1.0, 4.5)), (2, (0.25, 0.5, 1.0, 4.5)), (3, (0.1667, 0.5, 0.9, 3.5)), (8, (0.1667, 0.5, 0.9, 3.5)),
            (10, (0.1667, 0.5, 0.9, 3.5)), (11, (0.1, 0.4, 0.8, 2.5)), (14, (0.1, 0.4, 0.8, 2.5)),
        )
        R = DFT.NWCHEM_BRAGG_SLATER[Z] * DFT.NWCHEM_ANGSTROM_TO_BOHR
        mid = (0.5 * cuts[1], 0.5 * (cuts[1] + cuts[2]), 0.5 * (cuts[2] + cuts[3]), 0.5 * (cuts[3] + cuts[4]), 2 * cuts[4])
        for (parent, expected) in ((434, (50, 86, 350, 434, 350)), (590, (50, 86, 434, 590, 434)), (110, (50, 86, 86, 110, 86)))
            [pruned_order(scheme, Z, f * R, parent) for f in mid] == collect(expected) || push!(bad_regions, (Z, parent))
        end
        # The boundaries belong to the outer region: r = r_k R is already in region k + 1.
        [pruned_order(scheme, Z, cuts[k] * R, 434) for k in 1:4] == [86, 350, 434, 350] || push!(bad_boundary, (Z, 434))
    end
    @test isempty(bad_regions)
    @test isempty(bad_boundary)
    # The series differ in their inner radius: at 0.2 R the first series (Z ≤ 2, r₁ = 0.25 R) is still in
    # the 50-point region and the later series (r₁ = 0.1667 R and 0.1 R) are not; at 0.15 R the second
    # series (Z = 3 to 10) is in it and the third is not.
    @test all(((1, 50), (2, 50), (3, 86), (10, 86), (11, 86), (36, 86))) do (Z, expected)
        pruned_order(scheme, Z, 0.2 * DFT.NWCHEM_BRAGG_SLATER[Z] * DFT.NWCHEM_ANGSTROM_TO_BOHR, 434) == expected
    end
    @test all(((3, 50), (8, 50), (10, 50), (11, 86), (18, 86))) do (Z, expected)
        pruned_order(scheme, Z, 0.15 * DFT.NWCHEM_BRAGG_SLATER[Z] * DFT.NWCHEM_ANGSTROM_TO_BOHR, 434) == expected
    end
    # The pruned schedule of an index-2 rule has two values and index 1 is never pruned.
    @test pruned_order(scheme, 1, 0.1, 50) == 38 && pruned_order(scheme, 1, 1.0, 50) == 50
    @test pruned_order(scheme, 1, 100.0, 50) == 38 && pruned_order(scheme, 1, 1.0, 38) == 38
    # A pruned spec checks that the table has every rule the schedule can use.
    @test AtomicGridSpec(75, 434; pruning = scheme).pruning == scheme
    @test isnothing(AtomicGridSpec(75, 434).pruning)
    @test_throws "dft: no Lebedev rule with 266 points" AtomicGridSpec(75, 302; pruning = scheme)
    @test AtomicGridSpec(75, 50; pruning = scheme).pruning == scheme
    @test AtomicGridSpec(75, 38; pruning = scheme).pruning == scheme
    @test_throws "dft: pruning has no schedule for a Lebedev rule of 100 points" AtomicGridSpec(75, 100; pruning = scheme)
    @test_throws "dft: pruning has no schedule for a Lebedev rule of 100 points" pruned_order(scheme, 1, 1.0, 100)
    @test_throws "dft: pruning has no Bragg-Slater radius for element 37" pruned_order(scheme, 37, 1.0, 434)
    @test_throws "dft: pruning has no Bragg-Slater radius for element 0" pruned_order(scheme, 0, 1.0, 434)
end

@testitem "pruning: point counts on Mura-Knowles shells" begin
    using QuantumEngine.DFT: DFT, pruned_order, nwchem_default, mura_knowles_radial, BRAGG_SLATER
    # The grid's own radial nodes (r_mk = 5 R, 75 shells) are not NWChem's, so its counts differ from
    # NWChem's printed 10302, 9662 and 9362 points; these are the counts of the schedule on them.
    scheme = nwchem_default()
    # The unpruned grid has 75 × 434 = 32550 points per atom.
    for (Z, expected) in ((1, 18066), (6, 18042), (8, 18306))
        r, _ = mura_knowles_radial(75, 5 * BRAGG_SLATER[Z])
        @test sum(pruned_order(scheme, Z, x, 434) for x in r) == expected
    end
end

@testitem "pruning: unpruned unchanged" begin
    using QuantumEngine: build_basis, Atom, Molecule
    using QuantumEngine.DFT: build_grid, AtomicGridSpec, lebedev_rule, mura_knowles_radial, BRAGG_SLATER
    # A single atom at the origin has Becke weight exactly 1 everywhere, so its unpruned grid is the radial
    # times the angular rule: the points and weights of `build_grid` equal those of the product exactly,
    # as sets, and a spec with `pruning = nothing` is the spec without the keyword.
    mol = Molecule([Atom("O", [0.0, 0.0, 0.0])])
    bs = build_basis(mol, "6-31g")
    g = build_grid(mol, bs, AtomicGridSpec(30, 110))
    @test g == build_grid(mol, bs, AtomicGridSpec(30, 110; pruning = nothing))
    r, wr = mura_knowles_radial(30, 5 * BRAGG_SLATER[8])
    ang, wa = lebedev_rule(110, Float64)
    expected = [(r[i] * ang[1, j], r[i] * ang[2, j], r[i] * ang[3, j], 4 * π * wr[i] * wa[j]) for i in eachindex(r) for j in eachindex(wa)]
    got = [(g.points[1, p], g.points[2, p], g.points[3, p], g.weights[p]) for p in axes(g.points, 2)]
    @test sort(got) == sort(expected)
end

@testitem "pruning: weights" setup = [Fixtures, DensityCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, AtomicGridSpec, nwchem_default, BeckeWorkspace, becke_weights!
    using QuantumEngine.SCF: total_density
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    spec = AtomicGridSpec(75, 434; pruning = nwchem_default())
    g = build_grid(mol, bs, spec)
    full = build_grid(mol, bs, AtomicGridSpec(75, 434))
    @test size(g.points, 2) < size(full.points, 2)
    # The Becke weights of the pruned points still sum to 1 over the atoms.
    ws = BeckeWorkspace(mol)
    pts = g.points[:, 1:37:end]
    w = zeros(3, size(pts, 2))
    becke_weights!(w, mol, pts, ws)
    @test maximum(abs, vec(sum(w; dims = 1)) .- 1) <= 1.0e-14
    # ∫ρ of the converged Hartree-Fock density of water: the error of the pruned grid against the
    # electron count, next to that of the unpruned grid with the same radial and full angular rule.
    P = total_density(DensityCheck.rhf(mol, "6-31g"))
    err = DensityCheck.integrate(mol, bs, spec, P) - 10
    err_full = DensityCheck.integrate(mol, bs, AtomicGridSpec(75, 434), P) - 10
    # Measured ∫ρ - 10: -1.6457e-7 unpruned and -1.6448e-7 pruned (the L434 rule's error on the
    # neighbouring atoms' grids), differing by 8.7e-11; bounds 2e-7 and 1e-9.
    @test abs(err_full) <= 2.0e-7
    @test abs(err) <= 2.0e-7
    @test abs(err - err_full) <= 1.0e-9
end

@testitem "pruning: generic indexing" begin
    using QuantumEngine.DFT: pruned_order, nwchem_default, mura_knowles_radial
    using OffsetArrays: OffsetArray
    r, _ = mura_knowles_radial(40, 3.0)
    o = OffsetArray(r, -5:34)
    scheme = nwchem_default()
    orders = [pruned_order(scheme, 6, x, 434) for x in o]
    @test axes(orders) == axes(o)
    @test collect(orders) == [pruned_order(scheme, 6, x, 434) for x in r]
end

@testitem "pruning: strict signatures" tags = [:checks] begin
    using QuantumEngine.DFT: DFT, PruningScheme, nwchem_default, pruned_order
    using StrictModeTest: test_signatures
    sigs = Any[
        (nwchem_default, ()), (pruned_order, (PruningScheme, Int, Float64, Int)), (pruned_order, (PruningScheme, Int, Float32, Int)),
        (DFT._pruning_orders, (PruningScheme, Int)), (DFT.check_pruning, (PruningScheme, Int)), (DFT._nwchem_index, (Int,)),
        (DFT._shell_orders, (DFT.AtomicGridSpec, Int, Vector{Float64})),
        (==, (DFT.ShellPartition, DFT.ShellPartition)), (==, (DFT.AtomicGridSpec, DFT.AtomicGridSpec)),
        (hash, (DFT.ShellPartition, UInt)), (hash, (DFT.AtomicGridSpec, UInt)),
        (DFT.check_pruning, (DFT.ShellPartition, Int)), (DFT.check_partition, (DFT.ShellPartition, Int)),
        (DFT.ShellPartition, (Symbol, Vector{Tuple{Int, Int}})), (DFT._sg_table, (Vector{DFT.SGRow},)),
        (DFT._sg_like, (Dict{Int, Tuple{Float64, Vector{Tuple{Int, Int}}}}, Symbol, Int, Int, Int)),
        (DFT.sg2_like, (Int,)), (DFT.sg3_like, (Int,)), (DFT.sg2_like_specs, ()), (DFT.sg3_like_specs, ()),
    ]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

@testmodule SGLike begin
    # Table 1 of Dasgupta & Herbert, J. Comput. Chem. 38, 869 (2017), for the rows whose partition adds up
    # to the printed number of points: element => (printed total, a). The rows of Si (SG-2) and Mg (SG-3)
    # do not add up to their printed totals and are left out.
    const SG2 = Dict(
        1 => (7094, 2.6), 3 => (7466, 3.2), 11 => (7466, 3.2), 4 => (7466, 2.4), 12 => (7466, 2.4), 5 => (7790, 2.4), 6 => (7790, 2.2),
        7 => (7370, 2.2), 8 => (8574, 2.2), 9 => (8834, 2.2), 13 => (8342, 2.5), 15 => (8142, 2.5), 16 => (8142, 2.5), 17 => (8834, 2.5),
    )
    const SG3 = Dict(
        1 => (16710, 2.7), 3 => (16630, 3.0), 11 => (16630, 3.2), 4 => (17046, 2.4), 13 => (17046, 2.6), 5 => (17334, 2.4), 14 => (17334, 2.8),
        6 => (17674, 2.4), 7 => (18286, 2.4), 8 => (18946, 2.6), 9 => (19274, 2.1), 17 => (19274, 2.6), 15 => (19658, 2.4), 16 => (19658, 2.4),
    )
end

@testitem "pruning: sg-like partitions" setup = [SGLike] begin
    using QuantumEngine.DFT: DFT, sg2_like, sg3_like, sg2_like_specs, sg3_like_specs, AtomicGridSpec, DE2Radial
    for (f, specs, tab, n, parent) in ((sg2_like, sg2_like_specs(), SGLike.SG2, 75, 302), (sg3_like, sg3_like_specs(), SGLike.SG3, 99, 590))
        @test sort(collect(keys(specs))) == collect(1:36)
        bad_spec, bad_shape, bad_length, bad_total, bad_max, bad_radial, bad_name, bad_unpruned, bad_bare = ntuple(_ -> Int[], 9)
        for Z in 1:36
            specs[Z] == f(Z) || push!(bad_spec, Z)
            spec = f(Z)
            if haskey(tab, Z)
                total, a = tab[Z]
                (spec.nradial == n && spec.lebedev_order == parent) || push!(bad_shape, Z)
                length(spec.pruning.orders) == n || push!(bad_length, Z)
                sum(spec.pruning.orders) == total || push!(bad_total, Z)
                maximum(spec.pruning.orders) == parent || push!(bad_max, Z)
                spec.radial == DE2Radial(n, a) || push!(bad_radial, Z)
                spec.pruning.name == (n == 75 ? :sg2_like : :sg3_like) || push!(bad_name, Z)
            else
                # An element without a resolved row has the unpruned Mura-Knowles grid.
                spec == AtomicGridSpec(n, parent) || push!(bad_unpruned, Z)
                (isnothing(spec.pruning) && isnothing(spec.radial)) || push!(bad_bare, Z)
            end
        end
        @test isempty(bad_spec)
        @test isempty(bad_shape)
        @test isempty(bad_length)
        @test isempty(bad_total)
        @test isempty(bad_max)
        @test isempty(bad_radial)
        @test isempty(bad_name)
        @test isempty(bad_unpruned)
        @test isempty(bad_bare)
    end
end

@testitem "pruning: sg-like fractions" setup = [SGLike] begin
    using QuantumEngine.DFT: sg2_like, sg3_like
    # The share of the (75, 302) and (99, 590) parents kept, over the tabulated elements. The paper's
    # figures are 34% and 30%; measured here: SG-2-like 34.93% (31.3% to 39.0% per element) and SG-3-like
    # 30.84% (28.5% to 33.7%). Bounds: the mean within one percentage point of the paper's figure.
    for (f, tab, n, parent, paper) in ((sg2_like, SGLike.SG2, 75, 302, 0.34), (sg3_like, SGLike.SG3, 99, 590, 0.3))
        fr = [sum(f(Z).pruning.orders) / (n * parent) for Z in sort(collect(keys(tab)))]
        @test abs(sum(fr) / length(fr) - paper) <= 0.01
        @test all(x -> paper - 0.03 <= x <= paper + 0.06, fr)
    end
end

@testitem "pruning: shell partition" begin
    using QuantumEngine.DFT: AtomicGridSpec, ShellPartition
    part = ShellPartition(:part, ((110, 3), (302, 2)))
    @test part.orders == [110, 110, 110, 302, 302]
    @test AtomicGridSpec(5, 302; pruning = part).pruning == part
    @test_throws "dft: the shell partition part has 5 shells but the grid has 6 radial shells" AtomicGridSpec(6, 302; pruning = part)
    @test_throws "dft: the shell partition part has the largest rule 302, not 590" AtomicGridSpec(5, 590; pruning = part)
    @test_throws "dft: no Lebedev rule with 100 points" AtomicGridSpec(3, 100; pruning = ShellPartition(:q, ((100, 3),)))
end

@testitem "pruning: sg-like weights" setup = [Fixtures, DensityCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, AtomicGridSpec, sg2_like_specs, sg3_like_specs, BeckeWorkspace, becke_weights!
    using QuantumEngine.SCF: total_density
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    P = total_density(DensityCheck.rhf(mol, "6-31g"))
    ws = BeckeWorkspace(mol)
    # Points kept (of 3 atoms' parent grids), and ∫ρ - 10 of the converged HF/6-31G density of water.
    # Measured: SG-2-like 21876 points, 8.66e-6; SG-3-like 50086 points, -1.66e-5; the unpruned
    # Mura-Knowles (75, 302) grid keeps 67516 points with 3.8e-7 and (99, 590) 173726 with 4.0e-8.
    for (specs, npts, bound) in ((sg2_like_specs(), 21876, 1.0e-5), (sg3_like_specs(), 50086, 1.8e-5))
        g = build_grid(mol, bs, specs)
        @test size(g.points, 2) == npts
        pts = g.points[:, 1:37:end]
        w = zeros(3, size(pts, 2))
        becke_weights!(w, mol, pts, ws)
        @test maximum(abs, vec(sum(w; dims = 1)) .- 1) <= 1.0e-14
        @test abs(DensityCheck.integrate(mol, bs, specs, P) - 10) <= bound
    end
end

# No pruning scheme meets the 1e-6 Eh energy criterion on the whole reference set (docs/src/dft.md,
# "Energy errors"), so none is exported as a named option; the types a spec holds and the schedule function stay.
@testitem "pruning: no scheme is a named option" begin
    using QuantumEngine.DFT: DFT
    exported = names(DFT)
    for name in (:nwchem_default, :sg2_like, :sg3_like, :sg2_like_specs, :sg3_like_specs)
        @test name ∉ exported
        @test isdefined(DFT, name)
    end
    for name in (:PruningScheme, :ShellPartition, :pruned_order, :AtomicGridSpec)
        @test name ∈ exported
    end
end
