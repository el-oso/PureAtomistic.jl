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
        for s in keys(idx)
            @test pruned_order(scheme, Z, r[s], 434) == DFT.NWCHEM_LEBEDEV[Int(idx[s])]
        end
        @test sum(pruned_order(scheme, Z, r[s], 434) for s in keys(r)) == npoints
    end
end

@testitem "pruning: schedule" begin
    using QuantumEngine.DFT: DFT, AtomicGridSpec, pruned_order, nwchem_default
    scheme = nwchem_default()
    # One radius inside each of the five regions of an element of each series, in units of R.
    for (Z, cuts) in (
            (1, (0.25, 0.5, 1.0, 4.5)), (2, (0.25, 0.5, 1.0, 4.5)), (3, (0.1667, 0.5, 0.9, 3.5)), (8, (0.1667, 0.5, 0.9, 3.5)),
            (10, (0.1667, 0.5, 0.9, 3.5)), (11, (0.1, 0.4, 0.8, 2.5)), (14, (0.1, 0.4, 0.8, 2.5)),
        )
        R = DFT.NWCHEM_BRAGG_SLATER[Z] * DFT.NWCHEM_ANGSTROM_TO_BOHR
        mid = (0.5 * cuts[1], 0.5 * (cuts[1] + cuts[2]), 0.5 * (cuts[2] + cuts[3]), 0.5 * (cuts[3] + cuts[4]), 2 * cuts[4])
        for (parent, expected) in ((434, (50, 86, 350, 434, 350)), (590, (50, 86, 434, 590, 434)), (110, (50, 86, 86, 110, 86)))
            @test [pruned_order(scheme, Z, f * R, parent) for f in mid] == collect(expected)
        end
        # The boundaries belong to the outer region: r = r_k R is already in region k + 1.
        @test pruned_order(scheme, Z, cuts[1] * R, 434) == 86
        @test pruned_order(scheme, Z, cuts[2] * R, 434) == 350
        @test pruned_order(scheme, Z, cuts[3] * R, 434) == 434
        @test pruned_order(scheme, Z, cuts[4] * R, 434) == 350
    end
    # The series differ in their inner radius: at 0.2 R the first series (Z ≤ 2, r₁ = 0.25 R) is still in
    # the 50-point region and the later series (r₁ = 0.1667 R and 0.1 R) are not; at 0.15 R the second
    # series (Z = 3 to 10) is in it and the third is not.
    for (Z, expected) in ((1, 50), (2, 50), (3, 86), (10, 86), (11, 86), (36, 86))
        @test pruned_order(scheme, Z, 0.2 * DFT.NWCHEM_BRAGG_SLATER[Z] * DFT.NWCHEM_ANGSTROM_TO_BOHR, 434) == expected
    end
    for (Z, expected) in ((3, 50), (8, 50), (10, 50), (11, 86), (18, 86))
        @test pruned_order(scheme, Z, 0.15 * DFT.NWCHEM_BRAGG_SLATER[Z] * DFT.NWCHEM_ANGSTROM_TO_BOHR, 434) == expected
    end
    # The pruned schedule of an index-2 rule has two values and index 1 is never pruned.
    @test pruned_order(scheme, 1, 0.1, 50) == 38 && pruned_order(scheme, 1, 1.0, 50) == 50
    @test pruned_order(scheme, 1, 100.0, 50) == 38 && pruned_order(scheme, 1, 1.0, 38) == 38
    # A pruned spec checks that the table has every rule the schedule can use.
    @test AtomicGridSpec(75, 434; pruning = scheme).pruning == scheme
    @test isnothing(AtomicGridSpec(75, 434).pruning)
    @test_throws "dft: no Lebedev rule with 266 points" AtomicGridSpec(75, 302; pruning = scheme)
    @test_throws "dft: no Lebedev rule with 38 points" AtomicGridSpec(75, 50; pruning = scheme)
    @test_throws "dft: no Lebedev rule with 38 points" AtomicGridSpec(75, 38; pruning = scheme)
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
    ]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end
