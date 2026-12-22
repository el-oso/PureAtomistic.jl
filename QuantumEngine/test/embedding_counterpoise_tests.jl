# The counterpoise-corrected interaction energy of `Embedding`: its definition against direct runs with ghosts, size consistency
# with and without external charges, the water dimer, ions, a correlated method, three fragments and the errors.

@testmodule Dimers begin
    using QuantumEngine
    using QuantumEngine.Input: InputFile
    using QuantumEngine.System: PointCharge
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using StaticArrays: SVector

    export h2_pair, dimer_input, water_dimer, CHARGES

    "Two hydrogen molecules (bond 1.4 bohr) in general orientations, their centers `r` bohr apart."
    h2_pair(r) = [
        Atom("H", [0.0, 0.0, -0.7]), Atom("H", [0.0, 0.0, 0.7]),
        Atom("H", [r - 0.42, 0.0, -0.56]), Atom("H", [r + 0.42, 0.0, 0.56]),
    ]

    "Two charges beside the first molecule of `h2_pair`, 6.4 bohr apart: their repulsion is −0.047 Ha."
    const CHARGES = [PointCharge(0.5, SVector(0.0, 3.0, 1.0)), PointCharge(-0.6, SVector(0.0, -3.0, -1.2))]

    "The input of `atoms` in `basis`, converged to 1e-10 Ha."
    dimer_input(atoms, basis; kw...) = InputFile(; atoms, basis, scf_convergence = 1.0e-10, kw...)

    "The hydrogen-bonded water dimer of the S22 set (`bench/oracle_cases/water_dimer.xyz`)."
    water_dimer() = map(readlines(joinpath(pkgdir(QuantumEngine), "bench", "oracle_cases", "water_dimer.xyz"))[3:8]) do line
        f = split(line)
        Atom(String(f[1]), parse.(Float64, f[2:4]) .* ANGSTROM_TO_BOHR)
    end
end

# Class (c), the stopping error of the runs: each is converged to 1e-10 Ha. A larger basis set cannot raise a variational energy,
# so a ghosted fragment is not above the isolated one. At 500 bohr the two molecules interact as quadrupoles, by about 1e-13 Ha,
# and at most five runs enter an interaction energy: 1e-9 Ha bounds it, with external charges too, whose own repulsion (−0.047 Ha)
# every run holds.
@testitem "counterpoise: h2 dimer" setup = [Dimers] begin
    using QuantumEngine.Embedding: counterpoise, Fragment, CounterpoiseResult
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, PackedJK, SCFOptions
    atoms = h2_pair(4.0)
    inp = dimer_input(atoms, "sto-3g")
    res = counterpoise(inp, [[1, 2], [3, 4]])
    @test res isa CounterpoiseResult{Float64}
    @test abs(res.raw + res.correction - res.corrected) <= 8 * eps() * abs(res.complex)
    @test all(res.ghosted .<= res.isolated .+ 2.0e-10)
    @test res.correction >= -4.0e-10
    ghost(a) = Atom(a.symbol * "@", a.position)
    energy(atoms) = (mol = Molecule(atoms); run_scf(RestrictedReference(), mol, build_basis(mol, "sto-3g"), HartreeFock(PackedJK()); options = SCFOptions(energy_tol = 1.0e-10)).energy)
    direct = (energy(atoms), energy([atoms[1:2]; ghost.(atoms[3:4])]), energy([ghost.(atoms[1:2]); atoms[3:4]]), energy(atoms[1:2]), energy(atoms[3:4]))
    @test all(isapprox.((res.complex, res.ghosted..., res.isolated...), direct; rtol = 8 * eps()))
    @test res.corrected ≈ direct[1] - direct[2] - direct[3] atol = 8 * eps() * abs(res.complex)
    println("counterpoise: H2 dimer, raw $(res.raw), correction $(res.correction), corrected $(res.corrected) Ha")
    for point_charges in (empty(CHARGES), CHARGES)
        far = counterpoise(dimer_input(h2_pair(500.0), "sto-3g"; point_charges), [Fragment([1, 2], 0, 1), Fragment([3, 4], 0, 1)])
        println("counterpoise: 500 bohr, $(length(point_charges)) charges, raw $(far.raw), correction $(far.correction) Ha")
        @test abs(far.raw) < 1.0e-9
        @test abs(far.correction) < 1.0e-9
    end
end

# Every input the driver refuses is refused before a run: the logger, which names each run, stays empty. The caller's input is
# not changed by a call.
@testitem "counterpoise: fragments" setup = [Dimers] begin
    using QuantumEngine.Embedding: counterpoise, Fragment
    using QuantumEngine.Embedding: _ghosted_input, _isolated_input
    using QuantumEngine.Input: modified, molecule, MethodSpec, ONIOMSpec, HF, AutoReference
    using QuantumEngine.IO: Logger
    using QuantumEngine.Dispersion: d3_parameters, dispersion_energy
    atoms = h2_pair(4.0)
    inp = dimer_input(atoms, "sto-3g"; guess = :sad, guess_charges = zeros(Int, 4), guess_spins = zeros(Int, 4))
    io = IOBuffer()
    refused(msg, inp, fragments) = @test_throws msg counterpoise(inp, fragments; logger = Logger(io, devnull))
    refused("embedding: atom 2 (counted from 1) is in fragments 1 and 2", inp, [[1, 2], [2, 3, 4]])
    refused("embedding: atom 2 (counted from 1) is in fragments 1 and 1", inp, [[1, 2, 2], [3, 4]])
    refused("embedding: atom 4 (counted from 1) is in no fragment", inp, [Fragment([1, 2], 0, 1), Fragment([3], 0, 2)])
    refused("embedding: fragment 2 names atom 5 (counted from 1), the system has 4 atoms", inp, [[1, 2], [3, 5]])
    refused("embedding: fragment 1 names atom 0", inp, [[0, 1], [2, 3]])
    refused("embedding: counterpoise needs at least 2 fragments, got 1", inp, [[1, 2, 3, 4]])
    refused("embedding: fragment 2 has no atoms", inp, [[1, 2, 3, 4], Int[]])
    refused("embedding: the charges of the fragments sum to 1, the system has charge 0", inp, [Fragment([1, 2], 1, 2), Fragment([3, 4], 0, 1)])
    refused("embedding: fragment 1 has 2 electrons, which cannot have multiplicity 2", inp, [Fragment([1, 2], 0, 2), Fragment([3, 4], 0, 1)])
    refused("embedding: fragment 1 has 3 electrons, which cannot have multiplicity 1", inp, [[1, 2, 3], [4]])
    refused("embedding: fragment 1 has 0 electrons", inp, [Fragment([1], 1, 1), Fragment([2, 3, 4], -1, 1)])
    refused("embedding: the multiplicities of the fragments cannot couple to the multiplicity 1 of the system", inp, [Fragment([1, 2], 0, 3), Fragment([3, 4], 0, 1)])
    layer = MethodSpec(HF, AutoReference, (0, 0), 0.0)
    @test_throws NotImplemented counterpoise(dimer_input(atoms, "sto-3g"; oniom = ONIOMSpec(layer, layer, [1, 2], nothing, nothing)), [[1, 2], [3, 4]]; logger = Logger(io, devnull))
    cation = modified(d -> (d.charge = 1; d.multiplicity = 2), inp)
    refused("embedding: a system of charge 1 and multiplicity 2 needs the charge and multiplicity of each fragment", cation, [[1, 2], [3, 4]])
    refused("embedding: a counterpoise run takes no checkpoint", modified(d -> (d.load_checkpoint = true), inp), [[1, 2], [3, 4]])
    @test isempty(take!(io))
    before = deepcopy(inp)
    logged = IOBuffer()
    counterpoise(inp, [[2, 1], [3, 4]]; logger = Logger(logged, devnull))
    @test all(f -> string(getfield(inp, f)) == string(getfield(before, f)), fieldnames(typeof(inp)))
    @test count("embedding: counterpoise, ", String(take!(logged))) == 5
    @test modified(d -> nothing, inp).atoms === inp.atoms
    # The runs of a fragment: the other atoms are ghosts, one that is a ghost already stays as it is, and the guess is cut.
    mixed = dimer_input([atoms; Atom("He@", [2.0, 2.0, 0.0])], "sto-3g"; guess_charges = [1, -1, 0, 0, 0], guess_spins = [2, 3, 4, 5, 6])
    fragment = Fragment([2, 1], -1, 2)
    g, i = _ghosted_input(mixed, fragment), _isolated_input(mixed, fragment)
    @test [a.symbol for a in g.atoms] == ["H", "H", "H@", "H@", "He@"]
    @test (g.guess_charges, g.guess_spins) == ([1, -1, 0, 0, 0], [2, 3, 0, 0, 0])
    @test (i.guess_charges, i.guess_spins) == ([-1, 1], [3, 2])
    @test all(r -> (r.charge, r.multiplicity) == (-1, 2), (g, i))
    # A ghost atom takes no part in the dispersion energy.
    dispersion(run) = dispersion_energy(d3_parameters(:hf), molecule(run))
    @test dispersion(g) ≈ dispersion(i) rtol = 8eps()
    @test dispersion(i) < 0
end

@testitem "counterpoise: water dimer" tags = [:checks] setup = [Dimers] begin
    using QuantumEngine.Embedding: counterpoise
    using QuantumEngine.Input: method_word
    atoms = water_dimer()
    for (method, basis) in (("hf", "sto-3g"), ("pbe", "6-31g"))
        res = counterpoise(dimer_input(atoms, basis; method = method_word([method])), [[1, 2, 3], [4, 5, 6]])
        println("counterpoise: water dimer, $(method)/$(basis), raw $(res.raw), correction $(res.correction), corrected $(res.corrected) Ha")
        @test res.correction > 0
        @test res.raw < 0
        @test res.corrected < 0
    end
    ghosted = [k <= 3 ? a : Atom(a.symbol * "@", a.position) for (k, a) in enumerate(atoms)]
    @test build_basis(Molecule(ghosted), "sto-3g").nao == build_basis(Molecule(atoms), "sto-3g").nao
end

# Li⁺ and F⁻, closed shells in a neutral molecule: each energy is the one of the ion, not of the radical atom.
@testitem "counterpoise: ions" tags = [:checks] setup = [Dimers] begin
    using QuantumEngine.Embedding: counterpoise, Fragment
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, PackedJK, SCFOptions
    lif = [Atom("Li", [0.0, 0.0, 0.0]), Atom("F", [0.0, 0.0, 2.955])]
    res = counterpoise(dimer_input(lif, "6-31g"), [Fragment([1], 1, 1), Fragment([2], -1, 1)])
    ion(a, charge) = (mol = Molecule([a]; charge); run_scf(RestrictedReference(), mol, build_basis(mol, "6-31g"), HartreeFock(PackedJK()); options = SCFOptions(energy_tol = 1.0e-10)).energy)
    println("counterpoise: LiF from its ions, raw $(res.raw), correction $(res.correction), corrected $(res.corrected) Ha")
    @test all(isapprox.(res.isolated, (ion(lif[1], 1), ion(lif[2], -1)); rtol = 8 * eps()))
    # The Coulomb energy of two unit charges at this distance is −0.338 Ha.
    @test -0.45 < res.corrected < -0.25
    @test res.correction > 0
end

# Each energy is the one of its own input, with the correlation energy of its own electrons: the ghosts bring no core orbitals.
@testitem "counterpoise: mp2" tags = [:checks] setup = [Dimers] begin
    using QuantumEngine.Embedding: counterpoise
    using QuantumEngine.Input: method_word, modified
    using QuantumEngine.Correlation: frozen_core
    using QuantumEngine.SCF: scf_from_input
    using QuantumEngine.IO: Logger
    atoms = water_dimer()
    inp = dimer_input(atoms, "6-31g"; method = method_word(["mp2"]))
    res = counterpoise(inp, [[1, 2, 3], [4, 5, 6]])
    energy(atoms) = (i = modified(d -> (d.atoms = atoms), inp); mol = molecule(i); scf_from_input(r -> nothing, i, mol, build_basis(mol, i.basis), Logger(devnull, devnull)))
    ghost(a) = Atom(a.symbol * "@", a.position)
    @test frozen_core(Molecule([atoms[1:3]; ghost.(atoms[4:6])])).n_frozen == 1
    runs = (energy(atoms), energy([atoms[1:3]; ghost.(atoms[4:6])]), energy([ghost.(atoms[1:3]); atoms[4:6]]), energy(atoms[1:3]), energy(atoms[4:6]))
    println("counterpoise: MP2 water dimer, raw $(res.raw), correction $(res.correction), corrected $(res.corrected) Ha")
    @test all(isapprox.((res.complex, res.ghosted..., res.isolated...), map(r -> r.energy, runs); rtol = 8 * eps()))
    @test all(r -> r.correlation_energy < -0.1, runs)
    @test res.correction > 0
end

# The result does not depend on the order of the fragments: each of the seven runs is converged to 1e-10 Ha.
@testitem "counterpoise: three fragments" tags = [:checks] setup = [Dimers] begin
    using QuantumEngine.Embedding: counterpoise
    third = [Atom("H", [1.8, 4.1, -0.3]), Atom("H", [1.9, 5.4, 0.2])]
    inp = dimer_input([h2_pair(4.0); third], "6-31g"; point_charges = CHARGES)
    a = counterpoise(inp, [[1, 2], [3, 4], [5, 6]])
    b = counterpoise(inp, [[5, 6], [2, 1], [3, 4]])
    println("counterpoise: three fragments, corrected $(a.corrected) Ha, change on a permutation $(b.corrected - a.corrected)")
    @test abs(a.raw - b.raw) <= 1.0e-9
    @test abs(a.corrected - b.corrected) <= 1.0e-9
    @test length(a.ghosted) == length(a.isolated) == 3
end
