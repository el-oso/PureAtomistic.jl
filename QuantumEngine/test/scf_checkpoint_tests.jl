# The SCF checkpoint: the round trip of restricted and unrestricted results, a ghost atom and point
# charges, the reference and element-type checks, the compatibility errors, the corrupted-file
# errors, a truncated file, and a restart from a displaced geometry.

@testmodule CkptRef begin
    using QuantumEngine
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK,
        SCFOptions, SCFResult, EnergyComponents, IterationRecord
    using QuantumEngine.IO: QChkContainer, QChkGroup, QChkDataset, read_qchk, write_qchk

    export run, as_float32, with_entry, tmpfile

    const OPTIONS = SCFOptions(energy_tol = 1.0e-8)

    "The run of `mol` in `basis` with `ref`."
    run(ref, mol, basis::AbstractString; kw...) =
        run_scf(ref, mol, build_basis(mol, basis), HartreeFock(DirectJK()); options = OPTIONS, kw...)

    "The result `r` with every array and number in Float32."
    function as_float32(r::SCFResult{R, N}) where {R, N}
        c = r.energy_components
        comps = EnergyComponents{Float32}(ntuple(i -> Float32(getfield(c, i)), 10)...)
        return SCFResult(
            r.reference, Float32(r.energy), r.iterations, map(x -> Float32.(x), r.density),
            map(x -> Float32.(x), r.fock), map(x -> Float32.(x), r.mo_coefficients),
            map(x -> Float32.(x), r.mo_energies), map(x -> Float32.(x), r.occupations), r.n_alpha, r.n_beta,
            comps, IterationRecord{Float32}[],
        )
    end

    "The container `c` with the attribute or dataset `name` of `group` replaced by `value`."
    function with_entry(c::QChkContainer, group::String, name::String, value::QChkDataset)
        E = Vector{Pair{String, QChkDataset}}
        groups = QChkGroup[]
        for g in c.groups
            if g.name == group
                a = E([n => (n == name ? value : v) for (n, v) in zip(g.attribute_names, g.attributes)])
                d = E([n => (n == name ? value : v) for (n, v) in zip(g.dataset_names, g.datasets)])
                push!(groups, QChkGroup(g.name, a, d))
            else
                push!(groups, g)
            end
        end
        return QChkContainer(groups)
    end

    "A path for a scratch file."
    tmpfile() = tempname()
end

@testitem "checkpoint: round trip" setup = [Fixtures, CkptRef] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference, RestrictedOpenReference, write_checkpoint,
        read_checkpoint, BasisRecord, DensityGuess
    using QuantumEngine.IO: read_qchk, read_dataset, read_attribute, qchk_groups
    using QuantumEngine.System: Atom, Molecule, PointCharge
    using StaticArrays: SVector
    water = Fixtures.water()
    cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
    for (ref, mol, spin, suffixes) in (
            (RestrictedReference(), water, 1, ("",)),
            (UnrestrictedReference(), cation, 2, ("_alpha", "_beta")),
            (RestrictedOpenReference(), cation, 2, ("_alpha", "_beta")),
        )
        bs = build_basis(mol, "sto-3g")
        r = CkptRef.run(ref, mol, "sto-3g")
        path = CkptRef.tmpfile()
        try
            write_checkpoint(path, r, mol, bs)
            guess, smol, rec = read_checkpoint(path, ref, Float64)
            @test guess isa DensityGuess{spin, Float64}
            @test guess.P == r.density
            @test guess.C == r.mo_coefficients
            @test guess.occ == r.occupations
            @test rec == BasisRecord(bs)
            @test rec.name == "sto-3g" && rec.nao == bs.nao
            @test smol.charge == mol.charge && smol.multiplicity == mol.multiplicity
            @test length(smol.atoms) == length(mol.atoms)
            @test all(zip(smol.atoms, mol.atoms)) do (a, b)
                a.Z == b.Z && a.symbol == b.symbol && a.ghost == b.ghost
            end
            @test all(zip(smol.atoms, mol.atoms)) do (a, b)
                a.position == b.position && a.mass == b.mass
            end
            c = read_qchk(path)
            @test qchk_groups(c) == ["scf", "molecule", "basis"]
            @test read_attribute(c, "scf", "energy", Float64) === r.energy
            @test read_attribute(c, "scf", "reference", String) == (spin == 1 ? "rhf" : ref isa UnrestrictedReference ? "uhf" : "rohf")
            @test read_attribute(c, "scf", "iterations", Int) == r.iterations
            @test read_attribute(c, "scf", "n_alpha", Int) == r.n_alpha
            @test read_attribute(c, "scf", "n_beta", Int) == r.n_beta
            @test all(enumerate(suffixes)) do (σ, s)
                read_dataset(c, "scf", "density" * s, Matrix{Float64}) == r.density[σ]
            end
            @test all(enumerate(suffixes)) do (σ, s)
                read_dataset(c, "scf", "fock" * s, Matrix{Float64}) == r.fock[σ]
            end
            @test all(enumerate(suffixes)) do (σ, s)
                read_dataset(c, "scf", "mo_coefficients" * s, Matrix{Float64}) == r.mo_coefficients[σ]
            end
            @test all(enumerate(suffixes)) do (σ, s)
                read_dataset(c, "scf", "mo_energies" * s, Vector{Float64}) == r.mo_energies[σ]
            end
            @test all(enumerate(suffixes)) do (σ, s)
                read_dataset(c, "scf", "occupations" * s, Vector{Float64}) == r.occupations[σ]
            end
            @test !ispath(path * ".tmp")
        finally
            rm(path; force = true)
        end
    end
    # Ghost atoms, masses and point charges come back as written.
    r = CkptRef.run(RestrictedReference(), water, "sto-3g")
    bs = build_basis(water, "sto-3g")
    mol = Molecule(
        [Atom("O", water.atoms[1].position; mass = 17.99916); water.atoms[2:end]; Atom("Bq-He", [0.0, 1.5, -2.5])]; point_charges = [PointCharge(0.5, SVector(1.0, 2.0, 3.0)), PointCharge(-1.0, SVector(0.0, 0.5, 4.0))],
    )
    bs2 = build_basis(mol, "sto-3g")
    r2 = CkptRef.run(RestrictedReference(), Molecule(mol.atoms), "sto-3g")
    path = CkptRef.tmpfile()
    try
        write_checkpoint(path, r2, mol, bs2)
        _, smol, rec = read_checkpoint(path, RestrictedReference(), Float64)
        @test [a.symbol for a in smol.atoms] == [a.symbol for a in mol.atoms]
        @test [a.ghost for a in smol.atoms] == [false, false, false, true]
        @test [a.mass for a in smol.atoms] == [a.mass for a in mol.atoms] && smol.atoms[1].mass == 17.99916
        @test smol.atoms[4].mass == 0.0 && smol.atoms[4].position == SVector(0.0, 1.5, -2.5)
        @test [p.charge for p in smol.point_charges] == [0.5, -1.0]
        @test [p.position for p in smol.point_charges] == [SVector(1.0, 2.0, 3.0), SVector(0.0, 0.5, 4.0)]
        @test rec == BasisRecord(bs2)
        # The result and the basis must agree on the number of AOs.
        @test_throws "scf: the result holds" write_checkpoint(path, r, mol, bs2)
        # The molecule must match the result's electron counts and carry every atom the basis uses.
        @test_throws "scf: the result holds n_alpha = 5 and n_beta = 5, the molecule 4 and 4" write_checkpoint(path, r, Molecule(water.atoms; charge = 2), bs)
        @test_throws "scf: shell 5 of the basis is on atom 3, the molecule has 2 atoms" write_checkpoint(path, r, Molecule(water.atoms[1:2]), bs)
    finally
        rm(path; force = true)
    end
    # Float32 arrays are stored and read as Float32.
    r32 = CkptRef.as_float32(r)
    path = CkptRef.tmpfile()
    try
        write_checkpoint(path, r32, water, bs)
        guess, _, _ = read_checkpoint(path, RestrictedReference(), Float32)
        @test guess isa DensityGuess{1, Float32}
        @test guess.P == r32.density && guess.C == r32.mo_coefficients
        @test read_attribute(read_qchk(path), "scf", "energy", Float32) === r32.energy
    finally
        rm(path; force = true)
    end
end

@testitem "checkpoint: wrong reference or type" setup = [Fixtures, CkptRef] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference, RestrictedOpenReference, write_checkpoint,
        read_checkpoint
    water = Fixtures.water()
    cation = QuantumEngine.System.Molecule(water.atoms; charge = 1, multiplicity = 2)
    rhf = CkptRef.run(RestrictedReference(), water, "sto-3g")
    uhf = CkptRef.run(UnrestrictedReference(), cation, "sto-3g")
    bs = build_basis(water, "sto-3g")
    bsc = build_basis(cation, "sto-3g")
    p1 = CkptRef.tmpfile()
    p2 = CkptRef.tmpfile()
    try
        write_checkpoint(p1, rhf, water, bs)
        write_checkpoint(p2, uhf, cation, bsc)
        @test_throws "scf: checkpoint field is_unrestricted is 0" read_checkpoint(p1, UnrestrictedReference(), Float64)
        @test_throws "scf: checkpoint field is_unrestricted is 1" read_checkpoint(p2, RestrictedReference(), Float64)
        @test_throws "scf: checkpoint field reference is uhf, the reference RestrictedOpenReference needs rohf" read_checkpoint(p2, RestrictedOpenReference(), Float64)
        @test_throws "scf: checkpoint field is_unrestricted is 0" read_checkpoint(p1, RestrictedOpenReference(), Float64)
        @test_throws "scf: checkpoint field element_type is Float64, the request is Float32" read_checkpoint(p1, RestrictedReference(), Float32)
        @test_throws "scf: checkpoint field element_type is Float64, the request is Float32" read_checkpoint(p2, UnrestrictedReference(), Float32)
    finally
        rm(p1; force = true)
        rm(p2; force = true)
    end
    rohf = CkptRef.run(RestrictedOpenReference(), cation, "sto-3g")
    p3 = CkptRef.tmpfile()
    try
        write_checkpoint(p3, rohf, cation, bsc)
        @test_throws "scf: checkpoint field reference is rohf, the reference UnrestrictedReference needs uhf" read_checkpoint(p3, UnrestrictedReference(), Float64)
    finally
        rm(p3; force = true)
    end
end

@testitem "checkpoint: incompatible" setup = [Fixtures, CkptRef] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference, write_checkpoint, read_checkpoint,
        compatible, BasisRecord
    using QuantumEngine.System: Atom, Molecule
    water = Fixtures.water()
    bs = build_basis(water, "sto-3g")
    r = CkptRef.run(RestrictedReference(), water, "sto-3g")
    path = CkptRef.tmpfile()
    stored = try
        write_checkpoint(path, r, water, bs)
        read_checkpoint(path, RestrictedReference(), Float64)
    finally
        rm(path; force = true)
    end
    ref = RestrictedReference()
    @test compatible(stored, water, bs, ref)
    # The geometry may differ.
    moved = Molecule([Atom(a.symbol, a.position .+ 0.1) for a in water.atoms])
    @test compatible(stored, moved, bs, ref)
    @test_throws "scf: checkpoint field basis name is sto-3g, the basis is 6-31g" compatible(stored, water, build_basis(water, "6-31g"), ref)
    triplet = Molecule(water.atoms; multiplicity = 3)
    @test_throws "scf: checkpoint field multiplicity is 1, the molecule has 3" compatible(stored, triplet, bs, ref)
    cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
    @test_throws "scf: checkpoint field charge is 0, the molecule has 1" compatible(stored, cation, bs, ref)
    @test_throws "scf: checkpoint field spin channels is 1, the reference needs 2" compatible(stored, water, bs, UnrestrictedReference())
    hydroxyl = Molecule(water.atoms[1:2])
    @test_throws "scf: checkpoint field natoms is 3, the molecule has 2" compatible(stored, hydroxyl, bs, ref)
    swapped = Molecule([water.atoms[1], water.atoms[2], Atom("F", water.atoms[3].position)])
    @test_throws "scf: checkpoint field symbol of atom 3 is H, the molecule has F" compatible(stored, swapped, bs, ref)
    ghosted = Molecule([water.atoms[1], water.atoms[2], Atom("Bq-H", water.atoms[3].position)])
    @test_throws "scf: checkpoint field symbol of atom 3" compatible(stored, ghosted, bs, ref)
    # A record that differs in its size or one shell.
    guess, smol, rec = stored
    now = BasisRecord(bs)
    nao = BasisRecord(now.name, now.nao + 1, now.atom, now.l, now.nprimitives)
    @test_throws "scf: checkpoint field nao is $(now.nao + 1), the basis has $(now.nao)" compatible((guess, smol, nao), water, bs, ref)
    fewer = BasisRecord(now.name, now.nao, now.atom[1:(end - 1)], now.l[1:(end - 1)], now.nprimitives[1:(end - 1)])
    @test_throws "scf: checkpoint field nshells is $(length(now.l) - 1)" compatible((guess, smol, fewer), water, bs, ref)
    for (field, changed) in (
            ("atom", BasisRecord(now.name, now.nao, [now.atom[1] + 1; now.atom[2:end]], now.l, now.nprimitives)),
            ("l", BasisRecord(now.name, now.nao, now.atom, [now.l[1] + 1; now.l[2:end]], now.nprimitives)),
            ("primitives", BasisRecord(now.name, now.nao, now.atom, now.l, [now.nprimitives[1] + 1; now.nprimitives[2:end]])),
        )
        @test_throws "scf: checkpoint field shell 1 is" compatible((guess, smol, changed), water, bs, ref)
    end
    @test_throws "scf: BasisRecord needs one atom, l and primitive count per shell" BasisRecord("x", 1, [1], [0, 0], [3])
    @test BasisRecord("x", 1, [1], [0], [3]) != BasisRecord("y", 1, [1], [0], [3])
end

@testitem "checkpoint: corrupted file" setup = [Fixtures, CkptRef] begin
    using QuantumEngine.SCF: RestrictedReference, write_checkpoint, read_checkpoint
    using QuantumEngine.IO: read_qchk, write_qchk, read_dataset, QChkDataset
    water = Fixtures.water()
    bs = build_basis(water, "sto-3g")
    r = CkptRef.run(RestrictedReference(), water, "sto-3g")
    path = CkptRef.tmpfile()
    good = try
        write_checkpoint(path, r, water, bs)
        read_qchk(path)
    finally
        rm(path; force = true)
    end
    function reads(c)
        write_qchk(path, c)
        try
            return read_checkpoint(path, RestrictedReference(), Float64)
        finally
            rm(path; force = true)
        end
    end
    @test reads(good)[3].nao == bs.nao
    @test_throws "scf: checkpoint field ghost is inconsistent" reads(CkptRef.with_entry(good, "molecule", "ghost", QChkDataset([0, 0])))
    @test_throws "scf: checkpoint field symbol_lengths is inconsistent" reads(CkptRef.with_entry(good, "molecule", "symbol_lengths", QChkDataset([1, 1, 2])))
    @test_throws "scf: checkpoint field nao is 99, the density has 7 rows" reads(CkptRef.with_entry(good, "basis", "nao", QChkDataset(99)))
    shells = read_dataset(good, "basis", "shell_atom", Vector{Int})
    ls = read_dataset(good, "basis", "shell_l", Vector{Int})
    prims = read_dataset(good, "basis", "shell_nprimitives", Vector{Int})
    @test_throws "scf: checkpoint field shell_atom holds an index outside 1:3" reads(CkptRef.with_entry(good, "basis", "shell_atom", QChkDataset([4; shells[2:end]])))
    @test_throws "scf: checkpoint field shell_atom holds an index outside 1:3" reads(CkptRef.with_entry(good, "basis", "shell_atom", QChkDataset([0; shells[2:end]])))
    @test_throws "scf: checkpoint field shell_l holds a negative" reads(CkptRef.with_entry(good, "basis", "shell_l", QChkDataset([-1; ls[2:end]])))
    @test_throws "scf: checkpoint field shell_nprimitives holds a count below 1" reads(CkptRef.with_entry(good, "basis", "shell_nprimitives", QChkDataset([0; prims[2:end]])))
    @test_throws "scf: checkpoint field nshells differs" reads(CkptRef.with_entry(good, "basis", "nshells", QChkDataset(1)))
    @test_throws "qchk: dataset \"scf/density\" holds Float32" reads(CkptRef.with_entry(good, "scf", "density", QChkDataset(Float32[1 2; 3 4])))
    E = Vector{Pair{String, QChkDataset}}
    bare = QuantumEngine.IO.QChkContainer([QuantumEngine.IO.QChkGroup("scf", E(), E()), good.groups[2], good.groups[3]])
    @test_throws "qchk: group \"scf\" has no attribute \"is_unrestricted\"" reads(bare)
end

@testitem "checkpoint: truncated file" setup = [Fixtures, CkptRef] begin
    using QuantumEngine.SCF: RestrictedReference, write_checkpoint, read_checkpoint
    using QuantumEngine.Errors: InputError
    water = Fixtures.water()
    bs = build_basis(water, "sto-3g")
    r = CkptRef.run(RestrictedReference(), water, "sto-3g")
    path = CkptRef.tmpfile()
    try
        write_checkpoint(path, r, water, bs)
        bytes = read(path)
        for n in (0, 7, 40, 200, length(bytes) ÷ 2, length(bytes) - 1)
            write(path, bytes[1:n])
            @test_throws "truncated" read_checkpoint(path, RestrictedReference(), Float64)
        end
        write(path, bytes[1:(end - 1)])
        @test_throws InputError read_checkpoint(path, RestrictedReference(), Float64)
        @test_throws SystemError read_checkpoint(path * ".absent", RestrictedReference(), Float64)
    finally
        rm(path; force = true)
    end
end

# The restart density is that of the undisplaced geometry. Measured: the default guess takes 14
# iterations, the restart 12.
@testitem "checkpoint: restart" setup = [Fixtures, CkptRef] begin
    using QuantumEngine.SCF: RestrictedReference, write_checkpoint, read_checkpoint, compatible
    using QuantumEngine.System: Atom, Molecule
    water = Fixtures.water()
    bs = build_basis(water, "6-31g")
    r0 = CkptRef.run(RestrictedReference(), water, "6-31g")
    shifted = Molecule([water.atoms[1], Atom("H", water.atoms[2].position .+ [0.01, 0.0, 0.0]), water.atoms[3]])
    path = CkptRef.tmpfile()
    try
        write_checkpoint(path, r0, water, bs)
        stored = read_checkpoint(path, RestrictedReference(), Float64)
        @test compatible(stored, shifted, build_basis(shifted, "6-31g"), RestrictedReference())
        cold = CkptRef.run(RestrictedReference(), shifted, "6-31g")
        warm = CkptRef.run(RestrictedReference(), shifted, "6-31g"; guess = stored[1])
        println("checkpoint restart: default guess $(cold.iterations) iterations, restart $(warm.iterations)")
        @test warm.iterations < cold.iterations
        @test warm.energy ≈ cold.energy atol = 1.0e-6
    finally
        rm(path; force = true)
    end
end
