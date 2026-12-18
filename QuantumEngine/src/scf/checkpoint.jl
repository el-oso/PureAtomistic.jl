# The SCF checkpoint: a Q-CHK container (see `IO`) of three groups.
#
#   "scf"       attributes energy (T), iterations, is_unrestricted (0 or 1), reference ("rhf", "uhf" or
#               "rohf"), element_type ("Float64"
#               or "Float32"), n_alpha, n_beta; datasets density, fock, mo_coefficients, mo_energies and
#               occupations (a restricted result) or each with the suffix _alpha and _beta
#   "molecule"  attributes natoms, npoint, charge, multiplicity; datasets symbols (every symbol, joined),
#               symbol_lengths, ghost (0 or 1), mass, position (3 × natoms, bohr), point_charge and
#               point_position (3 × npoint)
#   "basis"     attributes name, nao, nshells; datasets shell_atom, shell_l, shell_nprimitives

"""
    BasisRecord(bs::BasisSet)
    BasisRecord(name, nao, atom, l, nprimitives)

What a checkpoint keeps of a basis: its `name`, its `nao` and, for each shell, the index of its atom,
its angular momentum `l` and its primitive count. `==` compares every field.
"""
struct BasisRecord
    name::String
    nao::Int
    atom::Vector{Int}
    l::Vector{Int}
    nprimitives::Vector{Int}
    function BasisRecord(name, nao, atom, l, nprimitives)
        length(atom) == length(l) == length(nprimitives) ||
            throw(DimensionMismatch(@msg("scf: BasisRecord needs one atom, l and primitive count per shell, got $(length(atom)), $(length(l)) and $(length(nprimitives))")))
        return new(String(name), Int(nao), Vector{Int}(atom), Vector{Int}(l), Vector{Int}(nprimitives))
    end
end

function BasisRecord(bs::BasisSet)
    return BasisRecord(
        bs.name, bs.nao, Int[s.atom for s in bs.shells], Int[s.l for s in bs.shells],
        Int[length(s.exponents) for s in bs.shells],
    )
end

Base.:(==)(a::BasisRecord, b::BasisRecord) =
    a.name == b.name && a.nao == b.nao && a.atom == b.atom && a.l == b.l && a.nprimitives == b.nprimitives

const _CheckpointEntries = Vector{Pair{String, QChkDataset}}

_spin_name(base::String, ::Val{1}, ::Int) = base
_spin_name(base::String, ::Val, σ::Int) = string(base, σ == 1 ? "_alpha" : "_beta")

_flag(b::Bool) = b ? 1 : 0

# The checkpoint tag of a reference, which tells the two kinds of two-channel result apart.
_reference_tag(::RestrictedReference) = "rhf"
_reference_tag(::UnrestrictedReference) = "uhf"
_reference_tag(::RestrictedOpenReference) = "rohf"

function _scf_group(r::SCFResult{R, N, T}) where {R, N, T}
    attributes = _CheckpointEntries(
        [
            "energy" => QChkDataset(r.energy),
            "iterations" => QChkDataset(r.iterations),
            "is_unrestricted" => QChkDataset(_flag(N == 2)),
            "reference" => QChkDataset(_reference_tag(R())),
            "element_type" => QChkDataset(String(nameof(T))),
            "n_alpha" => QChkDataset(r.n_alpha),
            "n_beta" => QChkDataset(r.n_beta),
        ],
    )
    datasets = _CheckpointEntries()
    for σ in 1:N
        push!(datasets, _spin_name("density", Val(N), σ) => QChkDataset(r.density[σ]))
        push!(datasets, _spin_name("fock", Val(N), σ) => QChkDataset(r.fock[σ]))
        push!(datasets, _spin_name("mo_coefficients", Val(N), σ) => QChkDataset(r.mo_coefficients[σ]))
        push!(datasets, _spin_name("mo_energies", Val(N), σ) => QChkDataset(r.mo_energies[σ]))
        push!(datasets, _spin_name("occupations", Val(N), σ) => QChkDataset(r.occupations[σ]))
    end
    return QChkGroup("scf", attributes, datasets)
end

function _molecule_group(mol::Molecule)
    n = length(mol.atoms)
    m = length(mol.point_charges)
    lengths = Int[ncodeunits(a.symbol) for a in mol.atoms]
    ghost = Int[_flag(a.ghost) for a in mol.atoms]
    mass = Float64[Float64(a.mass) for a in mol.atoms]
    position = Matrix{Float64}(undef, 3, n)
    for (k, a) in enumerate(mol.atoms), d in 1:3
        position[d, k] = Float64(a.position[d])
    end
    charge = Float64[Float64(p.charge) for p in mol.point_charges]
    point_position = Matrix{Float64}(undef, 3, m)
    for (k, p) in enumerate(mol.point_charges), d in 1:3
        point_position[d, k] = Float64(p.position[d])
    end
    attributes = _CheckpointEntries(
        [
            "natoms" => QChkDataset(n), "npoint" => QChkDataset(m),
            "charge" => QChkDataset(mol.charge), "multiplicity" => QChkDataset(mol.multiplicity),
        ],
    )
    datasets = _CheckpointEntries(
        [
            "symbols" => QChkDataset(join(a.symbol for a in mol.atoms)),
            "symbol_lengths" => QChkDataset(lengths), "ghost" => QChkDataset(ghost),
            "mass" => QChkDataset(mass), "position" => QChkDataset(position),
            "point_charge" => QChkDataset(charge), "point_position" => QChkDataset(point_position),
        ],
    )
    return QChkGroup("molecule", attributes, datasets)
end

function _basis_group(rec::BasisRecord)
    attributes = _CheckpointEntries(
        ["name" => QChkDataset(rec.name), "nao" => QChkDataset(rec.nao), "nshells" => QChkDataset(length(rec.l))],
    )
    datasets = _CheckpointEntries(
        [
            "shell_atom" => QChkDataset(rec.atom), "shell_l" => QChkDataset(rec.l),
            "shell_nprimitives" => QChkDataset(rec.nprimitives),
        ],
    )
    return QChkGroup("basis", attributes, datasets)
end

"""
    write_checkpoint(path, r::SCFResult, mol::Molecule, bs::BasisSet) -> nothing

Writes the result `r` of a run on `mol` in `bs` as a Q-CHK file: the energy, iteration count and
electron counts, and per spin channel the density, Fock matrix, orbital coefficients, orbital
energies and occupations, in the element type of `r`; the atoms (symbols, masses, positions in
bohr), the charge, multiplicity and point charges of `mol`; and the [`BasisRecord`](@ref) of `bs`.
The file replaces an existing one only when it is complete. Throws a `DimensionMismatch` when the
number of AOs of `bs` is not the size of the matrices of `r`.
"""
function write_checkpoint(path::AbstractString, r::SCFResult, mol::Molecule, bs::BasisSet)
    size(r.density[1], 1) == bs.nao ||
        throw(DimensionMismatch(@msg("scf: the result holds $(size(r.density[1], 1)) AOs, the basis $(bs.nao)")))
    natoms = length(mol.atoms)
    for (k, s) in enumerate(bs.shells)
        1 <= s.atom <= natoms ||
            throw(DimensionMismatch(@msg("scf: shell $(k) of the basis is on atom $(s.atom), the molecule has $(natoms) atoms")))
    end
    (nalpha(mol) == r.n_alpha && nbeta(mol) == r.n_beta) ||
        throw(DimensionMismatch(@msg("scf: the result holds n_alpha = $(r.n_alpha) and n_beta = $(r.n_beta), the molecule $(nalpha(mol)) and $(nbeta(mol))")))
    c = QChkContainer(QChkGroup[_scf_group(r), _molecule_group(mol), _basis_group(BasisRecord(bs))])
    write_qchk(path, c)
    return nothing
end

function _check_header(c::QChkContainer, ref::AbstractReference, ::Type{T}) where {T}
    stored = read_attribute(c, "scf", "is_unrestricted", Int)
    want = _flag(nspin(ref) == 2)
    stored == want ||
        throw(ArgumentError(@msg("scf: checkpoint field is_unrestricted is $(stored), the reference $(nameof(typeof(ref))) needs $(want)")))
    # A file written before the tag existed holds a restricted or an unrestricted result.
    tag = "reference" in qchk_attributes(c, "scf") ? read_attribute(c, "scf", "reference", String) : (stored == 1 ? "uhf" : "rhf")
    tag == _reference_tag(ref) ||
        throw(ArgumentError(@msg("scf: checkpoint field reference is $(tag), the reference $(nameof(typeof(ref))) needs $(_reference_tag(ref))")))
    eltype_name = read_attribute(c, "scf", "element_type", String)
    eltype_name == String(nameof(T)) ||
        throw(ArgumentError(@msg("scf: checkpoint field element_type is $(eltype_name), the request is $(nameof(T))")))
    return nothing
end

function _read_guess(c::QChkContainer, ::RestrictedReference, ::Type{T}) where {T}
    P = read_dataset(c, "scf", "density", Matrix{T})
    C = read_dataset(c, "scf", "mo_coefficients", Matrix{T})
    occ = read_dataset(c, "scf", "occupations", Vector{T})
    return DensityGuess((P,), (C,), (occ,))
end

function _read_guess(c::QChkContainer, ::Union{UnrestrictedReference, RestrictedOpenReference}, ::Type{T}) where {T}
    P = ntuple(σ -> read_dataset(c, "scf", _spin_name("density", Val(2), σ), Matrix{T}), 2)
    C = ntuple(σ -> read_dataset(c, "scf", _spin_name("mo_coefficients", Val(2), σ), Matrix{T}), 2)
    occ = ntuple(σ -> read_dataset(c, "scf", _spin_name("occupations", Val(2), σ), Vector{T}), 2)
    return DensityGuess(P, C, occ)
end

function _require(ok::Bool, what::String)
    ok || throw(ArgumentError(@msg("scf: checkpoint field $(what) is inconsistent with the atom or point-charge count")))
    return nothing
end

function _read_molecule(c::QChkContainer)
    n = read_attribute(c, "molecule", "natoms", Int)
    m = read_attribute(c, "molecule", "npoint", Int)
    symbols = read_dataset(c, "molecule", "symbols", String)
    lengths = read_dataset(c, "molecule", "symbol_lengths", Vector{Int})
    ghost = read_dataset(c, "molecule", "ghost", Vector{Int})
    mass = read_dataset(c, "molecule", "mass", Vector{Float64})
    position = read_dataset(c, "molecule", "position", Matrix{Float64})
    pcharge = read_dataset(c, "molecule", "point_charge", Vector{Float64})
    pposition = read_dataset(c, "molecule", "point_position", Matrix{Float64})
    _require(length(lengths) == n, "symbol_lengths")
    _require(length(ghost) == n, "ghost")
    _require(length(mass) == n, "mass")
    _require(size(position) == (3, n), "position")
    _require(length(pcharge) == m, "point_charge")
    _require(size(pposition) == (3, m), "point_position")
    _require(all(>=(0), lengths) && sum(lengths) == ncodeunits(symbols), "symbol_lengths")
    units = codeunits(symbols)
    atoms = Atom{Float64}[]
    start = 0
    for k in 1:n
        symbol = String(units[(start + 1):(start + lengths[k])])
        start += lengths[k]
        p = SVector{3, Float64}(position[1, k], position[2, k], position[3, k])
        push!(atoms, ghost[k] == 0 ? Atom(symbol, p; mass = mass[k]) : Atom(symbol, p))
    end
    points = PointCharge{Float64}[]
    for k in 1:m
        push!(points, PointCharge{Float64}(pcharge[k], SVector{3, Float64}(pposition[1, k], pposition[2, k], pposition[3, k])))
    end
    return Molecule(
        atoms; charge = read_attribute(c, "molecule", "charge", Int),
        multiplicity = read_attribute(c, "molecule", "multiplicity", Int), point_charges = points,
    )
end

function _read_basis(c::QChkContainer)
    rec = BasisRecord(
        read_attribute(c, "basis", "name", String), read_attribute(c, "basis", "nao", Int),
        read_dataset(c, "basis", "shell_atom", Vector{Int}), read_dataset(c, "basis", "shell_l", Vector{Int}),
        read_dataset(c, "basis", "shell_nprimitives", Vector{Int}),
    )
    read_attribute(c, "basis", "nshells", Int) == length(rec.l) ||
        throw(ArgumentError("scf: checkpoint field nshells differs from the length of shell_l"))
    natoms = read_attribute(c, "molecule", "natoms", Int)
    all(a -> 1 <= a <= natoms, rec.atom) ||
        throw(ArgumentError(@msg("scf: checkpoint field shell_atom holds an index outside 1:$(natoms)")))
    all(>=(0), rec.l) || throw(ArgumentError("scf: checkpoint field shell_l holds a negative angular momentum"))
    all(>=(1), rec.nprimitives) || throw(ArgumentError("scf: checkpoint field shell_nprimitives holds a count below 1"))
    return rec
end

"""
    read_checkpoint(path, ref::AbstractReference, ::Type{T}) -> (guess, mol, record)

Reads a file of [`write_checkpoint`](@ref): the [`DensityGuess`](@ref)`{nspin(ref), T}` of its
densities, orbital coefficients and occupations (the total density for a restricted reference), the
`Molecule{Float64}` and the [`BasisRecord`](@ref). Throws an `ArgumentError` naming the field
`is_unrestricted` when the file holds the other spin treatment than `ref`, naming `element_type`
when it holds another element type than `T`, and naming the group and dataset that a request does
not find or finds of another type; the errors of `read_qchk` for a file that is truncated or not a
checkpoint.
"""
function read_checkpoint(path::AbstractString, ref::AbstractReference, ::Type{T}) where {T <: AbstractFloat}
    c = read_qchk(path)
    _check_header(c, ref, T)
    guess = _read_guess(c, ref, T)
    rec = _read_basis(c)
    size(guess.P[1], 1) == rec.nao ||
        throw(ArgumentError(@msg("scf: checkpoint field nao is $(rec.nao), the density has $(size(guess.P[1], 1)) rows")))
    return guess, _read_molecule(c), rec
end

"""
    compatible(stored, mol::Molecule, bs::BasisSet, ref::AbstractReference) -> true

Whether the `stored` triple of [`read_checkpoint`](@ref) can start a run of `mol` in `bs` with `ref`:
the same number of spin channels, the same elements and ghost flags atom by atom, the same charge and
multiplicity, and the same basis (name, `nao` and every shell's atom, `l` and primitive count). The
geometry and the point charges may differ. Returns `true`, or throws an `ArgumentError` naming the first field that
differs.
"""
function compatible(stored::Tuple{DensityGuess, Molecule, BasisRecord}, mol::Molecule, bs::BasisSet, ref::AbstractReference)
    why = incompatibility(stored, mol, bs, ref)
    isempty(why) || throw(ArgumentError(why))
    return true
end

"""
    incompatibility(stored, mol::Molecule, bs::BasisSet, ref::AbstractReference) -> String

The message [`compatible`](@ref) throws for the first field of `stored` that differs from `mol`, `bs`
and `ref`, or the empty string when `stored` can start the run. Throws nothing itself.
"""
function incompatibility(stored::Tuple{DensityGuess, Molecule, BasisRecord}, mol::Molecule, bs::BasisSet, ref::AbstractReference)
    guess, smol, rec = stored
    length(guess.P) == nspin(ref) ||
        return @msg("scf: checkpoint field spin channels is $(length(guess.P)), the reference needs $(nspin(ref))")
    length(smol.atoms) == length(mol.atoms) ||
        return @msg("scf: checkpoint field natoms is $(length(smol.atoms)), the molecule has $(length(mol.atoms))")
    for (k, (a, b)) in enumerate(zip(smol.atoms, mol.atoms))
        (a.Z == b.Z && a.ghost == b.ghost) ||
            return @msg("scf: checkpoint field symbol of atom $(k) is $(a.symbol), the molecule has $(b.symbol)")
    end
    smol.charge == mol.charge ||
        return @msg("scf: checkpoint field charge is $(smol.charge), the molecule has $(mol.charge)")
    smol.multiplicity == mol.multiplicity ||
        return @msg("scf: checkpoint field multiplicity is $(smol.multiplicity), the molecule has $(mol.multiplicity)")
    now = BasisRecord(bs)
    rec.name == now.name ||
        return @msg("scf: checkpoint field basis name is $(rec.name), the basis is $(now.name)")
    rec.nao == now.nao ||
        return @msg("scf: checkpoint field nao is $(rec.nao), the basis has $(now.nao)")
    length(rec.l) == length(now.l) ||
        return @msg("scf: checkpoint field nshells is $(length(rec.l)), the basis has $(length(now.l))")
    for k in eachindex(rec.l)
        (rec.atom[k] == now.atom[k] && rec.l[k] == now.l[k] && rec.nprimitives[k] == now.nprimitives[k]) ||
            return @msg("scf: checkpoint field shell $(k) is (atom $(rec.atom[k]), l $(rec.l[k]), $(rec.nprimitives[k]) primitives), the basis has (atom $(now.atom[k]), l $(now.l[k]), $(now.nprimitives[k]) primitives)")
    end
    return ""
end
