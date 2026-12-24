# The superposition-of-atomic-densities guess: the ground-state configuration table, the
# spherically averaged restricted atomic runs and the assembly of the molecular guess.

# Electrons in the s, p, d and f subshells of the neutral atoms Z = 1–36, from the ground-state
# configurations of the NIST Atomic Spectra Database (A. Kramida, Yu. Ralchenko, J. Reader and NIST
# ASD Team, NIST Atomic Spectra Database, version 5.11, National Institute of Standards and
# Technology, https://physics.nist.gov/asd). Cr is 3d5 4s1, Cu 3d10 4s1.
const _NEUTRAL_CONFIGURATIONS = (
    (1, 0, 0, 0), (2, 0, 0, 0),                                                     # H, He
    (3, 0, 0, 0), (4, 0, 0, 0), (4, 1, 0, 0), (4, 2, 0, 0), (4, 3, 0, 0),           # Li–N
    (4, 4, 0, 0), (4, 5, 0, 0), (4, 6, 0, 0),                                       # O–Ne
    (5, 6, 0, 0), (6, 6, 0, 0), (6, 7, 0, 0), (6, 8, 0, 0), (6, 9, 0, 0),           # Na–P
    (6, 10, 0, 0), (6, 11, 0, 0), (6, 12, 0, 0),                                    # S–Ar
    (7, 12, 0, 0), (8, 12, 0, 0),                                                   # K, Ca
    (8, 12, 1, 0), (8, 12, 2, 0), (8, 12, 3, 0), (7, 12, 5, 0), (8, 12, 5, 0),      # Sc–Mn
    (8, 12, 6, 0), (8, 12, 7, 0), (8, 12, 8, 0), (7, 12, 10, 0), (8, 12, 10, 0),    # Fe–Zn
    (8, 13, 10, 0), (8, 14, 10, 0), (8, 15, 10, 0), (8, 16, 10, 0), (8, 17, 10, 0), # Ga–Br
    (8, 18, 10, 0),                                                                 # Kr
)

# The ions of the table, `(Z, charge, (s, p, d, f))`, from the same database: Cu⁺ 3d10, Cu²⁺ 3d9,
# Zn²⁺ 3d10.
const _ION_CONFIGURATIONS = ((29, 1, (6, 12, 10, 0)), (29, 2, (6, 12, 9, 0)), (30, 2, (6, 12, 10, 0)))

"""
    ground_state_configuration(Z::Integer, charge::Integer) -> NTuple{4,Int}

The electrons in the s, p, d and f subshells of the ground-state configuration of the atom of
atomic number `Z` with charge `charge`, from the ground-state configurations of the NIST Atomic
Spectra Database (A. Kramida, Yu. Ralchenko, J. Reader and NIST ASD Team, NIST Atomic Spectra
Database, version 5.11, https://physics.nist.gov/asd). The table holds the neutral atoms
`Z = 1–36` (Cr is 3d5 4s1 and Cu 3d10 4s1: `(7, 12, 5, 0)` and `(7, 12, 10, 0)`) and the ions
Cu⁺ (3d10), Cu²⁺ (3d9) and Zn²⁺ (3d10). Their sum is `Z − charge`.

Throws an `ArgumentError` naming the atom and charge for any other pair.
"""
function ground_state_configuration(Z::Integer, charge::Integer)
    z, q = Int(Z), Int(charge)
    iszero(q) && 1 <= z <= length(_NEUTRAL_CONFIGURATIONS) && return _NEUTRAL_CONFIGURATIONS[z]
    for (zi, qi, c) in _ION_CONFIGURATIONS
        (zi == z && qi == q) && return c
    end
    throw(
        ArgumentError(
            @msg("scf: no ground-state configuration for Z = $(z) with charge $(q); the table holds the neutral atoms Z = 1–36 and Cu⁺, Cu²⁺ and Zn²⁺")
        )
    )
end

# The orbitals with nonzero occupation of a configuration (`2l + 1` per started subshell) and the
# electrons and holes of its partly filled subshells.
function _configuration_counts(c::NTuple{4, Int})
    nocc, e, h = 0, 0, 0
    for l in 0:3
        cap = 2(2l + 1)
        nocc += (2l + 1) * cld(c[l + 1], cap)
        r = c[l + 1] % cap
        if r > 0
            e += r
            h += cap - r
        end
    end
    return nocc, e, h
end

"""
    SADGuess(; charges = nothing, spins = nothing)

The superposition-of-atomic-densities guess (J. Almlöf, K. Faegri Jr. and K. Korsell, J. Comput.
Chem. 3, 385–399 (1982), doi:10.1002/jcc.540030314; J. H. van Lenthe, R. Zwaans, H. J. J. van Dam
and M. F. Guest, J. Comput. Chem. 27, 926–932 (2006), doi:10.1002/jcc.20393).
Every atom with electrons contributes the density of a spin-restricted, spherically averaged
Hartree–Fock run of the atom alone, with charge `charges[A]`, in the molecule's basis functions on
that atom; the molecular guess is the block-diagonal sum of these densities over the atoms' AO
ranges.

- The atomic run occupies, for each angular momentum `l`, the lowest orbitals of that `l` with the
  electrons of [`ground_state_configuration`](@ref)`(Z, charges[A])`, 2 per orbital, and spreads
  the electrons of a partly filled subshell equally over its `2l + 1` orbitals. An orbital's `l` is
  the one on whose components it has the largest Mulliken weight; a Cartesian shell of angular
  momentum `L` holds components of `l = L, L − 2, …` (the `x² + y² + z²` combination of a d shell
  is of `l = 0`, the three `r²·p` combinations of an f shell of `l = 1`). The density is
  spherical, holds `Z − charges[A]` electrons, and for a closed-shell atom (Ne, Ar, Zn) is the
  atom's RHF density. One run is made per distinct element, charge and shells, within one guess.
- A restricted reference takes the sum `P`. An unrestricted one takes
  `P_α,β = ½P_A ± ½ m_A D_A` on each atom, with `m_A = spins[A]` (unpaired electrons, `+` α and
  `−` β; a broken-symmetry pattern is a sign pattern) and `D_A` the density of the atom's partly
  filled subshells with one electron in all, spread equally over their orbitals.
- The guess orbitals of each channel are the natural orbitals of its density (the eigenvectors of
  `S^{1/2} P_σ S^{1/2}`, transformed by `S^{-1/2}`), in descending order of occupation, with the
  eigenvalues as occupations. Past the guess's occupied count (the orbitals of nonzero occupation
  of the atomic runs, summed over the atoms; the rank of `P_σ` is at most that) the occupations
  are zero. The superposition is not idempotent, so an eigenvalue can exceed `g` (2 restricted, 1
  unrestricted): such an orbital takes the occupation `g` and its column is scaled by
  `√(eigenvalue / g)`, so that `C diag(occ) Cᵀ = P_σ` with every occupation in `[0, g]`. These
  orbitals are read only by the exchange of an `RIJK` or `RIK` builder in the first iteration, which takes them
  `nalpha(mol)` at a time.

`charges` and `spins` default to zero on every atom; given, each holds one integer per atom in the
order of `mol.atoms` (copied in iteration order). The sum of `charges` need not equal the molecular
charge: the first Roothaan solve occupies the molecule's electrons. `SCFState` checks, before
computing any integral, that each given vector has one entry per atom, that every atom with
electrons has a configuration in the table (a ghost atom contributes nothing and must have charge
and spin zero), that `|m_A|` is at most the electrons and at most the holes of the partly filled
subshells of its configuration, and that a restricted reference has every `m_A` zero; each
violation throws an `ArgumentError`. A basis with fewer orbitals of some `l` on an atom than its
configuration needs throws an `ArgumentError` from the atomic run.
"""
struct SADGuess
    charges::Vector{Int}
    spins::Vector{Int}
end

SADGuess(; charges = nothing, spins = nothing) = SADGuess(_per_atom(charges), _per_atom(spins))

_per_atom(::Nothing) = Int[]
_per_atom(v::AbstractVector{<:Integer}) = copyto!(Vector{Int}(undef, length(v)), v)

# The per-atom value `k` of a guess vector, zero when the vector is empty.
_atom_value(v::Vector{Int}, k::Int) = isempty(v) ? 0 : v[k]

# The guess's checks that need only the molecule: the vector lengths, the configurations and the
# spins.
function _check_guess_atoms(::SADGuess, ::RestrictedOpenReference, ::Molecule)
    throw(ArgumentError(@msg("scf: SADGuess with a RestrictedOpenReference is not defined: its guess has one set of orbitals per spin and the restricted open-shell run needs one set")))
end
function _check_guess_atoms(g::SADGuess, ref::AbstractReference, mol::Molecule)
    atoms = mol.atoms
    nat = length(atoms)
    for (v, name) in ((g.charges, "charges"), (g.spins, "spins"))
        isempty(v) || length(v) == nat ||
            throw(ArgumentError(@msg("scf: SADGuess $(name) has $(length(v)) entries for $(nat) atoms")))
    end
    for (k, a) in enumerate(atoms)
        q, m = _atom_value(g.charges, k), _atom_value(g.spins, k)
        if iszero(a.Z)
            (iszero(q) && iszero(m)) || throw(ArgumentError(@msg("scf: SADGuess gives ghost atom $(k) a charge or a spin")))
            continue
        end
        ref isa RestrictedReference && !iszero(m) &&
            throw(ArgumentError(@msg("scf: SADGuess gives atom $(k) the spin $(m); a restricted reference takes no spins")))
        _, e, h = _configuration_counts(ground_state_configuration(a.Z, q))
        abs(m) <= min(e, h) || throw(
            ArgumentError(@msg("scf: SADGuess spin $(m) of atom $(k) (Z = $(a.Z), charge $(q)) exceeds the $(e) electrons or $(h) holes of its partly filled subshells"))
        )
    end
    return nothing
end

# The guess that `DefaultGuess` stands for: the atomic densities for a restricted run where they are defined, else GWH.
# Any other guess is returned as it is.
function _resolve_default(g::StartGuess{N, T}, ref::AbstractReference, mol::Molecule, bs::BasisSet) where {N, T}
    g.kind === DEFAULT_GUESS || return g
    atomic = ref isa RestrictedReference && _has_atomic_densities(mol, bs)
    return StartGuess{N, T}(atomic ? SAD_GUESS : GWH_GUESS)
end

# Whether every atom has a configuration in the table and the functions that it occupies.
function _has_atomic_densities(mol::Molecule, bs::BasisSet)
    for (k, a) in enumerate(mol.atoms)
        iszero(a.Z) && continue
        a.Z <= length(_NEUTRAL_CONFIGURATIONS) || return false
        c = _NEUTRAL_CONFIGURATIONS[a.Z]
        for l in 0:3
            # A Cartesian shell of angular momentum L has one component of each l = L, L - 2, ….
            have = count(s -> s.atom == k && s.l >= l && iseven(s.l - l), bs.shells)
            have >= cld(c[l + 1], 2(2l + 1)) || return false
        end
    end
    return true
end

# The occupied orbitals of the guess: those of nonzero occupation of the atomic runs, summed.
function _guess_occupied(g::SADGuess, mol::Molecule)
    n = 0
    for (k, a) in enumerate(mol.atoms)
        iszero(a.Z) && continue
        n += _configuration_counts(ground_state_configuration(a.Z, _atom_value(g.charges, k)))[1]
    end
    return n
end

# The occupation rule of a spherically averaged restricted atomic run: per angular momentum
# `l = 0, …, lmax` the projector `Π[l + 1]` of AO coefficient vectors onto the components of that
# `l` and the electrons `counts[l + 1]`, with the scratch of the classification. Empty for every run
# but the atomic runs of `SADGuess`.
struct _SphericalAtom{T}
    Π::Vector{Matrix{T}}
    counts::Vector{Int}
    SC::Matrix{T}
    ΠC::Matrix{T}
    best::Vector{T}
    lclass::Vector{Int}
    seen::Vector{Int}
end

_SphericalAtom{T}() where {T} = _SphericalAtom{T}(Matrix{T}[], Int[], zeros(T, 0, 0), zeros(T, 0, 0), T[], Int[], Int[])

function _SphericalAtom{T}(bs::BasisSet, c::NTuple{4, Int}) where {T}
    n = bs.nao
    lmax = 3
    for s in bs.shells
        lmax = max(lmax, s.l)
    end
    Π = [zeros(T, n, n) for _ in 0:lmax]
    for s in bs.shells
        r = ao_range(s)
        for l in s.l:-2:0
            Π[l + 1][r, r] .= _cartesian_l_projector(T, s.l, l)
        end
    end
    counts = zeros(Int, lmax + 1)
    for l in 0:3
        counts[l + 1] = c[l + 1]
    end
    return _SphericalAtom{T}(Π, counts, zeros(T, n, n), zeros(T, n, n), zeros(T, n), zeros(Int, n), zeros(Int, lmax + 1))
end

# The projector, on the AO coefficients of a Cartesian shell of angular momentum `L`, onto its
# components of angular momentum `l` (`L − l` even). On the polynomial coefficients of
# `x^a y^b z^c` the operator `L̂² p = L(L + 1)p − r²∇²p` has eigenvalues `l'(l' + 1)`,
# `l' = L, L − 2, …`, and the projector is `∏_{l' ≠ l} (L̂² − l'(l' + 1)) / (l(l + 1) − l'(l' + 1))`.
# An AO coefficient `c_μ` is the polynomial coefficient `c_μ d_μ`, `d_μ` the component's
# normalization relative to the shell's, so the AO form is `D⁻¹ Π D`.
function _cartesian_l_projector(::Type{T}, L::Int, l::Int) where {T}
    nc = ncart(L)
    comps = [cartesian_component(L, i) for i in 1:nc]
    M = zeros(Float64, nc, nc)
    for j in 1:nc
        M[j, j] += L * (L + 1)
        c = comps[j]
        for ax in 1:3
            e = c[ax]
            e >= 2 || continue
            for t in 1:3
                m = ntuple(i -> c[i] - 2 * (i == ax) + 2 * (i == t), 3)
                M[findfirst(==(m), comps)::Int, j] -= e * (e - 1)
            end
        end
    end
    Π = Matrix{Float64}(undef, nc, nc)
    for j in 1:nc, i in 1:nc
        Π[i, j] = i == j
    end
    λ = l * (l + 1)
    for lp in L:-2:0
        lp == l && continue
        λp = lp * (lp + 1)
        A = copy(M)
        for i in 1:nc
            A[i, i] -= λp
        end
        Π = (A * Π) ./ (λ - λp)
    end
    d = [primitive_norm(1.0, c[1], c[2], c[3]) for c in comps]
    return T[Π[i, j] * d[j] / d[i] for i in 1:nc, j in 1:nc]
end

# The occupations of a spherically averaged restricted atomic run into `occ`: each orbital (column
# of `C`, in ascending energy) is classified by the largest Mulliken weight `(Π_l c)ᵀ S c` (the
# components of different `l` are `S`-orthogonal), and the orbitals of each `l`, in order, take 2
# electrons up to the filled subshells of `counts[l + 1]`, then the remaining electrons spread
# equally over the next `2l + 1`. Throws an `ArgumentError` when the orbitals of some `l` are fewer
# than the configuration needs. Returns the entropy term, zero. Allocates nothing.
function _spherical_occupations!(occ::AbstractVector{T}, C::Matrix{T}, S::Matrix{T}, r::_SphericalAtom{T}) where {T}
    n = size(C, 2)
    mul!(r.SC, S, C)
    fill!(r.best, -one(T))
    for l in eachindex(r.Π)
        mul!(r.ΠC, r.Π[l], C)
        for k in 1:n
            w = zero(T)
            for μ in axes(C, 1)
                w += r.ΠC[μ, k] * r.SC[μ, k]
            end
            if w > r.best[k]
                r.best[k] = w
                r.lclass[k] = l - 1
            end
        end
    end
    fill!(r.seen, 0)
    o1 = first(axes(occ, 1)) - 1
    for k in 1:n
        l = r.lclass[k]
        j = (r.seen[l + 1] += 1)
        m = 2l + 1
        N = r.counts[l + 1]
        full = N ÷ (2m)
        x = j <= m * full ? T(2) : j <= m * (full + 1) ? T(N - 2m * full) / T(m) : zero(T)
        occ[o1 + k] = x
    end
    for l in eachindex(r.counts)
        m = 2l - 1
        need = m * cld(r.counts[l], 2m)
        r.seen[l] >= need || throw(
            ArgumentError(@msg("scf: the atom's basis has $(r.seen[l]) orbitals of l = $(l - 1); its configuration needs $(need)"))
        )
    end
    return zero(T)
end

function _guess!(P, C, ε, occ, g::_SphericalAtom{T}, S, H, X, ws::EigenWorkspace{T}, nelec, o) where {T}
    core_guess!(C[1], ε[1], H, X, ws)
    _spherical_occupations!(occ[1], C[1], S, g)
    density!(P[1], C[1], occ[1], ws)
    return zero(T)
end

# The basis of the shells of atom `a` (contiguous in the AO order), renumbered to start at AO 1
# and to belong to atom 1, and the AO range of those shells in `bs`.
function _atom_basis(bs::BasisSet{T}, a::Int) where {T}
    shells = Shell{T}[]
    lo, hi = 0, -1
    for s in bs.shells
        s.atom == a || continue
        r = ao_range(s)
        if isempty(shells)
            lo = first(r)
        else
            first(r) == hi + 1 || throw(ArgumentError(@msg("scf: SADGuess needs the shells of atom $(a) contiguous in the AO order")))
        end
        hi = last(r)
        push!(shells, Shell{T}(s.center, 1, s.l, s.exponents, s.coefficients, s.ao_offset - lo + 1))
    end
    n = isempty(shells) ? 0 : hi - lo + 1
    return BasisSet{T}(shells, n, bs.name), lo:hi
end

# Whether two one-atom bases hold the same shells.
function _same_shells(a::BasisSet, b::BasisSet)
    length(a.shells) == length(b.shells) || return false
    for (s, t) in zip(a.shells, b.shells)
        (s.l == t.l && s.exponents == t.exponents && s.coefficients == t.coefficients) || return false
    end
    return true
end

# The options of an atomic run: those of the molecule without smearing and with at least 100 iterations, so that a
# small limit for the molecule does not end the run of an atom.
function _atomic_options(o::SCFOptions{T}) where {T}
    return SCFOptions{T}(
        max(o.max_iterations, 100), o.energy_tol, o.commutator_tol, o.density_tol, o.auto_tolerances, o.converge_all, o.diis,
        o.diis_subspace, o.diis_start, o.damping, o.level_shift, o.auto_stabilize, o.robust, o.diis_reset_threshold,
        o.beta_break, :none, zero(T), o.nworkers, o.memory_limit_bytes, o.lenient, o.rohf_canonicalization,
        zero(T),
    )
end

# The prepared `SADGuess` of a state: per atom its atomic density `P_A` and open-subshell density
# `D_A` (shared between atoms of one kind; `0 × 0` for an atom without electrons or basis
# functions), its AO range and spin, the occupied count of the guess, `S^{1/2}` and two `nao × nao`
# scratch matrices.
struct _SADStart{T}
    atoms_P::Vector{Matrix{T}}
    open_D::Vector{Matrix{T}}
    ranges::Vector{UnitRange{Int}}
    spins::Vector{T}
    nocc::Int
    Shalf::Matrix{T}
    M1::Matrix{T}
    M2::Matrix{T}
end

# The prepared guess of a state: the atomic runs of `SADGuess`.
_prepare_guess(g::SADGuess, mol, bs, Shalf, o, boys::F, boys_eri::G) where {F, G} =
    _prepare_sad(g, mol, bs, Shalf, o, boys, boys_eri)
function _prepare_sad(
        g::SADGuess, mol::Molecule, bs::BasisSet{T}, Shalf::Matrix{T}, o::SCFOptions{T}, boys::F, boys_eri::G,
    ) where {T, F, G}
    atoms = collect(mol.atoms)
    nat = length(atoms)
    n = bs.nao
    atoms_P, open_D = Matrix{T}[], Matrix{T}[]
    ranges = UnitRange{Int}[]
    # One entry per atomic run: its Z, its charge and the atom's basis.
    runs = Tuple{Int, Int, BasisSet{T}}[]
    run_P, run_D = Matrix{T}[], Matrix{T}[]
    ao = _atomic_options(o)
    for k in 1:nat
        a = atoms[k]
        q = _atom_value(g.charges, k)
        bsa, r = _atom_basis(bs, k)
        push!(ranges, r)
        if iszero(a.Z) || iszero(bsa.nao)
            push!(atoms_P, zeros(T, 0, 0))
            push!(open_D, zeros(T, 0, 0))
            continue
        end
        j = findfirst(x -> x[1] == a.Z && x[2] == q && _same_shells(x[3], bsa), runs)
        if isnothing(j)
            PA, DA = _sad_atom(a, q, bsa, ao, boys, boys_eri)
            push!(runs, (a.Z, q, bsa))
            push!(run_P, PA)
            push!(run_D, DA)
            j = length(runs)
        end
        push!(atoms_P, run_P[j])
        push!(open_D, run_D[j])
    end
    spins = T[T(_atom_value(g.spins, k)) for k in 1:nat]
    return _SADStart{T}(atoms_P, open_D, ranges, spins, _guess_occupied(g, mol), Shalf, zeros(T, n, n), zeros(T, n, n))
end

# The J/K path of an atomic run and its options with the workers that pay there: the stored integrals, which take the time of about one
# integral-direct Fock build, or, where the memory limit does not hold them, that build with the buffers of one worker.
function _atomic_path(bsa::BasisSet{T}, o::SCFOptions{T}) where {T}
    w = run_workers(HartreeFock(JKPath{T}(PackedJK())), bsa, o.nworkers)
    fits = _packed_fits(T, bsa, w, o.memory_limit_bytes)
    return JKPath{T}(fits ? PackedJK() : DirectJK()), _with_resources(o, fits ? w : 1, o.memory_limit_bytes)
end

# The spherically averaged restricted run of atom `a` with charge `q` in its basis `bsa`: its
# density and the density of its partly filled subshells with one electron in all.
function _sad_atom(a::Atom, q::Int, bsa::BasisSet{T}, o::SCFOptions{T}, boys::F, boys_eri::G) where {T, F, G}
    c = ground_state_configuration(a.Z, q)
    ne = a.Z - q
    # The multiplicity only satisfies `Molecule`'s parity check: the restricted run with the
    # `_SphericalAtom` rule holds all `ne` electrons in one channel. The run enters `_new_state`
    # directly, so it never prepares a guess of its own.
    mol = Molecule([a]; charge = q, multiplicity = isodd(ne) ? 2 : 1)
    rule = _SphericalAtom{T}(bsa, c)
    path, options = _atomic_path(bsa, o)
    st = _new_state(
        RestrictedReference(), mol, bsa, HartreeFock(path), options, StartGuess{1, T}(SPHERICAL_GUESS), rule, nalpha(mol), nothing, nothing,
        Logger(devnull, devnull; verbosity = Silent), boys, boys_eri,
    )
    r = try
        resume_scf(st)
    finally
        close(st)
    end
    n = bsa.nao
    C, occ = r.mo_coefficients[1], r.occupations[1]
    D = zeros(T, n, n)
    nopen = 0
    for k in eachindex(occ)
        x = occ[k]
        (zero(T) < x < T(2)) || continue
        nopen += 1
        for j in 1:n, i in 1:n
            D[i, j] += C[i, k] * C[j, k]
        end
    end
    nopen > 0 && (D ./= nopen)
    return r.density[1], D
end

# The block-diagonal guess densities into `P`, `Pα` and `Pβ`, returning `P`: zero outside the atoms'
# blocks, and on the block `r = ranges[A]` of each atom with a density `P[r, r] = atoms_P[A]`,
# `Pα[r, r] = ½ atoms_P[A] + ½ spins[A] open_D[A]` and `Pβ[r, r] = ½ atoms_P[A] − ½ spins[A] open_D[A]`.
# The matrices are indexed through their axes. Allocates nothing.
function _sad_assemble!(
        P::AbstractMatrix{T}, Pα::AbstractMatrix{T}, Pβ::AbstractMatrix{T}, atoms_P::Vector{Matrix{T}},
        open_D::Vector{Matrix{T}}, ranges::Vector{UnitRange{Int}}, spins::Vector{T},
    ) where {T}
    fill!(P, zero(T))
    fill!(Pα, zero(T))
    fill!(Pβ, zero(T))
    r0, c0 = first(axes(P, 1)) - 1, first(axes(P, 2)) - 1
    ra, ca = first(axes(Pα, 1)) - 1, first(axes(Pα, 2)) - 1
    rb, cb = first(axes(Pβ, 1)) - 1, first(axes(Pβ, 2)) - 1
    half = T(0.5)
    for A in eachindex(atoms_P, open_D, ranges, spins)
        PA, DA, r = atoms_P[A], open_D[A], ranges[A]
        isempty(PA) && continue
        m = half * spins[A]
        o = first(r) - 1
        for j in axes(PA, 2), i in axes(PA, 1)
            p, d = PA[i, j], DA[i, j]
            P[r0 + o + i, c0 + o + j] = p
            Pα[ra + o + i, ca + o + j] = half * p + m * d
            Pβ[rb + o + i, cb + o + j] = half * p - m * d
        end
    end
    return P
end

function _guess!(P, C, ε, occ, g::_SADStart{T}, S, H, X, ws::EigenWorkspace{T}, nelec, o) where {T}
    if length(P) == 1
        _sad_assemble!(P[1], g.M1, g.M2, g.atoms_P, g.open_D, g.ranges, g.spins)
    else
        _sad_assemble!(g.M1, P[1], P[2], g.atoms_P, g.open_D, g.ranges, g.spins)
    end
    gσ = T(_orbital_electrons(length(P)))
    for σ in eachindex(P)
        _natural_orbitals!(C[σ], occ[σ], P[σ], X, g, ws, gσ)
        fill!(ε[σ], zero(T))
    end
    return zero(T)
end

# The natural orbitals of `P` into `C` (`X V` with `V` the eigenvectors of `S^{1/2} P S^{1/2}`,
# descending) and their occupations `n_k` into `occ`: zero past `start.nocc` (the rank of `P`) and
# for a rounding-level negative `n_k`. An occupation above `g` (overlapping atomic densities are
# not idempotent) is stored as `g` with its column scaled by `√(n_k / g)`, so `C diag(occ) Cᵀ = P`
# holds with every occupation in `[0, g]`, the range the RI-K builders take.
function _natural_orbitals!(C::Matrix{T}, occ::Vector{T}, P::Matrix{T}, X::Matrix{T}, start::_SADStart{T}, ws::EigenWorkspace{T}, g::T) where {T}
    n = ws.n
    mul!(start.M1, start.Shalf, P)
    mul!(start.M2, start.M1, start.Shalf)
    symmetric_eigen!(ws.λ, ws.V, start.M2, ws)
    mul!(start.M1, X, ws.V)
    for k in 1:n
        src = n + 1 - k
        x = k <= start.nocc ? max(ws.λ[src], zero(T)) : zero(T)
        f = x > g ? sqrt(x / g) : one(T)
        occ[k] = min(x, g)
        for i in 1:n
            C[i, k] = f * start.M1[i, src]
        end
    end
    return C
end

# The `StartGuess` of a `SADGuess`.
_start_guess(g::SADGuess, ref::AbstractReference, ::Type{T}) where {T} =
    StartGuess{nspin(ref), T}(SAD_GUESS, g.charges, g.spins, DensityGuess{nspin(ref), T}[])

"""
    atomic_densities(mol::Molecule, bs::BasisSet{T}; options = SCFOptions{T}()) -> Vector{Matrix{T}}

For each atom of `mol`, the density matrix of the neutral, spherically averaged free atom in the basis
functions of `bs` on that atom (`n × n` for its `n` functions, in their order), as [`SADGuess`](@ref)
prepares it: the diagonal block of the promolecular density. It is `0 × 0` for a ghost atom and for an
atom without basis functions. Atoms of one element with the same shells share one matrix. `options`
gives the tolerances of the atomic runs. Throws the errors of [`SADGuess`](@ref) for an element outside
its configuration table and for a basis too small for the configuration.
"""
function atomic_densities(mol::Molecule, bs::BasisSet{T}; options::SCFOptions{T} = SCFOptions{T}()) where {T}
    guess = SADGuess()
    _check_guess_atoms(guess, RestrictedReference(), mol)
    # The atomic runs do not read the molecule's `S^{1/2}`; only the natural orbitals of the guess do.
    return _prepare_sad(guess, mol, bs, zeros(T, 0, 0), options, boys!, boys!).atoms_P
end
