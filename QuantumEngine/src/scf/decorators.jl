# The decorators of a method: a wrapper around an [`AbstractMethod`](@ref) whose builder wraps the
# builder of the method and adds a term to the Fock matrices and the energy.

"""
    WithField(method::AbstractMethod, field::SVector{3})

`method` in a uniform electric field `field` (atomic units, Cartesian components). Its builder adds
`Σ_k f_k D_k` to every Fock matrix, with `D_k` the dipole matrices about the origin
([`dipole`](@ref QuantumEngine.Integrals.dipole)`(bs)`), and reports the energy
`field = Σ_k f_k (tr(P D_k) − Σ_A Z_A R_A,k)` over the densities of the reference and the nuclei, which is
`−μ·f` with `μ` the dipole moment about the origin ([`dipole_moment`](@ref)). For a molecule with a net
charge it depends on the origin. The energy of the point charges of the molecule in the field is not
included. The field applies to both spins of an unrestricted reference. Throws an `ArgumentError` for a
field with an entry that is not finite.
"""
struct WithField{M <: AbstractMethod} <: AbstractMethod
    method::M
    field::SVector{3, Float64}
    function WithField{M}(method, field) where {M}
        all(isfinite, field) || throw(ArgumentError(@msg("scf: WithField needs a finite field, got ($(field[1]), $(field[2]), $(field[3]))")))
        return new{M}(method, field)
    end
end
WithField(method::AbstractMethod, field::SVector{3}) = WithField{typeof(method)}(method, SVector{3, Float64}(field))

"""
    FieldBuilder{T,B} <: AbstractFockBuilder{T}

The builder of a [`WithField`](@ref) method: the builder `inner` of the wrapped method, the dipole
matrices `D = (D_x, D_y, D_z)` (`Matrix{T}`, origin 0), the field `f` in `T` and `nuclear`, the energy
`−Σ_k f_k Σ_A Z_A R_A,k` of the nuclei in the field.
[`fock_builder`](@ref) makes one and `close` closes `inner`.
"""
struct FieldBuilder{T <: AbstractFloat, B <: AbstractFockBuilder{T}} <: AbstractFockBuilder{T}
    inner::B
    D::NTuple{3, Matrix{T}}
    f::SVector{3, T}
    nuclear::T
    FieldBuilder{T, B}(inner, D, f, nuclear) where {T, B} = new{T, B}(inner, D, f, nuclear)
end

"""
    fock_builder(m::WithField, ref, bs::BasisSet{T}, mol, S, H; kw...) -> FieldBuilder{T}

The dipole matrices of `bs` and the builder of `m.method` (`fock_builder(m.method, ref, bs, mol, S, H; kw...)`),
wrapped. The dipole matrices are computed first, so no pool of the inner builder is open when they
throw.
"""
function fock_builder(
        m::WithField, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix, H::AbstractMatrix; kw...
    ) where {T <: AbstractFloat}
    D = _dipole_matrices(m, bs)
    return _field_builder(m, D, mol, fock_builder(m.method, ref, bs, mol, S, H; kw...))
end

# The dipole matrices of `bs`, none (`0 × 0`) for the zero field, whose term vanishes.
_dipole_matrices(m::WithField, bs::BasisSet{T}) where {T} =
    iszero(m.field) ? ntuple(_ -> Matrix{T}(undef, 0, 0), 3) : dipole(bs)

# The energy `−Σ_k f_k Σ_A Z_A R_A,k` of the nuclei in the field, about the origin of the dipole matrices.
# A ghost has `Z = 0`.
function _nuclear_field_energy(field::SVector{3}, mol::Molecule)
    e = 0.0
    for a in mol.atoms, k in 1:3
        e -= field[k] * a.Z * a.position[k]
    end
    return e
end

_field_builder(m::WithField, D::NTuple{3, Matrix{T}}, mol::Molecule, inner::B) where {T, B} =
    FieldBuilder{T, B}(inner, D, SVector{3, T}(m.field), T(_nuclear_field_energy(m.field, mol)))

_check_builder(m::WithField, bs::BasisSet, nworkers::Int, memory_limit_bytes::Int, max_occupied::Int) =
    _check_builder(m.method, bs, nworkers, memory_limit_bytes, max_occupied)

function _state_builder(
        m::WithField, ref, bs::BasisSet, mol::Molecule, S, H, o::SCFOptions, maxocc::Int, boys::F, boys_eri::G, logger::Logger,
    ) where {F, G}
    D = _dipole_matrices(m, bs)
    return _field_builder(m, D, mol, _state_builder(m.method, ref, bs, mol, S, H, o, maxocc, boys, boys_eri, logger))
end

# The axes of `A` as text, in a message.
function _axes_text(A::AbstractMatrix)
    r, c = axes(A)
    return @msg("$(Int(first(r))):$(Int(last(r))) × $(Int(first(c))):$(Int(last(c)))")
end

# The builder's converted densities, which the field term is traced against.
_densities(b::Union{HFBuilder, RIBuilder}) = b.P
_densities(b::FieldBuilder) = _densities(b.inner)

Base.close(b::FieldBuilder) = close(b.inner)

park!(b::FieldBuilder) = park!(b.inner)
unpark!(b::FieldBuilder) = unpark!(b.inner)

exact_exchange(b::FieldBuilder) = exact_exchange(b.inner)

on_iteration!(b::FieldBuilder, F, S, iter::Int) = on_iteration!(b.inner, F, S, iter)

"""
    fock!(F, b::FieldBuilder{T}, P, C, occ) -> EnergyComponents{T}

`fock!` of the inner builder, then `F_σ += Σ_k f_k D_k` for every channel, and the `field` term: the inner
builder's plus the energy of the nuclei in the field, once, plus `Σ_σ Σ_k f_k tr(P_σ, D_k)` (the lower-triangle
trace of [`fock!`](@ref), on the densities as the inner builder converted them to `T`). The other terms are the
inner builder's. Throws the errors of the inner `fock!`, and an `ArgumentError` when an `F` shares memory with a dipole matrix; a `DimensionMismatch` when an `F` does not have the axes of the dipole matrices; nothing is
written to `F` when it throws. Allocates nothing.
"""
function fock!(
        F::NTuple{N, AbstractMatrix}, b::FieldBuilder{T}, P::NTuple{N, AbstractMatrix}, C::NTuple{N, AbstractMatrix},
        occ::NTuple{N, AbstractVector},
    ) where {N, T}
    # The zero field adds nothing: no dipole matrices are held and no term is formed.
    iszero(b.f) && return fock!(F, b.inner, P, C, occ)
    for σ in 1:N, k in 1:3
        Base.mightalias(F[σ], b.D[k]) &&
            throw(ArgumentError("scf: fock! needs F that shares no memory with the builder or with the other F"))
    end
    for σ in 1:N, k in 1:3
        axes(F[σ]) == axes(b.D[k]) || throw(
            DimensionMismatch(@msg("scf: fock! needs F of axes $(_axes_text(b.D[k])), got $(_axes_text(F[σ]))")),
        )
    end
    c = fock!(F, b.inner, P, C, occ)
    field = c.field + b.nuclear
    Pin = _densities(b)
    for σ in 1:N, k in 1:3
        fk, Dk, Fσ = b.f[k], b.D[k], F[σ]
        field += fk * _tr_lower(Pin[σ], Dk)
        for (x, i) in zip(Dk, eachindex(Fσ))
            Fσ[i] += fk * x
        end
    end
    return EnergyComponents{T}(
        c.one_electron, c.coulomb, c.exchange, c.xc, c.hubbard, c.vdw, c.solvation, field, c.entropy, c.nuclear,
    )
end

"""
    WithHubbard(method::AbstractMethod, U)

`method` with Dudarev's rotationally invariant +U (Phys. Rev. B 57, 1505 (1998)) on the atoms
named in `U`, a collection of `symbol => U` pairs with `U` in hartree. On each non-ghost atom whose
symbol equals a key of `U`, case included, the correlated orbitals are the Cartesian components of
its d and f shells, and `n_σ` is the block of the Löwdin density `S^{1/2} P_σ S^{1/2}` on them
(with one density, the total `P`, each spin takes half of it). The builder adds
`S^{1/2} V_σ S^{1/2}`, `V_σ = U (½ I − n_σ)` on the block, to the Fock matrix of each spin (with one
density, the potential of one spin, which is `∂E_U/∂P`) and reports
`hubbard = Σ_A Σ_σ (U_A/2)(tr n_σ − tr n_σ²)`. An atom with no d or f shell, or with `U` equal to
zero, adds nothing. Throws an `ArgumentError` for a `U` that is not finite and for a symbol given
twice.
"""
struct WithHubbard{M <: AbstractMethod} <: AbstractMethod
    method::M
    symbols::Vector{String}
    U::Vector{Float64}
    function WithHubbard{M}(method, symbols, U) where {M}
        s = Vector{String}(symbols)
        u = Vector{Float64}(U)
        length(s) == length(u) ||
            throw(ArgumentError(@msg("scf: WithHubbard needs one U per symbol, got $(length(s)) symbols and $(length(u)) values")))
        for i in eachindex(s, u)
            isfinite(u[i]) || throw(ArgumentError(@msg("scf: WithHubbard needs a finite U for $(s[i]), got $(u[i])")))
            for j in firstindex(s):(i - 1)
                s[j] == s[i] && throw(ArgumentError(@msg("scf: WithHubbard gives $(s[i]) twice")))
            end
        end
        return new{M}(method, s, u)
    end
end
WithHubbard(method::AbstractMethod, U) =
    WithHubbard{typeof(method)}(method, String[String(first(p)) for p in U], Float64[Float64(last(p)) for p in U])

"""
    HubbardBuilder{T,B} <: AbstractFockBuilder{T}

The builder of a [`WithHubbard`](@ref) method: the builder `inner` of the wrapped method and, for
the `K` correlated orbitals of all atoms with a nonzero `U`, their AO indices `idx` (block `a` is
`idx[ptr[a]:ptr[a+1]-1]`, its `U` in `u[a]`), the columns `Sc = S^{1/2}[:, idx]` and the scratch
`W` (`nao × K`), `M`, `Vk` (`K × K`) and `G` (`nao × nao`). [`fock_builder`](@ref) makes one and
`close` closes `inner`.
"""
struct HubbardBuilder{T <: AbstractFloat, B <: AbstractFockBuilder{T}} <: AbstractFockBuilder{T}
    inner::B
    idx::Vector{Int}
    ptr::Vector{Int}
    u::Vector{T}
    Sc::Matrix{T}
    W::Matrix{T}
    M::Matrix{T}
    Vk::Matrix{T}
    G::Matrix{T}
    HubbardBuilder{T, B}(inner, idx, ptr, u, Sc, W, M, Vk, G) where {T, B} = new{T, B}(inner, idx, ptr, u, Sc, W, M, Vk, G)
end

"""
    fock_builder(m::WithHubbard, ref, bs::BasisSet{T}, mol, S, H; kw...) -> HubbardBuilder{T}

`S^{1/2}` of `S` by [`lowdin_orthogonalizer!`](@ref) (whose `NumericalError` a nearly linearly
dependent basis throws), the correlated orbitals of `m` in `bs` and `mol`, and the builder of
`m.method` (`fock_builder(m.method, ref, bs, mol, S, H; kw...)`), wrapped. Everything of the
decorator is computed first, so no pool of the inner builder is open when it throws.
"""
function fock_builder(
        m::WithHubbard, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix, H::AbstractMatrix; kw...
    ) where {T <: AbstractFloat}
    idx, ptr, u = _hubbard_blocks(T, m, bs, mol)
    Shalf = _hubbard_shalf(T, bs.nao, S, false, idx)
    return _hubbard_builder(Shalf, idx, ptr, u, fock_builder(m.method, ref, bs, mol, S, H; kw...))
end

_check_builder(m::WithHubbard, bs::BasisSet, nworkers::Int, memory_limit_bytes::Int, max_occupied::Int) =
    _check_builder(m.method, bs, nworkers, memory_limit_bytes, max_occupied)

# In a state, S^{1/2} is formed as the state forms its own: the same `lowdin_orthogonalizer!` call on
# the same S under the run's `lenient`, so the two are equal.
function _state_builder(
        m::WithHubbard, ref, bs::BasisSet, mol::Molecule, S, H, o::SCFOptions, maxocc::Int, boys::F, boys_eri::G, logger::Logger,
    ) where {F, G}
    T = _options_type(o)
    idx, ptr, u = _hubbard_blocks(T, m, bs, mol)
    Shalf = _hubbard_shalf(T, bs.nao, S, o.lenient, idx)
    return _hubbard_builder(Shalf, idx, ptr, u, _state_builder(m.method, ref, bs, mol, S, H, o, maxocc, boys, boys_eri, logger))
end

_options_type(::SCFOptions{T}) where {T} = T

# `S^{1/2}` of `S`; for no correlated orbital (`idx` empty) the builder needs none, and it is
# `0 × 0`, after the same check of `S`.
function _hubbard_shalf(::Type{T}, n::Int, S::AbstractMatrix, lenient::Bool, idx::Vector{Int}) where {T}
    _check_square(S, n, "fock_builder", "S")
    isempty(idx) && return Matrix{T}(undef, 0, 0)
    Sm = Matrix{T}(undef, n, n)
    copyto!(Sm, S)
    X, Shalf = Matrix{T}(undef, n, n), Matrix{T}(undef, n, n)
    lowdin_orthogonalizer!(X, Shalf, Sm, EigenWorkspace{T}(n); lenient)
    return Shalf
end

# Whether `sh` is a correlated shell (d or f) of atom `a`.
_correlated(sh, a::Int) = sh.atom == a && (sh.l == 2 || sh.l == 3)

# Whether a non-ghost atom of `mol` with symbol `sym` has a d or f shell in `bs`.
function _hubbard_selects(sym::AbstractString, mol::Molecule, bs::BasisSet)
    for (a, atom) in enumerate(mol.atoms)
        (atom.ghost || atom.symbol != sym) && continue
        any(sh -> _correlated(sh, a), bs.shells) && return true
    end
    return false
end

# The AO indices of the d and f shells of each non-ghost atom whose symbol has a nonzero U, one block
# per atom in the order of `mol.atoms`.
function _hubbard_blocks(::Type{T}, m::WithHubbard, bs::BasisSet, mol::Molecule) where {T}
    idx, ptr, u = Int[], Int[1], T[]
    for (a, atom) in enumerate(mol.atoms)
        atom.ghost && continue
        k = findfirst(==(atom.symbol), m.symbols)
        (isnothing(k) || iszero(m.U[k])) && continue
        n0 = length(idx)
        for sh in bs.shells
            _correlated(sh, a) && append!(idx, ao_range(sh))
        end
        length(idx) == n0 && continue
        push!(ptr, length(idx) + 1)
        push!(u, T(m.U[k]))
    end
    return idx, ptr, u
end

function _hubbard_builder(Shalf::Matrix{T}, idx::Vector{Int}, ptr::Vector{Int}, u::Vector{T}, inner::B) where {T, B}
    n, K = size(Shalf, 1), length(idx)
    Sc = Shalf[:, idx]
    return HubbardBuilder{T, B}(inner, idx, ptr, u, Sc, zeros(T, n, K), zeros(T, K, K), zeros(T, K, K), zeros(T, n, n))
end

_densities(b::HubbardBuilder) = _densities(b.inner)

Base.close(b::HubbardBuilder) = close(b.inner)

park!(b::HubbardBuilder) = park!(b.inner)
unpark!(b::HubbardBuilder) = unpark!(b.inner)

exact_exchange(b::HubbardBuilder) = exact_exchange(b.inner)

on_iteration!(b::HubbardBuilder, F, S, iter::Int) = on_iteration!(b.inner, F, S, iter)

"""
    fock!(F, b::HubbardBuilder{T}, P, C, occ) -> EnergyComponents{T}

`fock!` of the inner builder, then for each channel the +U terms of [`WithHubbard`](@ref) on the
densities as the inner builder converted them to `T`: `M = Scᵀ P_σ Sc` (the correlated block of
`S^{1/2} P_σ S^{1/2}`, mirrored from its lower triangle so it is exactly symmetric, halved for one
density), `V` block by block, and `F_σ += Sc V Scᵀ`, mirrored from its lower triangle. The
`hubbard` term is the inner builder's plus `Σ_A Σ_σ (U_A/2)(tr n_σ − tr n_σ²)`; the other terms are
the inner builder's. Throws the errors of the inner `fock!`, an `ArgumentError` when `Base.mightalias`
finds an `F` sharing memory with the builder's `nao × nao` scratch `G` (the only scratch an `F` of
the checked axes can be), and a `DimensionMismatch` when an `F` does not have the axes of `G`
(`1:nao × 1:nao`); nothing is written to `F` when it throws. Allocates nothing.
"""
function fock!(
        F::NTuple{N, AbstractMatrix}, b::HubbardBuilder{T}, P::NTuple{N, AbstractMatrix}, C::NTuple{N, AbstractMatrix},
        occ::NTuple{N, AbstractVector},
    ) where {N, T}
    # No correlated orbital: the builder holds no scratch and adds nothing.
    isempty(b.idx) && return fock!(F, b.inner, P, C, occ)
    G = b.G
    for σ in 1:N
        Base.mightalias(F[σ], G) &&
            throw(ArgumentError("scf: fock! needs F that shares no memory with the builder's scratch G"))
        axes(F[σ]) == axes(G) ||
            throw(DimensionMismatch(@msg("scf: fock! needs F of axes $(_axes_text(G)), got $(_axes_text(F[σ]))")))
    end
    c = fock!(F, b.inner, P, C, occ)
    hubbard = c.hubbard
    Pin = _densities(b)
    Sc, W, M, Vk = b.Sc, b.W, b.M, b.Vk
    half = T(1) / 2
    # One density is the total of two equal spins: each takes half, and the energy counts both.
    f = N == 1 ? half : one(T)
    spins = N == 1 ? 2 : 1
    for σ in 1:N
        mul!(W, Pin[σ], Sc)
        mul!(M, transpose(Sc), W)
        _mirror_lower!(M)
        fill!(Vk, zero(T))
        for a in eachindex(b.u)
            ua, r = b.u[a], b.ptr[a]:(b.ptr[a + 1] - 1)
            trn, trn2 = zero(T), zero(T)
            for j in r
                trn += f * M[j, j]
                for i in r
                    nij = f * M[i, j]
                    trn2 += nij * nij
                    Vk[i, j] = (i == j ? ua * half : zero(T)) - ua * nij
                end
            end
            hubbard += spins * (ua / 2) * (trn - trn2)
        end
        mul!(W, Sc, Vk)
        mul!(G, W, transpose(Sc))
        _mirror_lower!(G)
        Fσ = F[σ]
        for (x, i) in zip(G, eachindex(Fσ))
            Fσ[i] += x
        end
    end
    return EnergyComponents{T}(
        c.one_electron, c.coulomb, c.exchange, c.xc, hubbard, c.vdw, c.solvation, c.field, c.entropy, c.nuclear,
    )
end
