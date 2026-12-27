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
_with_path(f::F, m::WithField) where {F} = WithField(_with_path(f, m.method), m.field)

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
_densities(b::HFBuilder) = b.P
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
    WithHubbard(method::AbstractMethod, U; projection = :spherical)

`method` with the rotationally invariant +U of one parameter, `E_U = (U/2) Σ_σ tr[n_σ(1 − n_σ)]` (Cococcioni and
de Gironcoli, Phys. Rev. B 71, 035105 (2005), eq. (9)), on the atoms named in `U`, a collection of `symbol => U`
pairs with `U` in hartree. The correlated orbitals are those of the d and f shells of each non-ghost atom whose symbol
equals a key of `U`, case included, and `n_σ` is the block of the density `P_σ` on them in a Löwdin-orthogonalized
basis (with one density, the total `P`, each spin takes half of it):

- `projection = :spherical`: the Cartesian components of every shell of the molecule are first combined into functions
  of pure angular momentum. `n_σ` holds the `2l + 1` functions of angular momentum `l` of all shells of that `l` on
  the atom, one block for the d and one for the f shells. The energy does not depend on the orientation of the
  molecule.
- `projection = :cartesian`: the Cartesian components of the d and f shells themselves, 6 per d and 10 per f shell, in one
  block per atom. They include an s function per d shell and three p functions per f shell, and the energy depends on
  the orientation of the molecule.

With `Q` the correlated columns such that `n_σ = Qᵀ P_σ Q`, the builder adds `Q V_σ Qᵀ`, `V_σ = U (½ I − n_σ)` on each block,
to the Fock matrix of each spin (with one density, the potential of one spin, which is `∂E_U/∂P`) and reports
`hubbard = Σ_blocks Σ_σ (U/2)(tr n_σ − tr n_σ²)`. An atom with no d or f shell, or with `U` equal to zero, adds nothing.
Throws an `ArgumentError` for a `U` that is not finite, a symbol given twice and another `projection`.
"""
struct WithHubbard{M <: AbstractMethod} <: AbstractMethod
    method::M
    symbols::Vector{String}
    U::Vector{Float64}
    projection::Symbol
    function WithHubbard{M}(method, symbols, U, projection = :spherical) where {M}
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
        projection === :spherical || projection === :cartesian ||
            throw(ArgumentError(@msg("scf: the projection of WithHubbard is :spherical or :cartesian, got :$(projection)")))
        return new{M}(method, s, u, projection)
    end
end
WithHubbard(method::AbstractMethod, U; projection::Symbol = :spherical) =
    WithHubbard{typeof(method)}(method, String[String(first(p)) for p in U], Float64[Float64(last(p)) for p in U], projection)
function _with_path(f::F, m::WithHubbard) where {F}
    inner = _with_path(f, m.method)
    return WithHubbard{typeof(inner)}(inner, m.symbols, m.U, m.projection)
end

"""
    HubbardBuilder{T,B} <: AbstractFockBuilder{T}

The builder of a [`WithHubbard`](@ref) method: the builder `inner` of the wrapped method and, for
the `K` correlated orbitals of all atoms with a nonzero `U`, their indices `idx` in the orthogonalized
basis (block `a` is `idx[ptr[a]:ptr[a+1]-1]`, its `U` in `u[a]`), their columns `Sc` (`nao × K`), which give the
occupations `n_σ = Scᵀ P_σ Sc`, and the scratch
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

The correlated orbitals of `m` in `bs` and `mol`, orthogonalized by [`lowdin_orthogonalizer!`](@ref) (whose
`NumericalError` a nearly linearly dependent basis throws), and the builder of
`m.method` (`fock_builder(m.method, ref, bs, mol, S, H; kw...)`), wrapped. Everything of the
decorator is computed first, so no pool of the inner builder is open when it throws.
"""
function fock_builder(
        m::WithHubbard, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix, H::AbstractMatrix; kw...
    ) where {T <: AbstractFloat}
    idx, ptr, u = _hubbard_blocks(T, m, bs, mol)
    Sc = _hubbard_columns(T, m, bs, S, false, idx, Logger(devnull, devnull; verbosity = Silent))
    return _hubbard_builder(Sc, idx, ptr, u, fock_builder(m.method, ref, bs, mol, S, H; kw...))
end

_check_builder(m::WithHubbard, bs::BasisSet, nworkers::Int, memory_limit_bytes::Int, max_occupied::Int) =
    _check_builder(m.method, bs, nworkers, memory_limit_bytes, max_occupied)

# In a state, the correlated orbitals are orthogonalized under the run's `lenient`, as the state's own basis is.
function _state_builder(
        m::WithHubbard, ref, bs::BasisSet, mol::Molecule, S, H, o::SCFOptions, maxocc::Int, boys::F, boys_eri::G, logger::Logger,
    ) where {F, G}
    T = _options_type(o)
    idx, ptr, u = _hubbard_blocks(T, m, bs, mol)
    Sc = _hubbard_columns(T, m, bs, S, o.lenient, idx, logger)
    return _hubbard_builder(Sc, idx, ptr, u, _state_builder(m.method, ref, bs, mol, S, H, o, maxocc, boys, boys_eri, logger))
end

_options_type(::SCFOptions{T}) where {T} = T

# `(m − 1)!!` for an even `m` and 0 for an odd one: the integral of `x^m` against a Gaussian, up to a power of its width.
_even_moment(m::Int) = isodd(m) ? 0.0 : prod(1.0:2.0:(m - 1.0); init = 1.0)

# The square of `1/N` of the component `c`, with `N` its normalization constant, up to a factor that depends on `l` alone.
_component_norm2(c::NTuple{3, Int}) = _even_moment(2c[1]) * _even_moment(2c[2]) * _even_moment(2c[3])

# The overlap of two normalized Cartesian components of one shell.
_component_overlap(a::NTuple{3, Int}, b::NTuple{3, Int}) =
    _even_moment(a[1] + b[1]) * _even_moment(a[2] + b[2]) * _even_moment(a[3] + b[3]) / sqrt(_component_norm2(a) * _component_norm2(b))

# The square matrix that takes the normalized Cartesian components of a shell of angular momentum `l` to an orthonormal
# basis of functions of pure angular momentum: the `2l + 1` of angular momentum `l`, then `r²` times the columns `inner` of
# `l − 2`, which hold the angular momenta `l − 2`, `l − 4`, …. Modulo `r²` every monomial is a combination of those
# with a power of z below 2, `2l + 1` in number, so their parts orthogonal to the other columns span the functions of angular momentum `l`.
function _pure_transform(l::Int, inner::Matrix{Float64})
    c = [cartesian_component(l, i) for i in 1:ncart(l)]
    G = [_component_overlap(a, b) for a in c, b in c]
    T = zeros(length(c), length(c))
    pure = 2l + 1
    for j in axes(inner, 1), k in 1:3
        b = cartesian_component(l - 2, j)
        a = ntuple(d -> b[d] + (d == k ? 2 : 0), Val(3))
        i = findfirst(==(a), c)::Int
        T[i, (pure + 1):end] .+= sqrt(_component_norm2(a) / _component_norm2(b)) .* view(inner, j, :)
    end
    for q in (pure + 1):lastindex(T, 2)
        u = view(T, :, q)
        u ./= sqrt(dot(u, G, u))
    end
    done = collect((pure + 1):lastindex(T, 2))
    for (q, i) in enumerate(findall(a -> a[3] < 2, c))
        u = view(T, :, q)
        u[i] = 1
        # The second pass removes the rounding of the first.
        for _ in 1:2, p in done
            v = view(T, :, p)
            u .-= dot(v, G, u) .* v
        end
        u ./= sqrt(dot(u, G, u))
        push!(done, q)
    end
    return T
end

# `_pure_transform` for l = 2 to 5, the largest angular momentum of a basis set.
const PURE_TRANSFORMS = let d = _pure_transform(2, ones(1, 1)), f = _pure_transform(3, [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0])
    (d, f, _pure_transform(4, d), _pure_transform(5, f))
end

# The inverse transposes of `PURE_TRANSFORMS`: `Tᵀ G T = I` for the overlap matrix `G` of the components, so `T⁻ᵀ = G T`.
function _pure_dual(l::Int, T::Matrix{Float64})
    c = [cartesian_component(l, i) for i in 1:ncart(l)]
    return [_component_overlap(a, b) for a in c, b in c] * T
end
const PURE_DUALS = map(_pure_dual, (2, 3, 4, 5), PURE_TRANSFORMS)

# Whether the components of the shell mix functions of several angular momenta. An s or p shell holds pure functions already.
_mixes(sh) = sh.l >= 2

# `A T` for the block-diagonal `T` that takes the shells of `bs` to functions of pure angular momentum.
function _times_pure(A::Matrix{T}, bs::BasisSet) where {T}
    B = copy(A)
    for sh in bs.shells
        _mixes(sh) || continue
        r = ao_range(sh)
        mul!(view(B, :, r), view(A, :, r), Matrix{T}(PURE_TRANSFORMS[sh.l - 1]))
    end
    return B
end

# `T⁻ᵀ A` for the same `T`.
function _dual_times(bs::BasisSet, A::Matrix{T}) where {T}
    B = copy(A)
    for sh in bs.shells
        _mixes(sh) || continue
        r = ao_range(sh)
        mul!(view(B, r, :), Matrix{T}(PURE_DUALS[sh.l - 1]), view(A, r, :))
    end
    return B
end

# The columns `Q` of the correlated orbitals `idx`, with `n = Qᵀ P Q`. For the Cartesian projection they are columns of
# `S^{1/2}`. For the spherical one the density in the basis of pure functions is `T⁻¹ P T⁻ᵀ` and its overlap matrix `S' = Tᵀ S T`, so
# `Q = T⁻ᵀ S'^{1/2}`. All shells are transformed, not only the correlated ones: the Löwdin orbitals of an
# atom depend on the whole basis, and they follow a rotation only when the rotation mixes each part of the basis by an
# orthogonal matrix, which it does not do to Cartesian components. The eigenvalues of `S'` are not those of `S`, whose
# raised ones the state logs, so those of `S'` get a line of their own. For no correlated orbital (`idx` empty) the
# result is `0 × 0`, after the same check of `S`.
function _hubbard_columns(::Type{T}, m::WithHubbard, bs::BasisSet, S::AbstractMatrix, lenient::Bool, idx::Vector{Int}, logger::Logger) where {T}
    n = bs.nao
    _check_square(S, n, "fock_builder", "S")
    isempty(idx) && return Matrix{T}(undef, 0, 0)
    Sm = Matrix{T}(undef, n, n)
    copyto!(Sm, S)
    X, Shalf, ws = Matrix{T}(undef, n, n), Matrix{T}(undef, n, n), EigenWorkspace{T}(n)
    if m.projection === :cartesian
        lowdin_orthogonalizer!(X, Shalf, Sm, ws; lenient)
        return Shalf[:, idx]
    end
    for sh in bs.shells
        sh.l <= 5 || throw(ArgumentError(@msg("scf: WithHubbard with the spherical projection takes shells up to l = 5, got l = $(sh.l)")))
    end
    pure = _times_pure(permutedims(_times_pure(Sm, bs)), bs)
    lowdin_orthogonalizer!(X, Shalf, pure, ws; lenient)
    iszero(ws.nfloored) ||
        log_print(logger, Normal, @msg("scf: Hubbard U: $(ws.nfloored) eigenvalues of the overlap of the spherical functions were raised (lenient)"))
    return _dual_times(bs, Shalf[:, idx])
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

# The indices of the correlated orbitals of each non-ghost atom whose symbol has a nonzero U, in the order of
# `mol.atoms`: for the spherical projection the pure functions, which come first in each shell, in one block for all d
# shells of an atom and one for its f shells; for the Cartesian one all components in one block per atom. The shells of one
# `l` share a block because a d orbital of the atom is a combination of all its radial functions: an occupied one has the
# eigenvalue 1 in the joint block only.
function _hubbard_blocks(::Type{T}, m::WithHubbard, bs::BasisSet, mol::Molecule) where {T}
    idx, ptr, u = Int[], Int[1], T[]
    spherical = m.projection === :spherical
    for (a, atom) in enumerate(mol.atoms)
        atom.ghost && continue
        k = findfirst(==(atom.symbol), m.symbols)
        (isnothing(k) || iszero(m.U[k])) && continue
        for l in 2:3
            for sh in bs.shells
                (sh.atom == a && sh.l == l) || continue
                r = ao_range(sh)
                append!(idx, spherical ? r[1:(2l + 1)] : r)
            end
            (spherical || l == 3) && length(idx) >= last(ptr) || continue
            push!(ptr, length(idx) + 1)
            push!(u, T(m.U[k]))
        end
    end
    return idx, ptr, u
end

function _hubbard_builder(Sc::Matrix{T}, idx::Vector{Int}, ptr::Vector{Int}, u::Vector{T}, inner::B) where {T, B}
    n, K = size(Sc, 1), length(idx)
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
densities as the inner builder converted them to `T`: `M = Scᵀ P_σ Sc` (the occupations of the correlated
orbitals, mirrored from the lower triangle so it is exactly symmetric, halved for one
density), `V` block by block, and `F_σ += Sc V Scᵀ`, mirrored from its lower triangle. The
`hubbard` term is the inner builder's plus `Σ_blocks Σ_σ (U/2)(tr n_σ − tr n_σ²)`; the other terms are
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
