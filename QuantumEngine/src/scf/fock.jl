# The Fock builders: the J/K paths and methods, the contract of a builder, and the Hartree–Fock
# builder on exact J and K.

"""
    AbstractJKPath

How a builder forms the Coulomb and exchange matrices: [`PackedJK`](@ref), [`DirectJK`](@ref),
or the density-fitted [`RIJ`](@ref), [`RIJK`](@ref) and [`RIK`](@ref).
"""
abstract type AbstractJKPath end

"""
    PackedJK()

Exact J and K from the in-core packed integral store `PackedERI`, built once by the builder. It runs
serially.
"""
struct PackedJK <: AbstractJKPath end

"""
    DirectJK()

Exact J and K by the integral-direct `jk!` on a `JKWorkspace`, serial or on a pool of workers.
"""
struct DirectJK <: AbstractJKPath end

"""
    RIJ(aux::BasisSet)

Density-fitted J on the auxiliary basis set `aux`, exact K.
"""
struct RIJ{B <: BasisSet} <: AbstractJKPath
    aux::B
end

"""
    RIJK(aux::BasisSet)

Density-fitted J and K on the auxiliary basis set `aux`.
"""
struct RIJK{B <: BasisSet} <: AbstractJKPath
    aux::B
end

"""
    RIK(aux::BasisSet)

Exact J, density-fitted K on the auxiliary basis set `aux`.
"""
struct RIK{B <: BasisSet} <: AbstractJKPath
    aux::B
end

"""
    AbstractMethod

The electronic-structure method of a self-consistent field run, such as [`HartreeFock`](@ref).
"""
abstract type AbstractMethod end

"""
    HartreeFock(jk::AbstractJKPath)

Hartree–Fock with its J and K formed by the path `jk`.
"""
struct HartreeFock{J <: AbstractJKPath} <: AbstractMethod
    jk::J
end

"""
    AbstractFockBuilder{T}

The supertype of the Fock builders of element type `T`, which [`fock_builder`](@ref) returns. Its
contract requires [`fock!`](@ref) with one density, matrices and vectors of element type `T` and an
`EnergyComponents{T}` return, and [`exact_exchange`](@ref) returning a `T`. Every builder also
takes two densities (an unrestricted reference) through the same `fock!` method.
"""
abstract type AbstractFockBuilder{T} end

"""
    HFBuilder{T<:AbstractFloat,S} <: AbstractFockBuilder{T}

The Hartree–Fock builder on exact J and K: the J/K store `jk` (a `JKWorkspace` or a `PackedERI` on
the builder's `MDEngine`), the core Hamiltonian `H` and, for each of up to two densities, the
buffers of the density `P`, its J and K and its Fock matrix `F`, all `Matrix{T}` of size
`nao × nao`. [`fock_builder`](@ref) makes one and `close` stops the pool of its `JKWorkspace`.
"""
struct HFBuilder{T <: AbstractFloat, S} <: AbstractFockBuilder{T}
    jk::S
    H::Matrix{T}
    P::NTuple{2, Matrix{T}}
    J::NTuple{2, Matrix{T}}
    K::NTuple{2, Matrix{T}}
    F::NTuple{2, Matrix{T}}
    HFBuilder{T, S}(jk, H, P, J, K, F) where {T, S} = new{T, S}(jk, H, P, J, K, F)
end

"""
    fock_builder(m::HartreeFock{PackedJK}, ref::AbstractReference, bs::BasisSet{T}, mol, S, H;
                 nworkers::Int, memory_limit_bytes::Int, boys = boys!, boys_eri = boys) -> HFBuilder{T}
    fock_builder(m::HartreeFock{DirectJK}, ref, bs, mol, S, H; nworkers, memory_limit_bytes, …) -> HFBuilder{T}

The Hartree–Fock builder of `bs` with the core Hamiltonian `H` (copied into a `Matrix{T}` through
its axes). It builds `MDEngine(bs; boys = boys_eri)` and on it, for `PackedJK`, the `PackedERI`
store within `memory_limit_bytes`, or, for `DirectJK`, a `JKWorkspace` with `nworkers` workers and
`memory_limit_bytes`. `boys` is the Boys function of the one-electron and density-fitting
integrals, which the exact-J/K builders do not compute. `mol` and `ref` are not read and `S` only
for its size; the builder holds scratch for two densities whatever `ref`.

Throws an `ArgumentError` when `nworkers < 1`, and for `PackedJK` with `nworkers > 1`
(`"scf: PackedJK runs serially; use DirectJK for nworkers > 1"`), before anything is built; a
`DimensionMismatch` when `S` or `H` is not `nao × nao`; a `NumericalError` when `H` has an entry
that is not finite in `T`; and the errors of `PackedERI` and `JKWorkspace`. The `JKWorkspace` is
built last, after every check and every other allocation, so no throw can follow the opening of its
pool.
"""
function fock_builder(
        m::HartreeFock{PackedJK}, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix,
        H::AbstractMatrix; nworkers::Int, memory_limit_bytes::Int, boys::F = boys!, boys_eri::G = boys,
    ) where {T <: AbstractFloat, F, G}
    _check_nworkers(nworkers)
    nworkers == 1 || throw(ArgumentError("scf: PackedJK runs serially; use DirectJK for nworkers > 1"))
    Hm = _builder_H(T, bs.nao, S, H)
    P, J, K, Fb = _hf_buffers(Hm)
    store = PackedERI(MDEngine(bs; boys = boys_eri); memory_limit_bytes)
    return HFBuilder{T, typeof(store)}(store, Hm, P, J, K, Fb)
end

function fock_builder(
        m::HartreeFock{DirectJK}, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix,
        H::AbstractMatrix; nworkers::Int, memory_limit_bytes::Int, boys::F = boys!, boys_eri::G = boys,
    ) where {T <: AbstractFloat, F, G}
    _check_nworkers(nworkers)
    Hm = _builder_H(T, bs.nao, S, H)
    P, J, K, Fb = _hf_buffers(Hm)
    eng = MDEngine(bs; boys = boys_eri)
    # The workspace opens a worker pool when `nworkers > 1`: it is built last, so nothing after it
    # can throw and leave the pool open.
    ws = JKWorkspace(eng; nworkers, memory_limit_bytes)
    return HFBuilder{T, typeof(ws)}(ws, Hm, P, J, K, Fb)
end

function _check_nworkers(nworkers::Int)
    nworkers >= 1 || throw(ArgumentError(@msg("scf: fock_builder needs nworkers ≥ 1, got $(nworkers)")))
    return nothing
end

# `H` copied through its axes into a `Matrix{T}`, after the size checks of `S` and `H`.
function _builder_H(::Type{T}, n::Int, S::AbstractMatrix, H::AbstractMatrix) where {T}
    (size(S) == (n, n) && size(H) == (n, n)) || throw(
        DimensionMismatch(
            @msg("scf: fock_builder needs S and H of size $(n) × $(n), got $(size(S, 1)) × $(size(S, 2)) and $(size(H, 1)) × $(size(H, 2))")
        )
    )
    Hm = Matrix{T}(undef, n, n)
    finite = true
    for (k, x) in zip(eachindex(Hm), H)
        y = T(x)
        finite &= isfinite(y)
        Hm[k] = y
    end
    finite || throw(NumericalError("fock_builder needs a finite H"))
    return Hm
end

# The density, J, K and Fock buffers of a builder, two of each, the size of `H`.
function _hf_buffers(H::Matrix{T}) where {T}
    n = size(H, 1)
    buffers() = (zeros(T, n, n), zeros(T, n, n))
    return buffers(), buffers(), buffers(), buffers()
end

"""
    close(b::HFBuilder) -> nothing

Stops the worker pool of the builder's `JKWorkspace` (nothing to stop for `PackedJK` or a serial
workspace). Throws as `close(::JKWorkspace)` does.
"""
function Base.close(b::HFBuilder)
    b.jk isa JKWorkspace && close(b.jk)
    return nothing
end

"""
    exact_exchange(b::AbstractFockBuilder{T}) -> T

The fraction `a_x` of exact exchange in the builder's Fock matrix: `one(T)` for Hartree–Fock.
"""
exact_exchange(::HFBuilder{T}) where {T} = one(T)

"""
    on_iteration!(b::HFBuilder, F, S, iter::Int) -> nothing

The builder's hook after each iteration; the Hartree–Fock builder does nothing.
"""
on_iteration!(::HFBuilder, F, S, iter::Int) = nothing

"""
    fock!(F::NTuple{N,AbstractMatrix}, b::HFBuilder{T}, P::NTuple{N,AbstractMatrix},
          C::NTuple{N,AbstractMatrix}, occ::NTuple{N,AbstractVector}) -> EnergyComponents{T}

The Fock matrices of the densities `P` into `F` and the two-electron energy terms, for `N = 1`
(a restricted reference, `P` the total density) or `N = 2` (unrestricted, `P = (P_α, P_β)`). The
densities are copied into the builder's buffers through their axes and converted to `T`; J and K
come from one `jk!` call on the builder's store, which reads the lower triangles. With
`a_x = exact_exchange(b)`, on `i ≥ j`:

- `N = 1`: `F[i, j] = (H[i, j] + J[i, j]) − (a_x/2) K[i, j]`;
- `N = 2`: `F_σ[i, j] = (H[i, j] + J[i, j]) − a_x K_σ[i, j]` with `J[i, j] = J_α[i, j] + J_β[i, j]`;

and the upper triangle is the mirror of the lower one, so each `F` is exactly symmetric; it is
written through its axes. With `tr(P, M) = Σ_j Σ_{i≥j} w_ij P[i, j] M[i, j]` (`w = 1` on the
diagonal, 2 off it, summed column by column with `i` ascending), the energy terms are, for `N = 1`,
`coulomb = tr(P, J)/2` and `exchange = −(a_x/4) tr(P, K)`; for `N = 2`,
`coulomb = (tr(P_α, J) + tr(P_β, J))/2` and `exchange = −(a_x/2)(tr(P_α, K_α) + tr(P_β, K_β))`.
Every other field is zero; the caller adds the one-electron, entropy and nuclear terms. `C` and
`occ` are not read by the Hartree–Fock builder. Allocates nothing.

Throws an `ArgumentError` for other than one or two densities, or when `Base.mightalias` finds an
`F` sharing memory with the builder's matrices or with the other `F`, or a density `P[σ]` sharing
memory with the builder's buffer of the other density; a `DimensionMismatch` when an `F` or `P`
is not `nao × nao`; and a `NumericalError` when a density has an entry that is not finite in `T`.
Nothing is written when it throws.
"""
function fock!(
        F::NTuple{N, AbstractMatrix}, b::HFBuilder{T}, P::NTuple{N, AbstractMatrix}, C::NTuple{N, AbstractMatrix},
        occ::NTuple{N, AbstractVector},
    ) where {N, T}
    1 <= N <= 2 || throw(ArgumentError(@msg("scf: fock! takes one or two densities, got $(N)")))
    n = size(b.H, 1)
    for σ in 1:N
        (size(F[σ]) == (n, n) && size(P[σ]) == (n, n)) || throw(
            DimensionMismatch(
                @msg("scf: fock! needs F and P of size $(n) × $(n), got $(size(F[σ], 1)) × $(size(F[σ], 2)) and $(size(P[σ], 1)) × $(size(P[σ], 2))")
            )
        )
        _shares_memory(F[σ], b) && throw(ArgumentError("scf: fock! needs F that shares no memory with the builder or with the other F"))
        # The densities are copied into `b.P` in order, so a density held in another spin's buffer would
        # be overwritten before it is read.
        Base.mightalias(P[σ], b.P[3 - σ]) &&
            throw(ArgumentError("scf: fock! needs a density that shares no memory with the builder's other density buffer"))
    end
    N == 2 && Base.mightalias(F[1], F[N]) &&
        throw(ArgumentError("scf: fock! needs F that shares no memory with the builder or with the other F"))
    finite = true
    for σ in 1:N
        Pb = b.P[σ]
        for (k, x) in zip(eachindex(Pb), P[σ])
            y = T(x)
            finite &= isfinite(y)
            Pb[k] = y
        end
    end
    finite || throw(NumericalError("fock! needs a finite density"))
    Ps, Js, Ks = _leading(b.P, Val(N)), _leading(b.J, Val(N)), _leading(b.K, Val(N))
    _jk!(Js, Ks, b.jk, Ps)
    ax = exact_exchange(b)
    H = b.H
    if N == 1
        P1, J1, K1, F1 = b.P[1], b.J[1], b.K[1], b.F[1]
        coulomb = _tr_lower(P1, J1) / 2
        exchange = -(ax / 4) * _tr_lower(P1, K1)
        for j in 1:n, i in j:n
            F1[i, j] = (H[i, j] + J1[i, j]) - (ax / 2) * K1[i, j]
        end
    else
        Pα, Pβ = b.P[1], b.P[2]
        J1, J2, Kα, Kβ, Fα, Fβ = b.J[1], b.J[2], b.K[1], b.K[2], b.F[1], b.F[2]
        for j in 1:n, i in j:n
            J1[i, j] = J1[i, j] + J2[i, j]
        end
        coulomb = (_tr_lower(Pα, J1) + _tr_lower(Pβ, J1)) / 2
        exchange = -(ax / 2) * (_tr_lower(Pα, Kα) + _tr_lower(Pβ, Kβ))
        for j in 1:n, i in j:n
            hj = H[i, j] + J1[i, j]
            Fα[i, j] = hj - ax * Kα[i, j]
            Fβ[i, j] = hj - ax * Kβ[i, j]
        end
    end
    for σ in 1:N
        Fb = b.F[σ]
        _mirror_lower!(Fb)
        for (x, k) in zip(Fb, eachindex(F[σ]))
            F[σ][k] = x
        end
    end
    z = zero(T)
    return EnergyComponents{T}(z, coulomb, exchange, z, z, z, z, z, z, z)
end

# Whether `A` may share memory with a matrix of the builder.
function _shares_memory(A::AbstractMatrix, b::HFBuilder)
    Base.mightalias(A, b.H) && return true
    for k in 1:2
        (Base.mightalias(A, b.P[k]) || Base.mightalias(A, b.J[k]) || Base.mightalias(A, b.K[k]) || Base.mightalias(A, b.F[k])) &&
            return true
    end
    return false
end

# The first `N` of the builder's two buffers.
_leading(t::NTuple{2}, ::Val{1}) = (t[1],)
_leading(t::NTuple{2}, ::Val{2}) = t

_jk!(Js::Tuple, Ks::Tuple, ws::JKWorkspace, Ps::Tuple) = jk!(Js, Ks, ws, ws.eng, Ps)
_jk!(Js::Tuple, Ks::Tuple, store::PackedERI, Ps::Tuple) = jk!(Js, Ks, store, Ps)

# Σ_j Σ_{i≥j} w_ij P[i, j] M[i, j], w = 1 on the diagonal and 2 off it, column by column.
function _tr_lower(P::Matrix{T}, M::Matrix{T}) where {T}
    n = size(P, 1)
    s = zero(T)
    for j in 1:n
        s += P[j, j] * M[j, j]
        for i in (j + 1):n
            s += 2 * P[i, j] * M[i, j]
        end
    end
    return s
end

# The upper triangle of `F` set to the mirror of its lower triangle.
function _mirror_lower!(F::Matrix)
    n = size(F, 1)
    for j in 1:n, i in (j + 1):n
        F[j, i] = F[i, j]
    end
    return F
end

@contract AbstractFockBuilder{T} "A Fock builder of a self-consistent field run." begin
    fock!(
        ::Tuple{AbstractMatrix{T}}, ::Self, ::Tuple{AbstractMatrix{T}}, ::Tuple{AbstractMatrix{T}}, ::Tuple{AbstractVector{T}},
    )::EnergyComponents{T} => "the Fock matrix and two-electron energy terms of one density"
    exact_exchange(::Self)::T => "the fraction of exact exchange"
end
