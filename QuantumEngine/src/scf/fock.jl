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

Exact J and K from the in-core packed integral store `PackedERI`, built once by the builder, on a
`PackedJKWorkspace` of the builder's `nworkers` chunks.
"""
struct PackedJK <: AbstractJKPath end

"""
    DirectJK()

Exact J and K by the integral-direct `jk!` on a `JKWorkspace`, serial or on a pool of workers.
"""
struct DirectJK <: AbstractJKPath end

"""
    RIJ(aux::BasisSet; relative_cutoff = RI_RELATIVE_CUTOFF)

Density-fitted J on the auxiliary basis set `aux`, exact K. `relative_cutoff` is the relative
eigenvalue cutoff of the exchange metric ([`RI_RELATIVE_CUTOFF`](@ref) by default; `0` keeps only
the absolute cutoffs). `RIJ` never forms RI-K, so its results do not depend on it.
"""
struct RIJ{B <: BasisSet} <: AbstractJKPath
    aux::B
    relative_cutoff::Float64
end
RIJ(aux::BasisSet; relative_cutoff = RI_RELATIVE_CUTOFF) = RIJ(aux, Float64(relative_cutoff))

"""
    RIJK(aux::BasisSet; relative_cutoff = RI_RELATIVE_CUTOFF)

Density-fitted J and K on the auxiliary basis set `aux`; `relative_cutoff` as for [`RIJ`](@ref).
"""
struct RIJK{B <: BasisSet} <: AbstractJKPath
    aux::B
    relative_cutoff::Float64
end
RIJK(aux::BasisSet; relative_cutoff = RI_RELATIVE_CUTOFF) = RIJK(aux, Float64(relative_cutoff))

"""
    RIK(aux::BasisSet; relative_cutoff = RI_RELATIVE_CUTOFF)

Exact J, density-fitted K on the auxiliary basis set `aux`; `relative_cutoff` as for [`RIJ`](@ref).
"""
struct RIK{B <: BasisSet} <: AbstractJKPath
    aux::B
    relative_cutoff::Float64
end
RIK(aux::BasisSet; relative_cutoff = RI_RELATIVE_CUTOFF) = RIK(aux, Float64(relative_cutoff))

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
    HFBuilder{T<:Real,S} <: AbstractFockBuilder{T}

The Hartree–Fock builder on exact J and K: the J/K store `jk` (a `JKWorkspace` or a `PackedJKWorkspace`
on the builder's `MDEngine`), the core Hamiltonian `H` and, for each of up to two densities, the
buffers of the density `P`, its J and K and its Fock matrix `F`, all `Matrix{T}` of size
`nao × nao`. [`fock_builder`](@ref) makes one and `close` stops the pool of its `JKWorkspace`.
"""
struct HFBuilder{T <: Real, S} <: AbstractFockBuilder{T}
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
store, built on `nworkers` chunks, and a `PackedJKWorkspace` of `nworkers` workers, with the store
and the workspace's buffers within `memory_limit_bytes`, or, for `DirectJK`, a `JKWorkspace` with
`nworkers` workers and `memory_limit_bytes`. `boys` is the Boys function of the one-electron and density-fitting
integrals, which the exact-J/K builders do not compute. `mol` and `ref` are not read and `S` only
for its size; the builder holds scratch for two densities whatever `ref`.

Before anything is built it runs the checks that need neither `S` nor `H` (`_check_builder`, which
`SCFState` also runs before it computes `S` or `H`): an `ArgumentError` when `nworkers < 1`; for
`PackedJK` a `PackedERI` store above `memory_limit_bytes`, with the store's message, and, with
`nworkers > 1`, the store with the workspace's buffers above it or the workers above the threads
the default pool has free, with the workspace's messages; for `DirectJK`
the `JKWorkspace`'s checks of its buffers against `memory_limit_bytes` and of its workers against
the default pool's threads and the threads other pools keep, with the workspace's messages. It
then throws a `DimensionMismatch` when `S` or `H` is not `nao × nao`, a `NumericalError` when `H`
has an entry that is not finite in `T`, and the other errors of `PackedERI`, `PackedJKWorkspace` and `JKWorkspace`. The workspace is
built last, after every check and every other allocation, so no throw can follow the opening of its
pool.
"""
function fock_builder(
        m::HartreeFock{PackedJK}, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix,
        H::AbstractMatrix; nworkers::Int, memory_limit_bytes::Int, boys::F = boys!, boys_eri::G = boys,
    ) where {T <: Real, F, G}
    _check_builder(m, bs, nworkers, memory_limit_bytes, 0)
    Hm = _builder_H(T, bs.nao, S, H)
    P, J, K, Fb = _hf_buffers(Hm)
    store = PackedERI(MDEngine(bs; boys = boys_eri, thresholds = _packed_thresholds(T)); memory_limit_bytes, nworkers)
    # The workspace opens a worker pool when `nworkers > 1`: it is built last, so nothing after it
    # can throw and leave the pool open.
    ws = PackedJKWorkspace(store; nworkers, memory_limit_bytes)
    return HFBuilder{T, typeof(ws)}(ws, Hm, P, J, K, Fb)
end

function fock_builder(
        m::HartreeFock{DirectJK}, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix,
        H::AbstractMatrix; nworkers::Int, memory_limit_bytes::Int, boys::F = boys!, boys_eri::G = boys,
    ) where {T <: AbstractFloat, F, G}
    _check_builder(m, bs, nworkers, memory_limit_bytes, 0)
    Hm = _builder_H(T, bs.nao, S, H)
    P, J, K, Fb = _hf_buffers(Hm)
    eng = MDEngine(bs; boys = boys_eri)
    # The workspace opens a worker pool when `nworkers > 1`: it is built last, so nothing after it
    # can throw and leave the pool open.
    ws = JKWorkspace(eng; nworkers, memory_limit_bytes)
    return HFBuilder{T, typeof(ws)}(ws, Hm, P, J, K, Fb)
end

# The screening thresholds of the packed store. Screening compares values, and an integral that
# vanishes by symmetry has a value of zero and first-order parts that need not be: a store on Taylor
# centers keeps every integral (the prefactor and exponent cuts act on positive quantities and stay).
_packed_thresholds(::Type{T}) where {T <: AbstractFloat} = IntegralThresholds{T}()
_packed_thresholds(::Type{T}) where {T <: Taylor} = IntegralThresholds{T}(; schwarz = 0, density = 0, primitive = 0)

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
    _check_finite_H(T, H)
    Hm = Matrix{T}(undef, n, n)
    for (k, x) in zip(eachindex(Hm), H)
        Hm[k] = T(x)
    end
    return Hm
end

# Throws a `NumericalError` unless every entry of `H` is finite in `T`; `SCFState` checks a given `H`
# with it before it computes anything.
function _check_finite_H(::Type{T}, H::AbstractMatrix) where {T}
    finite = true
    for x in H
        finite &= isfinite(T(x))
    end
    finite || throw(NumericalError("fock_builder needs a finite H"))
    return nothing
end

# The density, J, K and Fock buffers of a builder, two of each, the size of `H`.
function _hf_buffers(H::Matrix{T}) where {T}
    n = size(H, 1)
    buffers() = (zeros(T, n, n), zeros(T, n, n))
    return buffers(), buffers(), buffers(), buffers()
end

"""
    close(b::HFBuilder) -> nothing

Stops the worker pool of the builder's `JKWorkspace` or `PackedJKWorkspace` (nothing to stop for a
serial workspace). Throws as `close(::JKWorkspace)` does.
"""
function Base.close(b::HFBuilder)
    close(b.jk)
    return nothing
end

"""
    park!(b::HFBuilder) -> nothing

Idles the builder's `JKWorkspace` pool; a Fock build throws until `unpark!(b)` releases it.
"""
function park!(b::HFBuilder)
    park!(b.jk)
    return nothing
end

"""
    unpark!(b::HFBuilder) -> nothing

Releases the pool that `park!(b)` idled.
"""
function unpark!(b::HFBuilder)
    unpark!(b.jk)
    return nothing
end

"""
    RIBuilder{T<:AbstractFloat,R,C,W} <: AbstractFockBuilder{T}

The Hartree–Fock builder on density-fitted J and K: the path `path` (an [`RIJ`](@ref),
[`RIJK`](@ref) or [`RIK`](@ref)), its `RIContext` `ctx`, the `JKWorkspace` `jk` on `ctx.eng` of the
exact half (exact K for `RIJ`, exact J for `RIK`; `nothing` for `RIJK`), the core Hamiltonian `H`
and, for each of up to two densities, the buffers of the density `P`, its J and K and its Fock
matrix `F`, all `Matrix{T}` of size `nao × nao`; the summed density `Ptot` of two densities; and
per density the occupied-orbital buffer `Cs` (`nao × max_occupied`, `nao × 0` for `RIJ`) passed to
`ri_exchange!`. [`fock_builder`](@ref) makes one and `close` stops the pools it owns.
"""
struct RIBuilder{T <: AbstractFloat, R <: AbstractJKPath, C <: RIContext{T}, W} <: AbstractFockBuilder{T}
    path::R
    ctx::C
    jk::W
    H::Matrix{T}
    P::NTuple{2, Matrix{T}}
    J::NTuple{2, Matrix{T}}
    K::NTuple{2, Matrix{T}}
    F::NTuple{2, Matrix{T}}
    Ptot::Matrix{T}
    Cs::NTuple{2, Matrix{T}}
    RIBuilder{T, R, C, W}(path, ctx, jk, H, P, J, K, F, Ptot, Cs) where {T, R, C, W} =
        new{T, R, C, W}(path, ctx, jk, H, P, J, K, F, Ptot, Cs)
end

"""
    fock_builder(m::HartreeFock{<:RIJ}, ref, bs::BasisSet{T}, mol, S, H; nworkers::Int,
                 memory_limit_bytes::Int, boys = boys!, boys_eri = boys) -> RIBuilder{T}
    fock_builder(m::HartreeFock{<:RIJK}, ref, bs, mol, S, H; nworkers, memory_limit_bytes,
                 max_occupied::Int = nalpha(mol), boys = boys!, boys_eri = boys) -> RIBuilder{T}
    fock_builder(m::HartreeFock{<:RIK}, ref, bs, mol, S, H; nworkers, memory_limit_bytes,
                 max_occupied::Int = nalpha(mol), boys = boys!, boys_eri = boys) -> RIBuilder{T}

The density-fitted Hartree–Fock builder of `bs` with the core Hamiltonian `H` (copied into a
`Matrix{T}` through its axes) on the auxiliary basis set of the path. It builds
`RIContext(bs, aux; relative_cutoff, memory_limit_bytes, max_occupied, nworkers, boys)`, with
`relative_cutoff` the field of the path, and with `max_occupied = 0` for
`RIJ`, which never forms RI-K; `RIJ` and `RIK` then build a `JKWorkspace` with `memory_limit_bytes`
on the context's engine, for the exact K (`exchange!`) and the exact J (`coulomb!`). An in-core
context keeps no thread after its constructor, and the context and the workspace each take
`nworkers` workers. A direct context (the packed three-center tensor above `memory_limit_bytes`)
keeps its workers' threads, so with `w = nworkers` the context takes `w_ri = cld(w + 1, 2)` workers
and the workspace `w + 1 − w_ri`, which keep `w − 1` threads together (`w = 4`: 3 and 2). `boys`
is the Boys function of the context's engine, so of the three-center, two-center and exact
four-center integrals alike; `boys_eri` is not read. The builder holds scratch for two
densities whatever `ref`, and `Cs` of `nao × max_occupied` per density.

Before building the `RIJK` or `RIK` context it computes the exchange scratch of the `RIContext`,
`b = (nao · naux · max_occupied + nao · naux + nao · max_occupied + nao²) · sizeof(T)` bytes, plus
`nao² · sizeof(T)` when the context will be in core (`npairs · naux · sizeof(T) ≤ memory_limit_bytes`,
`npairs = nao(nao + 1)/2`), and throws an `ArgumentError`
(`"scf: RI exchange scratch needs b bytes, above memory_limit_bytes = m"`) when `b` is above
`memory_limit_bytes`.

For `RIJ` and `RIK` it then runs the checks the `JKWorkspace` would fail (its buffers against
`memory_limit_bytes`, its workers against the default pool's threads, and the threads its workers
need, counting those that a direct context keeps), with the workspace's messages; and for every RI
path the context's checks of the auxiliary set's angular momenta (`l ≤ 5`) and of the threads its
pool needs, with the context's messages. All of these run before anything is built
(`_check_builder`, which `SCFState` also runs before it computes `S` or `H`), so no check fails
after a pool opens; when the workers of the `JKWorkspace` do not start within their time limit
(`ErrorException`), the builder closes the context, and with it the context's pool, before the
error propagates.

Throws an `ArgumentError` when `nworkers < 1` or `max_occupied < 0`, the scratch error and the
workspace's and context's errors above, all before anything is built; then a `DimensionMismatch`
when `S` or `H` is not `nao × nao`, a `NumericalError` when `H` has an entry that is not finite in
`T`, and the other errors of `RIContext`.
"""
function fock_builder(
        m::HartreeFock{<:RIJ}, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix,
        H::AbstractMatrix; nworkers::Int, memory_limit_bytes::Int, boys::F = boys!, boys_eri::G = boys,
    ) where {T <: AbstractFloat, F, G}
    _check_builder(m, bs, nworkers, memory_limit_bytes, 0)
    n = bs.nao
    Hm = _builder_H(T, n, S, H)
    P, J, K, Fb = _hf_buffers(Hm)
    Ptot, Cs = zeros(T, n, n), (zeros(T, n, 0), zeros(T, n, 0))
    w_ri, w_jk = _ri_workers(bs, m.jk.aux, nworkers, memory_limit_bytes)
    ctx = RIContext(bs, m.jk.aux; relative_cutoff = m.jk.relative_cutoff, memory_limit_bytes, max_occupied = 0, nworkers = w_ri, boys)
    ws = _context_workspace(ctx, w_jk, memory_limit_bytes)
    return RIBuilder{T, typeof(m.jk), typeof(ctx), typeof(ws)}(m.jk, ctx, ws, Hm, P, J, K, Fb, Ptot, Cs)
end

function fock_builder(
        m::HartreeFock{<:RIJK}, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix,
        H::AbstractMatrix; nworkers::Int, memory_limit_bytes::Int, max_occupied::Int = nalpha(mol), boys::F = boys!,
        boys_eri::G = boys,
    ) where {T <: AbstractFloat, F, G}
    _check_builder(m, bs, nworkers, memory_limit_bytes, max_occupied)
    Hm, P, J, K, Fb, Ptot, Cs = _ri_k_buffers(T, bs, S, H, max_occupied)
    # The context keeps a worker pool when it is direct with `nworkers > 1`; it is built last.
    ctx = RIContext(bs, m.jk.aux; relative_cutoff = m.jk.relative_cutoff, memory_limit_bytes, max_occupied, nworkers, boys)
    return RIBuilder{T, typeof(m.jk), typeof(ctx), Nothing}(m.jk, ctx, nothing, Hm, P, J, K, Fb, Ptot, Cs)
end

function fock_builder(
        m::HartreeFock{<:RIK}, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix,
        H::AbstractMatrix; nworkers::Int, memory_limit_bytes::Int, max_occupied::Int = nalpha(mol), boys::F = boys!,
        boys_eri::G = boys,
    ) where {T <: AbstractFloat, F, G}
    _check_builder(m, bs, nworkers, memory_limit_bytes, max_occupied)
    Hm, P, J, K, Fb, Ptot, Cs = _ri_k_buffers(T, bs, S, H, max_occupied)
    w_ri, w_jk = _ri_workers(bs, m.jk.aux, nworkers, memory_limit_bytes)
    ctx = RIContext(bs, m.jk.aux; relative_cutoff = m.jk.relative_cutoff, memory_limit_bytes, max_occupied, nworkers = w_ri, boys)
    ws = _context_workspace(ctx, w_jk, memory_limit_bytes)
    return RIBuilder{T, typeof(m.jk), typeof(ctx), typeof(ws)}(m.jk, ctx, ws, Hm, P, J, K, Fb, Ptot, Cs)
end

# The buffers of an RI-K builder, before its context, after the size and finiteness checks of `S`
# and `H`.
function _ri_k_buffers(::Type{T}, bs::BasisSet{T}, S::AbstractMatrix, H::AbstractMatrix, max_occupied::Int) where {T}
    n = bs.nao
    Hm = _builder_H(T, n, S, H)
    P, J, K, Fb = _hf_buffers(Hm)
    Cs = (zeros(T, n, max_occupied), zeros(T, n, max_occupied))
    return Hm, P, J, K, Fb, zeros(T, n, n), Cs
end

# The checks of a builder that need neither `S` nor `H`, in the order `fock_builder` runs them before
# it builds anything; `SCFState` runs them before it computes `S` or `H`, so a refused configuration
# does no integral work. `max_occupied` is read by the RI-K builders only.
function _check_builder(::HartreeFock{PackedJK}, bs::BasisSet{T}, nworkers::Int, memory_limit_bytes::Int, max_occupied::Int) where {T}
    _check_nworkers(nworkers)
    _check_packed_eri(T, bs.nao, memory_limit_bytes)
    nworkers > 1 && _check_packed_workspace(T, bs.nao, nworkers, memory_limit_bytes)
    _check_pool_threads(nworkers)
    return nothing
end

function _check_builder(::HartreeFock{DirectJK}, bs::BasisSet, nworkers::Int, memory_limit_bytes::Int, max_occupied::Int)
    _check_nworkers(nworkers)
    _check_jk_workspace(bs, nworkers, memory_limit_bytes)
    _check_pool_threads(nworkers)
    return nothing
end

function _check_builder(m::HartreeFock{<:RIJ}, bs::BasisSet, nworkers::Int, memory_limit_bytes::Int, max_occupied::Int)
    _check_nworkers(nworkers)
    return _check_ri_pools(bs, m.jk.aux, nworkers, memory_limit_bytes, true)
end

function _check_builder(m::HartreeFock{<:RIK}, bs::BasisSet, nworkers::Int, memory_limit_bytes::Int, max_occupied::Int)
    _check_nworkers(nworkers)
    _check_ri_scratch(bs, m.jk.aux, memory_limit_bytes, max_occupied)
    return _check_ri_pools(bs, m.jk.aux, nworkers, memory_limit_bytes, true)
end

function _check_builder(m::HartreeFock{<:RIJK}, bs::BasisSet, nworkers::Int, memory_limit_bytes::Int, max_occupied::Int)
    _check_nworkers(nworkers)
    _check_ri_scratch(bs, m.jk.aux, memory_limit_bytes, max_occupied)
    return _check_ri_pools(bs, m.jk.aux, nworkers, memory_limit_bytes, false)
end

# `max_occupied` and the exchange scratch of an RI-K context against `memory_limit_bytes`.
function _check_ri_scratch(bs::BasisSet{T}, aux::BasisSet, memory_limit_bytes::Int, max_occupied::Int) where {T}
    max_occupied >= 0 || throw(ArgumentError(@msg("scf: fock_builder needs max_occupied ≥ 0, got $(max_occupied)")))
    n, naux = bs.nao, aux.nao
    b = (n * naux * max_occupied + n * naux + n * max_occupied + n * n) * sizeof(T)
    _ri_in_core(bs, aux, memory_limit_bytes) && (b += n * n * sizeof(T))
    b <= memory_limit_bytes || throw(
        ArgumentError(@msg("scf: RI exchange scratch needs $(b) bytes, above memory_limit_bytes = $(memory_limit_bytes)"))
    )
    return nothing
end

# The auxiliary set's angular momenta, the `JKWorkspace` of an RIJ or RIK builder (`workspace`) at
# the split worker counts, and the threads of the context's pool.
function _check_ri_pools(bs::BasisSet, aux::BasisSet, nworkers::Int, memory_limit_bytes::Int, workspace::Bool)
    _check_aux_l(aux)
    workspace || return _check_pool_threads(nworkers)
    w_ri, w_jk = _ri_workers(bs, aux, nworkers, memory_limit_bytes)
    _check_ri_workspace(bs, aux, w_ri, w_jk, memory_limit_bytes)
    return _check_pool_threads(w_ri)
end

# The threads a pool of `w` workers needs: `w` against the default pool's threads, and `w − 1`
# threads not kept by other pools.
function _check_pool_threads(w::Int)
    w > 1 || return nothing
    _check_default_threads(w)
    _check_threads(w - 1)
    return nothing
end

# The workers of the `RIContext` and of the `JKWorkspace` of an RIJ or RIK builder: `nworkers` each
# with an in-core context, which keeps no thread; with a direct context, which keeps `w_ri − 1`
# threads, `w_ri = cld(nworkers + 1, 2)` and `w_jk = nworkers + 1 − w_ri`, so the two pools keep
# `nworkers − 1` threads together.
function _ri_workers(bs::BasisSet, aux::BasisSet, nworkers::Int, memory_limit_bytes::Int)
    _ri_in_core(bs, aux, memory_limit_bytes) && return nworkers, nworkers
    w_ri = cld(nworkers + 1, 2)
    return w_ri, nworkers + 1 - w_ri
end

# The checks of the `JKWorkspace` of `w_jk` workers an RIJ or RIK builder builds on its context's
# engine, run before the context: a direct context of `w_ri` workers keeps `w_ri − 1` threads while
# the workspace starts its workers.
function _check_ri_workspace(bs::BasisSet, aux::BasisSet, w_ri::Int, w_jk::Int, memory_limit_bytes::Int)
    held = _ri_in_core(bs, aux, memory_limit_bytes) ? 0 : w_ri - 1
    return _check_jk_workspace(bs, w_jk, memory_limit_bytes; held)
end

# The `JKWorkspace` of `nworkers` workers on the engine of `ctx`, built last. Its checks have run, so
# it throws only when its workers do not start; the context's pool is then closed before that error
# propagates.
function _context_workspace(ctx::RIContext, nworkers::Int, memory_limit_bytes::Int)
    try
        return JKWorkspace(ctx.eng; nworkers, memory_limit_bytes)
    catch err
        _close_after(ctx, err)
        rethrow()
    end
end

# Closes `x` after the error `err`. When `close` throws too, both propagate as a `CompositeException`
# with `err` first, so the error that started the cleanup stays the primary one.
function _close_after(x, @nospecialize(err))
    try
        close(x)
    catch closeerr
        throw(CompositeException(Any[err, closeerr]))
    end
    return nothing
end

"""
    close(b::RIBuilder) -> nothing

Stops the worker pools of the builder's `JKWorkspace` and `RIContext` (nothing to stop for serial
or in-core ones). Throws as `close(::JKWorkspace)` and `close(::RIContext)` do.
"""
function Base.close(b::RIBuilder)
    b.jk isa JKWorkspace && close(b.jk)
    close(b.ctx)
    return nothing
end

"""
    park!(b::RIBuilder) -> nothing

Idles the pools of the builder's `JKWorkspace` and `RIContext`; a Fock build throws until
`unpark!(b)` releases them.
"""
function park!(b::RIBuilder)
    b.jk isa JKWorkspace && park!(b.jk)
    park!(b.ctx)
    return nothing
end

"""
    unpark!(b::RIBuilder) -> nothing

Releases the pools that `park!(b)` idled.
"""
function unpark!(b::RIBuilder)
    b.jk isa JKWorkspace && unpark!(b.jk)
    unpark!(b.ctx)
    return nothing
end

"""
    park!(b::AbstractFockBuilder) -> nothing
    unpark!(b::AbstractFockBuilder) -> nothing

Idles the builder's worker pools, and releases them again; a Fock build throws while they are
parked. A builder without a pool does nothing.
"""
park!(::AbstractFockBuilder) = nothing
unpark!(::AbstractFockBuilder) = nothing

"""
    exact_exchange(b::AbstractFockBuilder{T}) -> T

The fraction `a_x` of exact exchange in the builder's Fock matrix: `one(T)` for Hartree–Fock.
"""
exact_exchange(::Union{HFBuilder{T}, RIBuilder{T}}) where {T} = one(T)

"""
    on_iteration!(b::Union{HFBuilder,RIBuilder}, F, S, iter::Int) -> nothing

The builder's hook after each iteration; the Hartree–Fock builders do nothing.
"""
on_iteration!(::Union{HFBuilder, RIBuilder}, F, S, iter::Int) = nothing

"""
    fock!(F::NTuple{N,AbstractMatrix}, b::Union{HFBuilder{T},RIBuilder{T}}, P::NTuple{N,AbstractMatrix},
          C::NTuple{N,AbstractMatrix}, occ::NTuple{N,AbstractVector}) -> EnergyComponents{T}

The Fock matrices of the densities `P` into `F` and the two-electron energy terms, for `N = 1`
(a restricted reference, `P` the total density) or `N = 2` (unrestricted, `P = (P_α, P_β)`). The
densities are copied into the builder's buffers through their axes and converted to `T`. J and K:

- `HFBuilder`: one `jk!` call on the builder's store, which reads the lower triangles; for `N = 2`
  `J[i, j] = J_α[i, j] + J_β[i, j]`.
- `RIBuilder`: J by `ri_coulomb!` (`RIJ`, `RIJK`) or `coulomb!` (`RIK`) of the density, for `N = 2`
  of `P_α + P_β`; K by `exchange!` of each density (`RIJ`) or by `ri_exchange!` (`RIJK`, `RIK`) of
  the orbital buffer `Cs[σ]`, whose column `i` is the `i`-th orbital `C_k` of positive occupation,
  scaled by `√(occ_k / g)` (`g = 2` for `N = 1`, 1 for `N = 2`), and whose other columns are zero.
  The whole buffer is passed; a zero column adds exactly 0 to K. For `N = 1` K is twice that of
  `ri_exchange!`, which is the exchange of `Cs Csᵀ = P/2`. `C[σ]` and `occ[σ]` are read through their
  axes, the `k`-th column of `C[σ]` with the `k`-th entry of `occ[σ]`.

With `a_x = exact_exchange(b)`, on `i ≥ j`:

- `N = 1`: `F[i, j] = (H[i, j] + J[i, j]) − (a_x/2) K[i, j]`;
- `N = 2`: `F_σ[i, j] = (H[i, j] + J[i, j]) − a_x K_σ[i, j]`;

and the upper triangle is the mirror of the lower one, so each `F` is exactly symmetric; it is
written through its axes. With `tr(P, M) = Σ_j Σ_{i≥j} w_ij P[i, j] M[i, j]` (`w = 1` on the
diagonal, 2 off it, summed column by column with `i` ascending), the energy terms are, for `N = 1`,
`coulomb = tr(P, J)/2` and `exchange = −(a_x/4) tr(P, K)`; for `N = 2`,
`coulomb = (tr(P_α, J) + tr(P_β, J))/2` and `exchange = −(a_x/2)(tr(P_α, K_α) + tr(P_β, K_β))`.
Every other field is zero; the caller adds the one-electron, entropy and nuclear terms. `C` and
`occ` are read only by the RI-K builders. Allocates nothing.

Throws an `ArgumentError` for other than one or two densities, or when `Base.mightalias` finds an
`F` sharing memory with the builder's matrices or with the other `F`, or a density `P[σ]` sharing
memory with the builder's buffer of the other density; a `DimensionMismatch` when an `F` or `P`
is not `nao × nao`; and a `NumericalError` when a density has an entry that is not finite in `T`.
The RI-K builders also throw an `ArgumentError` when a `C[σ]` has other than `nao` rows and one
column per entry of `occ[σ]`, when `C[σ]` shares memory with the builder's matrices, when an
occupation is outside `[0, g]`, or when more orbitals are occupied than `Cs` has columns; and a
`NumericalError` when an occupation or an entry of `C[σ]` is not finite in `T`. These checks run
before any J or K is formed. Nothing is written to `F` when it throws.
"""
function fock!(
        F::NTuple{N, AbstractMatrix}, b::Union{HFBuilder{T}, RIBuilder{T}}, P::NTuple{N, AbstractMatrix},
        C::NTuple{N, AbstractMatrix}, occ::NTuple{N, AbstractVector},
    ) where {N, T}
    return _fock!(F, b, P, C, occ, exact_exchange(b), nothing)
end

# `fock!` with the exact-exchange fraction `ax` and an optional exchange-correlation term `xc`
# (`nothing`, or an `XCTerm` whose energy goes into the `xc` field and whose potential is added to
# the Fock matrices). K is not formed when `ax` is zero.
function _fock!(
        F::NTuple{N, AbstractMatrix}, b::Union{HFBuilder{T}, RIBuilder{T}}, P::NTuple{N, AbstractMatrix},
        C::NTuple{N, AbstractMatrix}, occ::NTuple{N, AbstractVector}, ax::T, xc,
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
        _check_orbitals(b, C[σ], occ[σ], _orbital_electrons(N))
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
    _two_electron!(b, Val(N), C, occ, !iszero(ax))
    exc = _xc!(xc, b.P, Val(N))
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
        J1, Kα, Kβ, Fα, Fβ = b.J[1], b.K[1], b.K[2], b.F[1], b.F[2]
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
        _add_xc!(Fb, xc, σ)
        _mirror_lower!(Fb)
        for (x, k) in zip(Fb, eachindex(F[σ]))
            F[σ][k] = x
        end
    end
    z = zero(T)
    return EnergyComponents{T}(z, coulomb, exchange, exc, z, z, z, z, z, z)
end

# J of the densities in `b.J[1]` and each density's K in `b.K[σ]`, from the densities in `b.P`.
function _two_electron!(b::HFBuilder, ::Val{N}, C::Tuple, occ::Tuple, want_K::Bool) where {N}
    _jk!(_leading(b.J, Val(N)), _leading(b.K, Val(N)), b.jk, _leading(b.P, Val(N)), want_K)
    if N == 2
        J1, J2 = b.J[1], b.J[2]
        n = size(J1, 1)
        for j in 1:n, i in j:n
            J1[i, j] = J1[i, j] + J2[i, j]
        end
    end
    return nothing
end

function _two_electron!(b::RIBuilder, ::Val{N}, C::Tuple, occ::Tuple, want_K::Bool) where {N}
    _coulomb!(b.J[1], b, _density_sum!(b, Val(N)))
    want_K || return nothing
    g = N == 1 ? 2 : 1
    for σ in 1:N
        _exchange!(b.K[σ], b, b.P[σ], b.Cs[σ], C[σ], occ[σ], g)
    end
    if N == 1
        # `ri_exchange!` gives the exchange of `Cs Csᵀ = P/2`.
        _scale_ri_exchange!(b.path, b.K[1])
    end
    return nothing
end

# The density J is formed from: `b.P[1]`, or `P_α + P_β` in `b.Ptot`.
_density_sum!(b::RIBuilder, ::Val{1}) = b.P[1]
function _density_sum!(b::RIBuilder, ::Val{2})
    Pt, Pα, Pβ = b.Ptot, b.P[1], b.P[2]
    for k in eachindex(Pt, Pα, Pβ)
        Pt[k] = Pα[k] + Pβ[k]
    end
    return Pt
end

_coulomb!(J::Matrix, b::RIBuilder{T, <:Union{RIJ, RIJK}}, P::Matrix) where {T} = ri_coulomb!(J, b.ctx, P)
_coulomb!(J::Matrix, b::RIBuilder{T, <:RIK}, P::Matrix) where {T} = coulomb!(J, b.jk, b.jk.eng, P)

_exchange!(K::Matrix, b::RIBuilder{T, <:RIJ}, P::Matrix, Cs::Matrix, C, occ, g::Int) where {T} =
    exchange!(K, b.jk, b.jk.eng, P)
function _exchange!(K::Matrix, b::RIBuilder{T, <:Union{RIJK, RIK}}, P::Matrix, Cs::Matrix, C, occ, g::Int) where {T}
    nocc = _occupied_columns!(Cs, C, occ, g)
    # Only the occupied columns go to `ri_exchange!`, so its products are the same BLAS calls for every
    # buffer width: a BLAS column of a product can differ in the last bits with the width of the call.
    ri_exchange!(K, b.ctx, view(Cs, :, 1:nocc))
    return nothing
end

_scale_ri_exchange!(::RIJ, K::Matrix) = nothing
function _scale_ri_exchange!(::Union{RIJK, RIK}, K::Matrix)
    for k in eachindex(K)
        K[k] = 2 * K[k]
    end
    return nothing
end

# `Cs` column by column: the orbitals of `C` with positive occupation, each scaled by `√(occ / g)`,
# then zeros; returns the count of occupied orbitals, which `_check_orbitals` has checked along with
# the sizes and the values.
function _occupied_columns!(Cs::Matrix{T}, C::AbstractMatrix, occ::AbstractVector, g::Int) where {T}
    fill!(Cs, zero(T))
    col = 0
    for (j, k) in zip(axes(C, 2), eachindex(occ))
        o = T(occ[k])
        o > 0 || continue
        col += 1
        s = sqrt(o / T(g))
        for (μ, i) in zip(axes(Cs, 1), axes(C, 1))
            Cs[μ, col] = T(C[i, j]) * s
        end
    end
    return col
end

# The orbitals and occupations an RI-K builder reads; the other builders read none.
# `g` is the electron count of a full orbital.
_check_orbitals(::HFBuilder, C::AbstractMatrix, occ::AbstractVector, g::Int) = nothing
_check_orbitals(b::RIBuilder{T, <:RIJ}, C::AbstractMatrix, occ::AbstractVector, g::Int) where {T} = nothing
function _check_orbitals(b::RIBuilder{T, <:Union{RIJK, RIK}}, C::AbstractMatrix, occ::AbstractVector, g::Int) where {T}
    n, m = size(b.Cs[1])
    (size(C, 1) == n && size(C, 2) == length(occ)) || throw(
        ArgumentError(
            @msg("scf: fock! needs orbitals with $(n) rows and one column per occupation, got $(size(C, 1)) × $(size(C, 2)) and $(length(occ))")
        )
    )
    _shares_memory(C, b) && throw(ArgumentError("scf: fock! needs orbitals that share no memory with the builder"))
    finite = true
    for x in C
        finite &= isfinite(T(x))
    end
    finite || throw(NumericalError("fock! needs finite orbitals and occupations"))
    nocc = 0
    for x in occ
        o = T(x)
        isfinite(o) || throw(NumericalError("fock! needs finite orbitals and occupations"))
        zero(T) <= o <= g || throw(ArgumentError(@msg("scf: fock! needs occupations in [0, $(g)], got $(Float64(o))")))
        nocc += o > 0
    end
    nocc <= m || throw(ArgumentError(@msg("scf: fock! has $(nocc) occupied orbitals, above max_occupied = $(m) of the builder")))
    return nothing
end

# Whether `A` may share memory with a matrix of the builder.
function _shares_memory(A::AbstractMatrix, b::Union{HFBuilder, RIBuilder})
    Base.mightalias(A, b.H) && return true
    for k in 1:2
        (Base.mightalias(A, b.P[k]) || Base.mightalias(A, b.J[k]) || Base.mightalias(A, b.K[k]) || Base.mightalias(A, b.F[k])) &&
            return true
    end
    b isa RIBuilder || return false
    return Base.mightalias(A, b.Ptot) || Base.mightalias(A, b.Cs[1]) || Base.mightalias(A, b.Cs[2])
end

# The first `N` of the builder's two buffers.
_leading(t::NTuple{2}, ::Val{1}) = (t[1],)
_leading(t::NTuple{2}, ::Val{2}) = t

_jk!(Js::Tuple, Ks::Tuple, ws::JKWorkspace, Ps::Tuple, want_K::Bool) = jk!(Js, Ks, ws, ws.eng, Ps; want_K)
_jk!(Js::Tuple, Ks::Tuple, ws::PackedJKWorkspace, Ps::Tuple, want_K::Bool) = jk!(Js, Ks, ws, Ps; want_K)
# The Hartree–Fock builders and the stability analysis build K as well.
_jk!(Js::Tuple, Ks::Tuple, store, Ps::Tuple) = _jk!(Js, Ks, store, Ps, true)

# The exchange-correlation term of a Fock build: none for Hartree-Fock.
_xc!(::Nothing, P::NTuple{2, Matrix{T}}, ::Val) where {T} = zero(T)
_add_xc!(F::Matrix, ::Nothing, σ::Int) = nothing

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
