# The Fock builders: the J/K paths and methods, the contract of a builder, and the Hartree–Fock
# builder.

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

# The J/K paths: a packed or a direct exact J and K, a fitted J with an exact K, both fitted, an exact J with a fitted K.
@enum JKKind::UInt8 PACKED_JK DIRECT_JK FIT_J FIT_JK FIT_K

"""
    JKPath{T}(jk::AbstractJKPath)

The path `jk` as a value: its `kind`, the auxiliary basis set `aux` of a density-fitted path as a vector of one element (none for an
exact path) and its `relative_cutoff`. Every path in the element type `T` is this one type, so that a run compiles once for all of them;
the Fock build branches on `kind`.
"""
struct JKPath{T <: AbstractFloat} <: AbstractJKPath
    kind::JKKind
    aux::Vector{BasisSet{T}}
    relative_cutoff::Float64
    JKPath{T}(kind::JKKind, aux, relative_cutoff) where {T} = new{T}(kind, aux, relative_cutoff)
end
JKPath{T}(jk::AbstractJKPath) where {T} = JKPath{T}(_path_kind(jk), _aux_sets(T, jk), _path_cutoff(jk))
JKPath{T}(jk::JKPath{T}) where {T} = jk

_path_kind(::PackedJK) = PACKED_JK
_path_kind(::DirectJK) = DIRECT_JK
_path_kind(::RIJ) = FIT_J
_path_kind(::RIJK) = FIT_JK
_path_kind(::RIK) = FIT_K
_path_kind(p::JKPath) = p.kind
_aux_sets(::Type{T}, ::Union{PackedJK, DirectJK}) where {T} = BasisSet{T}[]
_aux_sets(::Type{T}, jk::Union{RIJ, RIJK, RIK}) where {T} = BasisSet{T}[jk.aux]
_aux_sets(::Type{T}, jk::JKPath) where {T} = BasisSet{T}[aux for aux in jk.aux]
_path_cutoff(::Union{PackedJK, DirectJK}) = 0.0
_path_cutoff(jk::Union{RIJ, RIJK, RIK, JKPath}) = jk.relative_cutoff

# Whether the path fits J, whether it fits K, and whether it fits either.
_fits_j(p::JKPath) = p.kind === FIT_J || p.kind === FIT_JK
_fits_k(p::JKPath) = p.kind === FIT_JK || p.kind === FIT_K
_fits(p::JKPath) = !_exact_path(p)

# The factors `(c_J, c_K)` of the exact Coulomb and exchange terms of the path with the exact-exchange fraction `ax`; the fitted
# terms take the rest, `(1 − c_J, ax − c_K)`.
_exact_share(p::JKPath, ax::T) where {T} = (_fits_j(p) ? zero(T) : one(T), _fits_k(p) ? zero(T) : ax)

# Whether neither J nor K is fitted.
_exact_path(jk::AbstractJKPath) = (k = _path_kind(jk); k === PACKED_JK || k === DIRECT_JK)

# The name of the path, that of its public type.
function _path_name(p::JKPath)
    p.kind === PACKED_JK && return "PackedJK"
    p.kind === DIRECT_JK && return "DirectJK"
    p.kind === FIT_J && return "RIJ"
    p.kind === FIT_JK && return "RIJK"
    return "RIK"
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

# The method `m` with its J/K path `jk` replaced by `f(jk)`, and with it as a `JKPath{T}`.
_with_path(f::F, m::HartreeFock) where {F} = HartreeFock(f(m.jk))
_by_value(::Type{T}, m::AbstractMethod) where {T} = _with_path(jk -> JKPath{T}(jk), m)

"""
    AbstractFockBuilder{T}

The supertype of the Fock builders of element type `T`, which [`fock_builder`](@ref) returns. Its
contract requires [`fock!`](@ref) with one density, matrices and vectors of element type `T` and an
`EnergyComponents{T}` return, and [`exact_exchange`](@ref) returning a `T`. Every builder also
takes two densities (an unrestricted reference) through the same `fock!` method.
"""
abstract type AbstractFockBuilder{T} end

"""
    HFBuilder{T<:AbstractFloat,E,R} <: AbstractFockBuilder{T}

The Hartree–Fock builder of the J/K path `path` (a [`JKPath`](@ref)). Its workspaces are vectors of one element, or of none where the path has no
use for them:

- `packed`: the `PackedJKWorkspace` of `PackedJK`;
- `direct`: the `JKWorkspace` of `DirectJK`, on an engine of type `E`;
- `ctx`: the `RIContext` of the density-fitted paths, on an engine of type `R`;
- `half`: the `JKWorkspace` on the engine of `ctx` for the exact K of `RIJ` or the exact J of `RIK`;
- `device`: the `DeviceTask` that forms the fitted matrices of `ctx`, when the builder was given a `backend`.

It also holds the core Hamiltonian `H` and, for each of up to two densities, the buffers of the density `P`, its J and K and its Fock
matrix `F`, all `Matrix{T}` of size `nao × nao`; the summed density `Ptot` of two densities on a density-fitted path (`0 × 0` on an exact one); and per density the
occupied-orbital buffer `Cs` (`nao × max_occupied` for a fitted K, `nao × 0` otherwise) passed to `ri_exchange!`.
[`fock_builder`](@ref) makes one and `close` stops the pools it owns.
"""
struct HFBuilder{T <: AbstractFloat, E <: MDEngine{T}, R <: MDEngine{T}} <: AbstractFockBuilder{T}
    path::JKPath{T}
    packed::Vector{PackedJKWorkspace{T}}
    direct::Vector{JKWorkspace{T, E}}
    ctx::Vector{RIContext{T, R}}
    half::Vector{JKWorkspace{T, R}}
    device::Vector{DeviceTask{T}}
    H::Matrix{T}
    P::NTuple{2, Matrix{T}}
    J::NTuple{2, Matrix{T}}
    K::NTuple{2, Matrix{T}}
    F::NTuple{2, Matrix{T}}
    Ptot::Matrix{T}
    Cs::NTuple{2, Matrix{T}}
    HFBuilder{T, E, R}(path, packed, direct, ctx, half, device, H, P, J, K, F, Ptot, Cs) where {T, E, R} =
        new{T, E, R}(path, packed, direct, ctx, half, device, H, P, J, K, F, Ptot, Cs)
end

"""
    fock_builder(m::HartreeFock, ref::AbstractReference, bs::BasisSet{T}, mol, S, H; nworkers::Int, memory_limit_bytes::Int,
                 max_occupied::Int = nalpha(mol), boys = boys!, boys_eri = boys, backend = nothing,
                 offload_jk::Bool = true, device_memory_limit_bytes::Int = 2^31) -> HFBuilder{T}

The Hartree–Fock builder of `bs` on the J/K path of `m`, with the core Hamiltonian `H` (copied into a `Matrix{T}` through
its axes). `mol` is read for the default of `max_occupied` only, `ref` is not read and `S` only
for its size; the builder holds scratch for two densities whatever `ref`.

An exact path builds `MDEngine(bs; boys = boys_eri)` and on it, for `PackedJK`, the `PackedERI`
store, built on `nworkers` chunks, and a `PackedJKWorkspace` of `nworkers` workers, with the store
and the workspace's buffers within `memory_limit_bytes`, or, for `DirectJK`, a `JKWorkspace` with
`nworkers` workers and `memory_limit_bytes`. These paths read neither `max_occupied` nor `boys`, the Boys function of the
one-electron and density-fitting integrals.

A density-fitted path builds `RIContext(bs, aux; relative_cutoff, memory_limit_bytes, max_occupied, nworkers, boys)`, with
`aux` and `relative_cutoff` those of the path, and with `max_occupied = 0` for
`RIJ`, which never forms RI-K; `RIJ` and `RIK` then build a `JKWorkspace` with `memory_limit_bytes`
on the context's engine, for the exact K (`exchange!`) and the exact J (`coulomb!`). An in-core
context keeps no thread after its constructor, and the context and the workspace each take
`nworkers` workers. A direct context (the packed three-center tensor above `memory_limit_bytes`)
keeps its workers' threads, so with `w = nworkers` the context takes `w_ri = cld(w + 1, 2)` workers
and the workspace `w + 1 − w_ri`, which keep `w − 1` threads together (`w = 4`: 3 and 2). `boys`
is the Boys function of the context's engine, so of the three-center, two-center and exact
four-center integrals alike; `boys_eri` is not read. `Cs` is `nao × max_occupied` per density, `nao × 0` on `RIJ`.
`max_occupied` sets the memory and not the orbitals that `fock!` takes: it forms K for `max_occupied` orbitals at a time.

With a KernelAbstractions `backend` a density-fitted path forms its fitted matrices on that device
([`ri_device`](@ref QuantumEngine.Integrals.ri_device), with `device_memory_limit_bytes`), which keeps one more thread until `close`; an exact matrix stays on the
CPU, and an exact path does not read `backend`; nor does any path with `offload_jk = false`. The gradients and the response use the context on the CPU.

Before anything is built it runs the checks that need neither `S` nor `H` (`_check_builder`, which
`SCFState` also runs before it computes `S` or `H`): an `ArgumentError` when `nworkers < 1`; for
`PackedJK` a `PackedERI` store above `memory_limit_bytes`, with the store's message, and, with
`nworkers > 1`, the store with the workspace's buffers above it or the workers above the threads
the default pool has free, with the workspace's messages; for `DirectJK`, `RIJ` and `RIK`
the `JKWorkspace`'s checks of its buffers against `memory_limit_bytes` and of its workers against
the default pool's threads and the threads other pools keep, counting those of a direct context, with the workspace's messages; for every
density-fitted path the context's checks of the auxiliary set's angular momenta (`l ≤ 5`) and of the threads its
pool needs, with the context's messages. For `RIJK` and `RIK` it computes the exchange scratch of the `RIContext`,
`b = (nao · naux · max_occupied + nao · naux + nao · max_occupied + nao²) · sizeof(T)` bytes, plus
`nao² · sizeof(T)` when the context will be in core (`npairs · naux · sizeof(T) ≤ memory_limit_bytes`,
`npairs = nao(nao + 1)/2`), and throws an `ArgumentError`
(`"scf: RI exchange scratch needs b bytes, above memory_limit_bytes = m"`) when `b` is above
`memory_limit_bytes`, or when `max_occupied < 0`.

It then throws a `DimensionMismatch` when `S` or `H` is not `nao × nao`, a `NumericalError` when `H`
has an entry that is not finite in `T`, and the other errors of `PackedERI`, `PackedJKWorkspace`, `JKWorkspace` and `RIContext`. The workspaces are
built last, after every check and every other allocation, so no check fails after a pool opens; when the workers of the `JKWorkspace` of a density-fitted path do not
start within their time limit (`ErrorException`), the builder closes the context, and with it the context's pool, before the
error propagates. The device is made last, so its errors (the precision of the backend, `device_memory_limit_bytes`, no free thread) come after
the integrals of the context are computed; the builder then closes both pools.
"""
function fock_builder(
        m::HartreeFock, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix, H::AbstractMatrix;
        nworkers::Int, memory_limit_bytes::Int, max_occupied::Int = nalpha(mol), boys::F = boys!, boys_eri::G = boys,
        backend::D = nothing, offload_jk::Bool = true, device_memory_limit_bytes::Int = 2^31,
    ) where {T <: AbstractFloat, F, G, D}
    return _hf_builder(
        JKPath{T}(m.jk), bs, S, H, nworkers, memory_limit_bytes, max_occupied, boys, boys_eri; backend, offload_jk, device_memory_limit_bytes,
    )
end

function _hf_builder(
        path::JKPath{T}, bs::BasisSet{T}, S::AbstractMatrix, H::AbstractMatrix, nworkers::Int, memory_limit_bytes::Int, max_occupied::Int,
        boys::F, boys_eri::G; backend::D = nothing, setup_workers::Int = nworkers, offload_jk::Bool = true, device_memory_limit_bytes::Int = 2^31,
    ) where {T <: AbstractFloat, F, G, D}
    _check_builder(HartreeFock(path), bs, nworkers, memory_limit_bytes, max_occupied)
    n = bs.nao
    Hm = _builder_H(T, n, S, H)
    P, J, K, Fb = _hf_buffers(Hm)
    nocc = _fits_k(path) ? max_occupied : 0
    ntot = _fits(path) ? n : 0
    Ptot, Cs = zeros(T, ntot, ntot), (zeros(T, n, nocc), zeros(T, n, nocc))
    w_ri, w_half = _path_workers(path, bs, nworkers, memory_limit_bytes)
    # A workspace with several workers opens a pool: they are built last, so nothing after them can throw and leave a pool open.
    packed = [_packed_workspace(bs, nworkers, memory_limit_bytes, boys_eri) for _ in 1:(path.kind === PACKED_JK)]
    direct = [JKWorkspace(MDEngine(bs; boys = boys_eri); nworkers, memory_limit_bytes) for _ in 1:(path.kind === DIRECT_JK)]
    # A direct context keeps threads, beside which `setup_workers` may be too many for the next one.
    build_workers = all(aux -> _ri_in_core(bs, aux, memory_limit_bytes), path.aux) ? setup_workers : w_ri
    ctx = [
        RIContext(bs, aux; path.relative_cutoff, memory_limit_bytes, max_occupied = nocc, nworkers = w_ri, build_workers, boys) for aux in path.aux
    ]
    half = [_context_workspace(ctx[1], w_half, memory_limit_bytes) for _ in 1:(path.kind === FIT_J || path.kind === FIT_K)]
    device = offload_jk ? _fitted_device(backend, ctx, half, device_memory_limit_bytes) : DeviceTask{T}[]
    return _hf_assemble(path, packed, direct, ctx, half, device, Hm, P, J, K, Fb, Ptot, Cs)
end

_hf_assemble(path::JKPath{T}, packed, direct::Vector{JKWorkspace{T, E}}, ctx::Vector{RIContext{T, R}}, half, device, H, P, J, K, F, Ptot, Cs) where {T, E, R} =
    HFBuilder{T, E, R}(path, packed, direct, ctx, half, device, H, P, J, K, F, Ptot, Cs)

# The device of the fitted matrices of `ctx`: none without a backend or on an exact path. It is built last; when it throws, the pools
# of `half` and `ctx` are closed before the error propagates.
_fitted_device(::Nothing, ::Vector{RIContext{T, R}}, half, limit::Int) where {T, R} = DeviceTask{T}[]
function _fitted_device(backend, ctx::Vector{RIContext{T, R}}, half, limit::Int) where {T, R}
    isempty(ctx) && return DeviceTask{T}[]
    try
        return ri_device(backend, ctx[1]; device_memory_limit_bytes = limit)
    catch err
        for w in half
            _close_after(w, err)
        end
        _close_after(ctx[1], err)
        rethrow()
    end
end

_packed_workspace(bs::BasisSet, nworkers::Int, memory_limit_bytes::Int, boys::G) where {G} =
    PackedJKWorkspace(PackedERI(MDEngine(bs; boys); memory_limit_bytes, nworkers); nworkers, memory_limit_bytes)

# The workers of the `RIContext` and of the `JKWorkspace` on its engine: all for the context of `RIJK`, which has no such workspace.
function _path_workers(path::JKPath, bs::BasisSet, nworkers::Int, memory_limit_bytes::Int)
    (path.kind === FIT_J || path.kind === FIT_K) || return nworkers, nworkers
    return _ri_workers(bs, path.aux[1], nworkers, memory_limit_bytes)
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

Stops the worker pools of the builder's workspaces (nothing to stop for serial
or in-core ones). Throws as `close(::JKWorkspace)` and `close(::RIContext)` do.
"""
function Base.close(b::HFBuilder)
    foreach(close, b.packed)
    foreach(close, b.direct)
    foreach(close, b.half)
    foreach(close, b.device)
    foreach(close, b.ctx)
    return nothing
end

"""
    park!(b::HFBuilder) -> nothing

Idles the pools of the builder's workspaces; a Fock build throws until `unpark!(b)` releases them.
"""
function park!(b::HFBuilder)
    foreach(park!, b.packed)
    foreach(park!, b.direct)
    foreach(park!, b.half)
    foreach(park!, b.device)
    foreach(park!, b.ctx)
    return nothing
end

"""
    unpark!(b::HFBuilder) -> nothing

Releases the pools that `park!(b)` idled.
"""
function unpark!(b::HFBuilder)
    foreach(unpark!, b.packed)
    foreach(unpark!, b.direct)
    foreach(unpark!, b.half)
    foreach(unpark!, b.device)
    foreach(unpark!, b.ctx)
    return nothing
end

# The checks of a builder that need neither `S` nor `H`, in the order `fock_builder` runs them before
# it builds anything; `SCFState` runs them before it computes `S` or `H`, so a refused configuration
# does no integral work. `max_occupied` is read for a fitted K only.
function _check_builder(m::HartreeFock, bs::BasisSet{T}, nworkers::Int, memory_limit_bytes::Int, max_occupied::Int) where {T}
    path = JKPath{T}(m.jk)
    _check_nworkers(nworkers)
    if path.kind === PACKED_JK
        _check_packed_eri(T, bs.nao, memory_limit_bytes)
        nworkers > 1 && _check_packed_workspace(T, bs.nao, nworkers, memory_limit_bytes)
        return _check_pool_threads(nworkers)
    elseif path.kind === DIRECT_JK
        _check_jk_workspace(bs, nworkers, memory_limit_bytes)
        return _check_pool_threads(nworkers)
    end
    isempty(path.aux) && throw(ArgumentError(@msg("scf: the path $(_path_name(path)) needs an auxiliary basis set; the method of an Evaluator holds none")))
    aux = path.aux[1]
    _fits_k(path) && _check_ri_scratch(bs, aux, memory_limit_bytes, max_occupied)
    return _check_ri_pools(bs, aux, nworkers, memory_limit_bytes, path.kind !== FIT_JK)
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
densities are copied into the builder's buffers through their axes and converted to `T`. J and K:

- `PackedJK`, `DirectJK`: one `jk!` call on the builder's store, which reads the lower triangles; for `N = 2`
  `J[i, j] = J_α[i, j] + J_β[i, j]`.
- `RIJ`, `RIJK`, `RIK`: J by `ri_coulomb!` (`RIJ`, `RIJK`) or `coulomb!` (`RIK`) of the density, for `N = 2`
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
        F::NTuple{N, AbstractMatrix}, b::HFBuilder{T}, P::NTuple{N, AbstractMatrix},
        C::NTuple{N, AbstractMatrix}, occ::NTuple{N, AbstractVector},
    ) where {N, T}
    return _fock!(F, b, P, C, occ, exact_exchange(b), nothing)
end

# `fock!` with the exact-exchange fraction `ax` and an optional exchange-correlation term `xc`
# (`nothing`, or an `XCTerm` whose energy goes into the `xc` field and whose potential is added to
# the Fock matrices). K is not formed when `ax` is zero.
function _fock!(
        F::NTuple{N, AbstractMatrix}, b::HFBuilder{T}, P::NTuple{N, AbstractMatrix},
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

# J of the densities in `b.J[1]` and each density's K in `b.K[σ]`, from the densities in `b.P`: the one branch on the J/K path of a Fock build.
function _two_electron!(b::HFBuilder, ::Val{N}, C::Tuple, occ::Tuple, want_K::Bool) where {N}
    _fits(b.path) && return _fitted_two_electron!(b, Val(N), C, occ, want_K)
    _exact_jk!(b, _leading(b.J, Val(N)), _leading(b.K, Val(N)), _leading(b.P, Val(N)), want_K)
    if N == 2
        J1, J2 = b.J[1], b.J[2]
        n = size(J1, 1)
        for j in 1:n, i in j:n
            J1[i, j] = J1[i, j] + J2[i, j]
        end
    end
    return nothing
end

function _fitted_two_electron!(b::HFBuilder, ::Val{N}, C::Tuple, occ::Tuple, want_K::Bool) where {N}
    _coulomb!(b.J[1], b, _density_sum!(b, Val(N)))
    want_K || return nothing
    g = N == 1 ? 2 : 1
    for σ in 1:N
        _exchange!(b.K[σ], b, b.P[σ], b.Cs[σ], C[σ], occ[σ], g)
    end
    if N == 1 && _fits_k(b.path)
        # `ri_exchange!` gives the exchange of `Cs Csᵀ = P/2`.
        K = b.K[1]
        for k in eachindex(K)
            K[k] = 2 * K[k]
        end
    end
    return nothing
end

# J and K of the densities `Ps` on an exact path.
function _exact_jk!(b::HFBuilder, Js::Tuple, Ks::Tuple, Ps::Tuple, want_K::Bool)
    if b.path.kind === PACKED_JK
        jk!(Js, Ks, b.packed[1], Ps; want_K)
    else
        ws = b.direct[1]
        jk!(Js, Ks, ws, ws.eng, Ps; want_K)
    end
    return nothing
end

# The density J is formed from: `b.P[1]`, or `P_α + P_β` in `b.Ptot`.
_density_sum!(b::HFBuilder, ::Val{1}) = b.P[1]
function _density_sum!(b::HFBuilder, ::Val{2})
    Pt, Pα, Pβ = b.Ptot, b.P[1], b.P[2]
    for k in eachindex(Pt, Pα, Pβ)
        Pt[k] = Pα[k] + Pβ[k]
    end
    return Pt
end

# The auxiliary functions from which on a builder with a device forms its fitted J there; below it only K is. A value of the process: it
# changes which side forms J in a builder that exists.
const DEVICE_J_MIN_AUX = Ref(0)

# Whether the device of the builder forms J.
_j_on_device(b::HFBuilder) = _fits_j(b.path) && !isempty(b.device) && b.ctx[1].aux.nao >= DEVICE_J_MIN_AUX[]

# J and K of one density on a density-fitted path.
function _coulomb!(J::Matrix, b::HFBuilder, P::Matrix)
    if _fits_j(b.path)
        _j_on_device(b) ? ri_coulomb!(J, b.device[1], P) : ri_coulomb!(J, b.ctx[1], P)
    else
        ws = b.half[1]
        coulomb!(J, ws, ws.eng, P)
    end
    return nothing
end

function _exchange!(K::Matrix, b::HFBuilder, P::Matrix, Cs::Matrix, C, occ, g::Int)
    if _fits_k(b.path)
        m = size(Cs, 2)
        nocc = _occupied_columns!(Cs, C, occ, g, 0)
        _fitted_exchange!(K, b, Cs, min(nocc, m))
        # K is a sum over the orbitals: those past the width of the buffer, which a superposition of atomic densities can
        # occupy, are added `m` at a time. No density on a fitted path uses `b.J[2]`.
        Kb = b.J[2]
        for skip in m:max(m, 1):(nocc - 1)
            _occupied_columns!(Cs, C, occ, g, skip)
            _fitted_exchange!(Kb, b, Cs, min(nocc - skip, m))
            for k in eachindex(K, Kb)
                K[k] += Kb[k]
            end
        end
    else
        ws = b.half[1]
        exchange!(K, ws, ws.eng, P)
    end
    return nothing
end

# The fitted K of the first `nocc` columns of `Cs`. Only these go to `ri_exchange!`, so its products are the same BLAS calls for
# every buffer width: a BLAS column of a product can differ in the last bits with the width of the call.
function _fitted_exchange!(K::Matrix, b::HFBuilder, Cs::Matrix, nocc::Int)
    occupied = view(Cs, :, 1:nocc)
    isempty(b.device) ? ri_exchange!(K, b.ctx[1], occupied) : ri_exchange!(K, b.device[1], occupied)
    return nothing
end

# `Cs` column by column: the orbitals of `C` with positive occupation after the first `skip` of them, each scaled by `√(occ / g)`,
# as many as there are columns, then zeros; returns the count of all occupied orbitals. `_check_orbitals` has checked
# the sizes and the values.
function _occupied_columns!(Cs::Matrix{T}, C::AbstractMatrix, occ::AbstractVector, g::Int, skip::Int) where {T}
    fill!(Cs, zero(T))
    count = 0
    for (j, k) in zip(axes(C, 2), eachindex(occ))
        o = T(occ[k])
        o > 0 || continue
        count += 1
        col = count - skip
        1 <= col <= size(Cs, 2) || continue
        s = sqrt(o / T(g))
        for (μ, i) in zip(axes(Cs, 1), axes(C, 1))
            Cs[μ, col] = T(C[i, j]) * s
        end
    end
    return count
end

# The orbitals and occupations a builder with a fitted K reads; the others read none.
# `g` is the electron count of a full orbital.
function _check_orbitals(b::HFBuilder{T}, C::AbstractMatrix, occ::AbstractVector, g::Int) where {T}
    _fits_k(b.path) || return nothing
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
    (m > 0 || iszero(nocc)) || throw(ArgumentError(@msg("scf: fock! has $(nocc) occupied orbitals, but the builder was made with max_occupied = 0")))
    return nothing
end

# Whether `A` may share memory with a matrix of the builder.
function _shares_memory(A::AbstractMatrix, b::HFBuilder)
    Base.mightalias(A, b.H) && return true
    for k in 1:2
        (Base.mightalias(A, b.P[k]) || Base.mightalias(A, b.J[k]) || Base.mightalias(A, b.K[k]) || Base.mightalias(A, b.F[k])) &&
            return true
    end
    return Base.mightalias(A, b.Ptot) || Base.mightalias(A, b.Cs[1]) || Base.mightalias(A, b.Cs[2])
end

# The first `N` of the builder's two buffers.
_leading(t::NTuple{2}, ::Val{1}) = (t[1],)
_leading(t::NTuple{2}, ::Val{2}) = t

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
