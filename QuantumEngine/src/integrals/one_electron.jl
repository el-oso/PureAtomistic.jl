# McMurchie–Davidson after Helgaker, Jørgensen & Olsen (2000), §9.3, §9.7–9.9.

# The chunk job of a threaded one-electron call: the scratch workspace and the accumulator of each
# chunk, the basis set and the molecule of `nuclear_attraction!`. The phase picks the matrix: 1
# overlap, 2 kinetic, 3 nuclear attraction. It holds no threaded workspace, so the pool, which keeps
# the last job, does not keep the workspace that owns it reachable.
struct _OneJob{T, W}
    scratch::Vector{W}
    acc::Vector{Matrix{T}}
    bs::BasisSet{T}
    mol::Molecule{Float64, Vector{Atom{Float64}}}
    _OneJob{T, W}(scratch, acc, bs, mol) where {T, W} = new{T, W}(scratch, acc, bs, mol)
end

# The molecule of the overlap and kinetic phases, which read none.
const _NO_MOLECULE = Molecule(Atom{Float64}[])

"""
    OneElectronWorkspace{T<:AbstractFloat,F}
    OneElectronWorkspace(bs::BasisSet{T}; boys = boys!, nworkers::Int = 1,
                         memory_limit_bytes::Int = 2^31) -> OneElectronWorkspace{T,typeof(boys)}

Scratch for [`overlap!`](@ref), [`kinetic!`](@ref) and [`nuclear_attraction!`](@ref) on a basis set
whose shells have `l ≤ lmax`, the largest `l` of `bs`: the Hermite tables ([`hermite_E!`](@ref)) of
every angular-momentum pair `(la, lb)` with `la ≤ lmax` and `lb ≤ lmax + 2`, one per Cartesian axis;
the Hermite Coulomb table ([`hermite_R!`](@ref)), its Boys scratch and the table of the summed
centers for orders up to `L = 2 lmax + 2`; a shell-pair block; and the Cartesian components and
their scale `primitive_norm(1, lx, ly, lz) / primitive_norm(1, l, 0, 0)` for each `l ≤ lmax`. The
Boys function `boys` is called as `boys(F, m, t)`, as `boys!` is.

A serial workspace (`nworkers = 1`) serves any basis set with `l ≤ lmax`. With `nworkers = w > 1`
a call runs on `w` chunks: chunks `1` to `w − 1` on `w − 1` worker tasks, which the constructor
starts, and chunk `w` on the calling task, each chunk with scratch of its own. Chunk `c` computes the
shell pairs `(i, j)` with `mod(pair_index(i, j) − 1, w) + 1 == c` into its own `nao × nao`
accumulator, zero elsewhere, and the matrix is the sum of the accumulators in chunk order `1:w`.
Each entry comes from one chunk, so the result is `==` to the serial one. A threaded workspace
serves basis sets with `l ≤ lmax` and the `nao` of `bs`, takes a
`Molecule{Float64, Vector{Atom{Float64}}}` in `nuclear_attraction!`, and serves one call at a
time. Each worker sleeps in the OS between calls and keeps its thread until `close(ws)` or until
`ws` is garbage collected, so every worker of every open threaded workspace needs a thread of the
default pool besides the calling one. Its buffers are the `w` accumulators,
`w nao² sizeof(T)` bytes, and `w + 1` copies of the scratch (one per chunk and its own); the
memory check counts all of them.

Throws an `ArgumentError` for a shell with `l > 5` (checked first), for `nworkers < 1`, for a
threaded workspace whose buffers need more than `memory_limit_bytes`, and for `nworkers` above
`Threads.nthreads(:default)`, checked in that order, and when the open threaded workspaces keep
the threads the workers need.
"""
mutable struct OneElectronWorkspace{T <: AbstractFloat, F}
    const lmax::Int
    const E::Vector{Array{T, 3}}
    const R::Vector{T}
    const Fm::Vector{T}
    const W::Vector{T}
    const block::Matrix{T}
    const comp::Vector{NTuple{3, Int}}
    const scale::Vector{T}
    const boys::F
    const nworkers::Int
    const nao::Int
    const scratch::Vector{OneElectronWorkspace{T, F}}
    const acc::Vector{Matrix{T}}
    const workers::Union{Nothing, ChunkWorkers{_OneJob{T, OneElectronWorkspace{T, F}}}}
    @atomic busy::Bool
    OneElectronWorkspace{T, F}(lmax, E, R, Fm, W, block, comp, scale, boys, nworkers, nao, scratch, acc, workers, busy) where {T, F} =
        new{T, F}(lmax, E, R, Fm, W, block, comp, scale, boys, nworkers, nao, scratch, acc, workers, busy)
end

function OneElectronWorkspace(bs::BasisSet{T}; boys::F = boys!, nworkers::Int = 1, memory_limit_bytes::Int = 2^31) where {T <: AbstractFloat, F}
    lmax = _check_lmax(bs)
    nworkers >= 1 || throw(ArgumentError(@msg("integrals: nworkers must be ≥ 1, got $(nworkers)")))
    WS = OneElectronWorkspace{T, F}
    nworkers == 1 && return _one_scratch(WS, lmax, boys, 1, 0, WS[], Matrix{T}[], nothing)
    nao = bs.nao
    probe = _one_scratch(WS, lmax, boys, 1, 0, WS[], Matrix{T}[], nothing)
    bytes = (nworkers + 1) * _buffer_bytes(probe) + nworkers * nao * nao * sizeof(T)
    bytes <= memory_limit_bytes || throw(
        ArgumentError(
            @msg("integrals: OneElectronWorkspace needs $(bytes) bytes for $(nworkers) workers, above memory_limit_bytes = $(memory_limit_bytes)")
        )
    )
    _check_nworkers(nworkers)
    scratch = WS[k == 1 ? probe : _one_scratch(WS, lmax, boys, 1, 0, WS[], Matrix{T}[], nothing) for k in 1:nworkers]
    acc = [zeros(T, nao, nao) for _ in 1:nworkers]
    workers = ChunkWorkers{_OneJob{T, WS}}(nworkers)
    return _one_scratch(WS, lmax, boys, nworkers, nao, scratch, acc, workers)
end

# A workspace of type `WS` with new scratch for `l ≤ lmax` and the given threading fields.
function _one_scratch(::Type{WS}, lmax::Int, boys, nworkers::Int, nao::Int, scratch, acc, workers) where {T, WS <: OneElectronWorkspace{T}}
    E = Array{T, 3}[]
    for la in 0:lmax, lb in 0:(lmax + 2), _ in 1:3
        push!(E, zeros(T, la + 1, lb + 1, la + lb + 1))
    end
    L = 2lmax + 2
    R = zeros(T, hermite_R_length(L))
    Fm = zeros(T, L + 1)
    W = zeros(T, (L + 1) * (L + 2) * (L + 3) ÷ 6)
    n = ncart(lmax)
    block = zeros(T, n, n)
    comp = NTuple{3, Int}[]
    scale = T[]
    for l in 0:lmax, c in 1:ncart(l)
        lx, ly, lz = cartesian_component(l, c)
        push!(comp, (lx, ly, lz))
        push!(scale, primitive_norm(one(T), lx, ly, lz) / primitive_norm(one(T), l, 0, 0))
    end
    return WS(lmax, E, R, Fm, W, block, comp, scale, boys, nworkers, nao, scratch, acc, workers, false)
end

# The bytes of the scratch arrays of a workspace.
function _buffer_bytes(ws::OneElectronWorkspace)
    bytes = sizeof(ws.R) + sizeof(ws.Fm) + sizeof(ws.W) + sizeof(ws.block) + sizeof(ws.comp) + sizeof(ws.scale)
    for e in ws.E
        bytes += sizeof(e)
    end
    return bytes
end

"""
    close(ws::OneElectronWorkspace) -> nothing

Stop the worker tasks of a threaded `OneElectronWorkspace` and free their threads; every later
call on `ws` throws an `ArgumentError` from the worker pool. Closing a closed or a serial
workspace does nothing. Throws an `ArgumentError` while a call runs on `ws`.
"""
function Base.close(ws::OneElectronWorkspace)
    _acquire_one!(ws)
    try
        workers = ws.workers
        workers === nothing || close(workers)
    finally
        _release_one!(ws)
    end
    return nothing
end

function _acquire_one!(ws::OneElectronWorkspace)
    (@atomicswap ws.busy = true) &&
        throw(ArgumentError("integrals: the OneElectronWorkspace is in use by another call; a workspace serves one call at a time"))
    return nothing
end

_release_one!(ws::OneElectronWorkspace) = (@atomic ws.busy = false; nothing)

# The largest l of `bs`, after the check that every shell has l ≤ 5.
function _check_lmax(bs::BasisSet)
    lmax = 0
    for s in bs.shells
        s.l <= 5 || throw(ArgumentError(@msg("integrals: l = $(s.l) is above the supported l ≤ 5")))
        lmax = max(lmax, s.l)
    end
    return lmax
end

# Computes matrix `phase` (1 overlap, 2 kinetic, 3 nuclear attraction of `mol`) of `bs` on the
# workers of the threaded workspace `ws` into `M`.
function _threaded_one!(M::AbstractMatrix, bs::BasisSet{T}, ws::OneElectronWorkspace{T}, phase::Int, mol::Molecule) where {T}
    bs.nao == ws.nao ||
        throw(DimensionMismatch(@msg("integrals: the threaded workspace holds $(ws.nao) functions, the basis has $(bs.nao)")))
    w = ws.nworkers
    m = _threaded_molecule(mol)
    _acquire_one!(ws)
    try
        _run_chunks!(ws.workers::ChunkWorkers, _OneJob{T, typeof(ws)}(ws.scratch, ws.acc, bs, m), phase, w)
        _sum_chunks!(M, ws.acc, 1, 1, w)
    finally
        _release_one!(ws)
    end
    return M
end

_threaded_molecule(mol::Molecule{Float64, Vector{Atom{Float64}}}) = mol
_threaded_molecule(::Molecule) =
    throw(ArgumentError("integrals: a threaded OneElectronWorkspace takes a Molecule{Float64, Vector{Atom{Float64}}}"))

function _chunk!(job::_OneJob, phase::Int, c::Int)
    w = length(job.acc)
    s = job.scratch[c]
    A = job.acc[c]
    fill!(A, zero(eltype(A)))
    if phase == 1
        _one_electron!(_overlap_kernel!, A, job.bs, s, c, w)
    elseif phase == 2
        _one_electron!(_kinetic_kernel!, A, job.bs, s, c, w)
    else
        _one_electron!(_nuclear_kernel!, A, job.bs, s, c, w, job.mol)
    end
    return nothing
end

# The Hermite tables of axis `ax` for the angular momenta `(la, lb)`.
_etab(ws::OneElectronWorkspace, la::Int, lb::Int, ax::Int) = ws.E[(la * (ws.lmax + 3) + lb) * 3 + ax]

# The position of the first component of angular momentum `l` in `ws.comp` and `ws.scale`, less one.
_comp_offset(l::Int) = l * (l + 1) * (l + 2) ÷ 6

# Throws unless `M` is nao × nao and every shell of `bs` is within the workspace.
function _check_one_electron(M::AbstractMatrix, name::String, bs::BasisSet, ws::OneElectronWorkspace)
    m, n = size(M)
    (m == bs.nao && n == bs.nao) ||
        throw(DimensionMismatch(@msg("integrals: $(name) is $(m)×$(n), the basis has $(bs.nao) functions")))
    for s in bs.shells
        s.l <= ws.lmax ||
            throw(ArgumentError(@msg("integrals: the workspace holds l ≤ $(ws.lmax), the basis has a shell with l = $(s.l)")))
    end
    return nothing
end

# Writes the block of shells `(i, j)`, `i ≥ j`, times the component scales, into `M` and its mirror;
# within a diagonal block only the entries with row ≥ column are read.
function _store_block!(M::AbstractMatrix{T}, ws::OneElectronWorkspace{T}, sa, sb, same::Bool) where {T}
    o1 = firstindex(M, 1) - 1
    o2 = firstindex(M, 2) - 1
    ca = _comp_offset(sa.l)
    cb = _comp_offset(sb.l)
    for ib in 1:ncart(sb.l), ia in 1:ncart(sa.l)
        same && ia < ib && continue
        μ = sa.ao_offset + ia
        ν = sb.ao_offset + ib
        v = ws.block[ia, ib] * ws.scale[ca + ia] * ws.scale[cb + ib]
        M[o1 + μ, o2 + ν] = v
        M[o1 + ν, o2 + μ] = v
    end
    return M
end

# Fills the Hermite tables of the three axes for the angular momenta (la, lb) with E00 = 1.
function _fill_E!(ws::OneElectronWorkspace{T}, la::Int, lb::Int, α::T, β::T, AB) where {T}
    for ax in 1:3
        hermite_E!(_etab(ws, la, lb, ax), la, lb, α, β, AB[ax], one(T))
    end
    return ws
end

# Runs `kernel!(ws, sa, sb, α, β, p, Kab, AB, args...)` for each primitive pair of the shells `sa`
# (on `A`) and `sb` (on `B`). `AB = A − B` and `Kab` is
# `exp(−αβ/p · |AB|²) c_α c_β primitive_norm(α, l_a, 0, 0) primitive_norm(β, l_b, 0, 0)`.
function _primitive_pairs!(kernel!::K, ws::OneElectronWorkspace{T}, sa, sb, args::Vararg{Any, N}) where {K, T, N}
    AB = sa.center - sb.center
    R2 = AB[1] * AB[1] + AB[2] * AB[2] + AB[3] * AB[3]
    for pa in eachindex(sa.exponents)
        α = sa.exponents[pa]
        wa = sa.coefficients[pa] * primitive_norm(α, sa.l, 0, 0)
        for pb in eachindex(sb.exponents)
            β = sb.exponents[pb]
            p = α + β
            Kab = exp(-(α * β / p) * R2) * wa * sb.coefficients[pb] * primitive_norm(β, sb.l, 0, 0)
            kernel!(ws, sa, sb, α, β, p, Kab, AB, args...)
        end
    end
    return ws
end

# Runs the kernel over the primitive pairs of each shell pair `(i, j)`, `i ≥ j`, of chunk `chunk` of
# `w`, those with `mod(pair_index(i, j) − 1, w) + 1 == chunk`, accumulating into `ws.block`, and
# stores each block.
function _one_electron!(
        kernel!::K, M::AbstractMatrix{T}, bs::BasisSet{T}, ws::OneElectronWorkspace{T}, chunk::Int, w::Int,
        args::Vararg{Any, N}
    ) where {K, T, N}
    shells = bs.shells
    for (i, j) in shell_pairs(bs)
        mod(pair_index(i, j) - 1, w) + 1 == chunk || continue
        sa, sb = shells[i], shells[j]
        fill!(view(ws.block, 1:ncart(sa.l), 1:ncart(sb.l)), zero(T))
        _primitive_pairs!(kernel!, ws, sa, sb, args...)
        _store_block!(M, ws, sa, sb, i == j)
    end
    return M
end

function _overlap_kernel!(ws::OneElectronWorkspace{T}, sa, sb, α::T, β::T, p::T, Kab::T, AB) where {T}
    la, lb = sa.l, sb.l
    _fill_E!(ws, la, lb, α, β, AB)
    Ex, Ey, Ez = _etab(ws, la, lb, 1), _etab(ws, la, lb, 2), _etab(ws, la, lb, 3)
    s = T(π) / p
    pref = Kab * s * sqrt(s)
    ca, cb = _comp_offset(la), _comp_offset(lb)
    for ib in 1:ncart(lb), ia in 1:ncart(la)
        ax, ay, az = ws.comp[ca + ia]
        bx, by, bz = ws.comp[cb + ib]
        ws.block[ia, ib] += pref * Ex[ax + 1, bx + 1, 1] * Ey[ay + 1, by + 1, 1] * Ez[az + 1, bz + 1, 1]
    end
    return ws
end

# The kinetic factor of one axis, `b(2j+1) S_{i,j} − 2b² S_{i,j+2} − ½ j(j−1) S_{i,j−2}`, from the
# E_0 coefficients of the table built with `lb + 2`.
function _kinetic_axis(E::Array{T, 3}, i::Int, j::Int, b::T) where {T}
    t = b * (2j + 1) * E[i + 1, j + 1, 1] - 2 * b * b * E[i + 1, j + 3, 1]
    j >= 2 && (t -= (j * (j - 1) ÷ 2) * E[i + 1, j - 1, 1])
    return t
end

function _kinetic_kernel!(ws::OneElectronWorkspace{T}, sa, sb, α::T, β::T, p::T, Kab::T, AB) where {T}
    la, lb = sa.l, sb.l
    _fill_E!(ws, la, lb + 2, α, β, AB)
    Ex, Ey, Ez = _etab(ws, la, lb + 2, 1), _etab(ws, la, lb + 2, 2), _etab(ws, la, lb + 2, 3)
    s = T(π) / p
    pref = Kab * s * sqrt(s)
    ca, cb = _comp_offset(la), _comp_offset(lb)
    for ib in 1:ncart(lb), ia in 1:ncart(la)
        ax, ay, az = ws.comp[ca + ia]
        bx, by, bz = ws.comp[cb + ib]
        sx, sy, sz = Ex[ax + 1, bx + 1, 1], Ey[ay + 1, by + 1, 1], Ez[az + 1, bz + 1, 1]
        tx = _kinetic_axis(Ex, ax, bx, β)
        ty = _kinetic_axis(Ey, ay, by, β)
        tz = _kinetic_axis(Ez, az, bz, β)
        ws.block[ia, ib] += pref * (tx * sy * sz + sx * ty * sz + sx * sy * tz)
    end
    return ws
end

function _nuclear_kernel!(ws::OneElectronWorkspace{T}, sa, sb, α::T, β::T, p::T, Kab::T, AB, mol::Molecule) where {T}
    la, lb = sa.l, sb.l
    if la <= 1 && lb <= 1
        k = la + 2lb
        k == 0 && return _nuclear_sp!(ws, sa, sb, α, β, p, Kab, AB, mol, Val(0), Val(0))
        k == 1 && return _nuclear_sp!(ws, sa, sb, α, β, p, Kab, AB, mol, Val(1), Val(0))
        k == 2 && return _nuclear_sp!(ws, sa, sb, α, β, p, Kab, AB, mol, Val(0), Val(1))
        return _nuclear_sp!(ws, sa, sb, α, β, p, Kab, AB, mol, Val(1), Val(1))
    end
    return _nuclear_general!(ws, sa, sb, α, β, p, Kab, AB, mol)
end

function _nuclear_general!(ws::OneElectronWorkspace{T}, sa, sb, α::T, β::T, p::T, Kab::T, AB, mol::Molecule) where {T}
    la, lb = sa.l, sb.l
    L = la + lb
    nL = (L + 1) * (L + 2) * (L + 3) ÷ 6
    P = (α * sa.center + β * sb.center) / p
    W = ws.W
    fill!(view(W, 1:nL), zero(T))
    for a in mol.atoms
        (a.ghost || a.Z <= 0) && continue
        _add_center!(ws, L, nL, p, P, SVector{3, T}(a.position), T(a.Z))
    end
    for c in mol.point_charges
        _add_center!(ws, L, nL, p, P, SVector{3, T}(c.position), T(c.charge))
    end
    return _contract_W!(ws, la, lb, α, β, p, Kab, AB)
end

# `_nuclear_general!` for `la, lb ≤ 1`: the same arithmetic in the same order, so the block is `==`,
# with the summed table `W` in local variables and `R^0` of each center from `_hermite_R0`, the
# unrolled recursion of `hermite_R!`.
@generated function _nuclear_sp!(
        ws::OneElectronWorkspace{T}, sa, sb, α::T, β::T, p::T, Kab::T, AB, mol::Molecule, ::Val{la}, ::Val{lb}
    ) where {T, la, lb}
    L = la + lb
    w(k) = Symbol("w_", k)
    nL = _hermite_level(L + 1)
    inits = Any[:($(w(k)) = zero($T)) for k in 1:nL]
    updates = Any[:($(w(k)) -= q * R0[$k]) for k in 1:nL]
    center = quote
        X, Y, Z = PC
        boys(Fv, $L, p * sum(abs2, PC))
        R0 = _hermite_R0(Fv, Val($L), p, X, Y, Z)
        $(updates...)
    end
    contraction = Any[]
    for ib in 1:ncart(lb), ia in 1:ncart(la)
        ax, ay, az = cartesian_component(la, ia)
        bx, by, bz = cartesian_component(lb, ib)
        terms = Any[:(acc = zero($T))]
        for t in 0:(ax + bx)
            push!(terms, :(et = Ex[$(ax + 1), $(bx + 1), $(t + 1)]))
            for u in 0:(ay + by)
                push!(terms, :(eu = et * Ey[$(ay + 1), $(by + 1), $(u + 1)]))
                for v in 0:(az + bz)
                    push!(terms, :(acc += eu * Ez[$(az + 1), $(bz + 1), $(v + 1)] * $(w(hermite_index(t, u, v)))))
                end
            end
        end
        push!(contraction, Expr(:block, terms..., :(ws.block[$ia, $ib] += pref * acc)))
    end
    return quote
        P = (α * sa.center + β * sb.center) / p
        Fv = ws.Fm
        boys = ws.boys
        $(inits...)
        for a in mol.atoms
            (a.ghost || a.Z <= 0) && continue
            q = $T(a.Z)
            PC = P - SVector{3, $T}(a.position)
            $center
        end
        for c in mol.point_charges
            q = $T(c.charge)
            PC = P - SVector{3, $T}(c.position)
            $center
        end
        _fill_E!(ws, $la, $lb, α, β, AB)
        Ex, Ey, Ez = _etab(ws, $la, $lb, 1), _etab(ws, $la, $lb, 2), _etab(ws, $la, $lb, 3)
        pref = Kab * 2 * $T(π) / p
        $(contraction...)
        return ws
    end
end

# Adds `Kab · 2π/p · Σ_{tuv} E^x_t E^y_u E^z_v W_{tuv}` to `ws.block` for each component pair of
# the angular momenta `(la, lb)`, with the summed Hermite Coulomb table `W = ws.W`.
function _contract_W!(ws::OneElectronWorkspace{T}, la::Int, lb::Int, α::T, β::T, p::T, Kab::T, AB) where {T}
    W = ws.W
    _fill_E!(ws, la, lb, α, β, AB)
    Ex, Ey, Ez = _etab(ws, la, lb, 1), _etab(ws, la, lb, 2), _etab(ws, la, lb, 3)
    pref = Kab * 2 * T(π) / p
    ca, cb = _comp_offset(la), _comp_offset(lb)
    for ib in 1:ncart(lb), ia in 1:ncart(la)
        ax, ay, az = ws.comp[ca + ia]
        bx, by, bz = ws.comp[cb + ib]
        acc = zero(T)
        for t in 0:(ax + bx)
            et = Ex[ax + 1, bx + 1, t + 1]
            for u in 0:(ay + by)
                eu = et * Ey[ay + 1, by + 1, u + 1]
                for v in 0:(az + bz)
                    acc += eu * Ez[az + 1, bz + 1, v + 1] * W[hermite_index(t, u, v)]
                end
            end
        end
        ws.block[ia, ib] += pref * acc
    end
    return ws
end

# Adds −q R^0_{tuv}(p, P − C) for t + u + v ≤ L to the first nL entries of `ws.W`.
function _add_center!(ws::OneElectronWorkspace{T}, L::Int, nL::Int, p::T, P::SVector{3, T}, C::SVector{3, T}, q::T) where {T}
    hermite_R!(ws.R, ws.Fm, L, p, P - C, ws.boys)
    for k in 1:nL
        ws.W[k] -= q * ws.R[k]
    end
    return ws
end

"""
    overlap!(S::AbstractMatrix{T}, bs::BasisSet{T}, ws::OneElectronWorkspace{T}) -> S

The overlap matrix `S_μν = ⟨μ|ν⟩` of the basis functions of `bs`, written into `S` (indexed through
its own axes) and returned; `overlap` builds the workspace and the matrix. The entries with
`μ ≥ ν` are computed and mirrored, so `S` is exactly symmetric. Per primitive pair,
`S_ab = Kab · E^x_0 E^y_0 E^z_0 · (π/p)^{3/2}`, and each AO pair is multiplied by the scales of its
two Cartesian components. With a threaded workspace the shell pairs are split into chunks and
summed as [`OneElectronWorkspace`](@ref) states, on the workers the workspace started.

Throws a `DimensionMismatch` unless `S` is `nao × nao` (and, for a threaded workspace, unless `bs`
has the workspace's `nao`), and an `ArgumentError` for a shell above the workspace's `lmax`, while
another call runs on a threaded workspace, and for a closed threaded workspace.
"""
function overlap!(S::AbstractMatrix{T}, bs::BasisSet{T}, ws::OneElectronWorkspace{T}) where {T <: AbstractFloat}
    _check_one_electron(S, "S", bs, ws)
    ws.nworkers == 1 && return _one_electron!(_overlap_kernel!, S, bs, ws, 1, 1)
    return _threaded_one!(S, bs, ws, 1, _NO_MOLECULE)
end

"""
    overlap(bs::BasisSet{T}) -> Matrix{T}

The overlap matrix of `bs` in a new `nao × nao` matrix, computed with a new workspace by
[`overlap!`](@ref).
"""
overlap(bs::BasisSet{T}) where {T <: AbstractFloat} =
    overlap!(Matrix{T}(undef, bs.nao, bs.nao), bs, OneElectronWorkspace(bs))

"""
    kinetic!(T::AbstractMatrix, bs::BasisSet, ws::OneElectronWorkspace) -> T

The kinetic-energy matrix `T_μν = ⟨μ|−½∇²|ν⟩`, written into `T` (indexed through its own axes) and
returned; `kinetic` builds the workspace and the matrix. Per axis,
`T_ij = b(2j+1) S_{i,j} − 2b² S_{i,j+2} − ½ j(j−1) S_{i,j−2}` with the exponent `b` of the
ket, and `T = T_x S_y S_z + S_x T_y S_z + S_x S_y T_z`. Filled, mirrored and checked as
[`overlap!`](@ref).
"""
function kinetic!(Tm::AbstractMatrix{T}, bs::BasisSet{T}, ws::OneElectronWorkspace{T}) where {T <: AbstractFloat}
    _check_one_electron(Tm, "T", bs, ws)
    ws.nworkers == 1 && return _one_electron!(_kinetic_kernel!, Tm, bs, ws, 1, 1)
    return _threaded_one!(Tm, bs, ws, 2, _NO_MOLECULE)
end

"""
    kinetic(bs::BasisSet{T}) -> Matrix{T}

The kinetic-energy matrix of `bs` in a new `nao × nao` matrix, computed with a new workspace by
[`kinetic!`](@ref).
"""
kinetic(bs::BasisSet{T}) where {T <: AbstractFloat} =
    kinetic!(Matrix{T}(undef, bs.nao, bs.nao), bs, OneElectronWorkspace(bs))

"""
    nuclear_attraction!(V::AbstractMatrix, bs::BasisSet, mol::Molecule, ws::OneElectronWorkspace) -> V

The nuclear-attraction matrix `V_μν = −Σ_C q_C ⟨μ|1/|r − C||ν⟩` over the atoms of `mol` with
`Z > 0` (charge `Z`; ghosts are skipped) and every point charge of `mol` (charge `q`), written into
`V` (indexed through its own axes) and returned; `nuclear_attraction` builds the workspace and the
matrix. Per primitive pair, `−Σ_C q_C · Kab · 2π/p · Σ_{tuv} E^x_t E^y_u E^z_v R^0_{tuv}(p, P − C)`,
with `R` from [`hermite_R!`](@ref) called with the workspace's Boys function; the centers are summed
into one table before it is contracted with `E`. Filled, mirrored and checked as
[`overlap!`](@ref); a threaded workspace also throws an `ArgumentError` for a molecule other than
a `Molecule{Float64, Vector{Atom{Float64}}}`.
"""
function nuclear_attraction!(V::AbstractMatrix{T}, bs::BasisSet{T}, mol::Molecule, ws::OneElectronWorkspace{T}) where {T <: AbstractFloat}
    _check_one_electron(V, "V", bs, ws)
    ws.nworkers == 1 && return _one_electron!(_nuclear_kernel!, V, bs, ws, 1, 1, mol)
    return _threaded_one!(V, bs, ws, 3, mol)
end

"""
    nuclear_attraction(bs::BasisSet{T}, mol::Molecule) -> Matrix{T}

The nuclear-attraction matrix of `bs` and `mol` in a new `nao × nao` matrix, computed with a new
workspace by [`nuclear_attraction!`](@ref).
"""
nuclear_attraction(bs::BasisSet{T}, mol::Molecule) where {T <: AbstractFloat} =
    nuclear_attraction!(Matrix{T}(undef, bs.nao, bs.nao), bs, mol, OneElectronWorkspace(bs))

"""
    core_hamiltonian(bs::BasisSet{T}, mol::Molecule) -> Matrix{T}

The core Hamiltonian `T + V`, the [`kinetic`](@ref) and [`nuclear_attraction`](@ref) matrices of
`bs` and `mol`. Effective-core-potential terms are absent: ECP integrals are not implemented
(14-embedding §ECP).
"""
function core_hamiltonian(bs::BasisSet{T}, mol::Molecule) where {T <: AbstractFloat}
    ws = OneElectronWorkspace(bs)
    H = kinetic!(Matrix{T}(undef, bs.nao, bs.nao), bs, ws)
    V = nuclear_attraction!(Matrix{T}(undef, bs.nao, bs.nao), bs, mol, ws)
    H .+= V
    return H
end
