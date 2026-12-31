# Density fitting: the two- and three-center Coulomb integrals of an auxiliary basis set, each
# auxiliary function a lone shell times the unit s function.

"""
    RI_J_METRIC_CUTOFF = 1e-10

The eigenvalue cutoff of the pseudo-inverse metric of RI-J: `1/λ` on the eigenvalues of `(A|B)`
above it, 0 on the others. It is the oracle's value.
"""
const RI_J_METRIC_CUTOFF = 1.0e-10

"""
    RI_INVSQRT_CUTOFF = 1e-12

The eigenvalue cutoff of every `V^{-1/2}` and `V^{-1}` of the metric `V = (A|B)`: `λ^{-1/2}`
(`1/λ`) on the eigenvalues above it, 0 on the others. It is the oracle's value.
"""
const RI_INVSQRT_CUTOFF = 1.0e-12

"""
    RI_RELATIVE_CUTOFF = 1e-10

The default relative eigenvalue cutoff of the exchange metric of an [`RIContext`](@ref): the
eigenvalues of `V = (A|B)` at or below `RI_RELATIVE_CUTOFF · λ_max` are discarded from `V^{-1/2}`
(and so `V^{-1}` of the fitted exchange), besides those at or below [`RI_INVSQRT_CUTOFF`](@ref). The
pseudo-inverse `V⁺` of the Coulomb fit keeps only the absolute cutoff [`RI_J_METRIC_CUTOFF`](@ref).
The cut bounds the condition number of the kept metric, which sets the Float64 round-off of the
fitted exchange energy and of its gradient. For `def2-universal-jkfit` on water (condition number
4.6e11 with nothing discarded) the exchange metric loses 2 eigenvalues (the largest dropped is
1.8e-8) and keeps `cond_kept = 4.4e9`. The analytic RIJK and RIK gradients differ from 7-point
central differences of the fitted energy at fixed orbitals (step 4e-3 bohr, water/6-31G*) by at most
1.1e-7 Ha/bohr at a cut of `1e-12` (nothing dropped, `cond_kept = 4.6e11`), 5.5e-8 at `1e-11` (1
dropped, `cond_kept = 3.8e10`) and 4.3e-9 at `1e-10`. The same cut on `V⁺` leaves RI-J nothing to
gain (its gradient already agrees to 3e-11) and adds a projector term that the gradient omits. A
`relative_cutoff` of `0` leaves the absolute cutoffs alone.
"""
const RI_RELATIVE_CUTOFF = 1.0e-10

# Whether the context of `bs` and `aux` is in core: its packed three-center tensor,
# `npairs · naux · sizeof(T)` bytes with `npairs = nao(nao + 1)/2`, fits `memory_limit_bytes`.
function _ri_in_core(bs::BasisSet{T}, aux::BasisSet, memory_limit_bytes::Int) where {T}
    np = bs.nao * (bs.nao + 1) ÷ 2
    return widemul(widemul(np, aux.nao), sizeof(T)) <= memory_limit_bytes
end

# Throws for an auxiliary shell above the supported angular momentum.
function _check_aux_l(aux::BasisSet)
    for s in aux.shells
        s.l <= 5 || throw(ArgumentError(@msg("integrals: l = $(s.l) is above the supported l ≤ 5")))
    end
    return nothing
end

_lmax(bs::BasisSet) = maximum(s -> s.l, bs.shells; init = 0)

function ERIWorkspace(eng::MDEngine{T}, aux::BasisSet{T}) where {T <: AbstractFloat}
    _check_aux_l(aux)
    l, lx = _lmax(eng.basis), _lmax(aux)
    d = eng.pairs.deriv_order
    return _eri_workspace(T, 2l + lx + d, max(l, lx), max(2l, lx) + d)
end

"""
    two_center(aux::BasisSet{T}; boys = boys!) -> Matrix{T}

The Coulomb metric `V[A, B] = (A|B)` of the auxiliary basis set `aux`, each auxiliary function a
contracted Cartesian Gaussian normalized as the orbital functions are; `V` is symmetric by
construction, each pair of shells computed once and mirrored. The default
[`IntegralThresholds`](@ref) cuts apply as in [`eri_shell_quartet!`](@ref). Throws an
`ArgumentError` for a shell with `l > 5` (checked first).
"""
function two_center(aux::BasisSet{T}; boys::F = boys!) where {T <: AbstractFloat, F}
    _check_aux_l(aux)
    lx = _lmax(aux)
    ws = _eri_workspace(T, 2lx, lx, lx)
    th = IntegralThresholds{T}()
    V = zeros(T, aux.nao, aux.nao)
    shells = aux.shells
    for a in eachindex(shells), b in 1:a
        sa, sb = shells[a], shells[b]
        block = _md_block!(ws, _ShellSide(sa), _ShellSide(sb), th, boys)
        ca, cb = _comp_offset(sa.l), _comp_offset(sb.l)
        for j in 1:ncart(sb.l), i in 1:ncart(sa.l)
            v = block[i, j] * (ws.cscale[ca + i] * ws.cscale[cb + j])
            V[sa.ao_offset + i, sb.ao_offset + j] = v
            V[sb.ao_offset + j, sa.ao_offset + i] = v
        end
    end
    return V
end

"""
    three_center!(B::AbstractMatrix{T}, ws::ERIWorkspace{T}, eng::MDEngine{T}, aux::BasisSet{T}) -> B

Overwrite `B` with the three-center integrals `(μν|A)` of the basis set of `eng` and the
auxiliary basis set `aux`, packed as `B[pair_index(μ, ν), A]` over the function pairs `μ ≥ ν`
(`nao(nao + 1)/2` rows, `aux.nao` columns), indexed through `B`'s own axes. The engine's exponent
and prefactor cuts apply as in [`eri_shell_quartet!`](@ref); there is no Schwarz screen.

`ws` must be sized for `L = 2 l + l_aux + eng.pairs.deriv_order` (`l` and `l_aux` the largest
angular momenta of the two sets), as `ERIWorkspace(eng, aux)` is: a smaller `L` throws a
`DimensionMismatch`, and a workspace whose shells stop below `max(l, l_aux)` an `ArgumentError`.
A `B` of another size throws a `DimensionMismatch`.
"""
function three_center!(
        B::AbstractMatrix{T}, ws::ERIWorkspace{T}, eng::MDEngine{T}, aux::BasisSet{T}
    ) where {T <: AbstractFloat}
    _check_three_center(B, ws, eng, aux)
    for c in eachindex(aux.shells)
        _three_center_shell!(B, ws, eng, aux, c, 0)
    end
    return B
end

# The offset of the first function and the number of functions of the auxiliary shells `shells`
# (a range of consecutive shells; `(0, 0)` when empty).
function _block_columns(aux::BasisSet, shells::UnitRange{Int})
    isempty(shells) && return 0, 0
    s1, s2 = aux.shells[first(shells)], aux.shells[last(shells)]
    return s1.ao_offset, s2.ao_offset + ncart(s2.l) - s1.ao_offset
end

"""
    three_center_block!(B::AbstractMatrix{T}, ws::ERIWorkspace{T}, eng::MDEngine{T}, aux::BasisSet{T},
                        shells::UnitRange{Int}) -> B

Write the columns of `three_center!` that belong to the auxiliary shells `shells` into `B`, packed
as there (`nao(nao + 1)/2` rows), column `A − o` for the function `A` of the block, `o` the offset of
the first function of the first shell; the block of a partition of the shells computed one at a time
is the matching columns of the full tensor, `==`. `B` is read through its axes and has exactly the
block's number of columns. Throws what [`three_center!`](@ref) throws for its workspace, an
`ArgumentError` for `shells` outside the auxiliary shells, and a `DimensionMismatch` for a `B` of
another size.
"""
function three_center_block!(
        B::AbstractMatrix{T}, ws::ERIWorkspace{T}, eng::MDEngine{T}, aux::BasisSet{T}, shells::UnitRange{Int}
    ) where {T <: AbstractFloat}
    (isempty(shells) || (first(shells) >= 1 && last(shells) <= length(aux.shells))) ||
        throw(ArgumentError(@msg("integrals: shells $(first(shells)):$(last(shells)) are not auxiliary shells 1:$(length(aux.shells))")))
    c0, ncol = _block_columns(aux, shells)
    _check_three_center(B, ws, eng, aux; ncol)
    for c in shells
        _three_center_shell!(B, ws, eng, aux, c, -c0)
    end
    return B
end

function _check_three_center(B::AbstractMatrix, ws::ERIWorkspace, eng::MDEngine, aux::BasisSet; ncol::Int = aux.nao)
    nao = eng.basis.nao
    np = nao * (nao + 1) ÷ 2
    m, k = size(B)
    (m == np && k == ncol) || throw(
        DimensionMismatch(@msg("integrals: three-center B is $(m)×$(k), the basis sets need $(np)×$(ncol)"))
    )
    l, lx = _lmax(eng.basis), _lmax(aux)
    L = 2l + lx + eng.pairs.deriv_order
    ws.L >= L || throw(
        DimensionMismatch(@msg("integrals: ERIWorkspace is sized for L = $(ws.L), the three-center integrals need L = $(L)"))
    )
    lq = max(l, lx)
    ws.lmax >= lq || throw(
        ArgumentError(@msg("integrals: the ERI workspace holds l ≤ $(ws.lmax), the three-center integrals have a shell with l = $(lq)"))
    )
    return nothing
end

# The columns of the auxiliary shell `c` of `B`: `(μν|A)` for every pair `μ ≥ ν` and every function
# `A` of the shell, written to column `col0 + (A's position in aux)` through `B`'s axes.
function _three_center_shell!(
        B::AbstractMatrix{T}, ws::ERIWorkspace{T}, eng::MDEngine{T}, aux::BasisSet{T}, c::Int, col0::Int
    ) where {T}
    shells = eng.basis.shells
    pd = eng.pairs
    cs = pd.comp_scale
    sc = aux.shells[c]
    nc = ncart(sc.l)
    co = _comp_offset(sc.l)
    o1, o2 = firstindex(B, 1) - 1, firstindex(B, 2) - 1 + col0 + sc.ao_offset
    for a in eachindex(shells), b in 1:a
        sa, sb = shells[a], shells[b]
        la, lb = sa.l, sb.l
        side = _PairSide(pd, pd.prim_range[pair_index(a, b)], la, lb, false)
        block = _md_block!(ws, side, _ShellSide(sc), eng.thresholds, eng.boys)
        na, nb = ncart(la), ncart(lb)
        oa, ob = sa.ao_offset, sb.ao_offset
        for k in 1:nc
            sk = ws.cscale[co + k]
            for j in 1:nb, i in 1:na
                μ, ν = oa + i, ob + j
                μ >= ν || continue
                B[o1 + pair_index(μ, ν), o2 + k] = block[i + (j - 1) * na, k] * ((cs[μ] * cs[ν]) * sk)
            end
        end
    end
    return B
end

"""
    AbstractRIContext{T}

The supertype of the density-fitting contexts of element type `T`, which give the Coulomb and
exchange matrices [`ri_coulomb!`](@ref) and [`ri_exchange!`](@ref).
"""
abstract type AbstractRIContext{T} end

# The chunk job of a context's three-center loops: the engine, the auxiliary set, each chunk's
# ERI workspace, three-center block (direct) and packed J accumulator, and the shared buffers. The
# phase picks the loop: 1 the columns of `B` (in core), 2 `γ`, 3 `J`, 4 the half-transformed `X`
# (direct). Chunk `c` of `w` takes the auxiliary shells `s` with `mod(s − 1, w) + 1 == c`.
struct _RIJob{T, E}
    eng::E
    aux::BasisSet{T}
    eris::Vector{ERIWorkspace{T}}
    S::Vector{Matrix{T}}
    Jacc::Vector{Vector{T}}
    B::Matrix{T}
    Pp::Vector{T}
    gamma::Vector{T}
    d::Vector{T}
    C::Matrix{T}
    X::Array{T, 3}
    nocc::Int
    nworkers::Int
    _RIJob{T, E}(eng, aux, eris, S, Jacc, B, Pp, gamma, d, C, X, nocc, nworkers) where {T, E} =
        new{T, E}(eng, aux, eris, S, Jacc, B, Pp, gamma, d, C, X, nocc, nworkers)
end

"""
    RIContext{T<:AbstractFloat,E} <: AbstractRIContext{T}
    RIContext(bs::BasisSet{T}, aux::BasisSet{T}; memory_limit_bytes::Int = 512_000_000,
              max_occupied::Int = bs.nao, boys = boys!, deriv_order::Int = 0,
              nworkers::Int = 1, build_workers::Int = nworkers,
              relative_cutoff::Real = RI_RELATIVE_CUTOFF) -> RIContext{T}

The density-fitting context of the basis set `bs` and the auxiliary basis set `aux`: the metric
`V = (A|B)` ([`two_center`](@ref)) through its eigenvalues `metric_values` (ascending) and
eigenvectors `metric_vectors`; the pseudo-inverse metric `inv_metric` (`1/λ` on the eigenvalues
above [`RI_J_METRIC_CUTOFF`](@ref), 0 on the others); `Vinvhalf = V^{-1/2}` (`λ^{-1/2}` on the
eigenvalues above `max(RI_INVSQRT_CUTOFF, relative_cutoff · λ_max)`, see [`RI_INVSQRT_CUTOFF`](@ref)
and [`RI_RELATIVE_CUTOFF`](@ref)); the [`MDEngine`](@ref) `eng` of `bs`, built with
`boys` and `deriv_order`; its three-center [`ERIWorkspace`](@ref)s; scratch; and, with
`deriv_order = 1`, the derivative scratch of [`ri_three_center_gradient!`](@ref) and
[`ri_two_center_gradient!`](@ref).

The context is in core (`in_core = true`) when the packed three-center tensor fits,
`npairs · naux · sizeof(T) ≤ memory_limit_bytes` with `npairs = nao(nao + 1)/2`: `B` then holds
[`three_center!`](@ref)'s `(μν|A)`, computed once here. Otherwise it is direct: `B` is `0 × 0`,
and every call computes the three-center integrals again, one auxiliary shell at a time, into a
block of `npairs · ncart(l_aux) · sizeof(T)` bytes per chunk. Both give the same J and K up to
summation order.

The exchange scratch of [`ri_exchange!`](@ref) is
`(nao · naux · max_occupied + nao · naux + nao · max_occupied + nao²) · sizeof(T)` bytes, and an
in-core context adds `nao² · sizeof(T)`; `ri_exchange!` takes at most `max_occupied` orbitals.

For `T` other than `Float64` the metric is built and diagonalized in `Float64` from the
auxiliary set's values and converted to `T` afterwards, so that the kept eigenvalues are those of
`Float64`. With `cond_kept` the ratio of the largest to the smallest kept eigenvalue under a
cutoff, such a context throws an `ArgumentError` naming the auxiliary set when
`eps(T) · cond_kept ≥ 1` under either cutoff: the fit then has no error bound in `T`, and a
`Float64` context works.

With `nworkers = w > 1` the three-center loops run on `w` chunks, the auxiliary shells
`s` with `mod(s − 1, w) + 1 == c` in chunk `c`: chunks `1` to `w − 1` on worker tasks and chunk `w`
on the calling task. An in-core context builds `B` so on `build_workers` chunks, on workers that it stops before it returns;
a direct context starts its workers here and keeps them until `close(ctx)` or until it is garbage
collected, each on a thread of the default pool besides the calling one. Each chunk writes its own
auxiliary functions' entries of `B`, `γ` and the half-transformed exchange tensor, which are
therefore `==` to the serial ones; the direct J sums one packed accumulator per chunk in chunk
order `1:w`, `w · npairs · sizeof(T)` bytes, so it is repeatable for a given `w` and differs from
the serial J by summation order only. The contractions with the metric and the in-core products
run on the calling task through BLAS, with BLAS's own threads. The metric is diagonalized before any worker
starts, with at least as many threads of BLAS as the default pool of Julia has, whatever `nworkers` and `build_workers` are: its last
digits depend on the number of BLAS threads, so the contexts of one process hold the same metric. Afterwards the number of BLAS threads is
the one before. A caller that divides its workers between several
pools gives `build_workers` all of them, since the others do not run yet. A context serves one call at a time.

Throws an `ArgumentError` for an auxiliary shell with `l > 5` (checked first), for `nworkers < 1`,
`build_workers < 1`, `max_occupied < 0`, a `relative_cutoff` that is negative or not finite, `nworkers` or `build_workers` above `Threads.nthreads(:default)` or the threads that open
threaded workspaces keep, and the condition above.
"""
mutable struct RIContext{T <: AbstractFloat, E <: MDEngine{T}} <: AbstractRIContext{T}
    const aux::BasisSet{T}
    const metric_values::Vector{T}
    const metric_vectors::Matrix{T}
    const inv_metric::Vector{T}
    const Vinvhalf::Matrix{T}
    const B::Matrix{T}
    const in_core::Bool
    const eng::E
    const max_occupied::Int
    const nworkers::Int
    const eris::Vector{ERIWorkspace{T}}
    const S::Vector{Matrix{T}}
    const Jacc::Vector{Vector{T}}
    const Pp::Vector{T}
    const gamma::Vector{T}
    const d::Vector{T}
    const t::Vector{T}
    const C::Matrix{T}
    const X::Array{T, 3}
    const Y::Matrix{T}
    const M::Matrix{T}
    const Kbuf::Matrix{T}
    const dscratch::_DerivScratch{T}
    const workers::Union{Nothing, ChunkWorkers{_RIJob{T, E}}}
    @atomic busy::Bool
    RIContext{T, E}(aux, metric_values, metric_vectors, inv_metric, Vinvhalf, B, in_core, eng, max_occupied, nworkers, eris, S, Jacc, Pp, gamma, d, t, C, X, Y, M, Kbuf, dscratch, workers, busy) where {T, E} =
        new{T, E}(aux, metric_values, metric_vectors, inv_metric, Vinvhalf, B, in_core, eng, max_occupied, nworkers, eris, S, Jacc, Pp, gamma, d, t, C, X, Y, M, Kbuf, dscratch, workers, busy)
end

function RIContext(
        bs::BasisSet{T}, aux::BasisSet{T}; memory_limit_bytes::Int = 512_000_000, max_occupied::Int = bs.nao,
        boys::F = boys!, deriv_order::Int = 0, nworkers::Int = 1,
        relative_cutoff::Real = RI_RELATIVE_CUTOFF, build_workers::Int = nworkers,
    ) where {T <: AbstractFloat, F}
    _check_aux_l(aux)
    nworkers >= 1 || throw(ArgumentError(@msg("integrals: nworkers must be ≥ 1, got $(nworkers)")))
    max_occupied >= 0 || throw(ArgumentError(@msg("integrals: max_occupied must be ≥ 0, got $(max_occupied)")))
    build_workers >= 1 || throw(ArgumentError(@msg("integrals: build_workers must be ≥ 1, got $(build_workers)")))
    max(nworkers, build_workers) > 1 && _check_nworkers(max(nworkers, build_workers))
    rc = Float64(relative_cutoff)
    (isfinite(rc) && rc >= 0) || throw(ArgumentError(@msg("integrals: relative_cutoff must be finite and ≥ 0, got $(relative_cutoff)")))
    λ, U, inv_metric, Vinvhalf = _ri_metric(T, aux, boys, rc, Threads.nthreads(:default))
    eng = MDEngine(bs; boys, deriv_order)
    E = typeof(eng)
    nao, naux = bs.nao, aux.nao
    np = nao * (nao + 1) ÷ 2
    in_core = _ri_in_core(bs, aux, memory_limit_bytes)
    w = nworkers
    eris = [ERIWorkspace(eng, aux) for _ in 1:w]
    ncl = ncart(_lmax(aux))
    S = in_core ? Matrix{T}[] : [zeros(T, np, ncl) for _ in 1:w]
    Jacc = [zeros(T, np) for _ in 1:(in_core ? 1 : w)]
    B = in_core ? zeros(T, np, naux) : zeros(T, 0, 0)
    M = in_core ? zeros(T, nao, nao) : zeros(T, 0, 0)
    workers = (w > 1 && !in_core) ? ChunkWorkers{_RIJob{T, E}}(w) : nothing
    ctx = RIContext{T, E}(
        aux, λ, U, inv_metric, Vinvhalf, B, in_core, eng, max_occupied, w, eris, S, Jacc, zeros(T, np),
        zeros(T, naux), zeros(T, naux), zeros(T, naux), zeros(T, nao, max_occupied),
        zeros(T, nao, naux, max_occupied), zeros(T, nao, naux), M, zeros(T, nao, nao), _ri_deriv_scratch(T, bs, aux, deriv_order), workers,
        false,
    )
    # The in-core B, on a pool of `build_workers` chunks that stops before the constructor returns.
    if in_core
        job = _ri_build_job(ctx, build_workers)
        if build_workers == 1
            chunk!(job, 1, 1)
        else
            pool = ChunkWorkers{_RIJob{T, E}}(build_workers)
            try
                run_chunks!(pool, job, 1, build_workers)
            finally
                close(pool)
            end
        end
    end
    return ctx
end

# The derivative scratch of the gradients `ri_three_center_gradient!` and `ri_two_center_gradient!`
# for a context of derivative order `d`: none (sized for `l = 0`) for `d = 0`; for `d = 1`, Hermite
# Coulomb tables to `max(2l + l_aux, 2 l_aux) + 1` and slots to `max(2l, l_aux) + 1`, with `l` and
# `l_aux` the largest angular momenta of the two sets, and the ket blocks of the largest auxiliary
# shell.
function _ri_deriv_scratch(::Type{T}, bs::BasisSet{T}, aux::BasisSet{T}, d::Int) where {T}
    d == 0 && return _deriv_scratch(T, 0, 0, 0, 0)
    l, lx = _lmax(bs), _lmax(aux)
    nket = 0
    for s in aux.shells
        nket = max(nket, _hermite_level(s.l + 1) * ncart(s.l) * length(s.exponents))
    end
    return _deriv_scratch(T, max(2l + lx, 2lx) + 1, max(l, lx), max(2l, lx) + 1, nket)
end

_ri_job(ctx::RIContext{T, E}, nocc::Int) where {T, E} = _RIJob{T, E}(
    ctx.eng, ctx.aux, ctx.eris, ctx.S, ctx.Jacc, ctx.B, ctx.Pp, ctx.gamma, ctx.d, ctx.C, ctx.X, nocc, ctx.nworkers
)

# The job that builds the in-core `B` on `w` chunks; it needs one ERI workspace per chunk and no other buffer of a chunk.
function _ri_build_job(ctx::RIContext{T, E}, w::Int) where {T, E}
    eris = [c <= length(ctx.eris) ? ctx.eris[c] : ERIWorkspace(ctx.eng, ctx.aux) for c in 1:w]
    return _RIJob{T, E}(ctx.eng, ctx.aux, eris, ctx.S, ctx.Jacc, ctx.B, ctx.Pp, ctx.gamma, ctx.d, ctx.C, ctx.X, 0, w)
end

# `f()` with at least `n` threads of BLAS. Their number belongs to the whole process, so the one before comes back, also after an error.
function _with_blas_threads(f::F, n::Int) where {F}
    before = BLAS.get_num_threads()
    n > before || return f()
    BLAS.set_num_threads(n)
    try
        return f()
    finally
        BLAS.set_num_threads(before)
    end
end

# The eigenvalues and eigenvectors of the metric, `V⁺`'s `1/λ` and `V^{-1/2}`, in `T`, from the
# `Float64` metric; throws for `T ≠ Float64` when `eps(T) · cond_kept ≥ 1` under either cutoff.
# BLAS has at least `nthreads` threads.
function _ri_metric(::Type{T}, aux::BasisSet{T}, boys::B, relative_cutoff::Float64, nthreads::Int) where {T, B}
    V = two_center(_basis_float64(aux); boys)
    λ, U, inv_metric, W = _with_blas_threads(() -> _metric_inverses(V, relative_cutoff), nthreads)
    if T !== Float64
        _check_cond(T, aux, λ, RI_J_METRIC_CUTOFF)
        _check_cond(T, aux, λ, max(RI_INVSQRT_CUTOFF, relative_cutoff * maximum(λ)))
    end
    return convert(Vector{T}, λ), convert(Matrix{T}, U), convert(Vector{T}, inv_metric), convert(Matrix{T}, W)
end

# The eigenvalues and eigenvectors of the metric `V`, `1/λ` and `V^{-1/2}`.
function _metric_inverses(V::Matrix{Float64}, relative_cutoff::Float64)
    F = eigen(Symmetric(V))
    λ, U = F.values, F.vectors
    inv_metric = zeros(Float64, length(λ))
    s = zeros(Float64, length(λ))
    rel = relative_cutoff * maximum(λ)
    cutJ, cutK = RI_J_METRIC_CUTOFF, max(RI_INVSQRT_CUTOFF, rel)
    for k in eachindex(λ, inv_metric, s)
        λ[k] > cutJ && (inv_metric[k] = 1 / λ[k])
        λ[k] > cutK && (s[k] = 1 / sqrt(λ[k]))
    end
    # V^{-1/2} = U diag(s) Uᵀ.
    Us = U .* transpose(s)
    return λ, U, inv_metric, Us * transpose(U)
end

_basis_float64(aux::BasisSet{Float64}) = aux
function _basis_float64(aux::BasisSet)
    shells = [
        Shell{Float64}(s.center, s.atom, s.l, Float64.(s.exponents), Float64.(s.coefficients), s.ao_offset) for s in aux.shells
    ]
    return BasisSet{Float64}(shells, aux.nao, aux.name)
end

# The ratio of the largest eigenvalue to the smallest above `cut`; 1 when none is above it.
function _cond_kept(λ::AbstractVector{Float64}, cut::Float64)
    hi, lo = 0.0, Inf
    for v in λ
        v > cut || continue
        hi, lo = max(hi, v), min(lo, v)
    end
    return isfinite(lo) ? hi / lo : 1.0
end

function _check_cond(::Type{T}, aux::BasisSet, λ::Vector{Float64}, cut::Float64) where {T}
    c = _cond_kept(λ, cut)
    e = Float64(eps(T))
    e * c < 1 || throw(
        ArgumentError(
            @msg("integrals: the metric of the auxiliary basis $(aux.name) has cond_kept = $(c) over the eigenvalues above $(cut), and eps($(nameof(T))) · cond_kept = $(e * c) ≥ 1: density fitting in $(nameof(T)) has no error bound for it; a Float64 RIContext works")
        )
    )
    return nothing
end

"""
    park!(ctx::RIContext) -> nothing

Idle the worker tasks of a threaded direct `RIContext`; a call on
`ctx` throws until `unpark!(ctx)` releases them (see [`park!(::ChunkWorkers)`](@ref park!)).
A serial or in-core context does nothing. Throws an `ArgumentError` while a call runs on `ctx`.
"""
function park!(ctx::RIContext)
    _acquire_ri!(ctx)
    try
        isnothing(ctx.workers) || park!(ctx.workers)
    finally
        _release_ri!(ctx)
    end
    return nothing
end

"""
    unpark!(ctx::RIContext) -> nothing

Release the worker tasks that `park!(ctx)` idled.
"""
function unpark!(ctx::RIContext)
    _acquire_ri!(ctx)
    try
        isnothing(ctx.workers) || unpark!(ctx.workers)
    finally
        _release_ri!(ctx)
    end
    return nothing
end

"""
    close(ctx::RIContext) -> nothing

Stop the worker tasks of a threaded direct `RIContext` and free their threads; every later call
on `ctx` throws an `ArgumentError` from the worker pool. Closing a closed, serial or in-core
context does nothing. Throws an `ArgumentError` while a call runs on `ctx`.
"""
function Base.close(ctx::RIContext)
    _acquire_ri!(ctx)
    try
        workers = ctx.workers
        workers === nothing || close(workers)
    finally
        _release_ri!(ctx)
    end
    return nothing
end

function _acquire_ri!(ctx::RIContext)
    (@atomicswap ctx.busy = true) &&
        throw(ArgumentError("integrals: the RIContext is in use by another call; a context serves one call at a time"))
    return nothing
end

_release_ri!(ctx::RIContext) = (@atomic ctx.busy = false; nothing)

"""
    ri_coulomb!(J::AbstractMatrix, ctx::RIContext, P::AbstractMatrix) -> J

Overwrite `J` with the density-fitted Coulomb matrix of `P`: `γ_A = Σ_μν (μν|A) P_μν`,
`d = V⁺ γ` with the pseudo-inverse metric (`1/λ` on the eigenvalues above
[`RI_J_METRIC_CUTOFF`](@ref)), and `J_μν = Σ_A (μν|A) d_A`. `P` is read from its lower triangle
`P_μν, μ ≥ ν` only, as `Symmetric(P, :L)` reads it, and `J` is written through its own axes,
exactly symmetric. Throws a `DimensionMismatch` for a `P` or `J` that is not `nao × nao`, and an
`ArgumentError` while another call runs on `ctx` or when `ctx` is threaded and closed.
"""
function ri_coulomb!(J::AbstractMatrix, ctx::RIContext{T}, P::AbstractMatrix) where {T}
    nao = ctx.eng.basis.nao
    _check_sizes((P,), "density", nao, 1)
    _check_sizes((J,), "J", nao, 1)
    _acquire_ri!(ctx)
    try
        _pack_density!(ctx.Pp, P)
        if ctx.in_core
            mul!(ctx.gamma, transpose(ctx.B), ctx.Pp)
        else
            _ri_direct!(ctx, 2, 0)
        end
        _coulomb_fit!(ctx.d, ctx.t, ctx, ctx.gamma)
        Jp = ctx.Jacc[1]
        if ctx.in_core
            mul!(Jp, ctx.B, ctx.d)
        else
            _ri_direct!(ctx, 3, 0)
            for c in 2:ctx.nworkers
                Jc = ctx.Jacc[c]
                for p in eachindex(Jp, Jc)
                    Jp[p] += Jc[p]
                end
            end
        end
        _unpack!(J, Jp)
    finally
        _release_ri!(ctx)
    end
    return J
end

# d = V⁺ γ = U (1/λ ⊙ (Uᵀ γ)) with `t` as scratch; reads the metric of `ctx` alone.
function _coulomb_fit!(d::Vector{T}, t::Vector{T}, ctx::RIContext{T}, γ::Vector{T}) where {T}
    mul!(t, transpose(ctx.metric_vectors), γ)
    for k in eachindex(t, ctx.inv_metric)
        t[k] *= ctx.inv_metric[k]
    end
    mul!(d, ctx.metric_vectors, t)
    return d
end

"""
    ri_exchange!(K::AbstractMatrix, ctx::RIContext, Cocc::AbstractMatrix) -> K

Overwrite `K` with the density-fitted exchange matrix of the orbitals `Cocc` (`nao × nocc`):
with `B̃_{μi,A} = Σ_C (Σ_λ (μλ|C) C_λi) V^{-1/2}_{CA}` (`λ^{-1/2}` on the eigenvalues above
[`RI_INVSQRT_CUTOFF`](@ref)), `K_μν = Σ_i Σ_A B̃_{μi,A} B̃_{νi,A}`. `Cocc` and `K` are indexed
through their own axes. Throws a `DimensionMismatch` for a `K` that is not `nao × nao` or a `Cocc`
without `nao` rows, and an `ArgumentError` when `Cocc` has more than `ctx.max_occupied` columns,
while another call runs on `ctx`, or when `ctx` is threaded and closed.
"""
function ri_exchange!(K::AbstractMatrix, ctx::RIContext{T}, Cocc::AbstractMatrix) where {T}
    nao = ctx.eng.basis.nao
    _check_sizes((K,), "K", nao, 1)
    nocc = _check_occupied(Cocc, nao, ctx.max_occupied)
    _acquire_ri!(ctx)
    try
        C, X = ctx.C, ctx.X
        o1, o2 = firstindex(Cocc, 1) - 1, firstindex(Cocc, 2) - 1
        for i in 1:nocc, μ in 1:nao
            C[μ, i] = Cocc[o1 + μ, o2 + i]
        end
        if ctx.in_core
            Cv = view(C, :, 1:nocc)
            for A in axes(ctx.B, 2)
                _unpack_column!(ctx.M, ctx.B, A)
                mul!(view(X, :, A, 1:nocc), ctx.M, Cv)
            end
        else
            _ri_direct!(ctx, 4, nocc)
        end
        Kb, Y = ctx.Kbuf, ctx.Y
        fill!(Kb, zero(T))
        for i in 1:nocc
            mul!(Y, view(X, :, :, i), ctx.Vinvhalf)
            mul!(Kb, Y, transpose(Y), true, true)
        end
        k1, k2 = firstindex(K, 1) - 1, firstindex(K, 2) - 1
        for ν in 1:nao, μ in 1:nao
            K[k1 + μ, k2 + ν] = Kb[μ, ν]
        end
    finally
        _release_ri!(ctx)
    end
    return K
end

# The phases of the device of a fitting context. `DeviceTask` hands its work a phase and host matrices and has no other place for
# an integer, so the exchange of `n ≥ 1` orbitals is phase `_RI_COULOMB + n`; `_ri_orbitals` gives `n` back.
const _RI_COULOMB = 1
_ri_orbitals(phase::Int) = phase - _RI_COULOMB

# The host matrices of such a device: the density, the matrix that comes back (J or K) and the occupied orbitals.
_ri_device_host(::Type{T}, nao::Int, max_occupied::Int) where {T} = [zeros(T, nao, nao), zeros(T, nao, nao), zeros(T, nao, max_occupied)]

"""
    ri_device(backend, ctx::RIContext{T}; device_memory_limit_bytes::Int = 2^31) -> Vector{DeviceTask{T}}

The device that forms the J and K of the in-core context `ctx`: a vector of one [`DeviceTask`](@ref), which `ri_coulomb!` and
`ri_exchange!` take in place of the context and `close` ends, and an empty vector for `backend = nothing`. The package extension
`QuantumEngineGPUExt`, loaded with KernelAbstractions, holds the method for a KernelAbstractions `Backend`; any other `backend`
is an `ArgumentError`. The device reads `ctx` during a call, so `ctx` must stay as it is. A direct context, or arrays that need more
than `device_memory_limit_bytes` on the device, are `ArgumentError`s that name the bytes.
"""
ri_device(::Nothing, ::RIContext{T}; kw...) where {T <: AbstractFloat} = DeviceTask{T}[]
function ri_device(backend, ::RIContext; kw...)
    throw(
        ArgumentError(
            @msg("integrals: a device needs a KernelAbstractions backend (load KernelAbstractions and Metal, CUDA or AMDGPU), got a value of type $(nameof(typeof(backend)))")
        )
    )
end

"""
    ri_coulomb!(J::AbstractMatrix, d::DeviceTask, P::AbstractMatrix) -> J
    ri_exchange!(K::AbstractMatrix, d::DeviceTask, Cocc::AbstractMatrix) -> K

The J and K of the context that `d` was made from ([`ri_device`](@ref)), with the products over the three-center tensor formed on the
device. The arguments and their errors are those of the methods for an [`RIContext`](@ref); a call allocates nothing on the
calling thread, and a device serves one call at a time.
"""
function ri_coulomb!(J::AbstractMatrix, d::DeviceTask{T}, P::AbstractMatrix) where {T}
    Pd, Jd = d.channel.host[1], d.channel.host[2]
    nao = size(Pd, 1)
    _check_sizes((P,), "density", nao, 1)
    _check_sizes((J,), "J", nao, 1)
    # Claimed from the first number written into the host matrices to the last one read.
    _claim!(d)
    try
        for ν in 1:nao, μ in ν:nao
            v = T(_lower(P, μ, ν))
            Pd[μ, ν] = v
            Pd[ν, μ] = v
        end
        _run_claimed!(d, _RI_COULOMB)
        j1, j2 = firstindex(J, 1) - 1, firstindex(J, 2) - 1
        for ν in 1:nao, μ in ν:nao
            J[j1 + μ, j2 + ν] = Jd[μ, ν]
            J[j1 + ν, j2 + μ] = Jd[μ, ν]
        end
    finally
        _release!(d)
    end
    return J
end

function ri_exchange!(K::AbstractMatrix, d::DeviceTask, Cocc::AbstractMatrix)
    Kd, Cd = d.channel.host[2], d.channel.host[3]
    nao = size(Kd, 1)
    _check_sizes((K,), "K", nao, 1)
    nocc = _check_occupied(Cocc, nao, size(Cd, 2))
    _claim!(d)
    try
        if nocc == 0
            fill!(K, zero(eltype(K)))
            return K
        end
        o1, o2 = firstindex(Cocc, 1) - 1, firstindex(Cocc, 2) - 1
        for i in 1:nocc, μ in 1:nao
            Cd[μ, i] = Cocc[o1 + μ, o2 + i]
        end
        _run_claimed!(d, _RI_COULOMB + nocc)
        k1, k2 = firstindex(K, 1) - 1, firstindex(K, 2) - 1
        for ν in 1:nao, μ in 1:nao
            K[k1 + μ, k2 + ν] = Kd[μ, ν]
        end
    finally
        _release!(d)
    end
    return K
end

# The number of orbitals in `Cocc`, which must have `nao` rows and at most `max_occupied` columns.
function _check_occupied(Cocc::AbstractMatrix, nao::Int, max_occupied::Int)
    m, nocc = size(Cocc)
    m == nao || throw(DimensionMismatch(@msg("integrals: Cocc is $(m)×$(nocc), the basis has $(nao) functions")))
    nocc <= max_occupied || throw(
        ArgumentError(@msg("integrals: Cocc has $(nocc) orbitals, above max_occupied = $(max_occupied) of the RIContext"))
    )
    return nocc
end

# Runs phase `phase` of the three-center loops of a direct context, on its workers when threaded.
function _ri_direct!(ctx::RIContext, phase::Int, nocc::Int)
    job = _ri_job(ctx, nocc)
    w = ctx.nworkers
    if w == 1
        chunk!(job, phase, 1)
    else
        run_chunks!(ctx.workers::ChunkWorkers, job, phase, w)
    end
    return nothing
end

function chunk!(job::_RIJob{T}, phase::Int, c::Int) where {T}
    aux, eng, eri, w = job.aux, job.eng, job.eris[c], job.nworkers
    if phase == 3
        fill!(job.Jacc[c], zero(T))
    end
    for s in eachindex(aux.shells)
        mod(s - 1, w) + 1 == c || continue
        if phase == 1
            _three_center_shell!(job.B, eri, eng, aux, s, 0)
            continue
        end
        sc = aux.shells[s]
        S = job.S[c]
        _three_center_shell!(S, eri, eng, aux, s, -sc.ao_offset)
        for k in 1:ncart(sc.l)
            A = sc.ao_offset + k
            if phase == 2
                job.gamma[A] = _column_dot(S, k, job.Pp)
            elseif phase == 3
                _column_axpy!(job.Jacc[c], job.d[A], S, k)
            else
                _half_transform!(job.X, S, k, A, job.C, job.nocc)
            end
        end
    end
    return nothing
end

# Σ_p S[p, k] v[p] over the rows of `v`.
function _column_dot(S::Matrix{T}, k::Int, v::Vector{T}) where {T}
    s = zero(T)
    for p in eachindex(v)
        s += S[p, k] * v[p]
    end
    return s
end

# y[p] += a S[p, k] over the rows of `y`.
function _column_axpy!(y::Vector{T}, a::T, S::Matrix{T}, k::Int) where {T}
    for p in eachindex(y)
        y[p] += a * S[p, k]
    end
    return y
end

# X[μ, A, i] = Σ_λ (μλ|A) C[λ, i] for i ≤ nocc, from the packed column `k` of `S`.
function _half_transform!(X::Array{T, 3}, S::Matrix{T}, k::Int, A::Int, C::Matrix{T}, nocc::Int) where {T}
    nao = size(X, 1)
    for i in 1:nocc
        for μ in 1:nao
            X[μ, A, i] = zero(T)
        end
        p = 0
        for μ in 1:nao
            cμ = C[μ, i]
            x = zero(T)
            for λ in 1:(μ - 1)
                p += 1
                v = S[p, k]
                x += v * C[λ, i]
                X[λ, A, i] += v * cμ
            end
            p += 1
            X[μ, A, i] += x + S[p, k] * cμ
        end
    end
    return X
end

# Pp[pair_index(μ, ν)] = P_μν for μ = ν and 2 P_μν for μ > ν, from the lower triangle of `P`.
function _pack_density!(Pp::Vector{T}, P::AbstractMatrix) where {T}
    n = size(P, 1)
    p = 0
    for μ in 1:n, ν in 1:μ
        p += 1
        v = T(_lower(P, μ, ν))
        Pp[p] = μ == ν ? v : 2v
    end
    return Pp
end

# J_μν = J_νμ = Jp[pair_index(μ, ν)], through the axes of `J`.
function _unpack!(J::AbstractMatrix, Jp::Vector)
    j1, j2 = firstindex(J, 1) - 1, firstindex(J, 2) - 1
    p = 0
    for μ in 1:size(J, 1), ν in 1:μ
        p += 1
        J[j1 + μ, j2 + ν] = Jp[p]
        J[j1 + ν, j2 + μ] = Jp[p]
    end
    return J
end

# M[μ, ν] = M[ν, μ] = B[pair_index(μ, ν), A].
function _unpack_column!(M::Matrix{T}, B::Matrix{T}, A::Int) where {T}
    p = 0
    for μ in axes(M, 1), ν in 1:μ
        p += 1
        M[μ, ν] = B[p, A]
        M[ν, μ] = B[p, A]
    end
    return M
end
