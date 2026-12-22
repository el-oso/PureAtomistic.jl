# The direct RPA correlation energy by quadrature over imaginary frequencies.

# Rows of one block of the `(ia|P)` matrix scaled and multiplied at a time: `_RPA_BLOCK · naux`
# numbers per worker, instead of a scaled copy of the whole block of integrals.
const _RPA_BLOCK = 512

"""
    _gauss_legendre!(x, w) -> nothing

The nodes `x`, ascending, and weights `w` of the Gauss–Legendre rule with `length(x)` points on
`[−1, 1]`: the roots of the Legendre polynomial `P_n`, each by Newton's method from
`cos(π (k − 1/4)/(n + 1/2))` with the three-term recurrence, and `w = 2/((1 − x²) P_n′(x)²)`.
"""
function _gauss_legendre!(x::Vector{Float64}, w::Vector{Float64})
    n = length(x)
    for k in 1:n
        t = cos(π * (k - 0.25) / (n + 0.5))
        dp = 0.0
        for _ in 1:100
            p0, p1 = 1.0, t
            for j in 2:n
                p0, p1 = p1, ((2j - 1) * t * p1 - (j - 1) * p0) / j
            end
            dp = n * (t * p1 - p0) / (t^2 - 1)
            dt = p1 / dp
            t -= dt
            abs(dt) <= 4 * eps(Float64) && break
        end
        x[n + 1 - k] = t
        w[n + 1 - k] = 2 / ((1 - t^2) * dp^2)
    end
    return nothing
end

# The chunk job of the frequency loop. `ov`, `eo` and `ev` hold one entry per spin, the second one
# unused when `nspin == 1`; `d`, `X` and `Π` are the buffers of each chunk and `e[k]` receives the
# integrand of frequency `k`, so that no result depends on the number of chunks.
struct _DRPAJob{T, A}
    ov::NTuple{2, A}
    eo::NTuple{2, Vector{T}}
    ev::NTuple{2, Vector{T}}
    nspin::Int
    ω::Vector{T}
    d::Vector{Vector{T}}
    X::Vector{Matrix{T}}
    Π::Vector{Matrix{T}}
    e::Vector{T}
    nchunks::Int
    _DRPAJob{T, A}(ov, eo, ev, nspin, ω, d, X, Π, e, nchunks) where {T, A} = new{T, A}(ov, eo, ev, nspin, ω, d, X, Π, e, nchunks)
end

"""
    DRPAWorkspace{T}(mo::MOIntegrals, nquad = 20; nworkers = 1)
    DRPAWorkspace{T}(mo::NTuple{2, MOIntegrals}, nquad = 20; nworkers = 1)

The buffers of [`drpa_energy!`](@ref) for the integrals `mo` of a restricted reference, or the α
and β integrals of an unrestricted one: the `nquad` frequencies and weights, the orbital energies of
the active orbitals, and per chunk one `naux × naux` matrix and one block of $(_RPA_BLOCK) scaled rows of the
`(ia|P)` matrix. With `nworkers = w > 1` the frequencies run on `w` chunks, `w − 1` of them on worker
tasks that the constructor starts and `close` stops; each worker calls BLAS, so the caller sets
BLAS's own threads for that.

The frequencies are `ω = (1 + t)/(1 − t)` for the Gauss–Legendre points `t` of `[−1, 1]`, with the
weights multiplied by `dω/dt = 2/(1 − t)²`.

Throws an `ArgumentError` for `nquad < 1`, for `nworkers < 1` or above the default threads, and when
the integrals of the two spins have different auxiliary dimensions.
"""
struct DRPAWorkspace{T, J}
    ω::Vector{T}
    weights::Vector{T}
    eo::NTuple{2, Vector{T}}
    ev::NTuple{2, Vector{T}}
    d::Vector{Vector{T}}
    X::Vector{Matrix{T}}
    Π::Vector{Matrix{T}}
    e::Vector{T}
    nworkers::Int
    workers::Union{Nothing, ChunkWorkers{J}}
    DRPAWorkspace{T, J}(ω, weights, eo, ev, d, X, Π, e, nworkers, workers) where {T, J} =
        new{T, J}(ω, weights, eo, ev, d, X, Π, e, nworkers, workers)
end

DRPAWorkspace{T}(mo::MOIntegrals{T, A}, nquad::Int = 20; nworkers::Int = 1) where {T, A} =
    _drpa_workspace(T, A, size(mo.ov), (0, 0, size(mo.ov, 3)), nquad, nworkers)

DRPAWorkspace{T}(mo::NTuple{2, MOIntegrals{T, A}}, nquad::Int = 20; nworkers::Int = 1) where {T, A} =
    _drpa_workspace(T, A, size(mo[1].ov), size(mo[2].ov), nquad, nworkers)

function _drpa_workspace(::Type{T}, ::Type{A}, a::NTuple{3, Int}, b::NTuple{3, Int}, nquad::Int, nworkers::Int) where {T, A}
    nquad >= 1 || throw(ArgumentError(@msg("correlation: nquad must be ≥ 1, got $(nquad)")))
    _check_workers(nworkers)
    naux = a[3]
    naux == b[3] || throw(ArgumentError(@msg("correlation: the α and β integrals have $(naux) and $(b[3]) auxiliary functions")))
    t, w = zeros(nquad), zeros(nquad)
    _gauss_legendre!(t, w)
    J = _DRPAJob{T, A}
    nrow = clamp(max(a[1] * a[2], b[1] * b[2]), 1, _RPA_BLOCK)
    return DRPAWorkspace{T, J}(
        T[(1 + x) / (1 - x) for x in t], T[2 * w[k] / (1 - t[k])^2 for k in eachindex(t)],
        (zeros(T, a[2]), zeros(T, b[2])), (zeros(T, a[1]), zeros(T, b[1])),
        [zeros(T, nrow) for _ in 1:nworkers], [zeros(T, nrow, naux) for _ in 1:nworkers], [zeros(T, naux, naux) for _ in 1:nworkers], zeros(T, nquad),
        nworkers, nworkers > 1 ? ChunkWorkers{J}(nworkers) : nothing,
    )
end

"""
    close(ws::DRPAWorkspace) -> nothing

Stops the worker tasks of a workspace with `nworkers > 1`; a no-op otherwise.
"""
function Base.close(ws::DRPAWorkspace)
    w = ws.workers
    isnothing(w) || close(w)
    return nothing
end

"""
    drpa_energy!(ws::DRPAWorkspace, mo::MOIntegrals, ε::AbstractVector, frozen::FrozenCore) -> E_c
    drpa_energy!(ws::DRPAWorkspace, mo::NTuple{2, MOIntegrals}, ε::NTuple{2, AbstractVector},
                 frozen::FrozenCore) -> E_c

The direct RPA correlation energy from the `ov` blocks `B` of `mo` and the orbital energies `ε`
(all orbitals in order, as [`mp2_energy!`](@ref) reads them), with `Δ_ia = ε_a − ε_i`:

    E_c = 1/(2π) ∫₀^∞ dω [ln det(1 + Π(iω)) − tr Π(iω)],
    Π_PQ(iω) = Σ_ia s Δ_ia/(Δ_ia² + ω²) B^P_ia B^Q_ia,

`s = 4` for a restricted reference and `s = 2`, summed over both spins, for an unrestricted one. `Π` is
`−χ⁰v` in the auxiliary basis. At each frequency `Π` is accumulated from blocks of scaled rows by
symmetric rank-k updates, and `ln det(1 + Π) = 2 Σ_P ln L_PP` from the Cholesky factor `L`.
Allocates nothing. The integrands are added in frequency order, so the result does not depend on the
number of workers.

Throws a `DimensionMismatch` when `mo` does not have the shape `ws` was built for or `ε` holds too few
energies, an `ArgumentError` when a virtual orbital does not lie above every active occupied one of its
spin, and a `NumericalError` when a factorization fails.
"""
function drpa_energy!(ws::DRPAWorkspace{T, J}, mo::MOIntegrals{T, A}, ε::AbstractVector, frozen::FrozenCore) where {T, A, J <: _DRPAJob{T, A}}
    _check_naux(ws, mo)
    _load_energies!(ws.eo[1], ws.ev[1], mo, ε, frozen)
    return _drpa!(ws, (mo.ov, mo.ov), 1)
end

function drpa_energy!(
        ws::DRPAWorkspace{T, J}, mo::NTuple{2, MOIntegrals{T, A}}, ε::NTuple{2, AbstractVector}, frozen::FrozenCore,
    ) where {T, A, J <: _DRPAJob{T, A}}
    for s in 1:2
        _check_naux(ws, mo[s])
    end
    _load_energies!(ws.eo[1], ws.ev[1], mo[1], ε[1], frozen)
    _load_energies!(ws.eo[2], ws.ev[2], mo[2], ε[2], frozen)
    return _drpa!(ws, (mo[1].ov, mo[2].ov), 2)
end

function _check_naux(ws::DRPAWorkspace, mo::MOIntegrals)
    Base.require_one_based_indexing(mo.ov)
    n, naux = size(ws.Π[1], 1), size(mo.ov, 3)
    n == naux || throw(DimensionMismatch(@msg("correlation: ov has $(naux) auxiliary functions, the workspace was built for $(n)")))
    return nothing
end

function _drpa!(ws::DRPAWorkspace{T, J}, ov::NTuple{2, A}, nspin::Int) where {T, A, J <: _DRPAJob{T, A}}
    for s in 1:nspin
        _check_gap(ws.eo[s], ws.ev[s])
    end
    w = ws.nworkers
    job = J(ov, ws.eo, ws.ev, nspin, ws.ω, ws.d, ws.X, ws.Π, ws.e, w)
    if w == 1
        chunk!(job, 1, 1)
    else
        run_chunks!(ws.workers::ChunkWorkers{J}, job, 1, w)
    end
    E = zero(T)
    for k in eachindex(ws.e, ws.weights)
        E += ws.weights[k] * ws.e[k]
    end
    return E / (2 * T(π))
end

# Throws unless every virtual energy lies above every occupied one.
function _check_gap(eo::Vector{T}, ev::Vector{T}) where {T}
    (isempty(eo) || isempty(ev)) && return nothing
    gap = minimum(ev) - maximum(eo)
    gap > 0 || throw(ArgumentError(@msg("correlation: the smallest virtual-occupied gap is $(Float64(gap)) Ha; it must be positive")))
    return nothing
end

function chunk!(job::_DRPAJob{T}, phase::Int, c::Int) where {T}
    d, X, Π = job.d[c], job.X[c], job.Π[c]
    s = job.nspin == 1 ? T(4) : T(2)
    for k in eachindex(job.ω)
        mod(k - 1, job.nchunks) + 1 == c || continue
        fill!(Π, zero(T))
        for σ in 1:job.nspin
            _add_polarizability!(Π, X, d, job.ov[σ], job.eo[σ], job.ev[σ], s, job.ω[k])
        end
        job.e[k] = _log_det_minus_trace!(Π)
    end
    return nothing
end

"""
    _add_polarizability!(Π, X, d, ov, eo, ev, s, ω) -> Π

`Π_PQ += Σ_ia X_ia,P X_ia,Q` with `X_ia,P = √(s Δ_ia/(Δ_ia² + ω²)) ov[a, i, P]`, in the upper triangle
of `Π`: blocks of `size(X, 1)` rows `ia`, one symmetric rank-k update each. `d` holds the factors of a block.
"""
function _add_polarizability!(
        Π::Matrix{T}, X::Matrix{T}, d::Vector{T}, ov::AbstractArray{T, 3}, eo::Vector{T}, ev::Vector{T}, s::T, ω::T,
    ) where {T}
    nv, n = length(ev), length(ev) * length(eo)
    for lo in 1:size(X, 1):n
        m = min(size(X, 1), n - lo + 1)
        for r in 1:m
            p = lo + r - 1
            Δ = ev[mod1(p, nv)] - eo[fld1(p, nv)]
            d[r] = sqrt(s * Δ / (Δ^2 + ω^2))
        end
        for P in axes(X, 2)
            shift = (P - 1) * n + lo - 1
            for r in 1:m
                X[r, P] = d[r] * ov[shift + r]
            end
        end
        BLAS.syrk!('U', 'T', one(T), view(X, 1:m, :), one(T), Π)
    end
    return Π
end

# ln det(1 + Π) − tr Π from the upper triangle of `Π`, which is overwritten by the Cholesky factor.
function _log_det_minus_trace!(Π::Matrix{T}) where {T}
    tr = zero(T)
    for P in axes(Π, 1)
        tr += Π[P, P]
        Π[P, P] += one(T)
    end
    info = LAPACK.potrf!('U', Π)[2]
    iszero(info) || throw(NumericalError(@msg("correlation: 1 + Π of the direct RPA is not positive definite (order $(info))")))
    ld = zero(T)
    for P in axes(Π, 1)
        ld += log(Π[P, P])
    end
    return 2 * ld - tr
end

"""
    drpa(scf::SCFResult, mo; frozen::FrozenCore, nquad = 20, nworkers = 1, memory_limit_bytes = $(CORRELATION_MEMORY_LIMIT)) -> E_c

The direct RPA correlation energy on the orbitals of a converged run, Hartree–Fock or Kohn–Sham:
[`drpa_energy!`](@ref) on a new [`DRPAWorkspace`](@ref) with `nquad` frequencies and `nworkers`, closed
afterwards. `mo` is one [`MOIntegrals`](@ref) for a restricted result and the tuple of the α and β
integrals for an unrestricted one, as for [`mp2`](@ref), whose errors it throws. An `ArgumentError` for a
restricted open-shell result, and when the buffers, `naux² + 20 20 12 61 79 80 81 399 33 98 100 204 250 395 398 400 701_RPA_BLOCK) naux` numbers per worker, need more than `memory_limit_bytes`.
"""
function drpa(
        scf::SCFResult{RestrictedReference, 1, T}, mo::MOIntegrals{T}; frozen::FrozenCore, nquad::Int = 20, nworkers::Int = 1,
        memory_limit_bytes::Int = CORRELATION_MEMORY_LIMIT,
    ) where {T}
    _check_block(mo, scf.n_alpha, length(scf.mo_energies[1]), frozen)
    _check_bytes("the direct RPA", _drpa_bytes(T, size(mo.ov, 3), nworkers), memory_limit_bytes)
    ws = DRPAWorkspace{T}(mo, nquad; nworkers)
    try
        return drpa_energy!(ws, mo, scf.mo_energies[1], frozen)
    finally
        close(ws)
    end
end

function drpa(
        scf::SCFResult{UnrestrictedReference, 2, T}, mo::NTuple{2, MOIntegrals{T, A}}; frozen::FrozenCore, nquad::Int = 20,
        nworkers::Int = 1, memory_limit_bytes::Int = CORRELATION_MEMORY_LIMIT,
    ) where {T, A}
    _check_block(mo[1], scf.n_alpha, length(scf.mo_energies[1]), frozen)
    _check_block(mo[2], scf.n_beta, length(scf.mo_energies[2]), frozen)
    _check_bytes("the direct RPA", _drpa_bytes(T, size(mo[1].ov, 3), nworkers), memory_limit_bytes)
    ws = DRPAWorkspace{T}(mo, nquad; nworkers)
    try
        return drpa_energy!(ws, mo, scf.mo_energies, frozen)
    finally
        close(ws)
    end
end

_drpa_bytes(::Type{T}, naux::Int, nworkers::Int) where {T} = Int128(sizeof(T)) * nworkers * naux * (naux + _RPA_BLOCK)

drpa(::SCFResult{RestrictedOpenReference}, mo; frozen::FrozenCore, nquad::Int = 20, nworkers::Int = 1, memory_limit_bytes::Int = CORRELATION_MEMORY_LIMIT) =
    _no_restricted_open("the direct RPA")

_no_restricted_open(method::String) =
    throw(ArgumentError(@msg("correlation: $(method) is not defined on a restricted open-shell result; run an unrestricted one")))
