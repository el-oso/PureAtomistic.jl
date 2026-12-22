# Second-order Brillouin–Wigner theory with a size-consistent energy, and the pair-shift form of the oracle.

"""
    BWS2Result{T}

The result of [`bws2`](@ref):

- `E_corr`: the correlation energy of the chosen variant;
- `E_mp2`: the MP2 correlation energy of the same integrals;
- `E_bw2`: the second-order Brillouin–Wigner energy with one shift for the whole system, the root of
  `E = Σ M/(D + E)` over all pairs, which is not size-consistent;
- `shift_max`: the largest absolute shift, `max_i |W_ii|` for `:bws2` and the largest pair energy for `:pair`;
- `iterations`: the iterations of `W` for `:bws2`, the most Newton steps of one pair for `:pair`.
"""
struct BWS2Result{T}
    E_corr::T
    E_mp2::T
    E_bw2::T
    shift_max::T
    iterations::Int
end

# Pair kinds: a restricted pair `i ≤ j` with its spin-summed energy, a same-spin pair `i < j` of spin
# 1 or 2, and an opposite-spin pair (`i` of spin 1, `j` of spin 2).
const _RESTRICTED_PAIR = 0
const _SAME_SPIN_1 = 1
const _SAME_SPIN_2 = 2
const _OPPOSITE_SPIN = 3

# The chunk job. Phase 1 builds column `i` of `R[σ]` for every row `(σ, i)` of `rows` from the rotated
# integrals `X` (`Xm` is the same memory as an `(nvir · nocc) × naux` matrix) and the energies `ed`
# (`_bws2_row!`). Phase 2 evaluates each pair of `pairs` at the shift `shift` and phase 3 solves each
# pair's own equation, from the integrals `ov` and the energies `eo` (`_pair_shift!`); `acc[:, k]`
# receives the results of pair `k`. `K`, `M` and `Y` are the buffers of each chunk.
struct _BWS2Job{T, A}
    ov::NTuple{2, A}
    eo::NTuple{2, Vector{T}}
    ev::NTuple{2, Vector{T}}
    X::NTuple{2, Array{T, 3}}
    Xm::NTuple{2, Matrix{T}}
    ed::NTuple{2, Vector{T}}
    R::NTuple{2, Matrix{T}}
    rows::Vector{NTuple{2, Int}}
    pairs::Vector{NTuple{3, Int}}
    acc::Matrix{T}
    K::Vector{Matrix{T}}
    M::Vector{Matrix{T}}
    Y::Vector{Matrix{T}}
    nspin::Int
    shift::T
    tol::T
    maxiter::Int
    nchunks::Int
    _BWS2Job{T, A}(ov, eo, ev, X, Xm, ed, R, rows, pairs, acc, K, M, Y, nspin, shift, tol, maxiter, nchunks) where {T, A} =
        new{T, A}(ov, eo, ev, X, Xm, ed, R, rows, pairs, acc, K, M, Y, nspin, shift, tol, maxiter, nchunks)
end

"""
    BWS2Workspace{T}(mo::MOIntegrals; nworkers = 1)
    BWS2Workspace{T}(mo::NTuple{2, MOIntegrals}; nworkers = 1)

The buffers of [`bws2`](@ref) for the integrals `mo` of a restricted reference, or the α and β integrals
of an unrestricted one: a second copy of the `ov` blocks for the rotated occupied orbitals, the
matrices of the occupied space, and per chunk one `(nvir · nocc) × nvir` block, one `nvir × nvir` matrix
and one `nvir × naux` matrix. With `nworkers = w > 1` the rows and the pairs run on `w` chunks, `w − 1` of
them on worker tasks that the constructor starts and `close` stops; each worker calls BLAS, so the caller sets
BLAS's own threads for that. Throws an `ArgumentError` for `nworkers < 1` or above the default threads.
"""
struct BWS2Workspace{T, J}
    eo::NTuple{2, Vector{T}}
    ev::NTuple{2, Vector{T}}
    X::NTuple{2, Array{T, 3}}
    Xm::NTuple{2, Matrix{T}}
    ed::NTuple{2, Vector{T}}
    R::NTuple{2, Matrix{T}}
    F::NTuple{2, Matrix{T}}
    W::NTuple{2, Matrix{T}}
    H::NTuple{2, Matrix{T}}
    eigen::NTuple{2, EigenWorkspace{T}}
    rows::Vector{NTuple{2, Int}}
    pairs::Vector{NTuple{3, Int}}
    acc::Matrix{T}
    K::Vector{Matrix{T}}
    M::Vector{Matrix{T}}
    Y::Vector{Matrix{T}}
    nspin::Int
    nworkers::Int
    workers::Union{Nothing, ChunkWorkers{J}}
    BWS2Workspace{T, J}(eo, ev, X, Xm, ed, R, F, W, H, eigen, rows, pairs, acc, K, M, Y, nspin, nworkers, workers) where {T, J} =
        new{T, J}(eo, ev, X, Xm, ed, R, F, W, H, eigen, rows, pairs, acc, K, M, Y, nspin, nworkers, workers)
end

BWS2Workspace{T}(mo::MOIntegrals{T, A}; nworkers::Int = 1) where {T, A} =
    _bws2_workspace(T, A, size(mo.ov), (0, 0, 0), 1, nworkers)

BWS2Workspace{T}(mo::NTuple{2, MOIntegrals{T, A}}; nworkers::Int = 1) where {T, A} =
    _bws2_workspace(T, A, size(mo[1].ov), size(mo[2].ov), 2, nworkers)

function _bws2_workspace(::Type{T}, ::Type{A}, a::NTuple{3, Int}, b::NTuple{3, Int}, nspin::Int, nworkers::Int) where {T, A}
    _check_workers(nworkers)
    (nspin == 1 || a[3] == b[3]) ||
        throw(ArgumentError(@msg("correlation: the α and β integrals have $(a[3]) and $(b[3]) auxiliary functions")))
    J = _BWS2Job{T, A}
    X = (zeros(T, a), zeros(T, b))
    no = (a[2], b[2])
    nv = max(a[1], b[1])
    pairs = NTuple{3, Int}[]
    if nspin == 1
        append!(pairs, ((_RESTRICTED_PAIR, i, j) for j in 1:no[1] for i in 1:j))
    else
        append!(pairs, ((_SAME_SPIN_1, i, j) for j in 1:no[1] for i in 1:(j - 1)))
        append!(pairs, ((_SAME_SPIN_2, i, j) for j in 1:no[2] for i in 1:(j - 1)))
        append!(pairs, ((_OPPOSITE_SPIN, i, j) for j in 1:no[2] for i in 1:no[1]))
    end
    square(n) = (zeros(T, n[1], n[1]), zeros(T, n[2], n[2]))
    return BWS2Workspace{T, J}(
        (zeros(T, a[2]), zeros(T, b[2])), (zeros(T, a[1]), zeros(T, b[1])),
        X, (reshape(X[1], a[1] * a[2], a[3]), reshape(X[2], b[1] * b[2], b[3])),
        (zeros(T, a[2]), zeros(T, b[2])), square(no), square(no), square(no), square(no),
        (EigenWorkspace{T}(no[1]), EigenWorkspace{T}(no[2])),
        [(σ, i) for σ in 1:nspin for i in 1:no[σ]], pairs, zeros(T, 3, length(pairs)),
        [zeros(T, max(a[1] * a[2], b[1] * b[2], nv), nv) for _ in 1:nworkers], [zeros(T, nv, nv) for _ in 1:nworkers],
        [zeros(T, nv, a[3]) for _ in 1:nworkers], nspin, nworkers, nworkers > 1 ? ChunkWorkers{J}(nworkers) : nothing,
    )
end

"""
    close(ws::BWS2Workspace) -> nothing

Stops the worker tasks of a workspace with `nworkers > 1`; a no-op otherwise.
"""
function Base.close(ws::BWS2Workspace)
    w = ws.workers
    isnothing(w) || close(w)
    return nothing
end

function _bws2_loop!(ws::BWS2Workspace{T, J}, ov::NTuple{2, A}, phase::Int, shift::T, tol::T, maxiter::Int) where {T, A, J <: _BWS2Job{T, A}}
    w = ws.nworkers
    job = J(
        ov, ws.eo, ws.ev, ws.X, ws.Xm, ws.ed, ws.R, ws.rows, ws.pairs, ws.acc, ws.K, ws.M, ws.Y, ws.nspin, shift, tol, maxiter, w,
    )
    if w == 1
        chunk!(job, phase, 1)
    else
        run_chunks!(ws.workers::ChunkWorkers{J}, job, phase, w)
    end
    return nothing
end

function chunk!(job::_BWS2Job, phase::Int, c::Int)
    n = phase == 1 ? length(job.rows) : length(job.pairs)
    for k in c:job.nchunks:n
        phase == 1 ? _bws2_row!(job, k, c) : _bws2_pair!(job, phase, k, c)
    end
    return nothing
end

# Column `i` of `R[σ]`, `(σ, i) = rows[k]`: `R_ji = Σ_{τ k ab} T_ik^ab (ja|kb)` with the amplitudes `T` of
# `_bws2_amplitudes!`. `(ja|kb)` enters through its factors: `Y[a, P] = Σ_kb T_ik^ab B^P_kb`, then
# `R_ji = Σ_aP Y[a, P] B^P_ja`.
function _bws2_row!(job::_BWS2Job{T}, k::Int, c::Int) where {T}
    σ, i = job.rows[k]
    Xσ = job.X[σ]
    nv = size(Xσ, 1)
    Y = view(job.Y[c], 1:nv, :)
    fill!(Y, zero(T))
    for τ in 1:job.nspin
        V = view(job.K[c], axes(job.Xm[τ], 1), 1:nv)
        mul!(V, job.Xm[τ], transpose(view(Xσ, :, i, :)))
        kind = job.nspin == 1 ? _RESTRICTED_PAIR : σ == τ ? _SAME_SPIN_1 : _OPPOSITE_SPIN
        _bws2_amplitudes!(V, kind, job.ed[σ][i], job.ed[τ], job.ev[σ], job.ev[τ])
        mul!(Y, transpose(V), job.Xm[τ], one(T), one(T))
    end
    r = view(job.R[σ], :, i)
    fill!(r, zero(T))
    for P in axes(Y, 2)
        mul!(r, transpose(view(Xσ, :, :, P)), view(Y, :, P), one(T), one(T))
    end
    return nothing
end

"""
    _bws2_amplitudes!(V, kind, ei, ek, ea, eb) -> V

Replaces `V[(b, k), a] = (ia|kb)` of one `i` by the amplitudes `T_ik^ab`, with
`t_ik^ab = (ia|kb)/(ε_i + ε_k − ε_a − ε_b)`: `2t_ik^ab − t_ik^ba` for a restricted reference,
`t_ik^ab − t_ik^ba` for `k` of the spin of `i`, and `t_ik^ab` for the other spin.
"""
function _bws2_amplitudes!(V::AbstractMatrix{T}, kind::Int, ei::T, ek::Vector{T}, ea::Vector{T}, eb::Vector{T}) where {T}
    nb = length(eb)
    c = kind == _RESTRICTED_PAIR ? T(2) : one(T)
    for k in eachindex(ek)
        e = ei + ek[k]
        s = (k - 1) * nb
        if kind == _OPPOSITE_SPIN
            for a in eachindex(ea), b in eachindex(eb)
                V[s + b, a] /= e - ea[a] - eb[b]
            end
        else
            for a in eachindex(ea), b in 1:a
                x, y = V[s + b, a], V[s + a, b]
                d = e - ea[a] - eb[b]
                V[s + b, a] = (c * x - y) / d
                V[s + a, b] = (c * y - x) / d
            end
        end
    end
    return V
end

# Pair `k`: its sums at the given shift (phase 2, `acc = (Σ M/(D + e), Σ M/(D + e)², 0)`) or the root of
# its own equation (phase 3, `acc = (e, Σ M/D, steps)`, `steps` negative when Newton's method did not converge).
function _bws2_pair!(job::_BWS2Job{T}, phase::Int, k::Int, c::Int) where {T}
    kind, i, j = job.pairs[k]
    σ = kind == _SAME_SPIN_2 ? 2 : 1
    τ = kind == _SAME_SPIN_2 || kind == _OPPOSITE_SPIN ? 2 : 1
    ea, eb = job.ev[σ], job.ev[τ]
    V = view(job.K[c], eachindex(ea), eachindex(eb))
    M = view(job.M[c], eachindex(ea), eachindex(eb))
    mul!(V, view(job.ov[σ], :, i, :), transpose(view(job.ov[τ], :, j, :)))
    _pair_numerators!(M, V, kind, i == j)
    e0 = job.eo[σ][i] + job.eo[τ][j]
    if phase == 2
        s1, s2 = _shifted_sums(M, e0 + job.shift, ea, eb)
        job.acc[1, k], job.acc[2, k], job.acc[3, k] = s1, s2, zero(T)
    else
        job.acc[1, k], job.acc[2, k], job.acc[3, k] = _pair_shift(M, e0, ea, eb, job.tol, job.maxiter)
    end
    return nothing
end

# `M_ab` of one pair, so that `Σ_ab M_ab/D_ab` is its MP2 energy, from `V[a, b] = (ia|jb)`: `V(2V − Vᵀ)`,
# twice that for `i ≠ j`, of a restricted pair, `V(V − Vᵀ)` of a same-spin pair and `V²` of an opposite-spin one.
function _pair_numerators!(M::AbstractMatrix{T}, V::AbstractMatrix{T}, kind::Int, diagonal::Bool) where {T}
    if kind == _OPPOSITE_SPIN
        for b in axes(V, 2), a in axes(V, 1)
            M[a, b] = V[a, b]^2
        end
    else
        c = kind == _RESTRICTED_PAIR ? T(2) : one(T)
        g = kind == _RESTRICTED_PAIR && !diagonal ? T(2) : one(T)
        for b in axes(V, 2), a in axes(V, 1)
            M[a, b] = g * V[a, b] * (c * V[a, b] - V[b, a])
        end
    end
    return M
end

# Σ_ab M_ab/D_ab and Σ_ab M_ab/D_ab², `D_ab = e − ea[a] − eb[b]`.
function _shifted_sums(M::AbstractMatrix{T}, e::T, ea::Vector{T}, eb::Vector{T}) where {T}
    s1, s2 = zero(T), zero(T)
    for b in axes(M, 2)
        x = e - eb[b]
        for a in axes(M, 1)
            q = inv(x - ea[a])
            m = M[a, b] * q
            s1 += m
            s2 += m * q
        end
    end
    return s1, s2
end

# The root of `s = Σ_ab M_ab/(e0 + s − ea[a] − eb[b])` by Newton's method from `s = Σ_ab M_ab/(e0 − ea[a] − eb[b])`:
# the root, the starting value and the number of steps, negated when the last step is above `tol`.
function _pair_shift(M::AbstractMatrix{T}, e0::T, ea::Vector{T}, eb::Vector{T}, tol::T, maxiter::Int) where {T}
    s0, _ = _shifted_sums(M, e0, ea, eb)
    s = s0
    for n in 1:maxiter
        f, g = _shifted_sums(M, e0 + s, ea, eb)
        ds = (s - f) / (1 + g)
        s -= ds
        abs(ds) <= tol && return s, s0, T(n)
    end
    return s, s0, -T(maxiter)
end

# The global second-order Brillouin–Wigner energy, the root of `E = Σ M/(D + E)` over all pairs, by Newton's
# method from the MP2 energy; returns both.
function _global_bw2!(ws::BWS2Workspace{T, J}, ov::NTuple{2, A}, tol::T, maxiter::Int) where {T, A, J <: _BWS2Job{T, A}}
    _bws2_loop!(ws, ov, 2, zero(T), tol, maxiter)
    E_mp2 = _row_sum(ws.acc, 1)
    E = E_mp2
    for _ in 1:maxiter
        _bws2_loop!(ws, ov, 2, E, tol, maxiter)
        dE = (E - _row_sum(ws.acc, 1)) / (1 + _row_sum(ws.acc, 2))
        E -= dE
        abs(dE) <= tol && return E_mp2, E
    end
    throw(NumericalError(@msg("correlation: the Brillouin-Wigner energy has not converged in $(maxiter) iterations")))
end

function _row_sum(acc::Matrix{T}, r::Int) where {T}
    s = zero(T)
    for k in axes(acc, 2)
        s += acc[r, k]
    end
    return s
end

# The fixed point `W = W[F + ½W]` of the occupied blocks from `W = 0`, for the occupied Fock blocks `ws.F`:
# the energy, `max_i |W_ii|` and the number of iterations.
function _bws2_fixed_point!(ws::BWS2Workspace{T, J}, ov::NTuple{2, A}, tol::T, maxiter::Int) where {T, A, J <: _BWS2Job{T, A}}
    for σ in 1:ws.nspin
        fill!(ws.W[σ], zero(T))
    end
    for n in 1:maxiter
        for σ in 1:ws.nspin
            F, W, H = ws.F[σ], ws.W[σ], ws.H[σ]
            for q in eachindex(H, F, W)
                H[q] = F[q] + W[q] / 2
            end
            symmetric_eigen!(ws.ed[σ], ws.eigen[σ].V, H, ws.eigen[σ])
            _check_gap(ws.ed[σ], ws.ev[σ])
            for P in axes(ov[σ], 3)
                mul!(view(ws.X[σ], :, :, P), view(ov[σ], :, :, P), ws.eigen[σ].V)
            end
        end
        _bws2_loop!(ws, ov, 1, zero(T), tol, maxiter)
        change = zero(T)
        for σ in 1:ws.nspin
            change = max(change, _update_w!(ws.W[σ], ws.R[σ], ws.eigen[σ].V, ws.H[σ]))
        end
        change <= tol && return _w_energy(ws)..., n
    end
    throw(NumericalError(@msg("correlation: the BW-s2 matrix W has not converged in $(maxiter) iterations")))
end

# `W = U ½(R + Rᵀ) Uᵀ`; returns the largest change of an entry. `R` and `H` are overwritten.
function _update_w!(W::Matrix{T}, R::Matrix{T}, U::Matrix{T}, H::Matrix{T}) where {T}
    for j in axes(R, 2), i in 1:j
        R[i, j] = R[j, i] = (R[i, j] + R[j, i]) / 2
    end
    mul!(H, U, R)
    mul!(R, H, transpose(U))
    change = zero(T)
    for q in eachindex(W, R)
        change = max(change, abs(R[q] - W[q]))
        W[q] = R[q]
    end
    return change
end

# The energy from the traces, `E = tr W` restricted and `2E = tr W^α + tr W^β` unrestricted, and `max_i |W_ii|`.
function _w_energy(ws::BWS2Workspace{T}) where {T}
    s, m = zero(T), zero(T)
    for σ in 1:ws.nspin
        W = ws.W[σ]
        for i in axes(W, 1)
            s += W[i, i]
            m = max(m, abs(W[i, i]))
        end
    end
    return (ws.nspin == 1 ? s : s / 2), m
end

"""
    bws2(scf::SCFResult, mo; frozen::FrozenCore, variant::Symbol = :bws2, tol = 1e-12, maxiter = 50,
         nworkers = 1, memory_limit_bytes = $(CORRELATION_MEMORY_LIMIT)) -> BWS2Result

Second-order Brillouin–Wigner correlation energies of a converged run. `mo` is one [`MOIntegrals`](@ref)
for a restricted result and the tuple of the α and β integrals for an unrestricted one, as for
[`mp2`](@ref), whose errors it throws.

`variant = :bws2` is the size-consistent BW-s2 of K. Carter-Fenk and M. Head-Gordon, J. Chem. Phys. 158,
234108 (2023), arXiv:2303.06271v2: MP2 with the occupied Fock block `F` replaced by `F + ½W[t]`, where
the matrix `W` is built from the amplitudes `t` themselves. In the basis that diagonalizes `F + ½W`, with
eigenvalues `ε̃`, `t_ij^ab = (ia|jb)/(ε̃_i + ε̃_j − ε_a − ε_b)`, and with `X_ij` below `W = ½(X + Xᵀ)`:

- restricted: `X_ij = Σ_kab (2t_ik^ab − t_ik^ba)(ja|kb)`, so that `E = tr W`;
- unrestricted, spin `σ`: `X_ij = Σ_{k∈σ} Σ_ab (t_ik^ab − t_ik^ba)(ja|kb) + Σ_{k∈σ'} Σ_ab t_ik^ab (ja|kb)`, so
  that `2E = tr W^α + tr W^β`.

The normalization is the one for which a single electron pair is shifted by its own energy, second-order
Brillouin–Wigner theory. `W` is iterated from 0 until no entry changes by more than `tol`. The energy is
invariant to a rotation of the occupied orbitals.
An unrestricted result is taken on its own orbitals, without a singles term; the paper's open-shell results stand on pseudocanonical restricted
open-shell orbitals with one, so they are another method.

`variant = :pair` solves `e_ij = Σ_ab M_ab/(ε_i + ε_j − ε_a − ε_b + e_ij)` for each pair of canonical
orbitals by itself, `M_ab` the numerators of its MP2 energy and `i ≠ j` pairs of a restricted reference taken with their
spin-summed energy. Its sum changes under a rotation of degenerate occupied orbitals.

An iteration stops at `max(tol, 8 eps(T) · max|ε_i|)`, below which rounding hides a change. Throws an
`ArgumentError` for another `variant`, `maxiter < 1`, a negative `tol`, a virtual orbital at or below an active occupied one and a
restricted open-shell result, and when the buffers (the `ov` blocks once more and, per worker, `nvir² nocc + nvir² + nvir naux` numbers) need more
than `memory_limit_bytes`; and a `NumericalError` when an iteration does not converge in `maxiter` steps.
"""
function bws2(
        scf::SCFResult{RestrictedReference, 1, T}, mo::MOIntegrals{T}; frozen::FrozenCore, variant::Symbol = :bws2,
        tol::Real = 1.0e-12, maxiter::Int = 50, nworkers::Int = 1, memory_limit_bytes::Int = CORRELATION_MEMORY_LIMIT,
    ) where {T}
    _check_block(mo, scf.n_alpha, length(scf.mo_energies[1]), frozen)
    _check_bytes("BW-s2", _bws2_bytes(T, size(mo.ov), (0, 0, 0), nworkers), memory_limit_bytes)
    ws = BWS2Workspace{T}(mo; nworkers)
    try
        _load_energies!(ws.eo[1], ws.ev[1], mo, scf.mo_energies[1], frozen)
        _load_fock!(ws)
        return _bws2(ws, (mo.ov, mo.ov), variant, T(tol), maxiter)
    finally
        close(ws)
    end
end

function bws2(
        scf::SCFResult{UnrestrictedReference, 2, T}, mo::NTuple{2, MOIntegrals{T, A}}; frozen::FrozenCore, variant::Symbol = :bws2,
        tol::Real = 1.0e-12, maxiter::Int = 50, nworkers::Int = 1, memory_limit_bytes::Int = CORRELATION_MEMORY_LIMIT,
    ) where {T, A}
    _check_block(mo[1], scf.n_alpha, length(scf.mo_energies[1]), frozen)
    _check_block(mo[2], scf.n_beta, length(scf.mo_energies[2]), frozen)
    _check_bytes("BW-s2", _bws2_bytes(T, size(mo[1].ov), size(mo[2].ov), nworkers), memory_limit_bytes)
    ws = BWS2Workspace{T}(mo; nworkers)
    try
        for s in 1:2
            _load_energies!(ws.eo[s], ws.ev[s], mo[s], scf.mo_energies[s], frozen)
        end
        _load_fock!(ws)
        return _bws2(ws, (mo[1].ov, mo[2].ov), variant, T(tol), maxiter)
    finally
        close(ws)
    end
end

bws2(
    ::SCFResult{RestrictedOpenReference}, mo; frozen::FrozenCore, variant::Symbol = :bws2, tol::Real = 1.0e-12, maxiter::Int = 50,
    nworkers::Int = 1, memory_limit_bytes::Int = CORRELATION_MEMORY_LIMIT,
) = _no_restricted_open("BW-s2")

function _bws2_bytes(::Type{T}, a::NTuple{3, Int}, b::NTuple{3, Int}, nworkers::Int) where {T}
    no, nv = Int128(max(a[2], b[2])), Int128(max(a[1], b[1]))
    return sizeof(T) * (prod(Int128, a) + prod(Int128, b) + nworkers * nv * (nv * no + nv + a[3]))
end

# The occupied Fock blocks of canonical orbitals.
function _load_fock!(ws::BWS2Workspace{T}) where {T}
    for s in 1:ws.nspin
        fill!(ws.F[s], zero(T))
        for i in eachindex(ws.eo[s])
            ws.F[s][i, i] = ws.eo[s][i]
        end
    end
    return nothing
end

# Both variants on loaded energies and occupied Fock blocks; `:pair` and the reported MP2 and BW2 energies take
# the diagonal `eo` only.
function _bws2(ws::BWS2Workspace{T, J}, ov::NTuple{2, A}, variant::Symbol, tol::T, maxiter::Int) where {T, A, J <: _BWS2Job{T, A}}
    variant === :bws2 || variant === :pair ||
        throw(ArgumentError(@msg("correlation: unknown BW-s2 variant $(variant); the variants are :bws2 and :pair")))
    maxiter >= 1 || throw(ArgumentError(@msg("correlation: maxiter must be ≥ 1, got $(maxiter)")))
    tol >= 0 || throw(ArgumentError(@msg("correlation: tol must be ≥ 0, got $(Float64(tol))")))
    Base.require_one_based_indexing(ov...)
    scale = zero(T)
    for s in 1:ws.nspin
        _check_gap(ws.eo[s], ws.ev[s])
        scale = max(scale, maximum(abs, ws.eo[s]; init = zero(T)))
    end
    stop = max(tol, 8 * eps(T) * scale)
    E_mp2, E_bw2 = _global_bw2!(ws, ov, stop, maxiter)
    if variant === :bws2
        E, shift, n = _bws2_fixed_point!(ws, ov, stop, maxiter)
        return BWS2Result{T}(E, E_mp2, E_bw2, shift, n)
    end
    _bws2_loop!(ws, ov, 3, zero(T), stop, maxiter)
    shift, steps = zero(T), 0
    for k in axes(ws.acc, 2)
        ws.acc[3, k] > 0 || throw(NumericalError(@msg("correlation: the shift of an electron pair has not converged in $(maxiter) iterations")))
        shift = max(shift, abs(ws.acc[1, k]))
        steps = max(steps, Int(ws.acc[3, k]))
    end
    return BWS2Result{T}(_row_sum(ws.acc, 1), E_mp2, E_bw2, shift, steps)
end
