# Closed-shell coupled cluster with singles and doubles on three-index factors.

"""
    CCSDResult{T}

The result of [`ccsd`](@ref):

- `E_corr`: the CCSD correlation energy;
- `E_mp2`: the MP2 correlation energy of the same integrals, the energy of the starting amplitudes;
- `t1`: the singles amplitudes `t1[a, i] = t_i^a`, `nvir × nocc`;
- `t2`: the doubles amplitudes `t2[a, i, b, j] = t_ij^ab`, `nvir × nocc × nvir × nocc`;
- `iterations`: the evaluations of the residual;
- `residual`: the largest absolute element of the residual at `t1`, `t2`.

`nocc` counts the active occupied orbitals.
"""
struct CCSDResult{T}
    E_corr::T
    E_mp2::T
    t1::Matrix{T}
    t2::Array{T, 4}
    iterations::Int
    residual::T
end

# The chunk job of the residual. Phase 1 is the matrix product `C = α A op(B) + β C` by blocks of
# columns (`transB` is 1 for `op(B) = Bᵀ`), phase 2 the particle ladder by its first virtual orbital
# (`_ladder!`) and phase 3 the one-index contractions by the pair `(b, j)` (`_one_index!`). `W`, `W2` (the
# same memory) and `L` are the ladder's buffers of each chunk.
struct _CCSDJob{T}
    C::Matrix{T}
    A::Matrix{T}
    B::Matrix{T}
    transB::Bool
    α::T
    β::T
    r2::Array{T, 4}
    t2::Array{T, 4}
    Bvv::Array{T, 3}
    Bvvm::Matrix{T}
    Pm::Matrix{T}
    W::Vector{Matrix{T}}
    W2::Vector{Matrix{T}}
    L::Vector{Matrix{T}}
    H::Array{T, 4}
    Evv::Matrix{T}
    Eoo::Matrix{T}
    nchunks::Int
end

# A matrix and the same memory as an array of more dimensions.
struct _Folded{T, N}
    a::Array{T, N}
    m::Matrix{T}
end

function _folded(::Type{T}, m::Int, n::Int, dims::NTuple{N, Int}) where {T, N}
    M = zeros(T, m, n)
    return _Folded{T, N}(reshape(M, dims), M)
end

"""
    CCSDWorkspace{T}(mo::MOIntegrals; nworkers = 1)

The buffers of [`ccsd_residual!`](@ref) for the integrals `mo`, which need all three blocks: the exchange integrals
`(kd|lc)`, the integrals dressed with the singles amplitudes, the intermediates, and per chunk one `nvir³` and
one `nvir × nocc²` buffer for the ladder. With `nworkers = w > 1` the matrix products and the loops run on `w`
chunks, `w − 1` of them on worker tasks that the constructor starts and `close` stops; each worker calls
BLAS, so the caller sets BLAS's own threads for that.

Throws a `DimensionMismatch` when the blocks do not belong together and an `ArgumentError` for `nworkers < 1` or
above the default threads.
"""
struct CCSDWorkspace{T, J}
    nocc::Int
    nvir::Int
    naux::Int
    ov::_Folded{T, 3}
    Gx::_Folded{T, 4}
    Bvv::_Folded{T, 3}
    Boo::_Folded{T, 3}
    Bvo::_Folded{T, 3}
    V::_Folded{T, 3}
    Zoo::Matrix{T}
    Zvo::Matrix{T}
    Fov::Matrix{T}
    Foo::Matrix{T}
    Fvv::Matrix{T}
    Fvo::Matrix{T}
    U::_Folded{T, 4}
    Tx::_Folded{T, 4}
    X::_Folded{T, 4}
    H::_Folded{T, 4}
    Y::_Folded{T, 4}
    P::_Folded{T, 4}
    K::_Folded{T, 4}
    Woo::_Folded{T, 4}
    Wp::_Folded{T, 4}
    W::Vector{Matrix{T}}
    W2::Vector{Matrix{T}}
    L::Vector{Matrix{T}}
    nworkers::Int
    workers::Union{Nothing, ChunkWorkers{J}}
    CCSDWorkspace{T, J}(nocc, nvir, naux, ov, Gx, Bvv, Boo, Bvo, V, Zoo, Zvo, Fov, Foo, Fvv, Fvo, U, Tx, X, H, Y, P, K, Woo, Wp, W, W2, L, nworkers, workers) where {T, J} =
        new{T, J}(nocc, nvir, naux, ov, Gx, Bvv, Boo, Bvo, V, Zoo, Zvo, Fov, Foo, Fvv, Fvo, U, Tx, X, H, Y, P, K, Woo, Wp, W, W2, L, nworkers, workers)
end

function CCSDWorkspace{T}(mo::MOIntegrals{T}; nworkers::Int = 1) where {T}
    _check_workers(nworkers)
    nv, no, nq = _check_blocks(mo)
    N = nv * no
    pairs4() = _folded(T, N, N, (nv, no, nv, no))
    oooo() = _folded(T, no^2, no^2, (no, no, no, no))
    vvoo() = _folded(T, nv^2, no^2, (nv, nv, no, no))
    J = _CCSDJob{T}
    ov = convert(Array{T, 3}, mo.ov)
    W = [zeros(T, nv, nv^2) for _ in 1:nworkers]
    ws = CCSDWorkspace{T, J}(
        no, nv, nq, _Folded{T, 3}(ov, reshape(ov, N, nq)), pairs4(), _folded(T, nv^2, nq, (nv, nv, nq)), _folded(T, no^2, nq, (no, no, nq)),
        _folded(T, N, nq, (nv, no, nq)), _folded(T, N, nq, (nv, no, nq)), zeros(T, no, no), zeros(T, nv, no), zeros(T, nv, no),
        zeros(T, no, no), zeros(T, nv, nv), zeros(T, nv, no), pairs4(), pairs4(), pairs4(), pairs4(), pairs4(), vvoo(), vvoo(),
        oooo(), oooo(), W, [reshape(w, nv^2, nv) for w in W], [zeros(T, nv, no^2) for _ in 1:nworkers], nworkers,
        nworkers > 1 ? ChunkWorkers{J}(nworkers) : nothing,
    )
    _exchange_integrals!(ws)
    return ws
end

# `(nvir, nocc, naux)` of integrals whose three blocks belong together.
function _check_blocks(mo::MOIntegrals)
    Base.require_one_based_indexing(mo.ov, mo.oo, mo.vv)
    nv, no, nq = size(mo.ov)
    (size(mo.oo) == (no, no, nq) && size(mo.vv) == (nv, nv, nq)) || throw(
        DimensionMismatch(
            @msg("correlation: coupled cluster needs the blocks ov, oo and vv of one orbital space; ov has $(nv) virtual, $(no) occupied and $(nq) auxiliary functions, oo $(size(mo.oo, 1)) and $(size(mo.oo, 3)), vv $(size(mo.vv, 1)) and $(size(mo.vv, 3))")
        )
    )
    return nv, no, nq
end

"""
    close(ws::CCSDWorkspace) -> nothing

Stops the worker tasks of a workspace with `nworkers > 1`; a no-op otherwise.
"""
function Base.close(ws::CCSDWorkspace)
    w = ws.workers
    isnothing(w) || close(w)
    return nothing
end

# Bytes of the workspace and the driver of `ccsd`: ten arrays of `(nvir nocc)²` numbers (the amplitudes, the residual, the exchange integrals and seven
# intermediates, two of them in the order `nvir² nocc²`), the DIIS pairs with their packed copies, the dressed integrals, and `nvir³` per worker. `Int128`, so that no product overflows.
function _ccsd_bytes(::Type{T}, no::Int, nv::Int, nq::Int, diis::Int, nworkers::Int) where {T}
    o, v, q = Int128(no), Int128(nv), Int128(nq)
    N2 = (o * v)^2
    return sizeof(T) * (10 * N2 + (2 * diis + 3) * (o * v + 1)^2 + q * (v^2 + o^2 + 2 * o * v) + 2 * o^4 + nworkers * (v^3 + v * o^2))
end

function _ccsd_loop!(
        ws::CCSDWorkspace{T, J}, phase::Int, r2::Array{T, 4}, t2::Array{T, 4}, C::Matrix{T}, A::Matrix{T}, B::Matrix{T}, transB::Bool, α::T, β::T,
    ) where {T, J}
    w = ws.nworkers
    job = J(C, A, B, transB, α, β, r2, t2, ws.Bvv.a, ws.Bvv.m, ws.P.m, ws.W, ws.W2, ws.L, ws.H.a, ws.Fvv, ws.Foo, w)
    if w == 1
        chunk!(job, phase, 1)
    else
        run_chunks!(ws.workers::ChunkWorkers{J}, job, phase, w)
    end
    return nothing
end

# `C = α A op(B) + β C`, one block of columns of `C` per chunk.
_product!(ws::CCSDWorkspace{T}, C::Matrix{T}, A::Matrix{T}, B::Matrix{T}, transB::Bool, α::T, β::T) where {T} =
    _ccsd_loop!(ws, 1, ws.Y.a, ws.Y.a, C, A, B, transB, α, β)

function chunk!(job::_CCSDJob{T}, phase::Int, c::Int) where {T}
    w = job.nchunks
    if phase == 1
        n = size(job.C, 2)
        cols = (div((c - 1) * n, w) + 1):div(c * n, w)
        isempty(cols) && return nothing
        C = view(job.C, :, cols)
        if job.transB
            mul!(C, job.A, transpose(view(job.B, cols, :)), job.α, job.β)
        else
            mul!(C, job.A, view(job.B, :, cols), job.α, job.β)
        end
    elseif phase == 2
        for a in c:w:size(job.Bvv, 2)
            _ladder!(job.r2, job.W[c], job.W2[c], job.L[c], job.Bvv, job.Bvvm, job.Pm, a)
        end
    else
        nv, no = size(job.H, 1), size(job.H, 2)
        for k in c:w:(nv * no)
            _one_index!(job.H, job.t2, job.Evv, job.Eoo, mod1(k, nv), fld1(k, nv))
        end
    end
    return nothing
end

"""
    _ladder!(r2, W, W2, L, Bvv, Bvvm, Pm, a) -> nothing

The particle ladder of one virtual orbital `a`: `r2[a, i, b, j] += Σ_cd t_ij^cd (ac|bd)` for `b ≤ a`, and the same
number into `r2[b, j, a, i]` for `b < a`, with the dressed integrals `(ac|bd) = Σ_P B^P_ac B^P_bd`. Two products:

    W[c, d, b] = Σ_P Bvv[c, a, P] Bvv[d, b, P]          (nvir × naux) · (naux × nvir a)
    L[b, (i, j)] = Σ_cd W[(c, d), b] Pm[(c, d), (i, j)]    (a × nvir²) · (nvir² × nocc²)

`W` and `W2` are one memory, as `nvir × nvir²` and `nvir² × nvir`; `Pm[(c, d), (i, j)] = t_ij^cd`.
"""
function _ladder!(
        r2::Array{T, 4}, W::Matrix{T}, W2::Matrix{T}, L::Matrix{T}, Bvv::Array{T, 3}, Bvvm::Matrix{T}, Pm::Matrix{T}, a::Int,
    ) where {T}
    nv = size(Bvv, 1)
    mul!(view(W, :, 1:(nv * a)), view(Bvv, :, a, :), transpose(view(Bvvm, 1:(nv * a), :)))
    l = view(L, 1:a, :)
    mul!(l, transpose(view(W2, :, 1:a)), Pm)
    ij = 0
    for j in axes(r2, 4), i in axes(r2, 2)
        ij += 1
        for b in 1:a
            r2[b, j, a, i] += l[b, ij]
        end
        for b in 1:(a - 1)
            r2[a, i, b, j] += l[b, ij]
        end
    end
    return nothing
end

"""
    _one_index!(H, t2, Evv, Eoo, b, j) -> nothing

`H[a, i, b, j] += Σ_c E_ac t_ij^cb − Σ_k t_kj^ab E_ki` for one pair `(b, j)`, `Evv[c, a] = E_ac`, `Eoo[k, i] = E_ki`.
"""
function _one_index!(H::Array{T, 4}, t2::Array{T, 4}, Evv::Matrix{T}, Eoo::Matrix{T}, b::Int, j::Int) where {T}
    h, t = view(H, :, :, b, j), view(t2, :, :, b, j)
    mul!(h, transpose(Evv), t, one(T), one(T))
    mul!(h, t, Eoo, -one(T), one(T))
    return nothing
end

# `Y[a, i, b, j] = X[a, j, b, i]`.
function _swap_occupied!(Y::Array{T, 4}, X::Array{T, 4}) where {T}
    for j in axes(Y, 4), b in axes(Y, 3), i in axes(Y, 2), a in axes(Y, 1)
        Y[a, i, b, j] = X[a, j, b, i]
    end
    return Y
end

# `Gx[d, l, c, k] = (kd|lc)` from the products `(dk|cl)` of the `ov` factors.
function _exchange_integrals!(ws::CCSDWorkspace{T}) where {T}
    _product!(ws, ws.Y.m, ws.ov.m, ws.ov.m, true, one(T), zero(T))
    _swap_occupied!(ws.Gx.a, ws.Y.a)
    return ws
end

_dot(A::AbstractMatrix{T}, B::AbstractMatrix{T}) where {T} = (
    s = zero(T); for i in eachindex(A, B)
        s += A[i] * B[i]
    end; s
)

"""
    _dress!(ws::CCSDWorkspace, mo, t1, F) -> E_1

The integrals and the Fock matrix transformed with the singles amplitudes, that is with the orbitals
`φ_a − Σ_k t_k^a φ_k` in the first index and `φ_i + Σ_c t_i^c φ_c` in the second (`e^{−T₁} H e^{T₁}`):

    Bvv[c, a, P] = B_ac = b_ac − Σ_k t_k^a b_kc
    Boo[k, i, P] = B_ki = b_ki + Σ_c b_kc t_i^c
    Bvo[a, i, P] = B_ai = b_ai + Σ_c b_ac t_i^c − Σ_k t_k^a B_ki

`B_kc = b_kc` is unchanged. The Fock blocks are first corrected for the changed density,
`Φ_pq = F_pq + Σ_kc t_k^c [2(pq|kc) − (pc|kq)]`, then transformed the same way:
`Fov[c, k] = Φ_kc`, `Foo[k, i]`, `Fvv[c, a] = F_ac`, `Fvo[a, i]`. Returns the energy of the singles,
`2 Σ F_kc t_k^c + Σ_ijab [2(ia|jb) − (ib|ja)] t_i^a t_j^b`.
"""
function _dress!(ws::CCSDWorkspace{T}, mo::MOIntegrals{T}, t1::AbstractMatrix{T}, F::AbstractMatrix{T}) where {T}
    no, nv = ws.nocc, ws.nvir
    Fov, Foo, Fvv, Fvo = ws.Fov, ws.Foo, ws.Fvv, ws.Fvo
    for k in 1:no
        for c in 1:nv
            Fov[c, k] = F[k, no + c]
            Fvo[c, k] = F[no + c, k]
        end
        for i in 1:no
            Foo[k, i] = F[k, i]
        end
    end
    for a in 1:nv, c in 1:nv
        Fvv[c, a] = F[no + a, no + c]
    end
    E = 2 * _dot(Fov, t1)
    Zoo, Zvo = ws.Zoo, ws.Zvo
    one_, minus = one(T), -one(T)
    for P in 1:ws.naux
        ov, oo, vv = view(mo.ov, :, :, P), view(mo.oo, :, :, P), view(mo.vv, :, :, P)
        γ = 2 * _dot(ov, t1)
        mul!(Zoo, transpose(ov), t1)
        mul!(Zvo, vv, t1)
        E += γ^2 / 2
        for i in 1:no, k in 1:no
            E -= Zoo[k, i] * Zoo[i, k]
        end
        _add_scaled!(Fov, γ, ov)
        _add_scaled!(Foo, γ, oo)
        _add_scaled!(Fvv, γ, vv)
        _add_scaled!(Fvo, γ, ov)
        mul!(Fov, ov, transpose(Zoo), minus, one_)
        mul!(Foo, Zoo, oo, minus, one_)
        mul!(Fvv, ov, transpose(Zvo), minus, one_)
        mul!(Fvo, Zvo, oo, minus, one_)
        Bvv, Boo, Bvo = view(ws.Bvv.a, :, :, P), view(ws.Boo.a, :, :, P), view(ws.Bvo.a, :, :, P)
        _copy!(Bvv, vv)
        mul!(Bvv, ov, transpose(t1), minus, one_)
        _copy!(Boo, oo)
        _add_scaled!(Boo, one_, Zoo)
        _copy!(Bvo, ov)
        _add_scaled!(Bvo, one_, Zvo)
        mul!(Bvo, t1, Boo, minus, one_)
    end
    mul!(Foo, transpose(Fov), t1, one_, one_)
    mul!(Fvo, transpose(Fvv), t1, one_, one_)
    mul!(Fvo, t1, Foo, minus, one_)
    mul!(Fvv, Fov, transpose(t1), minus, one_)
    return E
end

# A plain loop: `copyto!` of a view keeps a path that copies an aliased source.
function _copy!(Y::AbstractMatrix{T}, X::AbstractMatrix{T}) where {T}
    for i in eachindex(Y, X)
        Y[i] = X[i]
    end
    return Y
end

function _add_scaled!(Y::AbstractMatrix{T}, α::T, X::AbstractMatrix{T}) where {T}
    for i in eachindex(Y, X)
        Y[i] += α * X[i]
    end
    return Y
end

"""
    ccsd_residual!(r1, r2, ws::CCSDWorkspace, mo::MOIntegrals, t1, t2, F) -> E

The residuals `r1[a, i] = ⟨Φ_i^a|H̄|0⟩` and `r2[a, i, b, j] = ⟨Φ_ij^ab|H̄|0⟩` (`i`, `a` of spin α and `j`, `b` of spin β) of the
closed-shell CCSD equations, `H̄ = e^{−T} H e^T`, and the correlation energy `E` of the amplitudes, for any `t1` and
any `t2` with `t2[a, i, b, j] = t2[b, j, a, i]`. `F` is the symmetric Fock matrix of the active orbitals, occupied ones first,
and `mo` the integrals `ws` was built for.

The singles are absorbed into the integrals ([`_dress!`](@ref QuantumEngine.Correlation._dress!)), so that the
equations are those of coupled-cluster doubles with the dressed quantities `B`, `F`. With
`u_ij^ab = 2t_ij^ab − t_ij^ba` and `V^P_ai = Σ_kc u_ik^ac B^P_kc`, and `P` adding the term with `(a, i)` and `(b, j)` exchanged:

    r_ai = F_ai + Σ_kc u_ik^ac F_kc + Σ_cP B^P_ac V^P_ci − Σ_kP V^P_ak B^P_ki

    r_ij^ab = Σ_P (B^P_ai + V^P_ai)(B^P_bj + V^P_bj)                       Coulomb rings and (ai|bj)
            + Σ_cd t_ij^cd (ac|bd)                                         particle ladder
            + Σ_kl t_kl^ab [(ki|lj) + Σ_cd t_ij^cd (kc|ld)]                hole ladder
            + P { Σ_c E_ac t_ij^cb − Σ_k t_kj^ab E_ki }
            − P { ½ Σ_kc [(ac|ki) + ½ Σ_ld u_il^ad (kd|lc)] u_kj^cb }      exchange rings
            − P { ½ Y_ij^ab + Y_ji^ab },  Y_ij^ab = Σ_kc [(ac|ki) − ½ Σ_ld t_li^ad (kd|lc)] t_kj^bc

    E_ac = F_ac − Σ_kP V^P_ak B^P_kc,   E_ki = F_ki + Σ_cP B^P_kc V^P_ci.

Each term is one matrix product on reshaped arrays, with a permutation where the index order needs it. The
particle ladder forms `(ac|bd)` for one `a` at a time and stores none of it. Allocates nothing.

Throws a `DimensionMismatch` when an array does not have the shape `ws` was built for, and an `ArgumentError` when `mo` does not hold the
`ov` block `ws` was built with.
"""
function ccsd_residual!(
        r1::Matrix{T}, r2::Array{T, 4}, ws::CCSDWorkspace{T}, mo::MOIntegrals{T}, t1::Matrix{T}, t2::Array{T, 4}, F::Matrix{T},
    ) where {T}
    no, nv = ws.nocc, ws.nvir
    _check_amplitudes(ws, r1, r2)
    _check_amplitudes(ws, t1, t2)
    size(F) == (no + nv, no + nv) ||
        throw(DimensionMismatch(@msg("correlation: F is $(size(F, 1)) × $(size(F, 2)); the active space has $(no + nv) orbitals")))
    mo.ov === ws.ov.a || throw(ArgumentError("correlation: the CCSD workspace was built for other integrals"))
    E = _dress!(ws, mo, t1, F)
    U, Tx, X, H, Y = ws.U, ws.Tx, ws.X, ws.H, ws.Y
    _swap_occupied!(Tx.a, t2)
    for q in eachindex(U.a, Tx.a, t2)
        U.a[q] = 2 * t2[q] - Tx.a[q]
    end
    # V^P_ai = Σ_kc u_ik^ac B^P_kc
    _product!(ws, ws.V.m, U.m, ws.ov.m, false, one(T), zero(T))
    E += _dot(ws.V.m, ws.ov.m)
    _singles_residual!(r1, ws)
    _one_index_intermediates!(ws)
    # X[a, i, c, k] = (ac|ki)
    _product!(ws, ws.K.m, ws.Bvv.m, ws.Boo.m, true, one(T), zero(T))
    K = ws.K.a
    for k in 1:no, c in 1:nv, i in 1:no, a in 1:nv
        X.a[a, i, c, k] = K[c, a, k, i]
    end
    # Exchange rings: H = −½ Y_ij^ab − Y_ji^ab − ½ [X + ½ U Gx] U.
    _copy!(H.m, X.m)
    _product!(ws, H.m, Tx.m, ws.Gx.m, false, -T(1 // 2), one(T))
    _product!(ws, Y.m, H.m, Tx.m, false, one(T), zero(T))
    for j in 1:no, b in 1:nv, i in 1:no, a in 1:nv
        H.a[a, i, b, j] = -Y.a[a, i, b, j] / 2 - Y.a[a, j, b, i]
    end
    _product!(ws, X.m, U.m, ws.Gx.m, false, T(1 // 2), one(T))
    _product!(ws, H.m, X.m, U.m, false, -T(1 // 2), one(T))
    _ccsd_loop!(ws, 3, r2, t2, Y.m, Y.m, Y.m, false, one(T), one(T))
    # Coulomb rings with the bare term, and the terms with their exchanged partners.
    for q in eachindex(ws.V.m, ws.Bvo.m)
        ws.V.m[q] += ws.Bvo.m[q]
    end
    _product!(ws, Y.m, ws.V.m, ws.V.m, true, one(T), zero(T))
    for j in 1:no, b in 1:nv, i in 1:no, a in 1:nv
        r2[a, i, b, j] = Y.a[a, i, b, j] + H.a[a, i, b, j] + H.a[b, j, a, i]
    end
    # P[c, d, i, j] = t_ij^cd
    P = ws.P.a
    for j in 1:no, i in 1:no, d in 1:nv, c in 1:nv
        P[c, d, i, j] = t2[c, i, d, j]
    end
    _ccsd_loop!(ws, 2, r2, t2, Y.m, Y.m, Y.m, false, one(T), one(T))
    _hole_ladder!(r2, ws)
    return E
end

# The singles residual from the dressed Fock blocks and `V`.
function _singles_residual!(r1::Matrix{T}, ws::CCSDWorkspace{T}) where {T}
    _copy!(r1, ws.Fvo)
    U = ws.U.a
    for k in axes(U, 4), c in axes(U, 3)
        f = ws.Fov[c, k]
        for i in axes(U, 2), a in axes(U, 1)
            r1[a, i] += U[a, i, c, k] * f
        end
    end
    for P in 1:ws.naux
        V = view(ws.V.a, :, :, P)
        mul!(r1, transpose(view(ws.Bvv.a, :, :, P)), V, one(T), one(T))
        mul!(r1, V, view(ws.Boo.a, :, :, P), -one(T), one(T))
    end
    return r1
end

# `E_ac` into `Fvv[c, a]` and `E_ki` into `Foo[k, i]`.
function _one_index_intermediates!(ws::CCSDWorkspace{T}) where {T}
    for P in 1:ws.naux
        V, ov = view(ws.V.a, :, :, P), view(ws.ov.a, :, :, P)
        mul!(ws.Fvv, ov, transpose(V), -one(T), one(T))
        mul!(ws.Foo, transpose(ov), V, one(T), one(T))
    end
    return nothing
end

function _check_amplitudes(ws::CCSDWorkspace, t1::Matrix, t2::Array)
    no, nv = ws.nocc, ws.nvir
    (size(t1) == (nv, no) && size(t2) == (nv, no, nv, no)) ||
        throw(DimensionMismatch(@msg("correlation: singles of size ($(nv), $(no)) and doubles of size ($(nv), $(no), $(nv), $(no)) are needed")))
    return nothing
end

"""
    _hole_ladder!(r2, ws) -> nothing

`r2[a, i, b, j] += Σ_kl t_kl^ab W[k, l, i, j]` with `W[k, l, i, j] = (ki|lj) + Σ_cd (kc|ld) t_ij^cd`: the products
`(nocc² × naux)(naux × nocc²)`, `(nocc² × nvir²)(nvir² × nocc²)` and `(nvir² × nocc²)(nocc² × nocc²)`.
"""
function _hole_ladder!(r2::Array{T, 4}, ws::CCSDWorkspace{T}) where {T}
    no, nv = ws.nocc, ws.nvir
    K, W, Gx = ws.K, ws.Wp, ws.Gx.a
    _product!(ws, ws.Woo.m, ws.Boo.m, ws.Boo.m, true, one(T), zero(T))
    for j in 1:no, i in 1:no, l in 1:no, k in 1:no
        W.a[k, l, i, j] = ws.Woo.a[k, i, l, j]
    end
    for l in 1:no, k in 1:no, d in 1:nv, c in 1:nv
        K.a[c, d, k, l] = Gx[c, l, d, k]
    end
    mul!(W.m, transpose(K.m), ws.P.m, one(T), one(T))
    _product!(ws, K.m, ws.P.m, W.m, false, one(T), zero(T))
    for j in 1:no, b in 1:nv, i in 1:no, a in 1:nv
        r2[a, i, b, j] += K.a[a, b, i, j]
    end
    return nothing
end

"""
    ccsd(scf::SCFResult, mo::MOIntegrals; frozen::FrozenCore, maxiter = 50, energy_tol = 1e-8, residual_tol = 1e-6,
         diis = 8, nworkers = 1, memory_limit_bytes = $(CORRELATION_MEMORY_LIMIT)) -> CCSDResult

The closed-shell CCSD correlation energy and amplitudes on the orbitals of a converged restricted Hartree–Fock run. `mo` holds the three
blocks of the active orbitals, fitted ([`ri_mo_integrals`](@ref) with `blocks = (:ov, :oo, :vv)`) or exact ([`exact_mo_integrals`](@ref)),
built with the same `frozen`. The Fock matrix is the diagonal of the orbital energies.

The iteration starts from the MP2 amplitudes, updates them by `r/D`, `D_ij^ab = ε_i + ε_j − ε_a − ε_b`, and extrapolates the last `diis`
of them with [`DIIS`](@ref QuantumEngine.SCF.DIIS). It stops when the energy changes by less than `energy_tol` and no
element of the residual ([`ccsd_residual!`](@ref)) exceeds `residual_tol`; both limits are at least 16 roundings, `16 eps(T) |E|` and
`16 eps(T) max |ε|`, which matters in Float32.

Throws a `NumericalError` with the last residual when `maxiter` evaluations do not reach that; an `ArgumentError` when the workspace
needs more than `memory_limit_bytes`, for `maxiter < 1`, `diis < 2`, negative tolerances and a virtual orbital at or below an active occupied one;
the errors of [`mp2`](@ref) for integrals that do not fit the result; and `NotImplemented` for an unrestricted result.
"""
function ccsd(
        scf::SCFResult{RestrictedReference, 1, T}, mo::MOIntegrals{T}; frozen::FrozenCore, maxiter::Int = 50, energy_tol::Real = 1.0e-8,
        residual_tol::Real = 1.0e-6, diis::Int = 8, nworkers::Int = 1, memory_limit_bytes::Int = CORRELATION_MEMORY_LIMIT,
    ) where {T}
    _check_block(mo, scf.n_alpha, length(scf.mo_energies[1]), frozen)
    maxiter >= 1 || throw(ArgumentError(@msg("correlation: maxiter must be ≥ 1, got $(maxiter)")))
    diis >= 2 || throw(ArgumentError(@msg("correlation: diis must be ≥ 2, got $(diis)")))
    (energy_tol >= 0 && residual_tol >= 0) || throw(
        ArgumentError(@msg("correlation: energy_tol and residual_tol must be ≥ 0, got $(Float64(energy_tol)) and $(Float64(residual_tol))"))
    )
    nv, no, nq = size(mo.ov)
    _check_bytes("CCSD", _ccsd_bytes(T, no, nv, nq, diis, nworkers), memory_limit_bytes)
    eo, ev = zeros(T, no), zeros(T, nv)
    _load_energies!(eo, ev, mo, scf.mo_energies[1], frozen)
    _check_gap(eo, ev)
    F = zeros(T, no + nv, no + nv)
    for i in 1:no
        F[i, i] = eo[i]
    end
    for a in 1:nv
        F[no + a, no + a] = ev[a]
    end
    ws = CCSDWorkspace{T}(mo; nworkers)
    try
        return _ccsd_iterations(ws, mo, F, eo, ev, maxiter, T(energy_tol), T(residual_tol), diis)
    finally
        close(ws)
    end
end

ccsd(::SCFResult{UnrestrictedReference}, mo; frozen::FrozenCore, kwargs...) =
    throw(NotImplemented("22 coupled-cluster extensions", "CCSD of an unrestricted reference is requested"))

ccsd(::SCFResult{RestrictedOpenReference}, mo; frozen::FrozenCore, kwargs...) = _no_restricted_open("closed-shell CCSD")

function _ccsd_iterations(
        ws::CCSDWorkspace{T}, mo::MOIntegrals{T}, F::Matrix{T}, eo::Vector{T}, ev::Vector{T}, maxiter::Int, energy_tol::T, residual_tol::T,
        subspace::Int,
    ) where {T}
    no, nv = ws.nocc, ws.nvir
    N = no * nv
    t1, r1 = zeros(T, nv, no), zeros(T, nv, no)
    t2, r2 = zeros(T, nv, no, nv, no), zeros(T, nv, no, nv, no)
    # The MP2 amplitudes `(ai|bj)/D`.
    _product!(ws, ws.Y.m, ws.ov.m, ws.ov.m, true, one(T), zero(T))
    copyto!(t2, ws.Y.a)
    _divide!(r1, t2, eo, ev)
    d = DIIS{T}(N + 1, subspace)
    x, e = zeros(T, N + 1, N + 1), zeros(T, N + 1, N + 1)
    E_mp2, E, res = zero(T), zero(T), zero(T)
    scale = max(maximum(abs, eo; init = zero(T)), maximum(abs, ev; init = zero(T)))
    for n in 1:maxiter
        E_old = E
        E = ccsd_residual!(r1, r2, ws, mo, t1, t2, F)
        n == 1 && (E_mp2 = E)
        res = max(maximum(abs, r1; init = zero(T)), maximum(abs, r2; init = zero(T)))
        isfinite(E) && isfinite(res) || throw(NumericalError(@msg("correlation: the CCSD iteration $(n) gave a value that is not finite")))
        done = abs(E - E_old) <= max(energy_tol, 16 * eps(T) * abs(E)) && res <= max(residual_tol, 16 * eps(T) * scale)
        (n > 1 || iszero(res)) && done && return CCSDResult{T}(E, E_mp2, t1, t2, n, res)
        _divide!(r1, r2, eo, ev)
        for q in eachindex(t1, r1)
            t1[q] += r1[q]
        end
        for q in eachindex(t2, r2)
            t2[q] += r2[q]
        end
        _pack!(x, t1, t2)
        _pack!(e, r1, r2)
        push!(d, x, e)
        extrapolate!(x, d) && _unpack!(t1, t2, x)
    end
    throw(NumericalError(@msg("correlation: CCSD has not converged in $(maxiter) iterations; the largest residual is $(Float64(res))")))
end

# `r / D`, `D_i^a = ε_i − ε_a` and `D_ij^ab = ε_i + ε_j − ε_a − ε_b`.
function _divide!(r1::Matrix{T}, r2::Array{T, 4}, eo::Vector{T}, ev::Vector{T}) where {T}
    for i in eachindex(eo), a in eachindex(ev)
        r1[a, i] /= eo[i] - ev[a]
    end
    for j in eachindex(eo), b in eachindex(ev), i in eachindex(eo)
        e = eo[i] + eo[j] - ev[b]
        for a in eachindex(ev)
            r2[a, i, b, j] /= e - ev[a]
        end
    end
    return nothing
end

# The amplitudes as one square matrix for `DIIS`: the doubles, the singles in the last column, and a zero row.
function _pack!(x::Matrix{T}, t1::Matrix{T}, t2::Array{T, 4}) where {T}
    N = length(t1)
    for q in 1:N
        for p in 1:N
            x[p, q] = t2[p + (q - 1) * N]
        end
        x[q, N + 1] = t1[q]
    end
    return x
end

function _unpack!(t1::Matrix{T}, t2::Array{T, 4}, x::Matrix{T}) where {T}
    N = length(t1)
    for q in 1:N
        for p in 1:N
            t2[p + (q - 1) * N] = x[p, q]
        end
        t1[q] = x[q, N + 1]
    end
    return nothing
end
