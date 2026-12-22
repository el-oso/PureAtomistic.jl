# The perturbative triples correction (T) of closed-shell coupled cluster.

# The chunk job over the occupied triples `i ≥ j ≥ k`. `Ivv[d, (b, c), r] = (db|rc)`, `Ioo[l, c, q, r] = (lq|rc)`,
# `T4[a, b, p, q] = t_pq^ab`, `Tm` the same memory with `(a, b)` in one index and `G[a, i, b, j] = (ia|jb)`; `M` and `W` are
# `nvir³` buffers of each chunk, `Mm` and `Mn` the memory of `M` as `nvir × nvir²` and `nvir² × nvir`; `e` receives the energy of each triple.
struct _TriplesJob{T}
    Ivv::Array{T, 3}
    Ioo::Array{T, 4}
    T4::Array{T, 4}
    Tm::Array{T, 3}
    G::Array{T, 4}
    t1::Matrix{T}
    eo::Vector{T}
    ev::Vector{T}
    M::Vector{Array{T, 3}}
    Mm::Vector{Matrix{T}}
    Mn::Vector{Matrix{T}}
    W::Vector{Array{T, 3}}
    triples::Vector{NTuple{3, Int}}
    e::Vector{T}
    nchunks::Int
end

function chunk!(job::_TriplesJob, phase::Int, c::Int)
    for n in c:job.nchunks:length(job.triples)
        job.e[n] = _triple_energy!(job, job.triples[n], c)
    end
    return nothing
end

"""
    _add_connected!(W, job, c, p, q, r, order) -> nothing

Adds one permutation of the connected triples numerator to `W[a, b, c]`: with `(A, B, C)` the virtual orbitals that go with
the occupied `(p, q, r)`,

    M[A, B, C] = Σ_d t_pq^Ad (dB|rC) − Σ_l t_pl^AB (lq|rC),

two matrix products, `(nvir × nvir)(nvir × nvir²)` and `(nvir² × nocc)(nocc × nvir)`. `order` says which of `a`, `b`, `c` (1, 2, 3) are `A`,
`B` and `C`.
"""
function _add_connected!(W::Array{T, 3}, job::_TriplesJob{T}, c::Int, p::Int, q::Int, r::Int, order::NTuple{3, Int}) where {T}
    M = job.M[c]
    mul!(job.Mm[c], view(job.T4, :, :, p, q), view(job.Ivv, :, :, r))
    mul!(job.Mn[c], view(job.Tm, :, p, :), view(job.Ioo, :, :, q, r), -one(T), one(T))
    nv = size(W, 1)
    # The strides of `a`, `b` and `c` in `M`.
    sa, sb, sc = ntuple(x -> order[1] == x ? 1 : order[2] == x ? nv : nv^2, Val(3))
    n = 0
    for vc in 0:(nv - 1), vb in 0:(nv - 1)
        m = 1 + vb * sb + vc * sc
        for va in 0:(nv - 1)
            n += 1
            W[n] += M[m + va * sa]
        end
    end
    return nothing
end

"""
    _triple_energy!(job, (i, j, k), c) -> e

The contribution of the occupied triple `i ≥ j ≥ k`, not all equal, to E(T): `W_ijk^abc`, the six permutations of
[`_add_connected!`](@ref QuantumEngine.Correlation._add_connected!), then
`V = W + t_i^a (jb|kc) + t_j^b (ia|kc) + t_k^c (ia|jb)` and

    e = g/3 Σ_abc (4W^abc + W^bca + W^cab)(3V^abc − V^cba − V^bac − V^acb)/(ε_i + ε_j + ε_k − ε_a − ε_b − ε_c),

`g = 2` for three different orbitals and 1 when two are equal. It is the sum over the permutations of `(i, j, k)` of
`⅓ (4W^abc + W^bca + W^cab)(V^abc − V^cba)/D`: a permutation of the occupied indices permutes `a`, `b`, `c`, over which the sum runs.
"""
function _triple_energy!(job::_TriplesJob{T}, triple::NTuple{3, Int}, c::Int) where {T}
    i, j, k = triple
    W, V, G, t1 = job.W[c], job.M[c], job.G, job.t1
    fill!(W, zero(T))
    for order in ((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1))
        _add_connected!(W, job, c, triple[order[1]], triple[order[2]], triple[order[3]], order)
    end
    for x in axes(W, 3), b in axes(W, 2)
        gbc, tb, tc = G[b, j, x, k], t1[b, j], t1[x, k]
        for a in axes(W, 1)
            V[a, b, x] = W[a, b, x] + t1[a, i] * gbc + tb * G[a, i, x, k] + tc * G[a, i, b, j]
        end
    end
    e = zero(T)
    eijk = job.eo[i] + job.eo[j] + job.eo[k]
    for x in axes(W, 3), b in axes(W, 2)
        d = eijk - job.ev[b] - job.ev[x]
        for a in axes(W, 1)
            w = 4 * W[a, b, x] + W[b, x, a] + W[x, a, b]
            v = 3 * V[a, b, x] - V[x, b, a] - V[b, a, x] - V[a, x, b]
            e += w * v / (d - job.ev[a])
        end
    end
    g = i == j || j == k ? one(T) : T(2)
    return g * e / 3
end

"""
    ccsd_t(cc::CCSDResult, scf::SCFResult, mo::MOIntegrals; frozen::FrozenCore, nworkers = 1, memory_limit_bytes) -> E_T
    ccsd_t(t1::AbstractMatrix, t2::AbstractArray{T, 4}, scf::SCFResult, mo::MOIntegrals; …) -> E_T

The perturbative triples correction (T) of closed-shell CCSD, from the converged amplitudes of [`ccsd`](@ref) or from any `t1[a, i]` and
`t2[a, i, b, j]`, on the orbitals and integrals they were computed with. The total energy is `scf.energy + cc.E_corr + E_T`.

In spin orbitals `E_T = 1/36 Σ_ijkabc t(c) D [t(c) + t(d)]` with the connected and disconnected triples
`D t(c) = P(i/jk) P(a/bc) [Σ_e t_jk^ae ⟨ei||bc⟩ − Σ_m t_im^bc ⟨ma||jk⟩]` and `D t(d) = P(i/jk) P(a/bc) t_i^a ⟨jk||bc⟩` (Project 6 of the
Crawford group's programming projects, <https://github.com/CrawfordGroup/ProgrammingProjects>). The closed-shell
form sums over the occupied triples `i ≥ j ≥ k`; see [`_triple_energy!`](@ref QuantumEngine.Correlation._triple_energy!).
A triple takes twelve matrix products, `6 (nvir⁴ + nocc nvir³)` multiplications. The integrals `(db|kc)` are formed once, `nocc nvir³` numbers. With `nworkers = w > 1`
the triples run on `w` chunks, whose workers call BLAS, so the caller sets BLAS's own threads for that; the energies of the triples are added in
order, so the result does not depend on `w`.

Throws a `DimensionMismatch` for amplitudes that do not fit `mo`, an `ArgumentError` when the arrays need more than `memory_limit_bytes`, and the
errors of [`ccsd`](@ref) for its arguments.
"""
ccsd_t(cc::CCSDResult, scf::SCFResult, mo; frozen::FrozenCore, nworkers::Int = 1, memory_limit_bytes::Int = CORRELATION_MEMORY_LIMIT) =
    ccsd_t(cc.t1, cc.t2, scf, mo; frozen, nworkers, memory_limit_bytes)

function ccsd_t(
        t1::AbstractMatrix, t2::AbstractArray{<:Real, 4}, scf::SCFResult{RestrictedReference, 1, T}, mo::MOIntegrals{T}; frozen::FrozenCore,
        nworkers::Int = 1, memory_limit_bytes::Int = CORRELATION_MEMORY_LIMIT,
    ) where {T}
    _check_block(mo, scf.n_alpha, length(scf.mo_energies[1]), frozen)
    _check_workers(nworkers)
    nv, no, nq = _check_blocks(mo)
    (size(t1) == (nv, no) && size(t2) == (nv, no, nv, no)) ||
        throw(DimensionMismatch(@msg("correlation: singles of size ($(nv), $(no)) and doubles of size ($(nv), $(no), $(nv), $(no)) are needed")))
    o, v = Int128(no), Int128(nv)
    _check_bytes("the triples correction", sizeof(T) * (o * v^3 + 2 * o^3 * v + 3 * (o * v)^2 + 2 * nworkers * v^3), memory_limit_bytes)
    eo, ev = zeros(T, no), zeros(T, nv)
    _load_energies!(eo, ev, mo, scf.mo_energies[1], frozen)
    _check_gap(eo, ev)
    job = _triples_job(T, t1, t2, mo, eo, ev, nworkers)
    if nworkers == 1
        chunk!(job, 1, 1)
    else
        workers = ChunkWorkers{typeof(job)}(nworkers)
        try
            run_chunks!(workers, job, 1, nworkers)
        finally
            close(workers)
        end
    end
    E = zero(T)
    for e in job.e
        E += e
    end
    return E
end

ccsd_t(::AbstractMatrix, ::AbstractArray{<:Real, 4}, ::SCFResult{UnrestrictedReference}, mo; frozen::FrozenCore, kwargs...) =
    throw(NotImplemented("22 coupled-cluster extensions", "the triples correction of an unrestricted reference is requested"))

ccsd_t(::AbstractMatrix, ::AbstractArray{<:Real, 4}, ::SCFResult{RestrictedOpenReference}, mo; frozen::FrozenCore, kwargs...) =
    _no_restricted_open("the closed-shell triples correction")

# The integrals and the amplitudes in the orders of `_TriplesJob`:
#   (db|rc) = Σ_P vv[d, b, P] ov[c, r, P]    (nvir² × naux)(naux × nvir) for each r
#   (lq|rc) = Σ_P oo[l, q, P] ov[c, r, P]    (nocc² × naux)(naux × nvir) for each r, then permuted
#   (ia|jb) = Σ_P ov[a, i, P] ov[b, j, P]    (nvir nocc × naux)(naux × nvir nocc)
function _triples_job(::Type{T}, t1::AbstractMatrix, t2::AbstractArray{<:Real, 4}, mo::MOIntegrals{T}, eo::Vector{T}, ev::Vector{T}, nworkers::Int) where {T}
    nv, no, nq = size(mo.ov)
    t = Array{T, 4}(undef, nv, no, nv, no)
    copyto!(t, t2)
    T4 = permutedims(t, (1, 3, 2, 4))
    s = Matrix{T}(undef, nv, no)
    copyto!(s, t1)
    vv, oo, ovm = reshape(mo.vv, nv^2, nq), reshape(mo.oo, no^2, nq), reshape(mo.ov, nv * no, nq)
    Ivv, Q = Array{T, 3}(undef, nv, nv^2, no), Array{T, 4}(undef, no, no, nv, no)
    Im, Qm = reshape(Ivv, nv^2, nv, no), reshape(Q, no^2, nv, no)
    for r in 1:no
        ov = transpose(view(mo.ov, :, r, :))
        mul!(view(Im, :, :, r), vv, ov)
        mul!(view(Qm, :, :, r), oo, ov)
    end
    G = reshape(ovm * transpose(ovm), nv, no, nv, no)
    M = [zeros(T, nv, nv, nv) for _ in 1:nworkers]
    triples = [(i, j, k) for i in 1:no for j in 1:i for k in 1:j if !(i == j == k)]
    return _TriplesJob{T}(
        Ivv, permutedims(Q, (1, 3, 2, 4)), T4, reshape(T4, nv^2, no, no), G, s, eo, ev, M, [reshape(m, nv, nv^2) for m in M],
        [reshape(m, nv^2, nv) for m in M], [zeros(T, nv, nv, nv) for _ in 1:nworkers], triples, zeros(T, length(triples)), nworkers,
    )
end
