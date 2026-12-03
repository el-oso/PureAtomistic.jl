# Integral transforms to the molecular-orbital basis: the four-index `(ia|jb)` and `(ij|ab)` from
# the engine's ERIs, and the density-fitted three-index tensor from an `RIContext`.

"""
    mo_eri_ovov(eng::MDEngine{T}, Cocc::AbstractMatrix, Cvir::AbstractMatrix) -> Array{T,4}

The MO electron-repulsion integrals `out[i, a, j, b] = (ia|jb)
= Σ_{μνλσ} Cocc_μi Cvir_νa (μν|λσ) Cocc_λj Cvir_σb` of the occupied orbitals `Cocc`
(`nao × nocc`) and the virtual orbitals `Cvir` (`nao × nvir`), in `nocc × nvir × nocc × nvir`.

The cost is `O(nao⁵)`: shell pair by shell pair, each symmetry-unique shell quartet is computed
once with the engine's exponent and prefactor cuts, a quartet whose Schwarz product is below
`eng.thresholds.schwarz` counting as zero, and each of its integrals is added with its first index
transformed to the half-transformed store `H[i, λσ, ν] = Σ_μ Cocc_μi (μν|λσ)` over the pairs
`λ ≥ σ` (`nocc · nao² (nao + 1)/2 · sizeof(T)` bytes); the other three indices are transformed by
matrix products. The engine's serial workspace `eng.workspaces[1]` is
used, so the engine serves one such call at a time.

The result is indexed by orbital number, so `Cocc` and `Cvir` must be one-based
(`Base.require_one_based_indexing`, an `ArgumentError`); they are converted to `Matrix{T}` first.
Throws a `DimensionMismatch` for a matrix without `nao` rows.
"""
function mo_eri_ovov(eng::MDEngine{T}, Cocc::AbstractMatrix, Cvir::AbstractMatrix) where {T}
    Co, Cv = _mo_coefficients(T, eng.basis.nao, Cocc, "Cocc", Cvir, "Cvir")
    o, v = size(Co, 2), size(Cv, 2)
    # X[i + (κ − 1) o, a] = (ia|λσ), κ = pair_index(λ, σ).
    X = _mo_half(eng, Co, Cv)
    out = Array{T, 4}(undef, o, v, o, v)
    ws = _MOPairWork{T}(eng.basis.nao, o, v)
    for q in 1:v, p in 1:o
        Z = _mo_pair!(ws, X, p, q, o, Co, Cv)
        _store_ovov!(out, Z, p, q)
    end
    return out
end

# out[:, :, j, b] = Z, with Z[i, a] = (ia|jb) by the symmetry (ia|jb) = (jb|ia).
function _store_ovov!(out::Array{T, 4}, Z::Matrix{T}, p::Int, q::Int) where {T}
    for s in axes(Z, 2), r in axes(Z, 1)
        out[r, s, p, q] = Z[r, s]
    end
    return out
end

"""
    mo_eri_oovv(eng::MDEngine{T}, Cocc::AbstractMatrix, Cvir::AbstractMatrix) -> Array{T,4}

The MO electron-repulsion integrals `out[i, j, a, b] = (ij|ab)
= Σ_{μνλσ} Cocc_μi Cocc_νj (μν|λσ) Cvir_λa Cvir_σb` of the occupied orbitals `Cocc`
(`nao × nocc`) and the virtual orbitals `Cvir` (`nao × nvir`), in `nocc × nocc × nvir × nvir`.

The transform, its screens, store, workspace and argument checks are those of
[`mo_eri_ovov`](@ref); the pair `(i, j)` is transformed for `i ≥ j` only and copied to `(j, i)`,
since `(ij|ab) = (ji|ab)` for real orbitals.
"""
function mo_eri_oovv(eng::MDEngine{T}, Cocc::AbstractMatrix, Cvir::AbstractMatrix) where {T}
    Co, Cv = _mo_coefficients(T, eng.basis.nao, Cocc, "Cocc", Cvir, "Cvir")
    o, v = size(Co, 2), size(Cv, 2)
    # X[i + (κ − 1) o, j] = (ij|λσ), κ = pair_index(λ, σ).
    X = _mo_half(eng, Co, Co)
    out = Array{T, 4}(undef, o, o, v, v)
    ws = _MOPairWork{T}(eng.basis.nao, v, v)
    for q in 1:o, p in q:o
        Z = _mo_pair!(ws, X, p, q, o, Cv, Cv)
        _store_oovv!(out, Z, p, q)
    end
    return out
end

# out[i, j, :, :] = out[j, i, :, :] = Z, with Z[a, b] = (ij|ab).
function _store_oovv!(out::Array{T, 4}, Z::Matrix{T}, p::Int, q::Int) where {T}
    for s in axes(Z, 2), r in axes(Z, 1)
        z = Z[r, s]
        out[p, q, r, s] = z
        out[q, p, r, s] = z
    end
    return out
end

# The coefficient matrices as `Matrix{T}`, after the one-based and row-count checks.
function _mo_coefficients(::Type{T}, nao::Int, C1::AbstractMatrix, n1::String, C2::AbstractMatrix, n2::String) where {T}
    Base.require_one_based_indexing(C1, C2)
    _check_mo_rows(C1, n1, nao)
    _check_mo_rows(C2, n2, nao)
    return Matrix{T}(C1), Matrix{T}(C2)
end

function _check_mo_rows(C::AbstractMatrix, name::String, nao::Int)
    m, k = size(C)
    m == nao || throw(DimensionMismatch(@msg("integrals: $(name) is $(m)×$(k), the basis has $(nao) functions")))
    return nothing
end

# Scratch of one pair `(p, q)` of the last two quarter transforms: the unpacked `M[λ, σ]`,
# `Y = M C4` and `Z = C3ᵀ Y`.
struct _MOPairWork{T}
    M::Matrix{T}
    Y::Matrix{T}
    Z::Matrix{T}
    _MOPairWork{T}(nao::Int, n3::Int, n4::Int) where {T} = new{T}(zeros(T, nao, nao), zeros(T, nao, n4), zeros(T, n3, n4))
end

# Z[r, s] = Σ_λσ C3_λr C4_σs X[p + (κ − 1) n1, q], κ = pair_index(λ, σ), with `M` the symmetric
# matrix of column `q` of `X` at row offset `p`.
function _mo_pair!(ws::_MOPairWork{T}, X::Matrix{T}, p::Int, q::Int, n1::Int, C3::Matrix{T}, C4::Matrix{T}) where {T}
    M = ws.M
    κ = 0
    for λ in axes(M, 1), σ in 1:λ
        κ += 1
        x = X[p + (κ - 1) * n1, q]
        M[λ, σ] = x
        M[σ, λ] = x
    end
    mul!(ws.Y, M, C4)
    mul!(ws.Z, transpose(C3), ws.Y)
    return ws.Z
end

# The first two quarter transforms: X[p + (κ − 1) n1, q] = Σ_μν C1_μp C2_νq (μν|λσ) for every
# function pair κ = pair_index(λ, σ), λ ≥ σ, as an `(n1 · npairs) × n2` matrix, through the
# half-transformed store H[p, κ + (ν − 1) npairs] = Σ_μ C1_μp (μν|λσ).
function _mo_half(eng::MDEngine{T}, C1::Matrix{T}, C2::Matrix{T}) where {T}
    shells = eng.basis.shells
    nao = eng.basis.nao
    np = nao * (nao + 1) ÷ 2
    n1 = size(C1, 2)
    C1t = Matrix(transpose(C1))
    H = zeros(T, n1, np * nao)
    pd = eng.pairs
    Q = pd.Q
    th = eng.thresholds
    for a in eachindex(shells), b in 1:a
        bra = _PairSide(pd, pd.prim_range[pair_index(a, b)], shells[a].l, shells[b].l, false)
        for c in 1:a, d in 1:(c == a ? b : c)
            Q[a, b] * Q[c, d] < th.schwarz && continue
            ket = _PairSide(pd, pd.prim_range[pair_index(c, d)], shells[c].l, shells[d].l, false)
            _md_block!(eng.workspaces[1], bra, ket, th, eng.boys)
            _mo_scatter!(H, C1t, eng, a, b, c, d)
        end
    end
    return reshape(H, n1 * np, nao) * C2
end

# Adds the integrals of the shell quartet `(ab|cd)` in `eng.workspaces[1].block` to `H`. Each
# integral `x = (μν|λσ)` with `μ ≥ ν`, `λ ≥ σ` and, within one shell pair, `pair_index(μ, ν) ≥
# pair_index(λ, σ)` is added once for each ordered index pair it stands for: to the packed ket
# `κ = pair_index(λ, σ)` as `(μν|κ)` and `(νμ|κ)`, and to `pair_index(μ, ν)` as `(λσ|..)` and
# `(σλ|..)`, without repeating a term when two of these coincide. Each value is
# `eri_shell_quartet!`'s, the same products in the same order.
function _mo_scatter!(H::Matrix{T}, C1t::Matrix{T}, eng::MDEngine{T}, a::Int, b::Int, c::Int, d::Int) where {T}
    shells = eng.basis.shells
    np = size(H, 2) ÷ eng.basis.nao
    cs = eng.pairs.comp_scale
    block = eng.workspaces[1].block
    sa, sb, sc, sd = shells[a], shells[b], shells[c], shells[d]
    na, nb, nc, nd = ncart(sa.l), ncart(sb.l), ncart(sc.l), ncart(sd.l)
    oa, ob, oc, od = sa.ao_offset, sb.ao_offset, sc.ao_offset, sd.ao_offset
    same = a == c && b == d
    for l in 1:nd, k in 1:nc
        λ, σ = oc + k, od + l
        λ >= σ || continue
        κ2 = pair_index(λ, σ)
        skl = cs[λ] * cs[σ]
        for j in 1:nb, i in 1:na
            μ, ν = oa + i, ob + j
            μ >= ν || continue
            κ1 = pair_index(μ, ν)
            (same && κ1 < κ2) && continue
            x = block[i + (j - 1) * na, k + (l - 1) * nc] * ((cs[μ] * cs[ν]) * skl)
            _mo_axpy!(H, κ2 + (ν - 1) * np, x, C1t, μ)
            μ == ν || _mo_axpy!(H, κ2 + (μ - 1) * np, x, C1t, ν)
            if κ1 != κ2
                _mo_axpy!(H, κ1 + (σ - 1) * np, x, C1t, λ)
                λ == σ || _mo_axpy!(H, κ1 + (λ - 1) * np, x, C1t, σ)
            end
        end
    end
    return nothing
end

# H[:, col] += x C1t[:, μ].
function _mo_axpy!(H::Matrix{T}, col::Int, x::T, C1t::Matrix{T}, μ::Int) where {T}
    for p in axes(H, 1)
        H[p, col] += x * C1t[p, μ]
    end
    return nothing
end

"""
    ri_mo_tensor(ctx::RIContext{T}, C1::AbstractMatrix, C2::AbstractMatrix) -> Array{T,3}

The density-fitted MO tensor `out[p, q, A] = Σ_C (Σ_μν (μν|C) C1_μp C2_νq) V^{-1/2}_{CA}` of the
orbitals `C1` (`nao × n1`) and `C2` (`nao × n2`), in `n1 × n2 × naux`, with the context's
`Vinvhalf` (`λ^{-1/2}` on the eigenvalues of the metric above [`RI_INVSQRT_CUTOFF`](@ref)), so
that `(pq|rs) ≈ Σ_A out[p, q, A] out[r, s, A]`.

For each auxiliary function the symmetric matrix `(μν|C)` is taken from the in-core `B`, or, for a
direct context, from the three-center integrals computed one auxiliary shell at a time on the
calling task, and is transformed by two matrix products; the metric is applied by one more. The
cost is `O(naux · nao² · n2 + naux² · n1 · n2)`.

The result is indexed by orbital number, so `C1` and `C2` must be one-based
(`Base.require_one_based_indexing`, an `ArgumentError`); they are converted to `Matrix{T}` first.
Throws a `DimensionMismatch` for a matrix without `nao` rows, and an `ArgumentError` while
another call runs on `ctx`.
"""
function ri_mo_tensor(ctx::RIContext{T}, C1::AbstractMatrix, C2::AbstractMatrix) where {T}
    eng, aux = ctx.eng, ctx.aux
    nao, naux = eng.basis.nao, aux.nao
    A1, A2 = _mo_coefficients(T, nao, C1, "C1", C2, "C2")
    n1, n2 = size(A1, 2), size(A2, 2)
    # R[p, q, C] = Σ_μν (μν|C) C1_μp C2_νq.
    R = Array{T, 3}(undef, n1, n2, naux)
    ws = _MOPairWork{T}(nao, n1, n2)
    _acquire_ri!(ctx)
    try
        if ctx.in_core
            for C in 1:naux
                _unpack_column!(ws.M, ctx.B, C)
                _ri_mo_column!(R, ws, C, A1, A2)
            end
        else
            S = ctx.S[1]
            for s in eachindex(aux.shells)
                sc = aux.shells[s]
                _three_center_shell!(S, ctx.eris[1], eng, aux, s, -sc.ao_offset)
                for k in 1:ncart(sc.l)
                    _unpack_column!(ws.M, S, k)
                    _ri_mo_column!(R, ws, sc.ao_offset + k, A1, A2)
                end
            end
        end
    finally
        _release_ri!(ctx)
    end
    out = Array{T, 3}(undef, n1, n2, naux)
    mul!(reshape(out, n1 * n2, naux), reshape(R, n1 * n2, naux), ctx.Vinvhalf)
    return out
end

# R[:, :, C] = C1ᵀ M C2 with `M = ws.M`.
function _ri_mo_column!(R::Array{T, 3}, ws::_MOPairWork{T}, C::Int, C1::Matrix{T}, C2::Matrix{T}) where {T}
    mul!(ws.Y, ws.M, C2)
    mul!(view(R, :, :, C), transpose(C1), ws.Y)
    return R
end
