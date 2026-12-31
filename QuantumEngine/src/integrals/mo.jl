# Integral transform to the molecular-orbital basis: the density-fitted three-index tensor from an
# `RIContext`.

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

# Scratch of one auxiliary function: the unpacked `M[μ, ν] = (μν|C)` and `Y = M C2`.
struct _MOPairWork{T}
    M::Matrix{T}
    Y::Matrix{T}
    _MOPairWork{T}(nao::Int, n2::Int) where {T} = new{T}(zeros(T, nao, nao), zeros(T, nao, n2))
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
    ws = _MOPairWork{T}(nao, n2)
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
