# Spin-flip excitations in the Tamm–Dancoff approximation: from the α occupied to the β virtual orbitals of a
# high-spin reference, A_ia,jb = δ_ij δ_ab (ε_a^β − ε_i^α) − c_x (ij|ab). The collinear kernel of a functional
# vanishes between them, so exact exchange alone couples the pairs.

# The spin-flip matrix as an operator on trial vectors, the `n_v^β × n_o^α` amplitudes in column-major order. The
# exchange of the general density `C_v^β X C_o^αᵀ` is that of its symmetric and its antisymmetric part.
struct _SpinFlipOperator{T <: AbstractFloat, B <: Union{HFBuilder{T}, RIBuilder{T}}, S, W}
    builder::B
    src::S
    jkr::W
    cx::T
    Co::Matrix{T}
    Cv::Matrix{T}
    diagonal::Vector{T}
    D::Array{T, 3}
    H::Array{T, 3}
    J::Array{T, 3}
    K::Array{T, 3}
    X::Matrix{T}
    Y::Matrix{T}
end

# The Hartree–Fock part of a builder, which holds its J and K.
_exchange_builder(b::Union{HFBuilder, RIBuilder}) = b
_exchange_builder(b::KSBuilder) = _exchange_builder(b.hf)
_exchange_builder(b::SolvationBuilder) = _exchange_builder(b.inner)

function _spin_flip_operator(scf::SCFResult{UnrestrictedReference, 2, T}, b::B, cx::T, nmax::Int, nworkers::Int, memory_limit_bytes::Int) where {T, B <: Union{HFBuilder{T}, RIBuilder{T}}}
    _check_response_context(b)
    Co, Cv = _occupied(scf, 1), _virtual(scf, 2)
    n, no, nv = size(Co, 1), size(Co, 2), size(Cv, 2)
    εo, εv = scf.mo_energies[1][findall(!iszero, scf.occupations[1])], scf.mo_energies[2][findall(iszero, scf.occupations[2])]
    src = _response_source(b)
    per = (4 + (isnothing(src) ? 0 : 2nworkers + 1)) * n * n * sizeof(T)
    block = min(nmax, memory_limit_bytes ÷ per)
    block >= 1 || throw(ArgumentError(@msg("response: spin flip needs $(per) bytes for one vector, above memory_limit_bytes = $(memory_limit_bytes)")))
    jkr = _response_jk_workspace(b, src, n, block, nworkers)
    A() = zeros(T, n, n, block)
    return _SpinFlipOperator{T, B, typeof(src), typeof(jkr)}(
        b, src, jkr, cx, Co, Cv, vec(T[a - i for a in εv, i in εo]), A(), A(), A(), A(), zeros(T, nv, no), zeros(T, n, no),
    )
end

Base.close(op::_SpinFlipOperator) = (isnothing(op.jkr) || close(op.jkr); nothing)

# K of the general densities `op.D[:, :, 1:nd]` into `op.K`, by the builder's path.
function _flip_exchange!(op::_SpinFlipOperator, b::RIBuilder{T, <:Union{RIJK, RIK}}, nd::Int) where {T}
    ri_exchange_density!(view(op.K, :, :, 1:nd), b.ctx, view(op.D, :, :, 1:nd))
    return nothing
end
function _flip_exchange!(op::_SpinFlipOperator, ::Union{HFBuilder{T}, RIBuilder{T, <:RIJ}}, nd::Int) where {T}
    D, H, J, K = op.D, op.H, op.J, op.K
    for k in 1:nd, j in axes(D, 2), i in axes(D, 1)
        H[i, j, k] = (D[i, j, k] + D[j, i, k]) / 2
    end
    Hv, Jv = view(H, :, :, 1:nd), view(J, :, :, 1:nd)
    jk_response!(Jv, view(K, :, :, 1:nd), op.jkr, op.src, Hv)
    # The symmetric densities are read no more; their array takes the antisymmetric part of K.
    jk_response!(Jv, Hv, op.jkr, op.src, view(D, :, :, 1:nd); antisymmetric = true)
    for k in 1:nd, j in axes(K, 2), i in axes(K, 1)
        K[i, j, k] += H[i, j, k]
    end
    return nothing
end

function SCF.products!(AV::AbstractMatrix, op::_SpinFlipOperator{T}, V::AbstractMatrix) where {T}
    Base.require_one_based_indexing(AV, V)
    X, Y, d, block = op.X, op.Y, op.diagonal, size(op.D, 3)
    for c0 in 0:block:(size(V, 2) - 1)
        nd = min(block, size(V, 2) - c0)
        for k in 1:nd
            for j in eachindex(X)
                X[j] = V[j, c0 + k]
            end
            mul!(Y, op.Cv, X)
            mul!(view(op.D, :, :, k), Y, transpose(op.Co))
        end
        iszero(op.cx) || _flip_exchange!(op, op.builder, nd)
        for k in 1:nd
            if iszero(op.cx)
                fill!(X, zero(T))
            else
                mul!(Y, view(op.K, :, :, k), op.Co)
                mul!(X, transpose(op.Cv), Y)
            end
            for j in eachindex(X, d)
                AV[j, c0 + k] = d[j] * V[j, c0 + k] - op.cx * X[j]
            end
        end
    end
    return AV
end

@noinline _spin_flip_reference() =
    throw(ArgumentError("response: spin-flip excitations take an unrestricted result with more α than β electrons"))

_spin_flip(::SCFResult, builder, options, nworkers::Int, memory_limit_bytes::Int, logger) = _spin_flip_reference()

# The spin-flip states of `tddft`.
function _spin_flip(
        scf::SCFResult{UnrestrictedReference, 2, T}, builder::AbstractFockBuilder{T}, options::TDOptions{T}, nworkers::Int,
        memory_limit_bytes::Int, logger::Logger,
    ) where {T}
    _check_term(_xc_term(builder))
    scf.n_alpha > scf.n_beta || _spin_flip_reference()
    cx = isnothing(options.spin_flip_exchange) ? T(exact_exchange(builder)) : options.spin_flip_exchange
    iszero(cx) && isnothing(options.spin_flip_exchange) && throw(
        ArgumentError("response: the functional has no exact exchange and its collinear kernel does not couple spin-flip excitations; give the fraction as spin_flip_exchange")
    )
    m = count(!iszero, scf.occupations[1]) * count(iszero, scf.occupations[2])
    n, nroots, dense = _state_counts(options, m, logger)
    iszero(m) && return Excitation{T, 2}[]
    dense && _check_dense(T, m, 3, memory_limit_bytes)
    op = _spin_flip_operator(scf, _exchange_builder(builder), cx, min(m, nroots + 6), nworkers, memory_limit_bytes)
    ω, X, _ = try
        _lowest_states(op, nroots, dense, options)
    finally
        close(op)
    end
    _warn_degenerate(ω, n, options, logger)
    shape = size(op.X)
    none = zeros(T, 0, 0)
    return [Excitation{T, 2}(ω[k], (reshape(X[:, k], shape), none), nothing, zero(T), zero(T), zero(SVector{3, T}), :spin_flip) for k in 1:n]
end

"""
    spin_square(exc::Excitation, scf::SCFResult, S::AbstractMatrix) -> T

The expectation value `⟨S²⟩` of the spin-flip state `exc` of the unrestricted result `scf`, with the overlap matrix `S` of
the basis functions. With `M = (N_α − N_β)/2 − 1` and `s_pq = ⟨p^α|q^β⟩`,

    ⟨S²⟩ = M(M + 1) + (Σ_ia X_ai s_ia)² + Σ_ib (Σ_a X_ai s_ba)² + Σ_ja (Σ_i X_ai s_ij)² + ‖X‖² Σ_bj s_bj²,

`M(M + 1)` and the squared norm of `S₊` on the state: the four sums run over the determinants it reaches, the reference, the
α and the β single excitations and the doubles (`i`, `b` occupied and virtual α orbitals, `j`, `a` occupied and virtual β
orbitals). It does not depend on the signs of the orbitals. Throws an `ArgumentError` for a state that is not a spin-flip state and a
`DimensionMismatch` for an `S` of another size.
"""
function spin_square(exc::Excitation{T, 2}, scf::SCFResult{UnrestrictedReference, 2, T}, S::AbstractMatrix) where {T}
    exc.spin === :spin_flip || throw(ArgumentError(@msg("response: spin_square takes a spin-flip state, got a :$(exc.spin) state")))
    n = size(scf.mo_coefficients[1], 1)
    size(S) == (n, n) || throw(DimensionMismatch(@msg("response: the overlap matrix is $(size(S, 1))×$(size(S, 2)), the result has $(n) basis functions")))
    X = exc.amplitudes_X[1]
    Oα, Vα, Oβ, Vβ = _occupied(scf, 1), _virtual(scf, 1), _occupied(scf, 2), _virtual(scf, 2)
    s_oo, s_ov = transpose(Oα) * S * Oβ, transpose(Oα) * S * Vβ
    s_vo, s_vv = transpose(Vα) * S * Oβ, transpose(Vα) * S * Vβ
    M = T(scf.n_alpha - scf.n_beta) / 2 - 1
    return M * (M + 1) + dot(transpose(X), s_ov)^2 + sum(abs2, s_vv * X) + sum(abs2, X * s_oo) + sum(abs2, X) * sum(abs2, s_vo)
end
