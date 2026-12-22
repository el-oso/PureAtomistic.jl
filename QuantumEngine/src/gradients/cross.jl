# The two-electron gradient of a second density in the field of the SCF density, on every J/K path.

"""
    TwoElectronCrossWorkspace(builder, bs::BasisSet{T}, natom::Integer, nspin::Integer)

The buffers of [`two_electron_cross_gradient!`](@ref) for the J/K path of the Fock builder `builder` (an `HFBuilder`, an `RIBuilder` or a
`KSBuilder`) and results of `nspin` spin channels, beside those of its [`TwoElectronGradientWorkspace`](@ref): two densities per spin channel, one `natom × 3` matrix and, on a density-fitted path, the packed second density with its fit
vectors and, for a fitted exchange, two `nao × nocc × naux` arrays per spin channel.
"""
struct TwoElectronCrossWorkspace{T <: AbstractFloat}
    G::Matrix{T}
    D::NTuple{2, Matrix{T}}
    pp::Vector{T}
    gamma::Vector{T}
    d::Vector{T}
    Y::NTuple{2, Array{T, 3}}
    Ym::NTuple{2, Matrix{T}}
    Z::NTuple{2, Array{T, 3}}
    Zm::NTuple{2, Matrix{T}}
    X::Matrix{T}
end

function TwoElectronCrossWorkspace(builder::AbstractFockBuilder{T}, bs::BasisSet{T}, natom::Integer, nspin::Integer) where {T <: AbstractFloat}
    natom >= 0 || throw(ArgumentError(@msg("gradients: the atom count must be ≥ 0, got $(natom)")))
    nspin in 1:2 || throw(ArgumentError(@msg("gradients: a result has 1 or 2 spin channels, got $(nspin)")))
    n = bs.nao
    naux, npair, no = _cross_sizes(builder, n)
    y() = ntuple(σ -> zeros(T, n, σ <= nspin ? no : 0, naux), Val(2))
    Y, Z = y(), y()
    flat(A) = reshape(A, n * size(A, 2), naux)
    return TwoElectronCrossWorkspace{T}(
        zeros(T, Int(natom), 3), (zeros(T, n, n), zeros(T, n, n)), zeros(T, npair), zeros(T, naux), zeros(T, naux),
        Y, map(flat, Y), Z, map(flat, Z), zeros(T, n, no),
    )
end

# The auxiliary functions, the function pairs of a fitted Coulomb term and the occupied orbitals of a fitted exchange.
_cross_sizes(b::KSBuilder, n::Int) = _cross_sizes(b.hf, n)
_cross_sizes(::HFBuilder, n::Int) = (0, 0, 0)
_cross_sizes(b::RIBuilder, n::Int) =
    (b.path.aux.nao, b.path isa RIK ? 0 : n * (n + 1) ÷ 2, b.path isa RIJ ? 0 : size(b.Cs[1], 2))

"""
    cross_workspace_bytes(builder, bs::BasisSet, nspin::Integer) -> Int128

The bytes of the arrays of a [`TwoElectronCrossWorkspace`](@ref) that grow with the basis set.
"""
function cross_workspace_bytes(builder::AbstractFockBuilder{T}, bs::BasisSet, nspin::Integer) where {T}
    n = Int128(bs.nao)
    naux, npair, no = _cross_sizes(builder, bs.nao)
    return sizeof(T) * (2 * n^2 + npair + 2 * nspin * n * no * naux)
end

"""
    two_electron_cross_gradient!(G::AbstractMatrix{T}, ws::TwoElectronCrossWorkspace{T}, two::TwoElectronGradientWorkspace{T},
                                 scf::SCFResult, D::Tuple, a_x::Real) -> G

Add to `G` (`natom × 3`) the derivative of the two-electron integrals in the energy of the symmetric densities `D` in the field of the
density of `scf`, both fixed: `Σ_σ tr(D_σ G_σ^x[P])`, with `P` the density of `scf`, one entry of `D` per spin channel of `scf` (the total
density for a restricted result) and `G_σ[P] = J[P] − a_x K[P_σ]` (`J[P] − (a_x/2) K[P]` restricted) on the J/K path of `two`, the workspace of the
builder `ws` was made for.

With `Q[P]` the energy whose gradient [`two_electron_gradient!`](@ref) gives, this is the mixed term `Q[P + D] − Q[P] − Q[D]`:

- exact terms: `½ (Q[P + D] − Q[P − D])`, two passes of `eri_gradient_contract!`;
- fitted Coulomb: with `γ_A[P] = Σ P_μν (μν|A)` and `d = V⁺ γ`, the weights `P_μν d_A[D] + D_μν d_A[P]` of `(μν|A)^x` and
  `−½ (d[P] d[D]ᵀ + d[D] d[P]ᵀ)` of `(A|B)^x`;
- fitted exchange: with the occupied orbitals `C` of each channel (`P_σ = C Cᵀ`), `Y_A = B_A C` and `Z = Y V⁻`, the weights
  `−a_x [D Z_A Cᵀ + (D Z_A Cᵀ)ᵀ]` of `(μν|A)^x` and `a_x Σ_μi (Z_A)_μi (D Z_B)_μi` of `(A|B)^x`.

Overwrites the density and fit buffers of `two`. Allocates nothing. Throws a
`DimensionMismatch` for densities of another size or number, and the errors of the kernels.
"""
function two_electron_cross_gradient!(
        G::AbstractMatrix{T}, ws::TwoElectronCrossWorkspace{T}, two::TwoElectronGradientWorkspace{T}, scf::SCFResult{R, N, T}, D::NTuple{N, Matrix{T}}, a_x::Real,
    ) where {T <: AbstractFloat, R, N}
    n = size(ws.D[1], 1)
    for σ in 1:N
        (size(D[σ]) == (n, n) && size(scf.density[σ]) == (n, n)) ||
            throw(DimensionMismatch(@msg("gradients: the densities must be $(n) × $(n)")))
    end
    size(G) == size(ws.G) || throw(DimensionMismatch(@msg("gradients: G must be $(size(ws.G, 1)) × 3")))
    return _cross_gradient!(G, ws, two, two.path, scf, D, T(a_x))
end

function _cross_gradient!(G, ws, two, ::Union{PackedJK, DirectJK}, scf, D, a_x::T) where {T}
    return _exact_cross!(G, ws, two, scf, D, a_x, one(T))
end
function _cross_gradient!(G, ws, two, ::RIJ, scf, D, a_x::T) where {T}
    iszero(a_x) || _exact_cross!(G, ws, two, scf, D, a_x, zero(T))
    return _fitted_cross!(G, ws, two, scf, D, a_x, true, false)
end
_cross_gradient!(G, ws, two, ::RIJK, scf, D, a_x) = _fitted_cross!(G, ws, two, scf, D, a_x, true, !iszero(a_x))
function _cross_gradient!(G, ws, two, ::RIK, scf, D, a_x::T) where {T}
    _exact_cross!(G, ws, two, scf, D, zero(T), one(T))
    return iszero(a_x) ? G : _fitted_cross!(G, ws, two, scf, D, a_x, false, true)
end

function _exact_cross!(G::AbstractMatrix{T}, ws::TwoElectronCrossWorkspace{T}, two::TwoElectronGradientWorkspace{T}, scf::SCFResult{R, N}, D::NTuple{N, Matrix{T}}, exx::T, coulomb::T) where {T, R, N}
    for s in (one(T), -one(T))
        for σ in 1:N
            S, P, d = ws.D[σ], scf.density[σ], D[σ]
            for q in eachindex(S, P, d)
                S[q] = P[q] + s * d[q]
            end
        end
        fill!(ws.G, zero(T))
        eri_gradient_contract!(ws.G, two.exact, two.exact.eng, _channels(ws.D, scf.density); exx, coulomb)
        for (g, x) in zip(eachindex(G), ws.G)
            G[g] += s / 2 * x
        end
    end
    return G
end

# The leading entries of `D`, one per spin channel of the second argument.
_channels(D::NTuple{2, Matrix{T}}, ::NTuple{1, Any}) where {T} = (D[1],)
_channels(D::NTuple{2, Matrix{T}}, ::NTuple{2, Any}) where {T} = D

function _fitted_cross!(
        G::AbstractMatrix{T}, ws::TwoElectronCrossWorkspace{T}, two::TwoElectronGradientWorkspace{T}, scf::SCFResult{R, N}, D::NTuple{N, Matrix{T}}, a_x::T, do_j::Bool, do_k::Bool,
    ) where {T, R, N}
    ri = two.ri
    ctx = ri.ctx
    # `Cs Csᵀ` is the density of one spin channel, for a restricted result half the total.
    g = _channel_weight(scf.reference, T)[1]
    no = ntuple(σ -> do_k ? _scaled_orbitals!(ri.Cs[σ], scf.mo_coefficients[σ], scf.occupations[σ], g) : 0, Val(N))
    if do_j
        _pack_densities!(ri.pp, scf.density)
        _pack_densities!(ws.pp, D)
    end
    for b in eachindex(ri.blocks)
        B, cols = _block_columns(ri, b), ri.cols[b]
        if do_j
            mul!(view(ri.gamma, cols), transpose(B), ri.pp)
            mul!(view(ws.gamma, cols), transpose(B), ws.pp)
        end
        for σ in 1:N
            iszero(no[σ]) && continue
            for (k, A) in enumerate(cols)
                _unpack_pair_column!(ri.M, B, k)
                mul!(view(ws.Y[σ], :, :, A), ri.M, ri.Cs[σ])
            end
        end
    end
    Γ2 = ri.Gamma2
    fill!(Γ2, zero(T))
    if do_j
        _coulomb_fit!(ri.d, ri.t, ctx, ri.gamma)
        _coulomb_fit!(ws.d, ri.t, ctx, ws.gamma)
        for B in axes(Γ2, 2), A in axes(Γ2, 1)
            Γ2[A, B] = -(ri.d[A] * ws.d[B] + ws.d[A] * ri.d[B]) / 2
        end
    end
    do_k && mul!(ri.Vm, ctx.Vinvhalf, ctx.Vinvhalf)
    for σ in 1:N
        iszero(no[σ]) && continue
        mul!(ws.Zm[σ], ws.Ym[σ], ri.Vm)
        for A in axes(ws.Y[σ], 3)
            mul!(view(ws.Y[σ], :, :, A), D[σ], view(ws.Z[σ], :, :, A))
        end
        mul!(Γ2, transpose(ws.Zm[σ]), ws.Ym[σ], a_x, one(T))
    end
    for b in eachindex(ri.blocks)
        cols = ri.cols[b]
        Γ = view(ri.Gblk, :, 1:length(cols))
        fill!(Γ, zero(T))
        if do_j
            for (k, A) in enumerate(cols), p in eachindex(ri.pp, ws.pp)
                Γ[p, k] = ri.pp[p] * ws.d[A] + ws.pp[p] * ri.d[A]
            end
        end
        for σ in 1:N
            iszero(no[σ]) && continue
            for (k, A) in enumerate(cols)
                mul!(ri.M, view(ws.Y[σ], :, :, A), transpose(ri.Cs[σ]))
                _add_packed_weight!(view(Γ, :, k), ri.M, -2 * a_x)
            end
        end
        ri_three_center_gradient!(G, ri.three, ri.Gblk; shells = ri.blocks[b])
    end
    ri_two_center_gradient!(G, ctx, Γ2)
    return G
end

# d = V⁺ γ with `t` as scratch.
function _coulomb_fit!(d::Vector{T}, t::Vector{T}, ctx::RIContext{T}, γ::Vector{T}) where {T}
    mul!(t, transpose(ctx.metric_vectors), γ)
    for k in eachindex(t, ctx.inv_metric)
        t[k] *= ctx.inv_metric[k]
    end
    mul!(d, ctx.metric_vectors, t)
    return d
end

"""
    _add_packed_weight!(Γ, M, w) -> Γ

Add to the packed weight `Γ` of the function pairs `μ ≥ ν` the weight of `w Σ_μν M_μν (μν|A)`: `w (M_μν + M_νμ)` off the diagonal and
`w M_μμ` on it.
"""
function _add_packed_weight!(Γ::AbstractVector{T}, M::Matrix{T}, w::T) where {T}
    p = 0
    for μ in axes(M, 1), ν in 1:μ
        p += 1
        Γ[p] += w * (μ == ν ? M[μ, μ] : M[μ, ν] + M[ν, μ])
    end
    return Γ
end
