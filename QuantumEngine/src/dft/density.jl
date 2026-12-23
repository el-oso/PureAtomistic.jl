# The electron density, its gradient and the kinetic-energy density on a batch of grid points.

# The block of `P` over the AOs in use by `b`, `P[idx, idx]`, copied into `b.P` through the axes of
# `P`, so that a view or an offset array gives the arithmetic of an `Array`.
function _gather_density_matrix!(b::AOBatch{T}, P::AbstractMatrix) where {T}
    nao = size(b.φ, 1)
    (size(P, 1) == nao && size(P, 2) == nao) ||
        throw(DimensionMismatch(@msg("dft: the density matrix must be $nao × $nao, got $(size(P, 1)) × $(size(P, 2))")))
    o1 = first(axes(P, 1)) - 1
    o2 = first(axes(P, 2)) - 1
    for j in 1:b.nφ
        cj = o2 + b.idx[j]
        for i in 1:b.nφ
            b.P[i, j] = P[o1 + b.idx[i], cj]
        end
    end
    return nothing
end

function _check_gradients(b::AOBatch, name::String)
    b.derivatives >= 1 ||
        throw(ArgumentError(@msg("dft: $name needs the AO gradients, but the batch was built with derivatives = $(b.derivatives)")))
    return nothing
end

# `X = P φ` for the AOs and points in use.
function _apply_density_matrix!(b::AOBatch{T}, φ::AbstractMatrix{T}) where {T}
    m = b.nφ
    mul!(view(b.X, 1:m, 1:b.npts), view(b.P, 1:m, 1:m), φ)
    return nothing
end

# ρ[p] = Σ_μ φ[μ,p] X[μ,p] and g[:, p] = 2 Σ_μ ∇φ[μ,p,:] X[μ,p] for the points in use; `X = P φ` is
# the batch's own unless given.
_density_pass!(ρ::AbstractVector{T}, g::AbstractMatrix{T}, b::AOBatch{T}) where {T} = _density_pass!(ρ, g, b, b.X)
function _density_pass!(ρ::AbstractVector{T}, g::AbstractMatrix{T}, b::AOBatch{T}, X::Matrix{T}) where {T}
    m = b.nφ
    for p in 1:b.npts
        s = zero(T)
        gx = zero(T)
        gy = zero(T)
        gz = zero(T)
        for μ in 1:m
            x = X[μ, p]
            s += b.φ[μ, p] * x
            gx += b.∇φ[μ, p, 1] * x
            gy += b.∇φ[μ, p, 2] * x
            gz += b.∇φ[μ, p, 3] * x
        end
        ρ[p] = s
        g[1, p] = 2gx
        g[2, p] = 2gy
        g[3, p] = 2gz
    end
    return nothing
end

# Σ_μν |P_μν| |u_μ| |u_ν| for the column `p` of `u`, the scale of the rounding error of the sums.
function _abs_form(b::AOBatch{T}, u::AbstractMatrix{T}, p::Int) where {T}
    s = zero(T)
    for ν in 1:b.nφ
        t = zero(T)
        for μ in 1:b.nφ
            t += abs(b.P[μ, ν]) * abs(u[μ, p])
        end
        s += t * abs(u[ν, p])
    end
    return s
end

# Σ_μν |P_μν| |∇φ_μ,c| |∇φ_ν,c| summed over c, for the point `p`.
function _abs_form_gradient(b::AOBatch{T}, p::Int) where {T}
    s = zero(T)
    for c in 1:3
        for ν in 1:b.nφ
            t = zero(T)
            for μ in 1:b.nφ
                t += abs(b.P[μ, ν]) * abs(b.∇φ[μ, p, c])
            end
            s += t * abs(b.∇φ[ν, p, c])
        end
    end
    return s
end

# The sum of the absolute values of the terms of ρ, or of τ, at the point `p`.
_rounding_scale(b::AOBatch, ::Val{:density}, p::Int) = _abs_form(b, b.φ, p)
_rounding_scale(b::AOBatch, ::Val{:tau}, p::Int) = _abs_form_gradient(b, p) / 2

# The quantity named in the error for spin `s` (0 for the restricted vector).
_what(::Val{:density}, s::Int) = iszero(s) ? "density" : isone(s) ? "α density" : "β density"
_what(::Val{:tau}, s::Int) = iszero(s) ? "kinetic-energy density" : isone(s) ? "α kinetic-energy density" : "β kinetic-energy density"

# A value that is negative by no more than the rounding error of its sum, `16 nφ eps(T)` times the
# sum of the absolute values of its terms, is 0; a more negative one is not a rounding error.
function _clip_negative!(v::AbstractVector{T}, b::AOBatch{T}, scale::Val) where {T}
    for p in 1:b.npts
        x = v[p]
        if x < zero(T)
            bound = 16 * b.nφ * eps(T) * _rounding_scale(b, scale, p)
            if -x > bound
                throw(NumericalError(@msg("dft: $(_what(scale, 0)) $(Float64(x)) at grid point $(b.point_index[p]) is negative beyond the rounding bound $(Float64(bound))")))
            end
            v[p] = zero(T)
        end
    end
    return nothing
end

function _clip_negative!(v::AbstractMatrix{T}, s::Int, b::AOBatch{T}, scale::Val) where {T}
    for p in 1:b.npts
        x = v[s, p]
        if x < zero(T)
            bound = 16 * b.nφ * eps(T) * _rounding_scale(b, scale, p)
            if -x > bound
                throw(NumericalError(@msg("dft: $(_what(scale, s)) $(Float64(x)) at grid point $(b.point_index[p]) is negative beyond the rounding bound $(Float64(bound))")))
            end
            v[s, p] = zero(T)
        end
    end
    return nothing
end

# The density and its gradient of spin `s` of the polarized layout.
function _spin_density!(b::AOBatch{T}, P::AbstractMatrix, s::Int) where {T}
    _gather_density_matrix!(b, P)
    _apply_density_matrix!(b, ao_values(b))
    _density_pass!(view(b.ρs, s, :), view(b.gρs, :, s, :), b)
    _clip_negative!(b.ρs, s, b, Val(:density))
    return nothing
end

# τ of spin `s` of the polarized layout.
function _spin_tau!(b::AOBatch{T}, P::AbstractMatrix, s::Int) where {T}
    _gather_density_matrix!(b, P)
    _tau_pass!(view(b.τs, s, :), b)
    _clip_negative!(b.τs, s, b, Val(:tau))
    return nothing
end

"""
    density!(batch, P) -> batch
    density!(batch, Pα, Pβ) -> batch

The density ρ, its gradient and σ = |∇ρ|² at the points of `batch`, which [`evaluate_aos!`](@ref)
has filled with the AOs and their gradients. `P` is the density matrix over all AOs of the basis,
`ρ = Σ_μν P_μν φ_μ φ_ν`, and the restricted method fills the vectors `batch.ρ` and `batch.σ` and
the gradient `batch.gρ` (`3 × n`); the polarized method takes the spin densities and fills the
`2 × n` matrix `batch.ρs`, the `3 × n` matrix `batch.σs` in the order (αα, αβ, ββ), the spin
gradients `batch.gρs[:, spin, :]` and, with it, PureXC's polarized layout. Read the blocks in use
with [`batch_rho`](@ref), [`batch_sigma`](@ref) and [`batch_gradient`](@ref).

A negative density by no more than `16 nφ eps(T) Σ|P_μν φ_μ φ_ν|` is the rounding of a sum of
cancelling terms and is set to 0; a more negative one throws a `NumericalError` naming the grid
point. A density is never raised to a floor.
"""
function density!(b::AOBatch{T}, P::AbstractMatrix) where {T}
    _check_gradients(b, "density!")
    _gather_density_matrix!(b, P)
    _apply_density_matrix!(b, ao_values(b))
    _density_pass!(b.ρ, b.gρ, b)
    _clip_negative!(b.ρ, b, Val(:density))
    _sigma!(b)
    return b
end

# σ = |∇ρ|² from the gradient in the batch.
@inline function _sigma!(b::AOBatch)
    for p in 1:b.npts
        b.σ[p] = b.gρ[1, p]^2 + b.gρ[2, p]^2 + b.gρ[3, p]^2
    end
    return nothing
end

function density!(b::AOBatch{T}, Pα::AbstractMatrix, Pβ::AbstractMatrix) where {T}
    _check_gradients(b, "density!")
    _spin_density!(b, Pα, 1)
    _spin_density!(b, Pβ, 2)
    _spin_sigma!(b)
    return b
end

# σ of the polarized layout from the spin gradients in the batch.
@inline function _spin_sigma!(b::AOBatch{T}) where {T}
    for p in 1:b.npts
        b.σs[1, p] = b.gρs[1, 1, p]^2 + b.gρs[2, 1, p]^2 + b.gρs[3, 1, p]^2
        b.σs[2, p] = b.gρs[1, 1, p] * b.gρs[1, 2, p] + b.gρs[2, 1, p] * b.gρs[2, 2, p] + b.gρs[3, 1, p] * b.gρs[3, 2, p]
        b.σs[3, p] = b.gρs[1, 2, p]^2 + b.gρs[2, 2, p]^2 + b.gρs[3, 2, p]^2
        # σαβ lies within √(σαα σββ) in exact arithmetic; where the squares underflow and the product
        # does not, it must not exceed it (PureXC refuses a σαβ above the bound by more than 8 eps).
        bound = sqrt(b.σs[1, p]) * sqrt(b.σs[3, p]) * (1 + 8 * eps(T))
        b.σs[2, p] = clamp(b.σs[2, p], -bound, bound)
    end
    return nothing
end

# τ[p] = ½ Σ_c Σ_μ ∇φ[μ,p,c] (P ∇φ_c)[μ,p] for the points in use.
function _tau_pass!(τ::AbstractVector{T}, b::AOBatch{T}) where {T}
    for p in 1:b.npts
        τ[p] = zero(T)
    end
    for c in 1:3
        _apply_density_matrix!(b, ao_gradient(b, c))
        for p in 1:b.npts
            s = zero(T)
            for μ in 1:b.nφ
                s += b.∇φ[μ, p, c] * b.X[μ, p]
            end
            τ[p] += s / 2
        end
    end
    return nothing
end

"""
    kinetic_energy_density!(batch, P) -> batch
    kinetic_energy_density!(batch, Pα, Pβ) -> batch

The kinetic-energy density `τ = ½ Σ_μν P_μν ∇φ_μ · ∇φ_ν` (PureXC's convention: ½ Σ_i |∇ψ_i|² of the
occupied orbitals) at the points of `batch`, in the vector `batch.τ`, or for the polarized method
the `2 × n` matrix `batch.τs` of (α, β). Read it with [`batch_tau`](@ref). The rounding rule of
[`density!`](@ref) applies to τ with the sum `½ Σ_c Σ_μν |P_μν| |∂_c φ_μ| |∂_c φ_ν|`.
"""
function kinetic_energy_density!(b::AOBatch{T}, P::AbstractMatrix) where {T}
    _check_gradients(b, "kinetic_energy_density!")
    _gather_density_matrix!(b, P)
    _tau_pass!(b.τ, b)
    _clip_negative!(b.τ, b, Val(:tau))
    return b
end

function kinetic_energy_density!(b::AOBatch{T}, Pα::AbstractMatrix, Pβ::AbstractMatrix) where {T}
    _check_gradients(b, "kinetic_energy_density!")
    _spin_tau!(b, Pα, 1)
    _spin_tau!(b, Pβ, 2)
    return b
end

# ρ[p] = Σ_μ φ[μ,p] X[μ,p] for the points in use: the density alone, by the arithmetic of `_density_pass!`.
function _value_pass!(ρ::AbstractVector{T}, b::AOBatch{T}) where {T}
    for p in 1:b.npts
        s = zero(T)
        for μ in 1:b.nφ
            s += b.φ[μ, p] * b.X[μ, p]
        end
        ρ[p] = s
    end
    return nothing
end

# With `X = P φ` in `b.X`, the second derivatives of ρ into the columns of `H` (order of `ao_hessian`)
# and τ, whose products `P ∂_cφ` the Hessian needs too, by the arithmetic of `_tau_pass!`.
function _hessian_pass!(H::AbstractMatrix{T}, τ::AbstractVector{T}, b::AOBatch{T}) where {T}
    for p in 1:b.npts
        τ[p] = zero(T)
        for k in 1:6
            s = zero(T)
            for μ in 1:b.nφ
                s += b.∇∇φ[μ, p, k] * b.X[μ, p]
            end
            H[k, p] = 2s
        end
    end
    for c in 1:3
        _apply_density_matrix!(b, ao_gradient(b, c))
        for p in 1:b.npts, d in c:3
            s = zero(T)
            for μ in 1:b.nφ
                s += b.∇φ[μ, p, d] * b.X[μ, p]
            end
            # The component (c, d) in the order xx, xy, xz, yy, yz, zz.
            H[(c - 1) * (6 - c) ÷ 2 + d, p] += 2s
            d == c && (τ[p] += s / 2)
        end
    end
    return nothing
end

"""
    density_fields!(H, batch, P, tau::Bool) -> batch

The density of the symmetric matrix `P` and its derivatives at the points of `batch`, which
[`evaluate_aos!`](@ref) has filled with every derivative the batch was built for, from one gathered
density matrix: ρ into `batch.ρ`; for `derivatives ≥ 1` ∇ρ into `batch.gρ`; for `derivatives = 2` the
second derivatives into the first columns of `H` (see [`density_hessian!`](@ref)); with `tau`, which
needs `derivatives ≥ 1`, τ into `batch.τ`. The values are those of [`density!`](@ref) and
[`kinetic_energy_density!`](@ref), with their rounding rules. `H` is not used for `derivatives < 2`, and
`batch.σ` is not set.
"""
function density_fields!(H::AbstractMatrix{T}, b::AOBatch{T}, P::AbstractMatrix, tau::Bool) where {T}
    tau && _check_gradients(b, "density_fields! with τ")
    if b.derivatives == 2
        Base.require_one_based_indexing(H)
        (size(H, 1) == 6 && size(H, 2) >= b.npts) ||
            throw(DimensionMismatch(@msg("dft: the density Hessian needs a 6 × $(b.npts) matrix, got $(size(H, 1)) × $(size(H, 2))")))
    end
    _gather_density_matrix!(b, P)
    _apply_density_matrix!(b, ao_values(b))
    if b.derivatives == 0
        _value_pass!(b.ρ, b)
    else
        _density_pass!(b.ρ, b.gρ, b)
    end
    _clip_negative!(b.ρ, b, Val(:density))
    if b.derivatives == 2
        _hessian_pass!(H, b.τ, b)
    elseif tau
        _tau_pass!(b.τ, b)
    end
    tau && _clip_negative!(b.τ, b, Val(:tau))
    return b
end

"""
    density_hessian!(H, batch, P) -> H

The second derivatives of the density of the symmetric matrix `P` at the points of `batch`, built with
`derivatives = 2` and filled by [`evaluate_aos!`](@ref): `H[k, p]` for the point `p` and `k` = 1 to 6
for xx, xy, xz, yy, yz, zz (the order of [`ao_hessian`](@ref)),
`2 Σ_μ (Pφ)_μ ∂²φ_μ + 2 Σ_μν ∂φ_μ P_μν ∂φ_ν`. The batch holds ρ, ∇ρ and τ afterwards, as
[`density_fields!`](@ref) leaves them.
"""
function density_hessian!(H::AbstractMatrix{T}, b::AOBatch{T}, P::AbstractMatrix) where {T}
    b.derivatives == 2 ||
        throw(ArgumentError(@msg("dft: density_hessian! needs the second AO derivatives, but the batch was built with derivatives = $(b.derivatives)")))
    density_fields!(H, b, P, true)
    return H
end

"""
    batch_rho(batch, Val(1)) -> SubArray
    batch_rho(batch, Val(2)) -> SubArray

The density of the `npts` points in use: the vector of the restricted method, or PureXC's `2 × n`
(α, β) matrix of the polarized one. `batch_sigma` is σ (`n` or `3 × n`), `batch_tau` is τ (`n` or
`2 × n`) and `batch_gradient` is ∇ρ (`3 × n`, or `3 × 2 × n`).
"""
batch_rho(b::AOBatch, ::Val{1}) = view(b.ρ, 1:b.npts)
batch_rho(b::AOBatch, ::Val{2}) = view(b.ρs, :, 1:b.npts)

"""
    batch_sigma(batch, Val(k))

σ = |∇ρ|² of the points in use, see [`batch_rho`](@ref).
"""
batch_sigma(b::AOBatch, ::Val{1}) = view(b.σ, 1:b.npts)
batch_sigma(b::AOBatch, ::Val{2}) = view(b.σs, :, 1:b.npts)

"""
    batch_tau(batch, Val(k))

τ of the points in use, see [`batch_rho`](@ref).
"""
batch_tau(b::AOBatch, ::Val{1}) = view(b.τ, 1:b.npts)
batch_tau(b::AOBatch, ::Val{2}) = view(b.τs, :, 1:b.npts)

"""
    batch_gradient(batch, Val(k))

∇ρ of the points in use, see [`batch_rho`](@ref).
"""
batch_gradient(b::AOBatch, ::Val{1}) = view(b.gρ, :, 1:b.npts)
batch_gradient(b::AOBatch, ::Val{2}) = view(b.gρs, :, :, 1:b.npts)
