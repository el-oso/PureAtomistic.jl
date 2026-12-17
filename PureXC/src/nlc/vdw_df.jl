# The vdW-DF1 nonlocal correlation of Dion et al., Phys. Rev. Lett. 92, 246401 (2004): the parameters of
# the term and its pointwise ingredient q0. The per-point parameter is p = (q0); the kernel φ(d, d′) with
# d = R q0, d′ = R q0′ is `vdw_kernel`.

"""
    VdWDFCorrelation{T}(density)

The vdW-DF1 nonlocal correlation in the number type `T` with the density threshold `density`: the
uniform-gas correlation `pw` (`lda_c_pw`, the object of the local part of `pbe_vdw` and `b88_vdw`) and the
gradient-correction constant `Z_ab` = −0.8491 of q0. Not an [`AbstractFunctional`](@ref). Built by
[`vdw_df1`](@ref).
"""
struct VdWDFCorrelation{T} <: NonlocalCorrelation{T}
    pw::PW92Correlation{T}
    zab::T
    density::T
    function VdWDFCorrelation{T}(density) where {T}
        T <: Taylor && _throw_input(lazy"xc: vdW-DF needs a number type that is not a Taylor, got $T")
        dt = convert(T, density)
        (isfinite(dt) && dt >= 0) || _throw_input(lazy"xc: vdW-DF needs a finite density threshold >= 0, got $density")
        return new{T}(lda_c_pw(T), parse(T, "-0.8491"), _vdw_floor(T, dt))
    end
end

# A threshold below floatmin of a hardware type is raised to it: k_F n² must not underflow.
_vdw_floor(::Type{T}, x) where {T <: Union{Float16, Float32, Float64}} = max(x, floatmin(T))
_vdw_floor(::Type{T}, x) where {T} = x

_with_number_type(t::VdWDFCorrelation, ::Type{S}) where {S} = VdWDFCorrelation{S}(t.density)

"""
    vdw_df1(T = Float64; density_threshold = 1e-15)

The vdW-DF1 nonlocal correlation term in the number type `T` (a [`VdWDFCorrelation`](@ref)).
"""
vdw_df1(; density_threshold = 1.0e-15) = VdWDFCorrelation{Float64}(density_threshold)
vdw_df1(::Type{T}; density_threshold = parse(T, "1e-15")) where {T} = VdWDFCorrelation{T}(density_threshold)

_nlc_nparams(::VdWDFCorrelation) = 1

# The kernel between points at squared distance R2 with q0 values pi[1], pj[1]: φ(R q0, R q0′). Its
# partial with respect to the outer point's q0 is R ∂φ/∂d. R2 = 0 is outside the domain: the diagonal of
# the grid sum is `_nlc_self`, and two distinct points at one position make the kernel throw.
@inline function _nlc_pair(::VdWDFCorrelation, ::Val{0}, R2, pi, pj)
    R = sqrt(R2)
    return (; phi = vdw_kernel(VDW_KERNEL_TABLE, R * pi[1], R * pj[1]).phi)
end

@inline function _nlc_pair(::VdWDFCorrelation, ::Val{1}, R2, pi, pj)
    R = sqrt(R2)
    v = vdw_kernel(VDW_KERNEL_TABLE, R * pi[1], R * pj[1])
    return (; phi = v.phi, dphi = (R * v.dphi_dd1,))
end

# The positive nodes and the weights of the 10-point Gauss-Legendre rule on [-1, 1] (the nodes are symmetric).
const _GL10_X = (0.14887433898163122, 0.4333953941292472, 0.6794095682990244, 0.8650633666889845, 0.9739065285171717)
const _GL10_W = (0.29552422471475287, 0.26926671930999635, 0.21908636251598204, 0.1494513491505806, 0.06667134430868814)

# Panel edges of the integral over the diagonal d ∈ [0, D]; the integrand is smooth on each.
const _VDW_DIAGONAL_EDGES = (0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 24.0)

# The diagonal term of a point with cell volume w and q0: the average of φ(q r, q r) over the sphere of
# volume w, Φ_ii = 3 M(D)/D³ with D = q a, (4π/3) a³ = w and M(D) = ∫₀^D d² φ(d, d) dd. With
# g(d) = φ(d, d) + (2/π) ln 2d, which is analytic, M = ∫₀^D d² g dd − (2/π) D³ (ln(2D)/3 − 1/9). Above
# D = 24 the sum rule ∫₀^∞ d² φ(d, d) dd = 0 and the asymptote give M = C/(6 D³).
@inline function _vdw_diagonal(D::T) where {T <: Real}
    integral = zero(T)
    for p in 1:(length(_VDW_DIAGONAL_EDGES) - 1)
        lo = T(_VDW_DIAGONAL_EDGES[p])
        lo < D || break
        hi = min(T(_VDW_DIAGONAL_EDGES[p + 1]), D)
        half = (hi - lo) / 2
        for i in eachindex(_GL10_X), sgn in (-1, 1)
            d = lo + half * (1 + sgn * T(_GL10_X[i]))
            g = vdw_kernel(VDW_KERNEL_TABLE, d, d).phi + 2 / T(π) * log(2d)
            integral += half * T(_GL10_W[i]) * d * d * g
        end
    end
    return integral - 2 / T(π) * D^3 * (log(2D) / 3 - one(T) / 9)
end

@inline function _vdw_self(::Type{T}, w, q) where {T}
    a = cbrt(3 * w / (4 * T(π)))
    D = q * a
    if D >= T(24)
        φ = -T(_VDW_C) / (2 * D^6)
        Φ = -φ
        return Φ, φ
    end
    Φ = 3 * _vdw_diagonal(D) / D^3
    return Φ, vdw_kernel(VDW_KERNEL_TABLE, D, D).phi
end

@inline _nlc_cell_diagonal(::VdWDFCorrelation) = true

# For the first slot of the symmetric kernel the partial is half the derivative of Φ_ii(q, q) with
# respect to q, (3/(2q))(φ(D, D) − Φ_ii).
@inline function _nlc_self(::VdWDFCorrelation{T}, ::Val{0}, w, p) where {T}
    Φ, _ = _vdw_self(T, w, p[1])
    return (; phi = Φ)
end

@inline function _nlc_self(::VdWDFCorrelation{T}, ::Val{1}, w, p) where {T}
    Φ, φ = _vdw_self(T, w, p[1])
    return (; phi = Φ, dphi = (3 * (φ - Φ) / (2 * p[1]),))
end
