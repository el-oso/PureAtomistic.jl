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
# the grid sum is omitted (`_nlc_omit_diagonal`), and two distinct points at one position make the kernel
# throw.
@inline function _nlc_pair(::VdWDFCorrelation, ::Val{0}, R2, pi, pj)
    R = sqrt(R2)
    return (; phi = vdw_kernel(VDW_KERNEL_TABLE, R * pi[1], R * pj[1]).phi)
end

@inline function _nlc_pair(::VdWDFCorrelation, ::Val{1}, R2, pi, pj)
    R = sqrt(R2)
    v = vdw_kernel(VDW_KERNEL_TABLE, R * pi[1], R * pj[1])
    return (; phi = v.phi, dphi = (R * v.dphi_dd1,))
end

# The diagonal term of the grid sum (i = j) is omitted: φ diverges logarithmically at R = 0, and the
# omission error falls roughly as the cube of the grid spacing (`specs/nlc/vdw_df.md`, section 8).
@inline _nlc_omit_diagonal(::VdWDFCorrelation) = true
