# q0 of [D04] Eqs. (11)-(12) and its first partials.

# 4π/3 and 3π², rounded once to the number type.
const _VDW_FP3 = (Float32 = Float32(4 * big(pi) / 3), Float64 = Float64(4 * big(pi) / 3))
const _VDW_K3 = (Float32 = Float32(3 * big(pi)^2), Float64 = Float64(3 * big(pi)^2))
_vdw_fp3(::Type{Float64}) = _VDW_FP3.Float64
_vdw_fp3(::Type{Float32}) = _VDW_FP3.Float32
_vdw_fp3(::Type{T}) where {T} = convert(T, 4 * big(pi) / 3)
_vdw_k3(::Type{Float64}) = _VDW_K3.Float64
_vdw_k3(::Type{Float32}) = _VDW_K3.Float32
_vdw_k3(::Type{T}) where {T} = convert(T, 3 * big(pi)^2)

# q0 = k_F − (4π/3) ε_c(n) − (Z_ab/9) s² k_F with k_F³ = 3π² n, s = |∇n|/(2 k_F n) and ε_c the
# unpolarized `lda_c_pw` correlation per electron. The gradient term is γ/(4 k_F n²), where γ = |∇n|²:
# s² k_F without γ² and without a division by a small k_F alone.
@inline function _vdw_q0(f::VdWDFCorrelation{T}, n, g) where {T}
    kF = cbrt(_vdw_k3(T) * n)
    ε = _pw92_eps(f.pw, _seitz_radius(n))
    return kF - _vdw_fp3(T) * ε - f.zab / 9 * (g / ((4 * kF * n) * n))
end

@inline _nlc_point(f::VdWDFCorrelation, ::Val{0}, n, g) = (; p = (_vdw_q0(f, n, g),))

@inline function _nlc_point(f::VdWDFCorrelation{T}, ::Val{1}, n, g) where {T}
    nv = variable(Val(2), Val(1), Val(1), n)
    gv = variable(Val(2), Val(1), Val(2), g)
    q = _vdw_q0(f, nv, gv)
    d = derivatives(q, (one(T), one(T)))
    return (; p = (value(q),), dn = (d[2],), dg = (d[3],))
end
