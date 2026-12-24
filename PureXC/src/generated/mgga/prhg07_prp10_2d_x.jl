# Written by gen/convert.jl from math/mgga/prhg07_prp10_2d_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:prhg07_prp10_2d_x}) = Val(:prhg07_prp10_2d_x)
_math_external(::Val{:prhg07_prp10_2d_x}) = ()
_math_defaults(::Val{:prhg07_prp10_2d_x}, ::Type{Float64}) = (;)
_math_defaults(::Val{:prhg07_prp10_2d_x}, ::Type{Float32}) = (;)
_math_defaults(::Val{:prhg07_prp10_2d_x}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:prhg07_prp10_2d_x}, ::Type{Float64}) = (; _r1_8 = 0.125, _c1 = 0.4244131815783876, _r1_2 = 0.5, _c2 = 0.07957747154594767, dmin = 1.0e-10, _c4 = 3.141592653589793)
_math_constants(::Val{:prhg07_prp10_2d_x}, ::Type{Float32}) = (; _r1_8 = 0.125f0, _c1 = 0.42441317f0, _r1_2 = 0.5f0, _c2 = 0.07957747f0, dmin = 1.0f-10, _c4 = 3.1415927f0)
_math_constants(::Val{:prhg07_prp10_2d_x}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01", _c1 = big"4.244131815783875620503567023267049654252257219745505299937795841570581270246029e-01", _r1_2 = big"5e-01", _c2 = big"7.957747154594766788444188168625718101722982287022822437383367202944839881711357e-02", dmin = big"1e-10", _c4 = big"3.141592653589793238462643383279502884197169399375105820974944592307816406286198e+00")

@inline function _math_construct(::Val{:prhg07_prp10_2d_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathPotential{:prhg07_prp10_2d_x, _T, _P}(_q, (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_potential(_f::MathPotential{:prhg07_prp10_2d_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _c4, _r1_2, _r1_8, dmin) = _math_constants(Val(:prhg07_prp10_2d_x), _R)
    lapl_s = _s.lapl
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    _v1 = _math_rpow(n_s, Val(-2), Val(1))
    _v2 = tau_s * _v1
    _v3 = sigma_s * _math_rpow(n_s, Val(-3), Val(1))
    _kin_s_ = fast_sqrt(_math_max(_v2 - _r1_8 * _v3, 0))
    kin_s = _c1 * _kin_s_
    _curv_s_ = lapl_s * _v1 - 4 * _v2 + _r1_2 * _v3
    _v5 = _math_through(
        @inline(
            function (_u4)
                local h_s = _math_lambertw1p(_math_max(1 + _c2 * _u4, dmin))
                return _math_besseli0(_r1_2 * h_s)
            end
        ), _curv_s_
    )
    return fast_sqrt(n_s) * (kin_s - _c4 * _v5)
end
_math_potential_inputs(::MathPotential{:prhg07_prp10_2d_x}) = (true, true, true)
