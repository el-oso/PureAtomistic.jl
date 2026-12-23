# Written by gen/convert.jl from math/gga/sogga11_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:sogga11_c}) = Val(:sogga11_c)
_math_density(::Val{:sogga11_c}) = 1.0e-14
_math_external(::Val{:sogga11_c}) = ()
_math_defaults(::Val{:sogga11_c}, ::Type{Float64}) = (; beta = 0.0667263212, ca = (0.5, -4.62334, 8.0041, -130.226, 38.2685, 69.5599), cb = (0.5, 3.62334, 9.36393, 34.5114, -18.5684, -0.16519))
_math_defaults(::Val{:sogga11_c}, ::Type{Float32}) = (; beta = 0.06672632f0, ca = (0.5f0, -4.62334f0, 8.0041f0, -130.226f0, 38.2685f0, 69.5599f0), cb = (0.5f0, 3.62334f0, 9.36393f0, 34.5114f0, -18.5684f0, -0.16519f0))
_math_defaults(::Val{:sogga11_c}, ::Type{BigFloat}) = (; beta = big"6.672632120000000000000000000000000000000000000000000000000000000000000000000013e-02", ca = (big"0.50000", big"-4.62334", big"8.00410", big"-130.226", big"38.2685", big"69.5599"), cb = (big"0.50000", big"3.62334", big"9.36393", big"34.5114", big"-18.5684", big"-0.16519"))
_math_file(::Val{:sogga11_x_c}) = Val(:sogga11_c)
_math_density(::Val{:sogga11_x_c}) = 1.0e-14
_math_external(::Val{:sogga11_x_c}) = ()
_math_defaults(::Val{:sogga11_x_c}, ::Type{Float64}) = (; beta = 0.0667263212, ca = (0.5, 78.2439, 25.7211, -13.883, -9.87375, -14.1357), cb = (0.5, -79.2439, 16.3725, 2.08129, 7.50769, -10.1861))
_math_defaults(::Val{:sogga11_x_c}, ::Type{Float32}) = (; beta = 0.06672632f0, ca = (0.5f0, 78.2439f0, 25.7211f0, -13.883f0, -9.87375f0, -14.1357f0), cb = (0.5f0, -79.2439f0, 16.3725f0, 2.08129f0, 7.50769f0, -10.1861f0))
_math_defaults(::Val{:sogga11_x_c}, ::Type{BigFloat}) = (; beta = big"6.672632120000000000000000000000000000000000000000000000000000000000000000000013e-02", ca = (big"0.50000", big"78.2439", big"25.7211", big"-13.8830", big"-9.87375", big"-14.1357"), cb = (big"0.50000", big"-79.2439", big"16.3725", big"2.08129", big"7.50769", big"-10.1861"))
_math_constants(::Val{:sogga11_c}, ::Type{Float64}) = (; _c1 = -0.03173410304885185, _c2 = 0.03173410304885185, _c3 = -0.0634682060977037, _c4 = 0.0634682060977037)
_math_constants(::Val{:sogga11_c}, ::Type{Float32}) = (; _c1 = -0.0317341f0, _c2 = 0.0317341f0, _c3 = -0.0634682f0, _c4 = 0.0634682f0)
_math_constants(::Val{:sogga11_c}, ::Type{BigFloat}) = (; _c1 = big"-3.173410304885185210123081254660810904641021622420420402715131329636004203250629e-02", _c2 = big"3.173410304885185210123081254660810904641021622420420402715131329636004203250629e-02", _c3 = big"-6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02", _c4 = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02")

@inline function _math_construct(::Val{:sogga11_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2, _c3, _c4) = _math_constants(Val(:sogga11_c), _R)
    (; beta) = _q
    _q1 = _c1 * beta
    _q2 = _c2 * beta
    _q3 = _c3 * beta
    _q4 = _c4 * beta
    return MathGGA{:sogga11_c, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (; lda_c_pw_mod = lda_c_pw_mod(_P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:sogga11_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1, _q2, ca, cb) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _z = _p.z
    _v1 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local _u2_upf = _u2.upf
                local _u2_umf = _u2.umf
                local _phi_ = _math_rpow(_u2_upf, Val(2), Val(3)) + _math_rpow(_u2_umf, Val(2), Val(3))
                return (_phi_^3, _phi_^2)
            end
        ), _z
    )
    _v4 = _v3[1]
    _v5 = _v3[2]
    _y_ = fast_div(_v4 * fast_div(_sigma * _math_rpow(_n, Val(-7), Val(3)), _v5), _v1)
    _v7 = _math_through(
        @inline(
            function (_u6)
                local y = _q1 * _u6
                return _math_poly(_q1 * fast_div(_u6, 1 + y), ca) + _math_poly(-_math_expm1(_q2 * _u6), cb)
            end
        ), _y_
    )
    return _n * (_v1 * _v7)
end

@inline function _math_total(_f::MathGGA{:sogga11_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q3, _q4, ca, cb) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _v1 = _component_per_particle(_c.lda_c_pw_mod, _p)
    _y_ = fast_div(_sigma * _math_rpow(_n, Val(-7), Val(3)), _v1)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local y = _q3 * _u2
                return _math_poly(_q3 * fast_div(_u2, 1 + y), ca) + _math_poly(-_math_expm1(_q4 * _u2), cb)
            end
        ), _y_
    )
    return _n * (_v1 * _v3)
end

_math_shape(::MathGGA{:sogga11_c}) = _ReducedTotal()
kind(::MathGGA{:sogga11_c}) = :correlation
