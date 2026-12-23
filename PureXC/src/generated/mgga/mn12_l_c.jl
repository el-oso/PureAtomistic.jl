# Written by gen/convert.jl from math/mgga/mn12_l_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:mn12_l_c}) = Val(:mn12_l_c)
_math_external(::Val{:mn12_l_c}) = ()
_math_defaults(::Val{:mn12_l_c}, ::Type{Float64}) = (; aw = (0.884461, -0.2202279, 5.701372, -2.562378, -0.9646827, 0.1982183, 10.19976, 0.9789352, -1.512722), bw = (0.5323948, -5.831909, 3.882386, 5.878488, 14.93228, -13.74636, -8.492327, -2.486548, -18.22346))
_math_defaults(::Val{:mn12_l_c}, ::Type{Float32}) = (; aw = (0.884461f0, -0.2202279f0, 5.701372f0, -2.562378f0, -0.9646827f0, 0.1982183f0, 10.19976f0, 0.9789352f0, -1.512722f0), bw = (0.5323948f0, -5.831909f0, 3.882386f0, 5.878488f0, 14.93228f0, -13.74636f0, -8.492327f0, -2.486548f0, -18.22346f0))
_math_defaults(::Val{:mn12_l_c}, ::Type{BigFloat}) = (; aw = (big"8.844610e-01", big"-2.202279e-01", big"5.701372e+00", big"-2.562378e+00", big"-9.646827e-01", big"1.982183e-01", big"1.019976e+01", big"9.789352e-01", big"-1.512722e+00"), bw = (big"5.323948e-01", big"-5.831909e+00", big"3.882386e+00", big"5.878488e+00", big"1.493228e+01", big"-1.374636e+01", big"-8.492327e+00", big"-2.486548e+00", big"-1.822346e+01"))
_math_file(::Val{:mn12_sx_c}) = Val(:mn12_l_c)
_math_external(::Val{:mn12_sx_c}) = ()
_math_defaults(::Val{:mn12_sx_c}, ::Type{Float64}) = (; aw = (0.7171161, -2.380914, 5.793565, -1.243624, 13.6492, -21.10812, -15.98767, 14.29208, 6.149191), bw = (0.4663699, -9.110685, 8.705051, -1.813949, -0.4147211, -10.21527, 0.824027, 4.993815, -25.6393))
_math_defaults(::Val{:mn12_sx_c}, ::Type{Float32}) = (; aw = (0.7171161f0, -2.380914f0, 5.793565f0, -1.243624f0, 13.6492f0, -21.10812f0, -15.98767f0, 14.29208f0, 6.149191f0), bw = (0.4663699f0, -9.110685f0, 8.705051f0, -1.813949f0, -0.4147211f0, -10.21527f0, 0.824027f0, 4.993815f0, -25.6393f0))
_math_defaults(::Val{:mn12_sx_c}, ::Type{BigFloat}) = (; aw = (big"7.171161e-01", big"-2.380914e+00", big"5.793565e+00", big"-1.243624e+00", big"1.364920e+01", big"-2.110812e+01", big"-1.598767e+01", big"1.429208e+01", big"6.149191e+00"), bw = (big"4.663699e-01", big"-9.110685e+00", big"8.705051e+00", big"-1.813949e+00", big"-4.147211e-01", big"-1.021527e+01", big"8.240270e-01", big"4.993815e+00", big"-2.563930e+01"))
_math_file(::Val{:mn15_c}) = Val(:mn12_l_c)
_math_external(::Val{:mn15_c}) = ()
_math_defaults(::Val{:mn15_c}, ::Type{Float64}) = (; aw = (1.093250748, -0.269735037, 6.368997613, -0.245337101, -1.587103441, 0.124698862, 1.605819855, 0.466206031, 3.484978654), bw = (1.427424993, -3.57883682, 7.398727547, 3.927810559, 2.789804639, 4.988320462, 3.079464318, 3.521636859, 4.769671992))
_math_defaults(::Val{:mn15_c}, ::Type{Float32}) = (; aw = (1.0932508f0, -0.26973504f0, 6.3689976f0, -0.2453371f0, -1.5871035f0, 0.12469886f0, 1.6058198f0, 0.46620604f0, 3.4849787f0), bw = (1.427425f0, -3.578837f0, 7.3987274f0, 3.9278107f0, 2.7898047f0, 4.9883204f0, 3.0794644f0, 3.521637f0, 4.769672f0))
_math_defaults(::Val{:mn15_c}, ::Type{BigFloat}) = (; aw = (big"1.093250748", big"-0.269735037", big"6.368997613", big"-0.245337101", big"-1.587103441", big"0.124698862", big"1.605819855", big"0.466206031", big"3.484978654"), bw = (big"1.427424993", big"-3.57883682", big"7.398727547", big"3.927810559", big"2.789804639", big"4.988320462", big"3.079464318", big"3.521636859", big"4.769671992"))
_math_file(::Val{:mn15_l_c}) = Val(:mn12_l_c)
_math_external(::Val{:mn15_l_c}) = ()
_math_defaults(::Val{:mn15_l_c}, ::Type{Float64}) = (; aw = (0.952058087, -0.756954364, 5.677396094, -5.017104782, -5.10654071, -4.812053335, 3.397640087, 1.980041517, 10.1231046), bw = (0.819504932, -7.689358913, -0.70532663, -0.600096421, 11.03332527, 5.861969337, 8.913865465, 5.74529876, 4.254880837))
_math_defaults(::Val{:mn15_l_c}, ::Type{Float32}) = (; aw = (0.9520581f0, -0.7569544f0, 5.6773963f0, -5.0171046f0, -5.1065407f0, -4.812053f0, 3.39764f0, 1.9800415f0, 10.123105f0), bw = (0.8195049f0, -7.6893587f0, -0.7053266f0, -0.6000964f0, 11.033325f0, 5.8619695f0, 8.913865f0, 5.745299f0, 4.254881f0))
_math_defaults(::Val{:mn15_l_c}, ::Type{BigFloat}) = (; aw = (big"0.952058087", big"-0.756954364", big"5.677396094", big"-5.017104782", big"-5.10654071", big"-4.812053335", big"3.397640087", big"1.980041517", big"10.1231046"), bw = (big"0.819504932", big"-7.689358913", big"-0.70532663", big"-0.600096421", big"11.03332527", big"5.861969337", big"8.913865465", big"5.74529876", big"4.254880837"))
_math_constants(::Val{:mn12_l_c}, ::Type{Float64}) = (; _c1 = 2.871234000188192)
_math_constants(::Val{:mn12_l_c}, ::Type{Float32}) = (; _c1 = 2.871234f0)
_math_constants(::Val{:mn12_l_c}, ::Type{BigFloat}) = (; _c1 = big"2.871234000188191815942496659453719672231622385005915707808457531500921233204302e+00")

@inline function _math_construct(::Val{:mn12_l_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathMGGA{:mn12_l_c, _T, _P}(_q, (; lda_c_pw_mod = lda_c_pw_mod(_P), pbe_c = pbe_c(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathMGGA{:mn12_l_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:mn12_l_c), _R)
    (; aw, bw) = _f.params
    n = _p.n
    tau = _p.tau
    _v1 = _c1 * _math_rpow(n, Val(5), Val(3))
    w = fast_div(_v1 - tau, _v1 + tau)
    _v2 = _component_per_particle(_c.lda_c_pw_mod, _p)
    return n * (_math_poly(w, aw) * _v2 + _math_poly(w, bw) * (_component_per_particle(_c.pbe_c, _p) - _v2))
end

@inline function _math_total(_f::MathMGGA{:mn12_l_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:mn12_l_c), _R)
    (; aw, bw) = _f.params
    n = _p.n
    tau = _p.tau
    _v1 = _c1 * _math_rpow(n, Val(5), Val(3))
    w = fast_div(_v1 - tau, _v1 + tau)
    _v2 = _component_per_particle(_c.lda_c_pw_mod, _p)
    return n * (_math_poly(w, aw) * _v2 + _math_poly(w, bw) * (_component_per_particle(_c.pbe_c, _p) - _v2))
end

_math_shape(::MathMGGA{:mn12_l_c}) = _JointTotal()
kind(::MathMGGA{:mn12_l_c}) = :correlation
