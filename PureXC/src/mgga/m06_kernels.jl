# The kernels shared by the M06 exchange and correlation functionals, from the specs
# `mgga/mgga_x_m06_l.md`, `mgga/mgga_c_m06_l.md`, `hyb/hyb_mgga_x_m06_2x.md` and
# `mgga/mgga_c_m06_2x.md`. Each acts on plain numbers or on `Taylor` numbers.

# C_F = (3/5)(6π²)^(2/3), K = C_F/2 = τ^LSDA_σ/n_σ^(5/3), (3/4)(6/π)^(1/3) of e^LSDA_σ,
# 1/(4(6π²)^(2/3)) of s_σ² and 2^(4/3), in 256-bit BigFloat and rounded once to Float64 and Float32
# at load.
const _M06_EXACT = setprecision(BigFloat, 256) do
    CF = 3 * cbrt(6 * big(π)^2)^2 / 5
    (; CF, K = CF / 2, cx = 3 * cbrt(6 / big(π)) / 4, cs = 1 / (4 * cbrt(6 * big(π)^2)^2), c43 = cbrt(big(16)))
end
const _M06_FLOAT64 = map(Float64, _M06_EXACT)
const _M06_FLOAT32 = map(Float32, _M06_EXACT)
@inline _m06_constants(::Type{R}) where {R} = map(x -> convert(R, x), _M06_EXACT)
@inline _m06_constants(::Type{Float64}) = _M06_FLOAT64
@inline _m06_constants(::Type{Float32}) = _M06_FLOAT32

# t̃ = τ·n^(−5/3), with `in53` = n^(−5/3).
@inline _m06_t(τ, in53) = τ * in53

# w = (K − t̃)/(K + t̃) of (X4): finite at τ = 0 (w = 1) and 0 at the uniform gas (t̃ = K). The value
# is that quotient; a series takes its derivatives from 2K/(K + t̃) − 1, which have no cancellation,
# where those of the quotient lose t̃/K relative for t̃ ≫ K.
@inline _m06_w(t, K) = _scan_value_as(2K / (K + t) - 1, (K - value(t)) / (K + value(t)))

# z = 2t̃ − C_F of (X5).
@inline _m06_z(t, CF) = 2 * t - CF

# Σ c_i x^(i−1) by Horner's rule, unrolled over the tuple `c`: f(w) of (X4), g(u) of (C4).
@inline _m06_poly(c::Tuple{Any}, x) = c[1] + zero(x)
@inline _m06_poly(c::Tuple, x) = c[1] + x * _m06_poly(Base.tail(c), x)

# h of (X5): d₀/γ + (d₁y + d₂z)/γ² + (d₃y² + d₄yz + d₅z²)/γ³, γ = 1 + α(y + z), from one division,
# as (d₀ + d₁Y + d₂Z + d₃Y² + d₄YZ + d₅Z²)/γ in Y = y/γ, Z = z/γ, which stay below 1/α for y, z ≥ 0:
# no product of two of y and z overflows where they are beyond the square root of floatmax.
@inline function _vs98_h(α, d::NTuple{6}, y, z)
    ig = inv(1 + α * (y + z))
    Y, Z = ig * y, ig * z
    return ig * (d[1] + (d[2] * Y + d[3] * Z) + ((d[4] * Y) * Y + (d[5] * Y) * Z + (d[6] * Z) * Z))
end

# g of (C4): Σ c_i u^i, u = γy/(1 + γy), evaluated on a univariate series in y and composed into the
# variables of y once (`_scan_through`). With w = 1/(1 + γy), u is formed as γy·w for γy ≤ 1 and as
# 1 − w above: cancellation in the derivatives of the quotient γy/(1 + γy) multiplies their rounding
# error by about 1 + γy; 1 − w has no cancellation, and γy·w multiplies it by at most 2 at γy ≤ 1.
@inline _b97_g(c::NTuple{5}, γ, y) = _scan_through(
    @inline(
        function (v)
            x = γ * v
            w = inv(1 + x)
            return _m06_poly(c, ifelse(value(x) > 1, 1 - w, x * w))
        end
    ), y
)

# y·g(y) of (C4), on a univariate series as `_b97_g`. With S_k = Σ_{i≥k} c_i, y·u^i = y − (u + … +
# u^i)/γ gives y·g(y) = S₀·y − (S₁u + S₂u² + S₃u³ + S₄u⁴)/γ, which is formed for γy > 1 with
# u = 1 − w: there g = S₀ + O(1/(γy)), so the product y·g(y) cancels in its derivatives; the form
# above does not. For γy ≤ 1 it is the product with u = γy·w.
@inline function _b97_yg(c::NTuple{5}, γ, y)
    S = (c[2] + c[3] + c[4] + c[5], c[3] + c[4] + c[5], c[4] + c[5], c[5])
    return _scan_through(
        @inline(
            function (v)
                x = γ * v
                w = inv(1 + x)
                u = 1 - w
                large = sum(c) * v - (u * _m06_poly(S, u)) / γ
                return ifelse(value(x) > 1, large, v * _m06_poly(c, x * w))
            end
        ), y
    )
end

# D_σ = 1 − σ/(8nτ) of (C6). Where 8nτ ≤ 2^−h·floatmax (h = e/4, e the exponent of floatmax) it is
# formed with 8nτ as `_mgga_cap` forms it, so that D_σ == 0 at a capped point; above, σ and 8n are
# both scaled by 2^−h. Without the scale the Taylor quotient overflows in its recurrence where 8nτ
# is near floatmax (sums of terms of size σ ≈ 8nτ), and its value rounds to 1 where 8nτ overflows
# (off by σ/(8nτ), above 1e-6 for σ above 1e-6·floatmax). The scale is a power of two, so the
# unscaled case is unchanged bit for bit; σ·2^−h is below floatmin only where σ/(8nτ) is too.
@inline function _m06_D(n, σ, τ)
    R = typeof(value(n))
    h = exponent(floatmax(R)) >> 2
    s = ifelse(value((8 * n) * τ) > ldexp(floatmax(R), -h), ldexp(one(R), -h), one(R))
    return 1 - (σ * s) / (((8 * n) * s) * τ)
end

# F_σ = −expm1(−q), q = (2t̃/c_D)², of (C7), and F_σ = 1 with every derivative 0 where q > X (`X`
# the cut of `_scan_cutoff`: every neglected term is below 1e-20 relative at X = 200 in Float64 and
# below eps(Float32)·1e-10 at X = 85 in Float32, `test/scans/m06_fermi_cut.jl`). q is replaced by 0
# there, so that the argument of fast_expm1 stays in its domain.
@inline function _m06_F(t, cD, X)
    q = (2 * t / cD)^2
    cut = !(value(q) <= X)
    F = -fast_expm1(-ifelse(cut, zero(q), q))
    return ifelse(cut, one(F), F)
end

# The instantiations the StrictMode policy checks, in Float64 and Float32: plain values, and series
# of orders 1 to 4 over the three variables (n_σ, σ_σσ, τ_σ) of one channel, each variable alone
# (`V1`–`V3`) and the three together (`S`, the type of a quantity formed from all of them). Built by
# a top-level loop, which defines no method of the package.
const _M06_SIGNATURES = let s = (t = [], w = [], z = [], poly = [], h = [], g = [], yg = [], D = [], F = [])
    for T in (Float64, Float32)
        types = Any[(T, T, T, T)]
        for K in 1:4
            V1 = variable(Val(3), Val(K), Val(1), one(T))
            V2 = variable(Val(3), Val(K), Val(2), one(T))
            V3 = variable(Val(3), Val(K), Val(3), one(T))
            push!(types, (typeof(V1), typeof(V2), typeof(V3), typeof(V1 + V2 + V3)))
        end
        for (V1, V2, V3, S) in types
            push!(s.t, (V3, V1))
            push!(s.w, (S, T))
            push!(s.z, (S, T))
            push!(s.poly, (NTuple{12, T}, S))
            push!(s.poly, (NTuple{5, T}, S))
            push!(s.h, (T, NTuple{6, T}, S, S))
            push!(s.g, (NTuple{5, T}, T, S))
            push!(s.yg, (NTuple{5, T}, T, S))
            push!(s.D, (V1, V2, V3))
            push!(s.F, (S, T, T))
        end
    end
    s
end
@strict_function signatures = _M06_SIGNATURES.t _m06_t
@strict_function signatures = _M06_SIGNATURES.w _m06_w
@strict_function signatures = _M06_SIGNATURES.z _m06_z
@strict_function signatures = _M06_SIGNATURES.poly _m06_poly
@strict_function signatures = _M06_SIGNATURES.h _vs98_h
@strict_function signatures = _M06_SIGNATURES.g _b97_g
@strict_function signatures = _M06_SIGNATURES.yg _b97_yg
@strict_function signatures = _M06_SIGNATURES.D _m06_D
@strict_function signatures = _M06_SIGNATURES.F _m06_F
@strict_function signatures = [(Type{Float64},), (Type{Float32},)] _m06_constants
