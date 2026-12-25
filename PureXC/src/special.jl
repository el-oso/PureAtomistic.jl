# Functions of a series in Float64, without a loop that depends on the argument and without a branch, so that a loop over
# points can vectorize.

# --- exp(x)·E₁(x) and exp(x)·E₂(x) ---------------------------------------------------------------------------------
#
# With G_n(x) = exp(x)·E_n(x) (DLMF 8.19), the Taylor coefficients of G_1 at x are (−1)^k·G_{k+1}(x)/x^k, and
# n·G_{n+1} = 1 − x·G_n (DLMF 8.19.12). All G_n are positive. Upward in n the difference loses the factor (x + n)/n per
# step, downward the factor about n/x, so each range of x starts the recurrence from another G_n:
#   x < 1:      G_1 = b(x) − a(x)·log(x) with a = exp and b entire, then upward;
#   1 ≤ x < 6:  x·G_m as a Chebyshev series in 1/x for the middle index m of the order, then upward and downward;
#   x ≥ 6:      x·G_{K+1} as a Chebyshev series in 6/x, then downward.
# All three are evaluated and one is selected.
#
# G_1(0) = Inf, G_1(Inf) = 0, and NaN for x < 0; G_n(0) for n > 1 is NaN. The largest error of G_1 is 2.5 eps, that of G_n
# up to n = 6 is 6 eps (`test/special_tests.jl`).

# G_n(x) by the recurrence from G_1, whose loss of a factor of about x^(n − 1) the 256 bits hold for the x of the tables.
_scaled_expint(n::Int, x::BigFloat) = foldl((g, m) -> (1 - x * g) / m, 1:(n - 1); init = PureTaylor.expint_e1x(x))
_x_scaled_expint(n::Int, x::BigFloat) = x * _scaled_expint(n, x)
# The Chebyshev coefficients of a and b on (0, 1), of x·G_m, m = 1 to 4, in 1/x on [1/6, 1], and of x·G_n, n = 1 to 6,
# in 6/x on (0, 1].
const _E1X_A = setprecision(() -> _chebyshev_table(Float64, τ -> exp((τ + 1) / 2), Val(15)), BigFloat, 256)
const _E1X_B = setprecision(() -> _chebyshev_table(Float64, τ -> PureTaylor.expint_e1x((τ + 1) / 2) + exp((τ + 1) / 2) * log((τ + 1) / 2), Val(15)), BigFloat, 256)
const _E1X_MIDDLE = setprecision(() -> ntuple(m -> _chebyshev_table(Float64, τ -> _x_scaled_expint(m, 12 / (5 * τ + 7)), Val(31)), 4), BigFloat, 256)
const _E1X_LARGE = setprecision(() -> ntuple(n -> _chebyshev_table(Float64, τ -> _x_scaled_expint(n, 12 / (τ + 1)), Val(31)), 6), BigFloat, 256)

# (G_{n+1}, …, G_{n+S}) from G_n = g, and (G_{n+1−S}, …, G_n) from G_{n+1} = g with r = 1/x.
@inline _e1x_upward(x, n::Int, g, ::Val{0}) = ()
@inline function _e1x_upward(x, n::Int, g, ::Val{S}) where {S}
    h = (1 - x * g) / n
    return (h, _e1x_upward(x, n + 1, h, Val(S - 1))...)
end
@inline _e1x_downward(r, n::Int, g, ::Val{0}) = ()
@inline function _e1x_downward(r, n::Int, g, ::Val{S}) where {S}
    h = (1 - n * g) * r
    return (_e1x_downward(r, n - 1, h, Val(S - 1))..., h)
end
# (G_1, …, G_{K+1}) at x, K ≤ 5. Each start is evaluated at an argument held inside its own range.
@inline function _math_e1x_all(x::Float64, ::Val{K}) where {K}
    r, m = inv(x), (K + 1) ÷ 2 + 1
    τ, u = 2 * min(x, 1.0) - 1, clamp(r, 1 / 6, 1.0)
    a = _math_chebyshev_sum(τ, _E1X_B) - _math_chebyshev_sum(τ, _E1X_A) * _math_log(x)
    b = u * _math_chebyshev_sum((12 * u - 7) / 5, _E1X_MIDDLE[m])
    c = r * _math_chebyshev_sum(2 * min(6 * r, 1.0) - 1, _E1X_LARGE[K + 1])
    s = (a, _e1x_upward(x, 1, a, Val(K))...)
    t = (_e1x_downward(r, m - 1, b, Val(m - 1))..., b, _e1x_upward(x, m, b, Val(K + 1 - m))...)
    w = (_e1x_downward(r, K, c, Val(K))..., c)
    return ntuple(@inline(i -> ifelse(x < 1, s[i], ifelse(x < 6, t[i], w[i]))), Val(K + 1))
end
# (g_1·p, g_2·p·q, g_3·p·q², …).
@inline _e1x_weighted(::Tuple{}, q, p) = ()
@inline _e1x_weighted(g::Tuple, q, p) = (g[1] * p, _e1x_weighted(Base.tail(g), q, p * q)...)

# (D_1, …, D_K), D_k = G_k − G_{k+1}, from g = (G_1, …, G_{K+1}). For large x the difference keeps only about eps·x of
# its accuracy; there one step of x·D_k = G_{k+1} − (k + 1)·D_{k+1} from the last difference restores it.
@inline function _e1x_differences(x, g::NTuple{L, Float64}) where {L}
    r, d = inv(x), ntuple(@inline(k -> g[k] - g[k + 1]), Val(L - 1))
    return ntuple(@inline(k -> k == L - 1 ? d[k] : ifelse(x < 6, d[k], (g[k + 1] - (k + 1) * d[k + 1]) * r)), Val(L - 1))
end

# exp(x)·E₁(x), and exp(x)·E₂(x) = 1 − x·exp(x)·E₁(x) without its cancellation for large x. The coefficients of the second
# are G_2 and (−1)^k·D_k/x^(k−1). Both start from G_1 to G_{K+2} at the order K, so that a formula with
# both evaluates them once. Orders above 4, numbers and other series take PureTaylor's function.
@inline _math_expint_e1x(a::Taylor{N, K, M, Float64}) where {N, K, M} =
    K > 4 ? PureTaylor.expint_e1x(a) : PureTaylor.compose(a, _e1x_weighted(Base.front(_math_e1x_all(value(a), Val(K + 1))), -inv(value(a)), 1.0), 1.0)
@inline function _math_expint_e2x(a::Taylor{N, K, M, Float64}) where {N, K, M}
    K > 4 && return 1 - a * PureTaylor.expint_e1x(a)
    g = _math_e1x_all(value(a), Val(K + 1))
    d = _e1x_weighted(Base.front(_e1x_differences(value(a), g)), -inv(value(a)), -1.0)
    return PureTaylor.compose(a, (g[2], d...), 1.0)
end
@inline _math_expint_e1x(x::Real) = PureTaylor.expint_e1x(x)
@inline _math_expint_e2x(x::Real) = 1 - x * PureTaylor.expint_e1x(x)

# exp(x)·E₄(x) and exp(x)·E_{7/2}(x) for x ≥ 1: x times each is a Chebyshev series in (x − 4)/(x + 3). It holds from 1/2 on,
# so that x = 1 is no end of its range, where the derivatives of a series lose the most digits. For 0 ≤ x ≤ 1:
# exp(x)·(E₁(x) + log x) and √π·exp(x)·erf(√x)/√x, two entire functions. With the recurrence of the G_n they give every
# G_n of whole and half order: downward from the first two for x ≥ 1, where no step amplifies an error, and upward below 1.
# In other number types they hold for every x > 0, from E₁, erf and erfcx.
_math_expint_regular(x::Real) = PureTaylor.expint_e1x(x) + exp(x) * log(x)
_math_expint_entire(x::Real) = (s = sqrt(x); sqrt(convert(typeof(value(x)), π)) * exp(x) * PureTaylor.erf(s) / s)
_scaled_expint_half(x) = foldl((g, m) -> (1 - x * g) * 2 / m, (1, 3, 5); init = sqrt(convert(typeof(value(x)), π) / x) * PureTaylor.erfcx(sqrt(x)))
_e4x_argument(τ) = (4 + 3 * τ) / (1 - τ)
const _E4X = setprecision(() -> _chebyshev_table(Float64, τ -> _x_scaled_expint(4, _e4x_argument(τ)), Val(32)), BigFloat, 256)
const _E72X = setprecision(() -> _chebyshev_table(Float64, τ -> _e4x_argument(τ) * _scaled_expint_half(_e4x_argument(τ)), Val(32)), BigFloat, 256)
const _E1X_C = setprecision(() -> _chebyshev_table(Float64, τ -> _math_expint_entire((τ + 1) / 2), Val(16)), BigFloat, 256)
@inline _math_expint_e4x(a::Taylor{N, K, M, Float64}) where {N, K, M} = _e1x_outer(a, _E4X)
@inline _math_expint_e72x(a::Taylor{N, K, M, Float64}) where {N, K, M} = _e1x_outer(a, _E72X)
@inline _math_expint_regular(a::Taylor{N, K, M, Float64}) where {N, K, M} = _math_chebyshev_sum(2 * a - 1, _E1X_B)
@inline _math_expint_entire(a::Taylor{N, K, M, Float64}) where {N, K, M} = _math_chebyshev_sum(2 * a - 1, _E1X_C)
# u·∫ G_1(v²) dv from u to infinity + G_1(u²)/2 − log(1 + 4/u²)/2 for u ≥ 1. The integral is 2·∫ exp(−w²)·atan(w/u) dw from 0
# to infinity, since G_1(v²) = ∫ exp(−s)/(s + v²) ds. The logarithm takes out that of G_1 at u = 0, which would slow the series
# in (u − 4)/(u + 3) down.
_math_expint_tail(u::Real) =
    2 * u * _math_integral(w -> exp(-w^2) * atan(w / u), zero(value(u)), convert(typeof(value(u)), Inf)) + (PureTaylor.expint_e1x(u^2) - log1p(4 / u^2)) / 2
const _E1X_TAIL = setprecision(() -> _chebyshev_table(Float64, τ -> _math_expint_tail(_e4x_argument(τ)), Val(32)), BigFloat, 256)
@inline _math_expint_tail(a::Taylor{N, K, M, Float64}) where {N, K, M} = _math_chebyshev_sum(1 - fast_div(7, a + 3), _E1X_TAIL)
# exp(x)·√(x + 1)·∫ (v − x)·K₀(v) dv from x to infinity for x ≥ 2. The integral is ∫ exp(−x·cosh t)/cosh(t)² dt from 0 to
# infinity. The trapezoidal rule with the step h leaves out exp(x − π²/h), from the poles at t = ±iπ/2. The series, in
# (x − 6)/(x + 3), holds from 3/2 on.
function _math_besselk_tail(x::Real)
    T = float(typeof(value(x)))
    l = precision(T) * log(convert(T, 2))
    h = convert(T, π)^2 / (l + value(x))
    s = zero(x) + one(T) / 2
    for k in 1:ceil(Int, acosh(1 + l / value(x)) / h)
        c = cosh(k * h)
        s += exp(-x * (c - 1)) / c^2
    end
    return sqrt(x + 1) * h * s
end
const _BESSELK_TAIL = setprecision(() -> _chebyshev_table(Float64, τ -> _math_besselk_tail((6 + 3 * τ) / (1 - τ)), Val(32)), BigFloat, 256)
@inline _math_besselk_tail(a::Taylor{N, K, M, Float64}) where {N, K, M} = _math_chebyshev_sum(1 - fast_div(9, a + 3), _BESSELK_TAIL)
@inline _e1x_outer(a, c) = fast_div(_math_chebyshev_sum(1 - fast_div(7, a + 3), c), a)
_math_expint_e4x(x::Real) = foldl((g, m) -> (1 - x * g) / m, 1:3; init = PureTaylor.expint_e1x(x))
_math_expint_e72x(x::Real) = _scaled_expint_half(x)

# --- Lambert W near its branch point, I₀ ---------------------------------------------------------------------------

# h(d) = 1 + W₀((d − 1)/e) for d > 0: the root h > 0 of (h − 1)·exp(h) = d − 1. For d < 2 it is √d times a Chebyshev series in
# √d/(1 + √d), which moves the singularity at √d = −1 to infinity; there d keeps the digits that 1 + W₀ would cancel. Above,
# two steps of fourth order for w + log(w) = log(z) (Fritsch, Shafer, Crowley, Commun. ACM 16, 123, 1973) reach the
# rounding level from a start that is right to a few percent. The derivatives follow from h′ = exp(−h)/h.
_math_lambertw1p(d::Real) = 1 + PureTaylor.lambertw((d - 1) * exp(-one(value(d))))
function _lambertw1p_scaled(u::BigFloat)
    p = u / (1 - u)
    return _math_lambertw1p(p^2) / p
end
const _LAMBERTW1P = setprecision(() -> _chebyshev_table(Float64, τ -> _lambertw1p_scaled((τ + 1) / 2 * (2 - sqrt(big(2)))), Val(22)), BigFloat, 256)
@inline function _lambertw_step(z::Float64, w::Float64)
    r = fast_log(z / w) - w
    q = 2 * (1 + w) * (1 + w + 2 * r / 3)
    return w * (1 + r / (1 + w) * (q - r) / (q - 2 * r))
end
@inline function _math_lambertw1p(d::Taylor{N, K, M, Float64}) where {N, K, M}
    v = value(d)
    s = fast_sqrt(min(v, 2.0))
    z = (max(v, 2.0) - 1) * 0.36787944117144233
    l = fast_log1p(z)
    w = _lambertw_step(z, _lambertw_step(z, l * (1 - fast_log1p(l) / (2 + l))))
    h = ifelse(v < 2, s * _math_chebyshev_sum(s / (1 + s) * (2 + sqrt(2.0)) - 1, _LAMBERTW1P), 1 + w)
    return compose(d, _lambertw1p_coefficients(h, Val(K)), 1.0)
end
# The value alone, without a call or a loop: a loop over points is then vectorized.
@inline _math_lambertw1p(d::Float64) = value(_math_lambertw1p(variable(Val(1), Val(0), Val(1), d)))
# (h, h′, h″/2, …) at the value h: order k + 1 from the series of h′ to order k.
@inline _lambertw1p_coefficients(h::Float64, ::Val{0}) = (h,)
@inline function _lambertw1p_coefficients(h::Float64, ::Val{K}) where {K}
    x = variable(Val(1), Val(K - 1), Val(1), 0.0)
    g = compose(x, _lambertw1p_coefficients(h, Val(K - 1)), 1.0)
    c = fast_div(_math_exp(-g), g).c
    return (h, ntuple(@inline(k -> c[k] / k), Val(K))...)
end

# w(y) = √y·asinh(√y) = y·h(y) for y ≥ 0, h that of `_b88_h`. Its derivative is (h(y) + (1 + y)^(-1/2))/2, whose terms have one sign at
# every order: a series of order K takes h to order K - 1 only.
@inline _math_asinh_product(y::Real) = y * _b88_h(y)
@inline function _math_asinh_product(y::Taylor{N, K, M, T}) where {N, K, M, T <: Union{Float32, Float64}}
    return compose(y, _asinh_product_coefficients(value(y), Val(K)), one(T))
end
@inline _asinh_product_coefficients(y::T, ::Val{0}) where {T} = (_math_asinh_product(y),)
@inline function _asinh_product_coefficients(y::T, ::Val{K}) where {T, K}
    h = _b88_h_coefficients(y, Val(K - 1))
    r = inv(fast_sqrt(1 + variable(Val(1), Val(K - 1), Val(1), y))).c
    return (y * h[1], ntuple(@inline(j -> (h[j] + r[j]) / (2 * j)), Val(K))...)
end

# --- the coupling-constant integral of LB94 -----------------------------------------------------------------------

# J(y) = ∫₀¹ -log(v)·k(√y·v) dv with k(z) = 1/(1 + a·z·asinh z), for y ≥ 0 and a ≥ 0. H(x) = x·J(x²) and G(x) = ∫₀ˣ k(z) dz obey
# H′ = G/x and G′ = k. `g` is G(2), which depends on a alone. In another type than Float64 it is the general rule.
@inline _math_lb94_integral(y::Real, a, g) = _math_integral(v -> -log(v) / (1 + a * _math_asinh_product(y * v^2)), zero(value(y)), one(value(y)))
_math_lb94_start(a::Real) = 2 * _math_integral(v -> 1 / (1 + a * _math_asinh_product(4 * v^2)), zero(a), one(a))
@inline _math_lb94_integral(y::Float64, a::Float64, g::Float64) = _lb94_coefficients(y, Val(0), a, g)[1]
@inline _math_lb94_integral(y::Taylor{N, K, M, Float64}, a::Float64, g::Float64) where {N, K, M} = compose(y, _lb94_coefficients(value(y), Val(K), a, g), 1.0)

# The coefficients of J in y up to order K. For x = √y ≤ 2 it is the Gauss rule for the weight -log(v) with 28 nodes, and at x = 2 above it. There,
# H(x) = H(2) + Λ·G(2) + Λ²·∫₀¹ (1 - s) z k(z) ds and G(x) = G(2) + Λ·∫₀¹ z k(z) ds with Λ = log(x/2) and z = 2·exp(Λs): the integrands
# are smooth up to the largest x, so 28 Gauss nodes serve both, and the derivatives follow from the equations of H and G.
# Largest relative error for a from 0.012 to 15, x up to 1e10 and K up to 2, by a scan against 384 bits: 6e-9.
@inline function _lb94_coefficients(y::Float64, ::Val{K}, a::Float64, g::Float64) where {K}
    u = variable(Val(1), Val(K), Val(1), min(y, 4.0))
    low = _math_sum(@inline((v, w) -> w * inv(1 + a * _math_asinh_product(u * v^2))), _LB94_LOG_NODES, _LB94_LOG_WEIGHTS).c
    high = _lb94_high(max(y, 4.0), Val(K), a, 2 * low[1], g)
    return ntuple(@inline(j -> ifelse(y <= 4, low[j], high[j])), Val(K + 1))
end
@inline function _lb94_high(y::Float64, ::Val{K}, a::Float64, h::Float64, g::Float64) where {K}
    Λ = fast_log(y / 4) / 2
    k = map(@inline(s -> _lb94_zk(Λ * s, a)), _LB94_NODES)
    G0 = g + Λ * _math_sum(*, k, _LB94_WEIGHTS)
    H0 = h + Λ * (g + Λ * _math_sum(@inline((q, s, w) -> q * (w * (1 - s))), k, _LB94_NODES, _LB94_WEIGHTS))
    return _lb94_series(y, Val(K), a, H0, G0)
end
# z·k(z) at z = 2·exp(t), t ≥ 0, with asinh z = log(2z) + log((1 + √(1 + 1/z²))/2).
@inline function _lb94_zk(t::Float64, a::Float64)
    e = fast_exp(-t) / 2
    return inv(e + a * (_LB94_LOG4 + t + _math_chebyshev_sum(8 * (e * e) - 1, _LB94_ASINH)))
end
@inline _lb94_series(y::Float64, ::Val{0}, a::Float64, H::Float64, G::Float64) = (H * inv(fast_sqrt(y)),)
@inline function _lb94_series(y::Float64, ::Val{K}, a::Float64, H::Float64, G::Float64) where {K}
    u = variable(Val(1), Val(K - 1), Val(1), y)
    # dG/dy = k/(2√y) and dH/dy = G/(2y).
    dG = inv(2 * fast_sqrt(u) * (1 + a * _math_asinh_product(u))).c
    dH = (compose(u, (G, ntuple(@inline(j -> dG[j] / j), Val(K - 1))...), 1.0) * inv(2 * u)).c
    w = variable(Val(1), Val(K), Val(1), y)
    return (compose(w, (H, ntuple(@inline(j -> dH[j] / j), Val(K))...), 1.0) * inv(fast_sqrt(w))).c
end
const _LB94_LOG4 = 1.3862943611198906
# log((1 + √(1 + e))/2) on 0 ≤ e ≤ 1/4 as a series in 8e - 1.
const _LB94_ASINH = Tuple(Float64.(_chebyshev_fit(τ -> log((1 + sqrt(1 + (τ + 1) / 8)) / 2), 13)))
# Nodes and weights on (0, 1), exact for polynomials up to degree 55: for the weight -log(v), and for the weight 1.
const _LB94_LOG_NODES = (
    0.0013830188064882147, 0.00806189155045789, 0.020423215085321765, 0.03838036558305486, 0.06175377139784979, 0.09028891430351722,
    0.12366392798121566, 0.16149541341280557, 0.20334405018679544, 0.24872045433041165, 0.29709141941481537, 0.34788656199313256,
    0.4005053408526624, 0.4543243930412474, 0.5087051145034861, 0.5630014040039238, 0.6165674834436795, 0.6687657045685557,
    0.7189742508477556, 0.7665946436558113, 0.8110589636165317, 0.8518367009075197, 0.8884411522841589, 0.9204352871598637,
    0.9474370089360719, 0.9691237346164339, 0.9852361633558145, 0.9955805171915848,
)
const _LB94_LOG_WEIGHTS = (
    0.02531226771750883, 0.04591557434153665, 0.0590759346721718, 0.067492085448055, 0.07240659934734336, 0.07458071079739584,
    0.07456117191864452, 0.0727810024494446, 0.0696045396371038, 0.06534952976316533, 0.06029843666061666, 0.054704239154232615,
    0.04879326946736657, 0.042766439561443506, 0.03679961728071223, 0.031043607834706183, 0.025624024863368507, 0.020641233599436593,
    0.016170484634337654, 0.012262314191514998, 0.008943256878765522, 0.0062168947811803215, 0.004065249701245467, 0.002450511739008814,
    0.001317086280012916, 0.0005939322623583249, 0.0001971570529428755, 3.282796438050828e-5,
)
const _LB94_NODES = (
    0.001778751213022775, 0.009348417314563623, 0.022870359685530903, 0.04218348680393396, 0.06705373871280247, 0.09717931454141042,
    0.1321945609931841, 0.17167445298056752, 0.21513976409429914, 0.2620628875224409, 0.31187424195546065, 0.363969186182411,
    0.41771535893330963, 0.47246035505798284, 0.5275396449420171, 0.5822846410666904, 0.6360308138175891, 0.6881257580445393,
    0.7379371124775591, 0.7848602359057009, 0.8283255470194325, 0.8678054390068158, 0.9028206854585896, 0.9329462612871975,
    0.9578165131960661, 0.9771296403144691, 0.9906515826854364, 0.9982212487869773,
)
const _LB94_WEIGHTS = (
    0.0045621412965472586, 0.01056605629638563, 0.01645071389115219, 0.022136467379502114, 0.027553672837858374, 0.0326364619834998,
    0.03732310711728439, 0.041556708614450606, 0.04528587219651642, 0.04846532899896496, 0.05105648378903038, 0.05302788296142321,
    0.05435559612914707, 0.0550235065082376, 0.0550235065082376, 0.05435559612914707, 0.05302788296142321, 0.05105648378903038,
    0.04846532899896496, 0.04528587219651642, 0.041556708614450606, 0.03732310711728439, 0.0326364619834998, 0.027553672837858374,
    0.022136467379502114, 0.01645071389115219, 0.01056605629638563, 0.0045621412965472586,
)

# I₀(x) for x ≥ 0: its power series in x²/4 below 4, whose terms are all positive, and √x·exp(−x)·I₀(x) as a Chebyshev series in
# 8/x above.
_math_besseli0(x::Real) = PureTaylor.besseli0(x)
@inline _math_besseli0(x::Float64) = value(_math_besseli0(variable(Val(1), Val(0), Val(1), x)))
const _BESSELI0_SMALL = ntuple(k -> Float64(1 / big(factorial(k - 1))^2), 19)
const _BESSELI0_LARGE = setprecision(() -> _chebyshev_table(Float64, τ -> (x = 8 / (1 - τ); sqrt(x) * exp(-x) * PureTaylor.besseli0(x)), Val(32)), BigFloat, 256)
@inline function _math_besseli0(a::Taylor{N, K, M, Float64}) where {N, K, M}
    b = _math_max(a, 4.0)
    large = _math_exp(b) * _math_rpow(b, Val(-1), Val(2)) * _math_chebyshev_sum(1 - fast_div(8, b), _BESSELI0_LARGE)
    return _math_select(value(a) < 4, _math_poly(a * a / 4, _BESSELI0_SMALL), large)
end

# --- erfcx ---------------------------------------------------------------------------------------------------------

# exp(x²)·erfc(x) for x ≥ 0, by the series of `_erfc_positive`.
@inline function _math_erfcx(a::Taylor{N, K, M, Float64}) where {N, K, M}
    t = fast_div(2, 2 + a)
    return t * _math_exp(_math_chebyshev_sum(2 * t - 1, _ERFC_64))
end
@inline _math_erfcx(x::Real) = PureTaylor.erfcx(x)

# --- sin -----------------------------------------------------------------------------------------------------------

# (sin(x), cos(x)) of a Float64 with an absolute error of 2 eps for |x| ≤ 2^50: x = k·π/2 + r with |r| ≤ π/4 up to
# rounding, π/2 in two parts, and the Taylor polynomials of r. Beyond 2^50 the values lose their accuracy.
@inline function _math_sincos(x::Float64)
    k = round(x * 0.6366197723675814)
    r = fma(-k, 6.123233995736766e-17, fma(-k, 1.5707963267948966, x))
    u, q = r * r, unsafe_trunc(Int64, k)
    s = r * evalpoly(u, ntuple(@inline(i -> (-1.0)^(i - 1) / factorial(2 * i - 1)), Val(9)))
    c = evalpoly(u, ntuple(@inline(i -> (-1.0)^(i - 1) / factorial(2 * i - 2)), Val(9)))
    a, b = ifelse(iszero(q & 1), s, c), ifelse(iszero(q & 1), c, s)
    return ifelse(iszero(q & 2), a, -a), ifelse(iszero((q + 1) & 2), b, -b)
end
# sin; the coefficient k of its series is the k-th derivative over k!, one of sin, cos, −sin and −cos.
@inline function _math_sin(a::Taylor{N, K, M, Float64}) where {N, K, M}
    s, c = _math_sincos(value(a))
    return PureTaylor.compose(a, ntuple(@inline(i -> (isodd(i) ? s : c) * ((-1.0)^((i - 1) ÷ 2) / factorial(i - 1))), Val(K + 1)), 1.0)
end
@inline _math_sin(x::Real) = sin(x)
