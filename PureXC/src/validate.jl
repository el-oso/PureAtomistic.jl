@noinline _throw_input(msg) = throw(ArgumentError(msg))

# A finite, nonnegative input. −0.0 is not negative.
function _check_nonnegative(x, name)
    isfinite(x) || _throw_input(lazy"xc: $name = $x is not finite")
    x < 0 && _throw_input(lazy"xc: $name = $x is negative")
    return nothing
end

function _check_finite(x, name)
    isfinite(x) || _throw_input(lazy"xc: $name = $x is not finite")
    return nothing
end

"""
    _check_inputs(f, Val(k), ρ[, σ[, τ]])

Throw an `ArgumentError` with the prefix `"xc: "` for an input the functional `f` does not accept
at derivative order `k`: a NaN or infinite input, a negative density, σ or τ, a total density above
the domain limit of an LDA (see `_lda_density_max`), an input outside the domain limits of a GGA
(see `_check_gga_domain`) or a meta-GGA (see `_check_mgga_domain`), or a polarized `σαβ` with
`|σαβ| > √σαα·√σββ·(1 + 8·eps(S))` in the type `S` of the σ inputs. Otherwise return `nothing`.
"""
function _check_inputs(f::AbstractLDA, k::Val, ρ::Real)
    _check_nonnegative(ρ, :ρ)
    R = _domain_type(f, ρ)
    _check_density_max(k, convert(R, ρ))
    return nothing
end

function _check_inputs(f::AbstractLDA, k::Val, ρ::NTuple{2, Real})
    _check_nonnegative(ρ[1], :ρα)
    _check_nonnegative(ρ[2], :ρβ)
    R = _domain_type(f, ρ)
    _check_density_max(k, convert(R, ρ[1]) + convert(R, ρ[2]))
    return nothing
end

# The floating-point type in which the functional `f` evaluates the inputs `x`: the promotion of
# its number type, or the value type of a `Taylor` number type, and the input types.
_domain_type(f::AbstractFunctional, x) = float(promote_type(_value_type(_number_type(f)), _input_type(x)))
_value_type(::Type{T}) where {T} = T
_value_type(::Type{<:Taylor{N, K, M, T}}) where {N, K, M, T} = T

"""
    _lda_density_max(R, Val(K))

n_max(R, K), the largest total density an LDA accepts at derivative order `K` in the type `R`:
`2^min(⌊3e/4⌋, p(K))`, with `e = exponent(floatmax(R))` and p(K) of `_pw92_density_exponent`.

- ⌊3e/4⌋ is set by `lda_x`: e(n) ∝ n^(4/3) overflows above about 2^(3e/4).
- p(K) is the largest power of two at which PW92 is accurate near full polarization, where
  1 − |ζ| is just above ε_ζ, with both channels seeded at the total density: a normalized
  coefficient of order K of (1 − |ζ|)^(4/3) then grows like n·(1 − |ζ|)^(4/3 − K). With the
  smaller channel seeded at (1 − |ζ|)·n (`_seed_scales` of the ζ-LDAs) that coefficient stays in
  range, and p(K) is a limit the ζ-LDAs meet with margin.

For Float32 and Float64 every output of `lda_x`, `lda_c_pw`, `lda_c_pw_mod`, `lda_c_vwn`,
`lda_c_vwn_rpa` and `lda_c_pz` at order `K` is within its bound against the same functional in
BigFloat (or the infinity of its sign where the exact value exceeds floatmax(R)) at the splits
below of the three largest powers of two up to n_max (`test/scans/lda_density_max.jl`); for the
ζ-LDAs in Float64 the largest error is 0.012 of its bound. The splits are n, (n, 0), (0, n),
(n/2, n/2), (3n/4, n/4), (n, x) and (x, n) for x ∈ {2e-15, 1e-6, 1}, and (n, r·n) for r log-spaced
over [1e-9, 1] (Float32) or [1e-17, 1] (Float64); for PW92, VWN and PZ81 in Float64 also (n, r·n),
(n/2, r·n/2) and their mirrors for r every 5e-18 over [5e-17, 4.5e-16] and every 1e-18 over [9e-17, 1.3e-16],
across ε_ζ/2 and ε_ζ, and r log-spaced over [1e-17, 1e-14]. The bound is `point_bound` of the LDA
tests: 2100 eps(R) at K ≤ 3 (3400 for VWN, 1200 for PZ81) and 1000 eps(R) above; a Float32 call
evaluated in Float64 has the bound 5 eps(Float32).
Measured: Float64 2^767 for K = 0 to 6, then 2^731, 679, 627, 575 for K = 7 to 10; Float32 2^95 for
K = 0 to 10. For other types and above K = 10 it is not measured. BigFloat and the other types use
the Float64 p(K), so that, for example, BigFloat at K = 7 rejects n > 2^731.
"""
_lda_density_max(::Type{R}, ::Val{K}) where {R, K} =
    ldexp(one(R), min(exponent(floatmax(R)) - cld(exponent(floatmax(R)), 4), _pw92_density_exponent(K)))

# p(K) for K = 0, 1, …, 10: the largest power of two at which PW92, with both channels seeded at the
# total density, is accurate in Float64 over the splits of `_lda_density_max` (measured). Above
# K = 10 it decreases by 53 per order, more than the measured step of 51 or 52 (log2 of 2/ε_ζ is
# 53); those orders are not measured.
const _PW92_DENSITY_EXPONENT = (1023, 1023, 987, 936, 885, 834, 782, 731, 679, 627, 575)
_pw92_density_exponent(K::Int) = K < length(_PW92_DENSITY_EXPONENT) ? _PW92_DENSITY_EXPONENT[K + 1] :
    _PW92_DENSITY_EXPONENT[end] - 53 * (K + 1 - length(_PW92_DENSITY_EXPONENT))

function _check_density_max(::Val{K}, n::R) where {K, R}
    m = _lda_density_max(R, Val(K))
    n > m && _throw_input(lazy"xc: total density n = $n exceeds $m, the largest an LDA accepts at order $K in $R")
    return nothing
end

function _check_inputs(f::AbstractGGA, k::Val, ρ::Real, σ::Real)
    _check_nonnegative(ρ, :ρ)
    _check_nonnegative(σ, :σ)
    _check_gga_domain(f, k, ρ, σ)
    return nothing
end

# The σαβ bound |σαβ| ≤ √σαα·√σββ·(1 + 8 eps) is a rounding bound for σ's formed as 3-term dot
# products in their own type S: each σ carries at most 3 eps, a product of two at most 6 eps, and a
# factor of 2 is margin. It is compared through square roots so that nothing underflows.
function _check_inputs(f::AbstractGGA, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real})
    _check_nonnegative(ρ[1], :ρα)
    _check_nonnegative(ρ[2], :ρβ)
    _check_nonnegative(σ[1], :σαα)
    _check_finite(σ[2], :σαβ)
    _check_nonnegative(σ[3], :σββ)
    S = float(promote_type(typeof(σ[1]), typeof(σ[2]), typeof(σ[3])))
    aa, ab, bb = convert(S, σ[1]), convert(S, σ[2]), convert(S, σ[3])
    abs(ab) > sqrt(aa) * sqrt(bb) * (1 + 8 * eps(S)) &&
        _throw_input(lazy"xc: σαβ = $(σ[2]) exceeds √(σαα·σββ) for σαα = $(σ[1]), σββ = $(σ[3])")
    _check_gga_domain(f, k, ρ, σ)
    return nothing
end

"""
    _check_gga_domain(f, Val(K), ρ, σ)

Throw an `ArgumentError` with the prefix `"xc: "` for inputs outside the domain limits of the GGA
`f` at order `K` (a total density above n_max or a reduced gradient above its limit), given inputs
that pass the sign, finiteness and σαβ checks. A GGA without limits accepts every such input.
"""
_check_gga_domain(::AbstractGGA, ::Val, ρ, σ) = nothing

# A meta-GGA: ρ and σ as for a GGA, τ finite and nonnegative (named τ, τα, τβ), then the domain
# limits of `_check_mgga_domain`. τ below the von Weizsäcker bound σ/(8ρ) is accepted.
function _check_inputs(f::AbstractMGGA, k::Val, ρ::Real, σ::Real, τ::Real)
    _check_nonnegative(ρ, :ρ)
    _check_nonnegative(σ, :σ)
    _check_nonnegative(τ, :τ)
    _check_mgga_domain(f, k, ρ, σ, τ)
    return nothing
end

function _check_inputs(f::AbstractMGGA, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real})
    _check_nonnegative(ρ[1], :ρα)
    _check_nonnegative(ρ[2], :ρβ)
    _check_nonnegative(σ[1], :σαα)
    _check_finite(σ[2], :σαβ)
    _check_nonnegative(σ[3], :σββ)
    _check_nonnegative(τ[1], :τα)
    _check_nonnegative(τ[2], :τβ)
    S = float(promote_type(typeof(σ[1]), typeof(σ[2]), typeof(σ[3])))
    aa, ab, bb = convert(S, σ[1]), convert(S, σ[2]), convert(S, σ[3])
    abs(ab) > sqrt(aa) * sqrt(bb) * (1 + 8 * eps(S)) &&
        _throw_input(lazy"xc: σαβ = $(σ[2]) exceeds √(σαα·σββ) for σαα = $(σ[1]), σββ = $(σ[3])")
    _check_mgga_domain(f, k, ρ, σ, τ)
    return nothing
end

"""
    _check_mgga_domain(f, Val(K), ρ, σ, τ)

Throw an `ArgumentError` with the prefix `"xc: "` for inputs outside the domain limits of the
meta-GGA `f` at order `K`, given inputs that pass the sign, finiteness and σαβ checks. The default
rejects a total density above `_mgga_density_max`; a functional with further limits defines a
method.
"""
function _check_mgga_domain(f::AbstractMGGA, ::Val{K}, ρ, σ, τ) where {K}
    R = _domain_type(f, (ρ..., σ..., τ...))
    n = _total_density(R, ρ)
    m = _mgga_density_max(f, R, Val(K))
    n > m && _throw_input(lazy"xc: total density n = $n exceeds $m, the largest a meta-GGA accepts at order $K in $R")
    return nothing
end

# The total density in the type R: ρ restricted, ρα + ρβ polarized.
@inline _total_density(::Type{R}, ρ::Real) where {R} = convert(R, ρ)
@inline _total_density(::Type{R}, ρ::NTuple{2, Real}) where {R} = convert(R, ρ[1]) + convert(R, ρ[2])

"""
    _mgga_density_max(f, R, Val(K))

n_max(R, K) of the meta-GGA `f`, the largest total density it accepts at order `K` in the type `R`.
The default is the GGA family value `_gga_density_max(R, Val(K))`, below which the σ scale
4(3π²)^(2/3)·n^(8/3) and the τ scale (3/10)(3π²)^(2/3)·n^(5/3) of the seeds are finite; a
functional whose measured limit is below it defines its own method.
"""
_mgga_density_max(::AbstractMGGA, ::Type{R}, k::Val) where {R} = _gga_density_max(R, k)

"""
    _gga_density_max(R, Val(K))

n_max(R, K) of the GGA family, the largest total density a PBE functional accepts at order `K` in
the type `R`: `2^p` with p = 381 in Float64 and 45 in Float32, above which the σ scale
4(6π²)^(2/3)·n^(8/3) of `pbe_x`, or σ itself at s² = 1, is beyond floatmax(R). The exponent is
⌊3(e − 6)/8⌋ with e = exponent(floatmax(R)), measured to be the largest power of two at which every
output is within its bound against BigFloat over the splits of `_lda_density_max` and the
reduced gradients up to their limits: `pbe_x` at orders 0 to 4 and `pbe_c` restricted and
polarized at orders 0 to 4 (`test/scans/pbe_c_t2_max.jl` for pbe_c). BigFloat and the other types
use the Float64 value.
"""
_gga_density_max(::Type{R}, ::Val{K}) where {R, K} = ldexp(one(R), 381)
_gga_density_max(::Type{Float32}, ::Val{K}) where {K} = ldexp(1.0f0, 45)

"""
    _gga_density_max(f, R, Val(K))

n_max(R, K) of the GGA functional `f`, the largest total density it accepts at order `K` in the
type `R`. The fallback is the family value `_gga_density_max(R, Val(K))`; a functional whose
measured limit is below it defines its own method.
"""
_gga_density_max(::AbstractGGA, ::Type{R}, k::Val) where {R} = _gga_density_max(R, k)

function _check_gga_density_max(f::AbstractGGA, ::Val{K}, n::R) where {K, R}
    m = _gga_density_max(f, R, Val(K))
    n > m && _throw_input(lazy"xc: total density n = $n exceeds $m, the largest a GGA accepts at order $K in $R")
    return nothing
end

# The reduced gradient s² = σ/(c·n^(8/3)) (or t² of `pbe_c`, with its own c and power) is formed as
# (√σ/(√c·n^p))², with n^p no smaller than n_thr^(4/3), so that no subnormal power is formed; an
# overflow gives Inf, which is above every limit. A NaN is rejected as well.
function _check_reduced_gradient(name::Symbol, x::R, m::R, ::Val{K}) where {R, K}
    x <= m || _throw_input(lazy"xc: reduced gradient $name = $x exceeds $m, the largest accepted at order $K in $R")
    return nothing
end

"""
    _inputs_ok(f, Val(k), ρ[, σ[, τ]])

Whether `_check_inputs(f, Val(k), ρ[, σ[, τ]])` returns without throwing, computed without branches
or throws, so that a loop over many points can be vectorized. Each condition is the negation of
one throwing condition of `_check_inputs`, with the same comparison in the same type; a square
root is taken of `abs` of its argument, which equals the argument wherever the condition decides
the result (a negative input already fails its sign condition).
"""
function _inputs_ok end

# The negation of the conditions of `_check_nonnegative`. For an IEEE float, the values it accepts
# (−0.0 and the numbers from 0 to floatmax) in two comparisons, which NaN fails.
@inline _nonnegative_ok(x) = isfinite(x) & !(x < 0)
@inline _nonnegative_ok(x::Base.IEEEFloat) = (x >= 0) & (x < typemax(x))

@inline function _inputs_ok(f::AbstractLDA, ::Val{K}, ρ::Real) where {K}
    R = _domain_type(f, ρ)
    return _nonnegative_ok(ρ) & !(convert(R, ρ) > _lda_density_max(R, Val(K)))
end

@inline function _inputs_ok(f::AbstractLDA, ::Val{K}, ρ::NTuple{2, Real}) where {K}
    R = _domain_type(f, ρ)
    n = convert(R, ρ[1]) + convert(R, ρ[2])
    return _nonnegative_ok(ρ[1]) & _nonnegative_ok(ρ[2]) & !(n > _lda_density_max(R, Val(K)))
end

@inline function _inputs_ok(f::AbstractGGA, k::Val, ρ::Real, σ::Real)
    return _nonnegative_ok(ρ) & _nonnegative_ok(σ) & _gga_domain_ok(f, k, ρ, σ)
end

@inline function _inputs_ok(f::AbstractGGA, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real})
    S = float(promote_type(typeof(σ[1]), typeof(σ[2]), typeof(σ[3])))
    aa, ab, bb = convert(S, σ[1]), convert(S, σ[2]), convert(S, σ[3])
    signs = _nonnegative_ok(ρ[1]) & _nonnegative_ok(ρ[2]) & _nonnegative_ok(σ[1]) & isfinite(σ[2]) & _nonnegative_ok(σ[3])
    bound = !(abs(ab) > fast_sqrt(abs(aa)) * fast_sqrt(abs(bb)) * (1 + 8 * eps(S)))
    return signs & bound & _gga_domain_ok(f, k, ρ, σ)
end

"""
    _gga_domain_ok(f, Val(K), ρ, σ)

Whether `_check_gga_domain(f, Val(K), ρ, σ)` returns without throwing, without branches (see
`_inputs_ok`); it may assume nothing about the signs of the inputs, whose conditions
`_inputs_ok` combines with it.
"""
@inline _gga_domain_ok(::AbstractGGA, ::Val, ρ, σ) = true

@inline function _inputs_ok(f::AbstractMGGA, k::Val, ρ::Real, σ::Real, τ::Real)
    return _nonnegative_ok(ρ) & _nonnegative_ok(σ) & _nonnegative_ok(τ) & _mgga_domain_ok(f, k, ρ, σ, τ)
end

@inline function _inputs_ok(f::AbstractMGGA, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}, τ::NTuple{2, Real})
    S = float(promote_type(typeof(σ[1]), typeof(σ[2]), typeof(σ[3])))
    aa, ab, bb = convert(S, σ[1]), convert(S, σ[2]), convert(S, σ[3])
    signs = _nonnegative_ok(ρ[1]) & _nonnegative_ok(ρ[2]) & _nonnegative_ok(σ[1]) & isfinite(σ[2]) & _nonnegative_ok(σ[3]) &
        _nonnegative_ok(τ[1]) & _nonnegative_ok(τ[2])
    bound = !(abs(ab) > fast_sqrt(abs(aa)) * fast_sqrt(abs(bb)) * (1 + 8 * eps(S)))
    return signs & bound & _mgga_domain_ok(f, k, ρ, σ, τ)
end

"""
    _mgga_domain_ok(f, Val(K), ρ, σ, τ)

Whether `_check_mgga_domain(f, Val(K), ρ, σ, τ)` returns without throwing, without branches (see
`_inputs_ok`); it may assume nothing about the signs of the inputs.
"""
@inline function _mgga_domain_ok(f::AbstractMGGA, ::Val{K}, ρ, σ, τ) where {K}
    R = _domain_type(f, (ρ..., σ..., τ...))
    return !(_total_density(R, ρ) > _mgga_density_max(f, R, Val(K)))
end

"""
    _inputs_excess(f, Val(k), ρ[, σ[, τ]])
    _inputs_key(f, Val(k), ρ[, σ[, τ]])
    _inputs_key_limit(f, Val(k), ρ[, σ[, τ]])

The input test of the dense point loop, which reduces each over its points by `max`, reductions that
cost less in a vectorized loop than one of `Bool`s: where the maximum of `_inputs_excess`, a signed
integer, is at most zero and each component of the maximum of `_inputs_key`, a pair of unsigned
integers, is at most that of `_inputs_key_limit` (constants of `f`, `k` and the input types),
`_inputs_ok` holds at every point; elsewhere `xc_evaluate!` evaluates `_inputs_ok` at every point.

The first key of an LDA with IEEE float inputs is the bit pattern of the density (polarized: the
largest of those of the channels and their sum) with the limit that of n_max, which decides
`_inputs_ok` exactly except at −0.0 (a negative input, −0.0 included, has the sign bit set and lies
above the limit); its excess is −1. A GGA with IEEE float inputs has the same first key with the
limit n_max of `_gga_density_max`, and as second key the bit pattern of σ converted to the domain
type R (polarized: the largest of those of σαα, |σαβ| and σββ) with the limit floatmax(R); its
excess decides the bound on a polarized σαβ without square roots (`_sigma_ab_sure`) and each
reduced-gradient limit from the bit patterns of the inputs (`_gga_domain_excess`). Every other
functional and input type has the excess −1 where `_inputs_ok` holds and 1 elsewhere, and keys
zero, whose limits are typemax(UInt64), so that the limits of a sum (the smallest of its terms')
are those of its other terms. The excess is as wide as the floats it comes from (`Int32` for
`Float32`) and the keys as the domain type, so that a vectorized loop keeps its lanes; a
combination of widths takes the wider.
"""
@inline _inputs_excess(f, k::Val, x::Vararg{Any, N}) where {N} = _excess(_inputs_ok(f, k, x...))
@inline _inputs_key(f, k::Val, x::Vararg{Any, N}) where {N} = (UInt32(0), UInt32(0))
@inline _inputs_key_limit(f, k::Val, x::Vararg{Any, N}) where {N} = (typemax(UInt64), typemax(UInt64))

# −1 where a condition holds, 1 where it does not.
@inline _excess(ok::Bool) = ifelse(ok, Int32(-1), Int32(1))

@inline _inputs_excess(f::AbstractLDA, ::Val, ρ::Union{Base.IEEEFloat, NTuple{2, Base.IEEEFloat}}) = Int32(-1)
@inline _inputs_key(f::AbstractLDA, ::Val, ρ::Base.IEEEFloat) = (_ubits(convert(_domain_type(f, ρ), ρ)), UInt32(0))

# n = ρα + ρβ ≥ ρα, ρβ for nonnegative channels, so each channel's range is that of n.
@inline function _inputs_key(f::AbstractLDA, ::Val, ρ::NTuple{2, Base.IEEEFloat})
    R = _domain_type(f, ρ)
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    return (max(_ubits(a), _ubits(b), _ubits(a + b)), UInt32(0))
end

@inline _inputs_key_limit(f::AbstractLDA, ::Val{K}, ρ::Union{Base.IEEEFloat, NTuple{2, Base.IEEEFloat}}) where {K} =
    (_ubits(_lda_density_max(_domain_type(f, ρ), Val(K))), typemax(UInt64))

# The bit pattern of x as an unsigned integer of its width: increasing with x from +0.0 to +Inf, a
# NaN with the sign bit clear above +Inf, and every x with the sign bit set above all of these.
@inline _ubits(x::Float64) = reinterpret(UInt64, x)
@inline _ubits(x::Float32) = reinterpret(UInt32, x)
@inline _ubits(x::Float16) = reinterpret(UInt16, x)

@inline function _inputs_excess(f::AbstractGGA, k::Val, ρ::Base.IEEEFloat, σ::Base.IEEEFloat)
    return _gga_domain_excess(f, k, ρ, σ)
end

@inline function _inputs_excess(f::AbstractGGA, k::Val, ρ::NTuple{2, Base.IEEEFloat}, σ::NTuple{3, Base.IEEEFloat})
    S = float(promote_type(typeof(σ[1]), typeof(σ[2]), typeof(σ[3])))
    aa, ab, bb = convert(S, σ[1]), convert(S, σ[2]), convert(S, σ[3])
    sure = _sigma_ab_by_range(f, k) && S === Float64 ? _sigma_ab_in_range(aa, ab, bb) : _sigma_ab_sure(_evaluation_type(f, S, k), aa, ab, bb)
    return max(_excess(sure), _gga_domain_excess(f, k, ρ, σ))
end

# The densities of a GGA are decided by the first key, as for an LDA, with the limit n_max of
# `_gga_density_max`, and the σ components by the second (σαβ by its absolute value) with the limit
# floatmax, both keys in the domain type R, so that the two limits are in one width and n_max ≤
# floatmax(R) orders them (`_merged_limits`). Converting σ to R keeps its sign and finiteness.
@inline function _inputs_key(f::AbstractGGA, ::Val, ρ::Base.IEEEFloat, σ::Base.IEEEFloat)
    R = _domain_type(f, (ρ, σ))
    return (_ubits(convert(R, ρ)), _ubits(convert(R, σ)))
end

@inline function _inputs_key(f::AbstractGGA, ::Val, ρ::NTuple{2, Base.IEEEFloat}, σ::NTuple{3, Base.IEEEFloat})
    R = _domain_type(f, (ρ..., σ...))
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    aa, ab, bb = convert(R, σ[1]), convert(R, σ[2]), convert(R, σ[3])
    return (max(_ubits(a), _ubits(b), _ubits(a + b)), max(_ubits(aa), _ubits(abs(ab)), _ubits(bb)))
end

@inline _inputs_key_limit(f::AbstractGGA, ::Val{K}, ρ::Base.IEEEFloat, σ::Base.IEEEFloat) where {K} =
    (R = _domain_type(f, (ρ, σ)); (_ubits(_gga_density_max(f, R, Val(K))), _ubits(floatmax(R))))
@inline _inputs_key_limit(f::AbstractGGA, ::Val{K}, ρ::NTuple{2, Base.IEEEFloat}, σ::NTuple{3, Base.IEEEFloat}) where {K} =
    (R = _domain_type(f, (ρ..., σ...)); (_ubits(_gga_density_max(f, R, Val(K))), _ubits(floatmax(R))))

# A meta-GGA with IEEE float inputs: the keys of a GGA in the domain type R, the first with the limit
# n_max of `_mgga_density_max` and the second with floatmax(R); the excess decides each τ converted to
# R (finite and nonnegative there, as the second key decides σ), the bound on a polarized σαβ
# (`_sigma_ab_sure`) and `_mgga_domain_excess`.
@inline function _inputs_excess(f::AbstractMGGA, k::Val, ρ::Base.IEEEFloat, σ::Base.IEEEFloat, τ::Base.IEEEFloat)
    R = _domain_type(f, (ρ, σ, τ))
    return _mgga_domain_excess(_nonnegative_ok(convert(R, τ)), f, k, ρ, σ, τ)
end

@inline function _inputs_excess(f::AbstractMGGA, k::Val, ρ::NTuple{2, Base.IEEEFloat}, σ::NTuple{3, Base.IEEEFloat}, τ::NTuple{2, Base.IEEEFloat})
    R = _domain_type(f, (ρ..., σ..., τ...))
    S = float(promote_type(typeof(σ[1]), typeof(σ[2]), typeof(σ[3])))
    aa, ab, bb = convert(S, σ[1]), convert(S, σ[2]), convert(S, σ[3])
    τok = _nonnegative_ok(convert(R, τ[1])) & _nonnegative_ok(convert(R, τ[2]))
    return _mgga_domain_excess(_sigma_ab_sure(_evaluation_type(f, S, k), aa, ab, bb) & τok, f, k, ρ, σ, τ)
end

@inline function _inputs_key(f::AbstractMGGA, ::Val, ρ::Base.IEEEFloat, σ::Base.IEEEFloat, τ::Base.IEEEFloat)
    R = _domain_type(f, (ρ, σ, τ))
    return (_ubits(convert(R, ρ)), _ubits(convert(R, σ)))
end

@inline function _inputs_key(f::AbstractMGGA, ::Val, ρ::NTuple{2, Base.IEEEFloat}, σ::NTuple{3, Base.IEEEFloat}, τ::NTuple{2, Base.IEEEFloat})
    R = _domain_type(f, (ρ..., σ..., τ...))
    a, b = convert(R, ρ[1]), convert(R, ρ[2])
    aa, ab, bb = convert(R, σ[1]), convert(R, σ[2]), convert(R, σ[3])
    return (max(_ubits(a), _ubits(b), _ubits(a + b)), max(_ubits(aa), _ubits(abs(ab)), _ubits(bb)))
end

@inline _inputs_key_limit(f::AbstractMGGA, ::Val{K}, ρ::Base.IEEEFloat, σ::Base.IEEEFloat, τ::Base.IEEEFloat) where {K} =
    (R = _domain_type(f, (ρ, σ, τ)); (_ubits(_mgga_density_max(f, R, Val(K))), _ubits(floatmax(R))))
@inline _inputs_key_limit(f::AbstractMGGA, ::Val{K}, ρ::NTuple{2, Base.IEEEFloat}, σ::NTuple{3, Base.IEEEFloat}, τ::NTuple{2, Base.IEEEFloat}) where {K} =
    (R = _domain_type(f, (ρ..., σ..., τ...)); (_ubits(_mgga_density_max(f, R, Val(K))), _ubits(floatmax(R))))

# Whether |σαβ| ≤ √σαα·√σββ·(1 + 8·eps(S)), the bound of `_inputs_ok`, holds, decided without square
# roots for finite σαα, σββ ≥ 0 (where it fails, `_inputs_ok` decides): |σαβ| is at most min(σαα, σββ), which is at most the
# geometric mean, also as evaluated; or (σαβ)² + t < σαα·σββ·(1 + 8·eps) with t = floatmin/eps, which holds only where the
# product is above t and so has its relative accuracy, and not where both sides overflow. The evaluated bound is at least
# √(σαα·σββ)·(1 + 11u), u = eps/2, and the evaluated test bounds |σαβ| by √(σαα·σββ)·(1 + 10u), so
# that σαβ = ±√σαα·√σββ, the largest that a computed geometric mean gives, is sure.
@inline function _sigma_ab_sure(aa::S, ab::S, bb::S) where {S}
    x = abs(ab)
    return (x <= min(aa, bb)) | (muladd(x, x, floatmin(S) / eps(S)) < aa * bb * (1 + 8 * eps(S)))
end

# In Float32 the product leaves the range of the type where the components are far from 1, so the test is (|σαβ|/hi)·|σαβ| ≤ lo·(1 + 6·eps)
# with lo and hi the smaller and the larger of σαα, σββ. A small lo is multiplied by 2^80 on both sides, which is exact, so that neither side
# underflows down to the smallest positive lo: σ is that small in the tail of a molecule. For |σαβ| ≤ 2^124·lo, underflow of the
# quotient, at most 2^-150, changes the left side by less than eps·lo/4, and each side has two roundings at most, so that the test bounds
# |σαβ| by √(σαα·σββ)·(1 + 10u) as above.
@inline function _sigma_ab_sure(aa::Float32, ab::Float32, bb::Float32)
    x, lo, hi = abs(ab), min(aa, bb), max(aa, bb)
    s = ifelse(lo < _SMALL_SIGMA, _SMALL_SIGMA_SCALE, one(Float32))
    return (x <= lo) | ((x <= lo * _SIGMA_AB_RATIO) & (x / hi * (x * s) <= lo * s * (1 + 6 * eps(Float32))))
end
const _SMALL_SIGMA, _SMALL_SIGMA_SCALE, _SIGMA_AB_RATIO = Float32(0x1p-40), Float32(0x1p80), Float32(0x1p124)

# The same in the type E in which the functional is evaluated. The squares and the product of Float32 and Float16 numbers are
# exact in Float64, where none of them underflows or overflows: the test is (σαβ)² ≤ σαα·σββ·(1 + 8·eps(S)) there. A loop that
# evaluates in Float64 holds the inputs in that type already; one that evaluates in Float32 may run on a device without Float64.
@inline _sigma_ab_sure(::Type, aa::S, ab::S, bb::S) where {S} = _sigma_ab_sure(aa, ab, bb)
@inline function _sigma_ab_sure(::Type{Float64}, aa::S, ab::S, bb::S) where {S <: Union{Float32, Float16}}
    x = Float64(ab)
    return x * x <= Float64(aa) * Float64(bb) * (1 + 8 * Float64(eps(S)))
end

# The bound of `_sigma_ab_sure` with the range of the product σαα·σββ tested by itself, in place of a term added to (σαβ)²: three more
# comparisons and no multiply-add. The loops of the functionals that `_sigma_ab_by_range` names are 5 to 18 % faster with it at
# order 2 in Float64 on Apple M-series, and on x86-64 none of them is more than 2 % slower; the loops of most others are not faster.
@inline function _sigma_ab_in_range(aa::S, ab::S, bb::S) where {S <: Base.IEEEFloat}
    x, lo, p = abs(ab), min(aa, bb), aa * bb
    return iszero(x) | ((x <= lo) & (lo >= floatmin(S))) | ((x * x <= p * (1 + 8 * eps(S))) & (p >= floatmin(S) / eps(S)) & (p <= floatmax(S) / 4))
end
_sigma_ab_by_range(::AbstractGGA, ::Val) = false

"""
    _gga_domain_excess(f, Val(K), ρ, σ)

A signed integer at most zero only where `_gga_domain_ok(f, Val(K), ρ, σ)` holds, wherever the
inputs are finite and nonnegative and the total density is at most n_max (the conditions of the
keys of `_inputs_key`). The fallback is −1 where `_gga_domain_ok` holds and 1
elsewhere.
"""
@inline _gga_domain_excess(f::AbstractGGA, k::Val, ρ, σ) = _excess(_gga_domain_ok(f, k, ρ, σ))

# The same for `_mgga_domain_ok` of a meta-GGA, and 1 where `ok`, the conditions on the other inputs, is false.
@inline _mgga_domain_excess(ok::Bool, f::AbstractMGGA, k::Val, ρ, σ, τ) = _excess(ok & _mgga_domain_ok(f, k, ρ, σ, τ))

# At most zero only where a reduced gradient evaluated as fl((√σ/√(c·n^(p/3)))²) is at most 2^M,
# where the evaluated form builds powers of n up to n^(q/3) (`_pbe_x_s2_unchecked` and `_lyp_c_s2`:
# n^(4/3); `_pbe_t_scale`: n^(7/3)), for 0 ≤ σ ≤ floatmax, the factor c (or a lower bound of it) and
# n ≤ nhi, which the caller guarantees wherever the value decides (up to a rounding, which the
# margin of 8 in the exponents below covers), with σ and n raised to `σfloor` and `nfloor` where these
# are given. It is decided by integer arithmetic on the bit patterns of σ and n: the bits of a
# positive float x, read as a fixed-point number (`_log2_fixed`), are ℓ(x) = e + m for
# x = (1 + m)·2^e, and log2(x) − 0.0861 ≤ ℓ(x) ≤ log2(x) for a normal x (log2(x) ≤ ℓ(x) + 0.0861 also
# for zero and the subnormal numbers). The value is at most zero where
# 3ℓ(σ) − p·ℓ(n) ≤ 3(M + ℓ(c) − 0.0861 − 0.01), so that log2 of the exact reduced gradient is at
# most M − 0.01, a margin that covers the rounding of the evaluated form and of the fixed-point
# numbers; and where n is normal (the domain of `fast_cbrt`) and n^(q/3) lies between 2^(emin + 8)
# and 2^(emax − 8), so that no factor of the evaluated form overflows or loses precision to
# underflow: 3(emin + 8)/8 ≤ ℓ(n) (for every q ≤ 8, one bound, so that the terms of a sum share
# it), and ℓ(n) ≤ 3(emax − 8)/q − 0.0861, which is not tested where ℓ(nhi) meets it (the comparison
# of constants is decided when the method is compiled). The bound takes ℓ(c) ≤ log2(c) and only integers: a device has no log2
# that its compiler evaluates at a constant, and may have no Float64. Other types give 1.
@inline function _ratio_excess(
        σ::R, n::R, ::Val{p}, ::Val{q}, c::R, M::Int, nhi::R; σfloor = nothing, nfloor = nothing
    ) where {R <: Union{Float32, Float64}, p, q}
    ln = _log2_at_least(n, nfloor)
    I = typeof(ln)
    one_ = 2.0^_LOG2_FRACTION_BITS
    emin, emax = exponent(floatmin(R)), exponent(floatmax(R))
    bound = I(3) * (I(M) << _LOG2_FRACTION_BITS + _log2_fixed(c)) - ceil(I, 3 * 0.0961 * one_)
    lo, hi = ceil(I, 3 * (emin + 8) / 8 * one_), floor(I, (3 * (emax - 8) / q - 0.0861) * one_)
    upper = ifelse(_log2_fixed(nhi) <= hi, -one(I), ln - hi)
    return max(I(3) * _log2_at_least(σ, σfloor) - I(p) * ln - bound, lo - ln, upper)
end

# ℓ(max(x, floor)) = max(ℓ(x), ℓ(floor)), as ℓ increases with a nonnegative x.
@inline _log2_at_least(x, ::Nothing) = _log2_fixed(x)
@inline _log2_at_least(x, floor) = max(_log2_fixed(x), _log2_fixed(floor))
@inline _ratio_excess(σ, n, ::Val, ::Val, c, M::Int, nhi; σfloor = nothing, nfloor = nothing) = Int32(1)

# ℓ(x)·2^19 for a nonnegative float x: its bit pattern with the exponent bias removed, as a
# fixed-point number with 19 fraction bits (the lower mantissa bits are dropped), in an integer as
# wide as x; 8ℓ(x)·2^19 and the bound of `_ratio_excess` stay within `Int32` for a `Float32`.
const _LOG2_FRACTION_BITS = 19
@inline _log2_fixed(x::Float64) = (reinterpret(Int64, x) >> 33) - (Int64(1023) << 19)
@inline _log2_fixed(x::Float32) = (reinterpret(Int32, x) >> 4) - (Int32(127) << 19)
