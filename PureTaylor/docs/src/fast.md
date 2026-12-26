# Fast functions

`fast_sqrt`, `fast_cbrt`, `fast_invcbrt`, `fast_log`, `fast_log1p`, `fast_exp`, `fast_expm1` and
`fast_atan` are replacements for the Base functions, written so that a loop over many points can
be vectorized (see reason 6 of [Why it is fast](performance.md)). They give up two things in
exchange: their domains are not checked, and their rounding error is slightly larger.

## What they are

For `Float32` and `Float64` each function compiles to code with no calls other than LLVM
intrinsics, no throws and no data-dependent branches. Where a choice is needed, as in the argument reduction of `fast_atan`, both results are computed
and one is selected without a branch.

Their domains are documented and not checked; outside a domain the result is unspecified. Any
other `Real` (a `BigFloat`, for example) falls back to the Base function.

On a `Taylor` number the value comes from the scalar function and the higher coefficients from
the same formulas as the Base-named methods (see
[The mathematics](math.md), "Elementary functions"). So `fast_exp(a)` and `exp(a)` differ only
in how ``e^{a_0}`` is computed.

## Domains

| function | domain, `Float32` and `Float64` |
|:---------|:--------------------------------|
| `fast_sqrt` | `x ≥ 0` |
| `fast_cbrt`, `fast_invcbrt`, `fast_log` | positive normal `x` |
| `fast_log1p` | `x > -1` with `1 + x` normal |
| `fast_exp`, `fast_expm1` | `abs(x) ≤ 700` for `Float64`, `abs(x) ≤ 85` for `Float32` |
| `fast_atan` | finite `x` |

A *normal* number is one that is not zero, not subnormal, not infinite and not `NaN`.

## Accuracy

Errors are given in *ulps*: units of the spacing between neighboring floating-point numbers at
the result. An error of at most 0.5 ulp is the best possible (the correctly rounded result).

`fast_sqrt` is the correctly rounded hardware square root, equal to Base's `sqrt` on its domain.

The tests bound `fast_atan` at 2 ulps and the other kernels at 4 ulps. Largest error measured over every `Float32` of each
domain (Julia 1.13, Apple M-series), in ulps of the correctly rounded result: `cbrt` 1, `invcbrt` 1,
`log` 1, `log1p` 1, `exp` 1, `expm1` 2. For `Float64`, over 10⁷ log-uniform samples per domain
plus the ends, the powers of two and the region near the zero of `log`, `log1p` and `expm1`, against a
128-bit `BigFloat` reference, in ulps: `cbrt` 1.3314, `invcbrt` 1.6275, `log` 0.8489, `log1p` 1.4369,
`exp` 1.0404, `expm1` 2.2245. The `Float64` figures are sampled, not exhaustive.

`fast_atan` is bounded at 2 ulps in both precisions: `Float32` against Base's `atan` in `Float64`
rounded to `Float32`, `Float64` against a 128-bit `BigFloat` reference.
Largest error measured: 1.0 ulps over every `Float32` against the `Float64` reference (1.3314
ulps against `BigFloat`), and 1.3197 ulps (`Float64`) over 10⁷ log-uniform samples, half of each
sign, plus points on both sides of each reduction boundary.

`PureTaylor.fast_cbrt_twostep` (public, not exported) is `fast_cbrt` with two third-order steps
to the inverse cube root in `Float64` in place of the two fourth-order ones, for loops where that is measured
to matter: 1.3637 ulps over the same `Float64` samples. In `Float32` it is `fast_cbrt`.

`PureTaylor.fast_cbrt_pair` (public, not exported) returns `(fast_cbrt(x), fast_invcbrt(x))` from
the one inverse cube root `fast_cbrt` is formed from, for code that needs both powers of one `x`.

`PureTaylor.fast_div(a, b)` and `PureTaylor.fast_inv(b)` (public, not exported) are `a / b` and `inv(b)` with one division
in all, for the reciprocal of the value of `b`; the value of the result has a second rounding. For numbers, and for
series with only a value, they are the division. `value(b)` and its reciprocal must be normal.

Source: the test items "fast kernels: Float32 accuracy, exhaustive" and "fast kernels: Float64
accuracy, 10^7 samples" in `test/fast_tests.jl`.
