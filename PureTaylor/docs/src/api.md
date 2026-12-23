# API

The documentation of each function. `Taylor`, `variable`, `constant`, `value`, `derivatives`,
`substitute` and the `fast_*` functions other than those named in the next sentence are exported. `coefficient`,
`power_series`, `compose`, `fast_cbrt_twostep`, `fast_cbrt_pair`, `fast_div` and `fast_inv` are public but not exported: call them as `PureTaylor.coefficient`, and so on.

## Construction and read-out

Create Taylor numbers with `variable` and `constant`, and read results with `value`,
`derivatives` and `coefficient`. `substitute` changes variables.

```@docs
Taylor
variable
constant
value
derivatives
PureTaylor.coefficient
substitute
```

## Arithmetic and elementary functions

`+`, `-`, `*`, `/`, `inv` and integer powers work as for any number and have no entry of their
own. The entries below state where each function takes its value from and what happens at a
singular point.

```@docs
Base.sqrt(::Taylor)
Base.cbrt(::Taylor)
Base.:^(::Taylor, ::Real)
PureTaylor.power_series
Base.:^(::Taylor, ::Taylor)
Base.exp(::Taylor)
Base.expm1(::Taylor)
Base.log(::Taylor)
Base.log1p(::Taylor)
Base.atan(::Taylor)
Base.sin(::Taylor)
Base.asinh(::Taylor)
PureTaylor.compose
```

## Conversion, promotion and comparison

These methods make a `Taylor` usable wherever Julia expects a `Real`.

```@docs
Base.convert(::Type{Taylor{N, K, M, T, L}}, ::Real) where {N, K, M, T, L}
Base.promote_rule(::Type{Taylor{N, K, M, T, L}}, ::Type{S}) where {N, K, M, T, L, S <: Real}
Base.float(::Type{Taylor{N, K, M, T, L}}) where {N, K, M, T, L}
Base.Float64(::Taylor{N, K, M, T, L}) where {N, K, M, T, L}
Base.:<(::Taylor, ::Taylor)
```

## Fast functions

Domains and measured accuracy are on [Fast functions](fast.md).

```@docs
fast_sqrt
fast_cbrt
fast_invcbrt
PureTaylor.fast_cbrt_twostep
PureTaylor.fast_cbrt_pair
PureTaylor.fast_div
fast_log
fast_log1p
fast_exp
fast_expm1
fast_atan
fast_asinh
```

## Special functions

Base has none of these. They take floats and Taylor numbers; call them as `PureTaylor.erf`, and so on.

```@docs
PureTaylor.erf
PureTaylor.expint_e1
PureTaylor.lambertw
PureTaylor.dilog
PureTaylor.besseli0
```
