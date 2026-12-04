# API

## Construction and read-out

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
PureTaylor.compose
```

## Conversion, promotion and comparison

```@docs
Base.convert(::Type{Taylor{N, K, M, T, L}}, ::Real) where {N, K, M, T, L}
Base.promote_rule(::Type{Taylor{N, K, M, T, L}}, ::Type{S}) where {N, K, M, T, L, S <: Real}
Base.float(::Type{Taylor{N, K, M, T, L}}) where {N, K, M, T, L}
Base.Float64(::Taylor{N, K, M, T, L}) where {N, K, M, T, L}
Base.:<(::Taylor, ::Taylor)
```

## Fast functions

```@docs
fast_sqrt
fast_cbrt
fast_invcbrt
fast_log
fast_log1p
fast_exp
fast_expm1
fast_atan
```
