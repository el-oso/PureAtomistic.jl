# PureTaylor

PureTaylor computes derivatives of a formula, to any order and in several variables, by evaluating
the formula once on *Taylor numbers*. A Taylor number is a Taylor polynomial cut off at a chosen
degree ``K`` and treated as a single number: you can add, multiply and divide it, and take its
`exp`, `log` or `sqrt`. The result of the formula is again a Taylor number, and its coefficients
are the derivatives of the formula divided by factorials.

No formula for any derivative is written by hand, and no finite differences are taken. The
derivatives are exact up to floating-point rounding.

```julia
using PureTaylor

# f(x, y) = x²·y at (2, 3), with every partial derivative up to order 2.
x = variable(Val(2), Val(2), Val(1), 2.0)
y = variable(Val(2), Val(2), Val(2), 3.0)
f = x^2 * y
value(f)                       # 12.0
derivatives(f, (1.0, 1.0))     # (12.0, 12.0, 4.0, 6.0, 4.0, 0.0), in multi-index order
```

The call `variable(Val(2), Val(2), Val(1), 2.0)` reads: of 2 variables, to order 2, this is
variable number 1, and its value is 2.0. The six results are
``f``, ``\partial f/\partial x``, ``\partial f/\partial y``, ``\partial^2 f/\partial x^2``,
``\partial^2 f/\partial x\,\partial y`` and ``\partial^2 f/\partial y^2``:
for ``f = x^2 y`` at ``(2, 3)`` these are ``12``, ``2xy = 12``, ``x^2 = 4``, ``2y = 6``,
``2x = 4`` and ``0``.

## What is provided

- **The number type** [`Taylor`](@ref), created by [`variable`](@ref) and [`constant`](@ref) and
  read by [`value`](@ref), [`derivatives`](@ref) and `PureTaylor.coefficient`.
- **Arithmetic**: `+`, `-`, `*`, `/`, `inv`, and integer and real powers.
- **Elementary functions**: `sqrt`, `cbrt`, `exp`, `expm1`, `log`, `log1p` and `atan`. Any other
  function of one variable (`sin`, for example) goes through `PureTaylor.compose`, which takes the
  function's derivatives at the value.
- **Change of variables**: [`substitute`](@ref).
- **Fast functions**: `fast_sqrt`, `fast_cbrt`, `fast_invcbrt`, `fast_log`, `fast_log1p`,
  `fast_exp`, `fast_expm1` and `fast_atan`, written so that a loop over many points can be
  vectorized.

A `Taylor` is a `Real`, so code written for real numbers accepts it. Its coefficients can be
`Float64`, `Float32`, `Rational` or another real number type.

PureTaylor requires Julia 1.13 or later. Its only dependency is StrictMode, which checks that the
package's functions are type-stable and allocate no memory.

## Where to read next

| page | what it answers |
|:-----|:----------------|
| [The mathematics](math.md) | What a truncated Taylor number is, how arithmetic and functions act on it, how partial derivatives and higher orders come out |
| [Implementation](implementation.md) | How the type stores its coefficients and how each operation is turned into code |
| [Why it is fast](performance.md) | The reasons for the speed, each with its measurement or check |
| [Fast functions](fast.md) | The `fast_*` functions: domains and measured accuracy |
| [Glossary](glossary.md) | The Julia and computing terms used on these pages |
| [API](api.md) | The documentation of each function |
