# Implementation

This page describes how the mathematics of [the previous page](math.md) is laid out in code: what
a `Taylor` value holds, what its type records, and how each operation becomes machine code. The
terms in *italics* on first use are defined in the [Glossary](glossary.md).

## The type

A Taylor number is one small structure with a single field:

```julia
struct Taylor{N, K, M, T, L} <: Real
    c::NTuple{L, T}     # the coefficients
end
```

The field `c` is an *`NTuple`*: a fixed-length list of `L` numbers of type `T`. Everything else
about the number is in its five *type parameters*, which are known when the code is compiled, not
looked up while it runs.

| parameter | meaning |
|:----------|:--------|
| `N` | number of variables ``n`` (1 to 63) |
| `K` | highest total degree kept |
| `M` | *bit mask* of the variables this number depends on (see "Masks" below) |
| `T` | type of each coefficient, such as `Float64` |
| `L` | number of stored coefficients |

The value `x^2 * y` from the home page has the type `Taylor{2, 2, 3, Float64, 6}`: 2 variables,
order 2, depending on both (mask `3` is binary `11`), six `Float64` coefficients.

The coefficients are the normalized ones, ``c_\alpha = \partial^\alpha f/\alpha!``, in the order
given on the mathematics page: by total degree, then descending lexicographic. `c[1]` is the
value.

Because the type is *immutable* and holds only plain numbers, a `Taylor` with floating-point
coefficients is an *`isbits`* value: a block of `L` numbers with no pointer and no header. The
six-coefficient example occupies 48 bytes, exactly six `Float64`. Such a value lives in processor
registers or on the *stack*; creating one does not ask the memory manager for anything.

`Taylor` is a subtype of `Real`. A function written for real numbers therefore accepts a Taylor
number without change, as long as it uses only the operations listed on the home page.

## Creating and reading

- `variable(Val(N), Val(K), Val(i), x)` is the seed ``x + u_i``. It depends on variable ``i``
  alone, so it stores only the ``K + 1`` powers of ``u_i``: the coefficients ``(x, 1, 0, \dots)``
  and the mask with bit ``i`` set. An optional fifth argument is the scale ``s`` of
  scaled seeds (see [The mathematics](math.md)).
- `constant(Val(N), Val(K), x)` has mask 0 and one coefficient.
- `value(a)` is `a.c[1]`.
- `derivatives(a, invscale)` multiplies each coefficient by ``\alpha!`` and by the inverse scales,
  and returns one entry for **every** multi-index of ``n`` variables up to degree ``K``, with
  zero for those the mask does not store.
- `PureTaylor.coefficient(a, α)` returns one ``c_\alpha``, or zero if it is not stored.

*`Val(2)`* wraps the number 2 so that it becomes part of a type. That is how `N`, `K` and the
variable index reach the compiler as constants.

## Masks

A formula in several variables is usually built from pieces that depend on only some of them. In
`x^2 * y`, the factor `x^2` does not depend on ``y``, so all its coefficients with a power of
``u_2`` are zero. PureTaylor does not store those zeros.

The mask `M` records which variables a number depends on: bit ``i - 1`` is set when variable
``i`` can have nonzero higher-order terms. Only the multi-indices that use those variables are
stored, so

```math
L = \binom{m + K}{K}, \qquad m = \text{number of bits set in } M .
```

Examples with three variables and ``K = 2``:

| expression | mask `M` (binary) | stored multi-indices | `L` |
|:-----------|:------------------|:---------------------|----:|
| `constant` | `000` | ``(0,0,0)`` | 1 |
| `x` | `001` | ``(0,0,0)``, ``(1,0,0)``, ``(2,0,0)`` | 3 |
| `x * z` | `101` | ``(0,0,0)``, ``(1,0,0)``, ``(0,0,1)``, ``(2,0,0)``, ``(1,0,1)``, ``(0,0,2)`` | 6 |
| `x * z + y` | `111` | all ten | 10 |

The mask of a sum, product or quotient is the union (bitwise OR) of the masks of its operands. It
is part of the result's type, so it is worked out when the code is compiled. A function of an
elementary function keeps the mask of its argument.

The mask describes which coefficients *can* be nonzero, not which ones are. `x - x` still has the
mask of `x`.

## How an operation becomes code

Each operation has a different list of coefficient pairs for every combination of `N`, `K` and
masks. PureTaylor writes a separate method body for each combination, using a
*generated function*: a function whose body is produced by a small program that runs once, when
the method is first compiled for given types.

For the product, that program lists, for each stored multi-index ``\gamma`` of the result, the
pairs of stored indices with ``\alpha + \beta = \gamma``, and writes the sum as one expression.
For two numbers in one variable with ``K = 2`` the generated body is

```julia
Taylor{N, K, 1, T, 3}((
    a.c[1] * b.c[1],
    _fma(a.c[2], b.c[1], a.c[1] * b.c[2]),
    _fma(a.c[3], b.c[1], _fma(a.c[2], b.c[2], a.c[1] * b.c[3])),
))
```

and for `x * y` with two variables, where each factor depends on one variable, it is

```julia
Taylor{N, K, 3, T, 6}((
    a.c[1] * b.c[1], a.c[2] * b.c[1], a.c[1] * b.c[2],
    a.c[3] * b.c[1], a.c[2] * b.c[2], a.c[1] * b.c[3],
))
```

This is called *unrolled* code: there is no loop, no index arithmetic and no test for zero at run
time. Which coefficients to multiply was decided when the method was generated.

`_fma(x, y, z)` computes ``x\,y + z`` with a single rounding, using the processor's fused
multiply-add instruction (*`fma`*). It is used instead of leaving the choice to the compiler so
that the same product gives bit-for-bit the same result wherever it is compiled.

The other operations are generated the same way:

- **Sum and difference**: one addition per stored coefficient, or a copy where only one operand
  stores it.
- **Division**: the recurrence of the mathematics page, one statement per coefficient.
- **Elementary functions**: the numbers ``d_k`` are computed from the value (one call of the
  scalar `exp`, `log`, ...), and `compose` performs the ``K`` Horner steps. Step ``j`` uses a
  product limited to the degree that can still survive, and skips the constant term of ``h``,
  which is zero. Above 126 coefficients `log` and `log1p` instead solve ``b\,L' = a'`` (``b = a``,
  or ``1 + a`` for `log1p`) with Euler's operator: with ``u_\alpha = |\alpha|\,L_\alpha`` and
  ``y = b_0``, ``u_\alpha = (|\alpha|\,a_\alpha - \sum_{\beta \ne 0} a_\beta\,u_{\alpha-\beta})/y``,
  one product's worth of multiply-adds. Their coefficients then differ from the unrolled form in
  the last bits.
- **Integer powers**: for a literal exponent such as `x^3` the sequence of squarings and products
  is fixed when the method is generated.
- **`substitute`**: the monomials ``\prod_i h_i^{\alpha_i}`` are built by products, each from a
  lower one, and added with their coefficients.

## Small, medium and large series

Unrolled code grows with the number of coefficient pairs, so it cannot be used at every size. Three
constants in `src/loops.jl` set the limits.

| stored coefficients | form of the code |
|:--------------------|:-----------------|
| up to 21 (`_INLINE_MAX`), up to order 2 up to 55 (`_INLINE_MAX_ORDER_2`) | unrolled, and *inlined* into the calling function |
| more, up to 126 (`_UNROLL_MAX`) | unrolled; inlining is left to the compiler |
| above 126 | a loop over index tables |

*Inlining* copies the body of an operation into the function that calls it, so that a formula
made of many Taylor operations compiles to one block of arithmetic with no function calls.

The **loop form** does the same arithmetic in the same order as the unrolled form, but reads the
pairs from tables. The tables are built when the method is generated and stored as constants.
For `isbits` coefficient types the result is written to a fixed-size array on the stack. The
product kernels leave out the products of a block of coefficients that are exact zeros with a
block of finite numbers; such a product would add a zero, which changes a sum only in the sign of
a zero sum, and where a sum comes out -0 the chain's sign is settled from the blocks left out or
the chain runs again with every product. The two forms therefore give the same bits, the sign of
a zero included; the tests compare them with `==`, and the products with blocks of zeros
coefficient by coefficient with `===`. The exception is `log` and `log1p`, computed by the recurrence above;
the tests compare them with the composed series in 512-bit `BigFloat`. How the loops are
organized is on [Why it is fast](performance.md) (reason 7).

The reasons for the two limits, with their measurements, are on
[Why it is fast](performance.md).

## Source files

| file | contents |
|:-----|:---------|
| `src/indices.jl` | the multi-index lists: all of them, and those stored for a mask |
| `src/type.jl` | the `Taylor` type, `variable`, `constant`, `value`, `coefficient`, `derivatives` |
| `src/arith.jl` | sum, product, division, integer powers |
| `src/univariate.jl` | `compose` and the elementary functions |
| `src/fast.jl` | the `fast_*` functions |
| `src/substitute.jl` | change of variables |
| `src/real.jl` | conversion, promotion and comparison, which make `Taylor` behave as a `Real` |
| `src/loops.jl` | the size limits, `_fma`, the stack arrays and the chain tables of the loop forms |

## How the properties are checked

- **No allocation, stable types.** The module ends with `@strict_policy (:typestable, :noalloc)`
  of StrictMode. The test items "StrictMode policy holds in PureTaylor" and "StrictMode gates
  reject the failing control" (`test/strict_tests.jl`) examine every compiled method of the
  package.
- **Loop form equals unrolled form.** `test/loop_tests.jl` compares the two on both sides of the
  126-coefficient limit.
- **Values.** The tests compare results with exact integer arithmetic, with closed-form
  derivatives in `BigFloat`, and with nested ForwardDiff (`test/arith_tests.jl`,
  `test/univariate_tests.jl`, `test/substitute_tests.jl`, `test/type_tests.jl`).
- **Standalone programs.** The item "TrimCheck: exported functions" (`test/trim_tests.jl`) runs
  TrimCheck, the check for programs built with *trimming*, on every exported function in `Float64`
  and `Float32`.
