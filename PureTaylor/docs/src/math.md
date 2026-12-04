# The mathematics

This page explains what a Taylor number is and why ordinary arithmetic on it produces
derivatives. It starts with one variable and then extends to several.

## A truncated Taylor number

Take a smooth function ``f`` and a point ``x_0``. Its Taylor polynomial of degree ``K`` in the
increment ``u = x - x_0`` is

```math
f(x_0 + u) \approx c_0 + c_1 u + c_2 u^2 + \dots + c_K u^K, \qquad c_k = \frac{f^{(k)}(x_0)}{k!}.
```

A **Taylor number** is the list of coefficients ``(c_0, c_1, \dots, c_K)``. The first entry
``c_0`` is the value ``f(x_0)``. The others are the derivatives divided by factorials, so the
``k``-th derivative is ``k!\,c_k``.

All arithmetic is done **modulo ``u^{K+1}``**: every term of degree above ``K`` is dropped as
soon as it appears. For a math major, the Taylor numbers of order ``K`` are the ring
``\mathbb{R}[u]/(u^{K+1})``.

Dropping the high terms loses nothing that is needed. The coefficient of ``u^k`` in a sum, a
product or a composition depends only on the coefficients of degree ``k`` and below of the
operands. So the result of truncated arithmetic is exactly the degree-``K`` Taylor polynomial of
the result, not an approximation of it.

## Where the derivatives come from

The independent variable itself is the Taylor number ``x_0 + u``, with coefficients
``(x_0, 1, 0, \dots, 0)``. This is called the **seed**. Evaluate a formula on the seed with
truncated arithmetic, and the result holds the Taylor coefficients of the formula at ``x_0``.

Example with ``K = 3``, ``f(x) = x^3`` at ``x_0 = 2``:

```math
(2 + u)^2 = 4 + 4u + u^2, \qquad (2 + u)^3 = 8 + 12u + 6u^2 + u^3 .
```

Multiplying the coefficients by ``0!, 1!, 2!, 3!`` gives ``f = 8``, ``f' = 12``, ``f'' = 12``,
``f''' = 6``, which are ``x^3``, ``3x^2``, ``6x`` and ``6`` at ``x = 2``.

```julia
x = variable(Val(1), Val(3), Val(1), 2.0)   # 1 variable, order 3, variable 1, value 2.0
(x^3).c                        # (8.0, 12.0, 6.0, 1.0): the coefficients c_k
derivatives(x^3, (1.0,))       # (8.0, 12.0, 12.0, 6.0): the derivatives k!·c_k
```

## Addition and multiplication

Let ``a = \sum_k a_k u^k`` and ``b = \sum_k b_k u^k``.

The sum is taken coefficient by coefficient: ``(a \pm b)_k = a_k \pm b_k``.

The product is the product of the two polynomials, cut off at degree ``K``:

```math
(a\,b)_k = \sum_{i=0}^{k} a_i\, b_{k-i}, \qquad k = 0, \dots, K .
```

This sum is called a convolution. It has no binomial factors, because the coefficients are stored
already divided by factorials. Written for derivatives instead, the same rule is Leibniz's
product rule ``(fg)^{(k)} = \sum_i \binom{k}{i} f^{(i)} g^{(k-i)}``; dividing by ``k!`` removes
the binomials.

For ``a = 1 + 2u + 3u^2`` and ``b = 4 + 5u + 6u^2`` with ``K = 2``:
``a\,b = 4 + (1\cdot 5 + 2\cdot 4)u + (1\cdot 6 + 2\cdot 5 + 3\cdot 4)u^2 = 4 + 13u + 28u^2``.

An integer power is a chain of products. PureTaylor uses repeated squaring, so `a^8` takes
three products, not seven.

## Division

The quotient ``c = a/b`` is the series that satisfies ``b\,c = a``. Writing out the product rule
for ``b\,c`` and solving for the highest coefficient gives a recurrence:

```math
c_k = \frac{1}{b_0}\Bigl(a_k - \sum_{i=1}^{k} b_i\, c_{k-i}\Bigr), \qquad k = 0, 1, \dots, K .
```

Each ``c_k`` uses only the coefficients ``c_0, \dots, c_{k-1}`` found before it. The reciprocal
`inv(b)` is the same recurrence with ``a = 1``.

For the ``a`` and ``b`` above: ``c_0 = 1/4``, ``c_1 = (2 - 5\cdot\tfrac14)/4 = 0.1875``,
``c_2 = (3 - 5\cdot 0.1875 - 6\cdot 0.25)/4 = 0.140625``.

## Elementary functions

Split a Taylor number into its value and the rest: ``a = a_0 + h``, where ``h`` has no constant
term. Then ``h^{K+1} = 0`` in truncated arithmetic, because every term of ``h^{K+1}`` has degree
at least ``K + 1``. So the Taylor series of a function ``g`` around ``a_0`` stops after ``K + 1``
terms, and it is exact:

```math
g(a) = g(a_0 + h) = \sum_{k=0}^{K} d_k\, h^k, \qquad d_k = \frac{g^{(k)}(a_0)}{k!} .
```

This one formula covers every elementary function. Each function supplies its numbers ``d_k``
at the value ``a_0``, and the powers of ``h`` are Taylor-number products:

- **`exp`**: ``d_k = e^{a_0}/k!``.
- **`log`**: ``d_0 = \log a_0`` and ``d_k = (-1)^{k-1}/(k\,a_0^k)`` for ``k \ge 1``.
- **real power ``a^p``**, including `sqrt` (``p = 1/2``) and `cbrt` (``p = 1/3``):
  ``d_k = a_0^p \binom{p}{k} / a_0^k``, with the generalized binomial coefficient built by
  ``\binom{p}{k} = \binom{p}{k-1}\,(p - k + 1)/k``.
- **`atan`**: ``d_0 = \arctan a_0`` and ``d_k = q_{k-1}/k``, where ``q_j`` are the Taylor
  coefficients of the derivative ``1/(1 + t^2)`` at ``t = a_0``:
  ``q_0 = 1/(1 + a_0^2)`` and ``q_j = -(2 a_0\, q_{j-1} + q_{j-2})/(1 + a_0^2)``, with
  ``q_{-1} = 0``.
- **`expm1`** and **`log1p`** have the series of `exp` and of `log` at ``1 + a_0``; only the
  value ``d_0`` is computed differently, to stay accurate near zero.
- **Taylor exponent**: ``a^b = \exp(b \log a)``.

The polynomial ``\sum_k d_k h^k`` is evaluated by Horner's rule,

```math
g(a) = d_0 + h\,\bigl(d_1 + h\,(d_2 + \dots + h\, d_K)\bigr),
```

which takes ``K`` products. The innermost bracket will still be multiplied by ``h`` several
times, and each multiplication raises the degree by at least one, so the early products are
computed only up to the degree that can survive.

For a function that PureTaylor does not provide, `PureTaylor.compose` applies the same formula to
numbers ``d_k`` that you supply. For `sin` at ``x_0 = 2`` to order 3:

```julia
x = variable(Val(1), Val(3), Val(1), 2.0)
s, c = sin(2.0), cos(2.0)
PureTaylor.compose(x, (s, c, -s / 2, -c / 6), 1.0)   # the series of sin(x)
```

A function is singular where its derivatives do not exist. `sqrt` at value 0 returns the value 0
and `NaN` for every higher coefficient.

## Several variables

With ``n`` variables the increment is a vector ``u = (u_1, \dots, u_n)``, and the Taylor
polynomial has one coefficient for each **multi-index** ``\alpha = (\alpha_1, \dots, \alpha_n)``
of non-negative integers. With the usual notation

```math
|\alpha| = \alpha_1 + \dots + \alpha_n, \qquad
\alpha! = \alpha_1! \cdots \alpha_n!, \qquad
u^\alpha = u_1^{\alpha_1} \cdots u_n^{\alpha_n}, \qquad
\partial^\alpha = \frac{\partial^{|\alpha|}}{\partial x_1^{\alpha_1} \cdots \partial x_n^{\alpha_n}},
```

the polynomial of total degree ``K`` is

```math
f(x_0 + u) \approx \sum_{|\alpha| \le K} c_\alpha\, u^\alpha, \qquad
c_\alpha = \frac{\partial^\alpha f(x_0)}{\alpha!} .
```

Everything above carries over with ``k`` replaced by ``\alpha``:

- variable ``i`` is seeded as ``x_{0,i} + u_i``;
- sums are coefficient by coefficient;
- the product is ``(a\,b)_\gamma = \sum_{\alpha + \beta = \gamma} a_\alpha\, b_\beta`` for
  ``|\gamma| \le K``;
- division is ``c_\alpha = \bigl(a_\alpha - \sum_{0 < \beta \le \alpha} b_\beta\, c_{\alpha-\beta}\bigr)/b_0``;
- the elementary functions use the same ``d_k`` and the same Horner evaluation, because ``g`` is
  still a function of one argument. Only the products inside are multivariate.

**Partial derivatives.** Each partial derivative is one coefficient times a factorial:
``\partial^\alpha f = \alpha!\, c_\alpha``. Mixed derivatives need no extra work: the product rule
above fills in ``c_{(1,1)}`` along with ``c_{(2,0)}`` and ``c_{(0,2)}``.

For ``f = x^2 y`` at ``(2, 3)`` with ``K = 2``, the coefficients are

| ``\alpha`` | ``(0,0)`` | ``(1,0)`` | ``(0,1)`` | ``(2,0)`` | ``(1,1)`` | ``(0,2)`` |
|:--|:--|:--|:--|:--|:--|:--|
| ``c_\alpha`` | 12 | 12 | 4 | 3 | 4 | 0 |
| ``\alpha!`` | 1 | 1 | 1 | 2 | 1 | 2 |
| ``\partial^\alpha f`` | 12 | 12 | 4 | 6 | 4 | 0 |

[`derivatives`](@ref) returns the last row. `PureTaylor.coefficient(f, (1, 1))` returns one entry
of the first row.

**Order of the coefficients.** The multi-indices are listed by total degree, lowest first. Within
one degree they are in descending lexicographic order: the exponent of the first variable
decreases first. For two variables and ``K = 2`` this is the order of the table above. For three
variables and ``K = 2`` it is
``(0,0,0)``, ``(1,0,0)``, ``(0,1,0)``, ``(0,0,1)``, ``(2,0,0)``, ``(1,1,0)``, ``(1,0,1)``,
``(0,2,0)``, ``(0,1,1)``, ``(0,0,2)``.
Every list of coefficients and every result of `derivatives` uses this order.

## Higher orders

The order ``K`` is a parameter, not a separate algorithm. The same formulas give first, second or
tenth derivatives; only the length of the coefficient list changes. One evaluation of the formula
produces **all** derivatives up to order ``K`` together. Nothing is differentiated twice.

The number of coefficients is the number of multi-indices with ``|\alpha| \le K``:

```math
L = \binom{n + K}{K} .
```

| variables ``n`` | ``K = 2`` | ``K = 4`` | ``K = 8`` | ``K = 10`` |
|:--|--:|--:|--:|--:|
| 1 | 3 | 5 | 9 | 11 |
| 2 | 6 | 15 | 45 | 66 |
| 3 | 10 | 35 | 165 | 286 |
| 5 | 21 | 126 | 1287 | 3003 |

This is also the number of *distinct* partial derivatives up to order ``K``, since the order of
differentiation does not matter (``\partial^2 f/\partial x\,\partial y`` is stored once).

A product of two full series takes one multiplication for every pair ``(\alpha, \beta)`` with
``|\alpha| + |\beta| \le K``. There are ``\binom{2n + K}{K}`` such pairs: 15 for ``n = 2``,
``K = 2``, and 1001 for ``n = 5``, ``K = 4``. The cost of high orders in many variables is
therefore set by this count. [Why it is fast](performance.md) shows how PureTaylor avoids the
pairs that are known to be zero.

## Scaled seeds

A seed can carry a scale ``s``: the variable is ``x_0 + s\,u`` instead of ``x_0 + u``. By the
chain rule, a derivative with respect to ``u`` is then ``s`` times the derivative with respect to
``x``, so the stored coefficients are

```math
c_\alpha = \frac{\partial^\alpha f}{\alpha!} \prod_i s_i^{\alpha_i} .
```

The scale changes how the series is stored, not the derivatives. Its purpose is to keep the
coefficients at a moderate size. Take ``\log x`` at ``x_0 = 10^{-8}``: its third derivative is
``2/x^3 = 2\cdot 10^{24}``. With ``s = x_0`` the stored coefficients are of order 1:

```julia
xs = variable(Val(1), Val(3), Val(1), 1.0e-8, 1.0e-8)   # value 1e-8, scale 1e-8
log(xs).c    # (-18.420680743952367, 1.0, -0.5, 0.3333333333333333)

xu = variable(Val(1), Val(3), Val(1), 1.0e-8)           # scale 1
log(xu).c    # (-18.420680743952367, 1.0e8, -5.0e15, 3.333333333333333e23)
```

[`derivatives`](@ref) undoes the scaling. Its second argument holds the inverse scales
``1/s_i``, and it returns
``\partial^\alpha f = \alpha!\, c_\alpha \prod_i (1/s_i)^{\alpha_i}``:

```julia
derivatives(log(xs), (1.0e8,))   # (-18.420680743952367, 1.0e8, -1.0e16, 1.9999999999999997e24)
```

## Change of variables

Sometimes a series is known in one set of variables and wanted in another. Let ``E`` be a series
in increments of quantities ``r_1, \dots, r_n``, and let each quantity be a Taylor number
``r_i(x)`` in new variables ``x``. Substituting the increments
``h_i = r_i(x) - r_i(x_0)`` into ``E`` gives the series in ``x``:

```math
E(x) = \sum_{|\alpha| \le K} c_\alpha \prod_i h_i^{\alpha_i} .
```

This is the multivariate chain rule to order ``K``, carried out on series. [`substitute`](@ref)
computes it.

```julia
# E(r) = r³ as a series in r around r₀ = 5.
r = variable(Val(1), Val(2), Val(1), 5.0)
E = r^3

# r = √(x² + y²) as a series in (x, y) around (3, 4), where r = 5.
x = variable(Val(2), Val(2), Val(1), 3.0)
y = variable(Val(2), Val(2), Val(2), 4.0)
rxy = sqrt(x^2 + y^2)

substitute(E, (rxy,)).c    # (125.0, 45.0, 60.0, 10.2, 7.199999999999998, 12.3)
```

The result is the series of ``(x^2 + y^2)^{3/2}`` in ``x`` and ``y``; computing `rxy^3` directly
gives the same coefficients up to rounding (the fifth differs in its last digit).

If a variable of ``E`` was seeded with a scale ``s``, that variable is the increment divided by
``s``, so pass `u[i] / s`.

## Comparisons and branches

A Taylor number compares by its value first: `a < b` holds when the value of `a` is below the
value of `b`. If the values are equal, the higher coefficients decide, in their stored order. So a
formula with a branch such as `x < 1 ? f(x) : g(x)` takes the branch of the value, and the
derivatives are those of the branch taken. `a == b` holds only when every coefficient is equal.
