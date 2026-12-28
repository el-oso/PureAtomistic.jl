# From math files to functionals

`gen/convert.jl` reads every file of `math/` (format: `math/FORMAT.md`) and writes one file of methods per math
file into `src/generated/<family>/<name>.jl`, with an index `src/generated/generated.jl`. The generated files hold
formulas and numbers alone. Everything else is written once, by hand, in `src/frames.jl`: types, threshold rules,
spin, seeds, drivers, the Laplacian, potentials, and the functions the formulas call.

## What a generated file contains

| method | content |
|---|---|
| `_math_file`, `_math_external`, `_math_defaults` | per functional and variant: its file, settable names, parameters and arrays, in Float64, Float32 and BigFloat |
| `_math_constants` | the numbers the formulas use, in the same three types, rounded once from 512 bits |
| `_math_construct` | values derived from the parameters, the components, and the functional |
| `_math_channel(f, s)` | energy per volume of one spin channel and the `[spin]` values the total part needs |
| `_math_total(f, p, a, b)` | the rest of the energy per volume, once for ζ = 0 and once polarized |
| `_math_value(f, args...)` | the result of a short frame at given arguments, only if another file calls it |
| `_math_potential`, `_math_potential_of` | a potential per channel or for both spins |
| `_math_shape`, `kind`, `_math_uses_tau`, `_math_exchange_terms`, `nonlocal_term` | traits, exact exchange, nonlocal term |

A user reaches a functional by `math_functional(Val(:name), T; omega = …)`, where only the names in `external` are
accepted. The table is `MATH_FUNCTIONALS`.

## Frames and types

The type follows from the inputs a file and its components use: `MathLDA`, `MathGGA`, `MathMGGA`, `MathLaplacian`,
subtypes of the package's abstract types, so that the contract of `src/contracts.jl`, the point layer, the array layer
and `XC` serve them unchanged. The type parameter `name` is that of the file. The shape says how the energy is put
together and picks the driver:

| shape | frames | polarized derivatives |
|---|---|---|
| `_ChannelSum` | `lda_x`, `gga_x`, `gga_k`, `mgga_x`, `general` with spin keys only | one series per channel, merged, as `pbe_x` and `tpss_x` |
| `_ReducedTotal` | `gga_c`, `general` of n, ζ, σ, τ | series in (n_α, n_β, σ, τ), spread, as `p86_c` and `scan_c` |
| `_JointTotal` | `lda_c`, any other total energy | one series in all inputs |
| `_DensityTotal` | `lda_c`, `general` of n alone | one series in n, each derivative repeated over the channels |
| `_ChannelsAndTotal` | `general` with both parts | one series in all inputs, as `wb97x_d` |

`mix` becomes a `MathMix`, which holds an `XC` of the components, where they are all LDAs and GGAs or all meta-GGAs.
Otherwise (a meta-GGA beside a GGA, a Laplacian) it is one joint functional.

- **Restricted.** The total part is generated a second time with ζ = 0 and both channels equal folded into the
  expressions, so the closed-shell code has no spin factors.
- **ζ.** `1 ± zeta` and `1 - zeta^m` (m = 2, 4, 6, 8, 12, 16) are replaced by factors formed from the channels
  (`_zeta_parts`). Non-integer and negative powers and logarithms of `1 ± zeta` use the factor kept at or above ε_ζ.
- **Thresholds.** σ_thr = n_thr^(4/3), ε_ζ = eps(Float64), τ_thr = 1e-20 and σ ≤ 8nτ, the rules of the hand-written
  functionals. n_thr is 1e-15 or the value of `gen/density_thresholds.txt`, which are those of Libxc measured from outside. An
  empty spin channel is raised to n_thr, so that the energy of a fully polarized gas depends on it. A component of a formula
  is evaluated at the channels raised by the formula; the terms of a weighted sum each have their own n_thr. A file with
  `[thresholds]` is refused.
- **The cap σ ≤ 8nτ** applies only where the formula takes τ, in its own expressions or through a component that receives
  the caller's τ. The converter knows it from the inputs met while it lowers the file (`State.needs`); a component whose τ
  is replaced does not count, its replacement does. For a functional of the Laplacian it writes the trait
  `_math_uses_tau`. Where that is `Val(false)` (SCAN-L, most kinetic functionals) the caller's τ is ignored completely:
  not checked, not used as a bound, with zero derivatives. The table gives such a functional the inputs `:laplacian`, the
  others `:laplacian_tau`.
- **BigFloat** is the reference: decimals to 256 bits, and special functions, attenuation functions, roots and
  integrals with as many terms or steps as the precision in force asks for.
- **Float32.** The type parameter `P` of a functional in `T` is the number type of its parameters and constants, and of
  the evaluation. A functional in Float32 has `P = Float64`: every order is evaluated in Float64 and rounded once
  (`_float32_max_order` = −1). `math_functional(Val(name), Float32, Float32)` has `P = Float32`: tables rounded once
  from the decimals, and every order in Float32. That path has no measured accuracy, so nothing uses it by default.

## Variants, parameters, arrays

Variants of one file differ in the values of `f.params` alone and share the compiled code. A value that depends on
parameters only, named or not, is computed in the constructor and stored beside them. Arrays are tuples: `poly` is
Horner's rule and `legendre` its recurrence. Arrays that hold integers ≥ 0 and
are used as exponents only are tuples of `Int`, and their powers are products.

## Functions of one variable

An operation on a series in several inputs costs a product of such series. So a sub-expression of one variable u is
evaluated on the series of u alone, and its result is composed into the inputs once (`_math_through`). The emitter
finds these sub-expressions in the graph of the formula, for every function it writes:

1. **The variable of a node** (`variable!`). An input is its own variable. A node takes the variable of its arguments
   where they all have the same one, and is its own variable where they differ. Values of parameters do not count. So the
   variable is the deepest quantity through which every path from the node to the inputs leads: x² = σ_σσ n_σ^(−8/3) for
   everything formed from s and x of a channel, n for r_s and its functions, the core of α = (τ − τ_W)/τ_TF for a
   switch function, t² for the correlation of PBE type, or a named intermediate of several inputs. No list of variables is
   needed. The leaves ζ, 1 ± ζ and their floored forms count as one variable, ζ, which is a `MathZeta`.
2. **The results** (`find_series!`). Going down from the result of the function, the first node met that is not its own
   variable is a result to compose. Factors and added values of parameters stay outside, since they cost no product.
3. **The choice.** All results of one variable are evaluated together, as a tuple, so that what they share is formed once.
   A variable whose functions have no more products and function calls than results is written plainly.

A series of at most one input (the density of a channel) is given to the function as it is, without a composition.

x, s and t are written as square roots of one quantity each. Even powers then have no root, and x·asinh(b·x) is
b·x²·h(b²x²) with the h of `b88_x` (`_b88_h`), wherever asinh takes a root: the series do not pass through √σ, whose
derivatives lose their digits at small σ.

**Selections.** Two sides that are one function, one power or one factor times different coefficients become a selection
of the argument and of the coefficient, with one evaluation (the two exponentials of the SCAN switch function). Other
selections evaluate both sides, because a loop over points with a branch does not vectorize. Where a side has an
implicit or integral quantity or a special function with a loop, the point loop is scalar anyway: inside a function of
one variable, where both sides have one type, such a selection is a branch that evaluates one side (`_math_branch`).

## Components

An unchanged component that PureXC has by hand (`KERNELS`) is that functional. One with changed parameters, called with
arguments, or whose energy in the gas of one channel is used, comes from its math file; so does one that has no energy at a
polarized point (`TERM_KERNELS`) where the file is not a sum. The correlations of r_s and ζ can be called in both cases. A component's
channel value is its energy in the gas of that channel alone, zero for a channel at or below n_thr.
`n * c - c_a - c_b` with PW92 or VWN becomes `_component_opposite`, which does not cancel. With PW92, `c - min(c_a / n_a, c_b / n_b)` becomes
`_component_major_difference` in the same way, and `min(c_a / n_a, c_b / n_b)` alone is the energy per particle of the larger channel
before the density threshold: the two add up to `c` also where both channels are at or below n_thr.
`max(c_a / n_a, c_b / n_b)` is the same for the smaller channel. The energy per particle of each
channel's fully polarized gas is formed once, in `_math_channel` (`_component_same`): the channel energies and the
opposite-spin part share it. Replaced inputs give the component
its own point. A mix that is one function adds the energies per volume of its components (`_component_energy`): energies per
particle, each a quotient by n multiplied by n again, would leave a rounding error of the size of the largest component in
the derivatives that only another one has. A component with parameters is rebuilt from those of the functional that holds it.

## Exact exchange and nonlocal correlation

`exact_exchange_terms(f)` gives each term as (α, β, ω) with its kind, and `exact_exchange` and `exx_fraction` give the
older forms where they exist. A `MathMix` holds the terms and the nonlocal term of its own file. Those of its components
are not inherited (`math/FORMAT.md`): an `XC`, which adds them up, is used for the semilocal sum only. `vv10` is
the `VV10Correlation` that `nonlocal_term` returns. For `rvv10` the semilocal part is generated and `nonlocal_term`
throws.

## The Laplacian

`AbstractLaplacianMGGA` is a type beside `AbstractMGGA`, not below it. It has its own methods of `xc_derivatives`,
`xc_evaluate!`, `xc_outputs` and the checks, for the inputs (ρ, σ, lapl, τ). No method of the other families changes,
and their code stays as it is. The only shared function that is edited is the name pattern in
`CodeGen.mirror_permutation`. The array loop is a plain loop over points.

## Potentials, roots, integrals

A file with `spin_potential` or `potential` gives a `MathPotential`, which is no `AbstractFunctional` and is evaluated
by `xc_potential` at order 0 only. `root` is solved in plain numbers inside its bracket. K Newton steps on the series
with the slope at the value then give K correct orders, with no derivative written by hand. A hint may write
`root(v, lo, hi, expr, start, k64, k32)`: the zero is then taken from the start value by k64 Newton steps in Float64 and
k32 in Float32, without a bracket and without a branch, so that the loop over points can vectorize; the bracket still
defines the zero for the comparison in 256 bits. The start and the step counts of each such hint are proved over the
whole range of the arguments in `test/math_newton_tests.jl`. A start is written with `number(x)`, the value of x without
its derivatives, since only its value enters. `gg99_x` solves τ³ − 3aτ − 1 = 0, a = k^(2/3)x²/3, the equation of its
math file for τ = w²/k^(2/3), where x²w² = 3aτ and 1 + x²w² = τ³. The unknown of the hint is τ/√(1 + 3a), whose cubic
has coefficients in [0, 1] for every a, where τ(τ² − 3a) overflows for large a; from min((1 + a)/√(1 + 3a), 1), which
is above the zero, the steps descend to it. Its dilogarithm is the series
Li₂(−q) = Σ Bₙ(−L)ⁿ⁺¹/((n + 1)n!) in L = ln(1 + q) with the Bernoulli numbers Bₙ (B₁ = −1/2), from
Li₂(x) = ∫₀ᵘ s/(eˢ − 1) ds with u = −ln(1 − x), cut after n = 14, where L ≤ 0.48 leaves less than 1e-18 of g. The equations of the exchange hole
(`br89_x`, `bj06_x`, `mbr_x`, `mbrxh_bg_x`, and in e = 1 + v `mbrxc_bg_x` and `mggac_x`) and Lambert's W of `am05_x`
start from closed forms that have the limits of the zero at both ends of the argument. In e the power e^(5/3) is
written e·e^(2/3): formed as e²·e^(−1/3) it rounds to 0 for e below √floatmin, and the steps then leave the zero.
`prhg07_2d_x` and `prhg07_prp10_2d_x` keep the bracket. `integral` is a
trapezoidal rule after a doubly exponential substitution, with a fixed number of points per precision.

**The integral of LB94.** `lb94_integral(y, a, g)` = ∫₀¹ −ln(v)/(1 + a·z·asinh z) dv, z = √y·v, with `g = lb94_start(a)`, is written out in
Float64 (`src/special.jl`): 28 Gauss nodes for the weight −ln v up to √y = 2, and above it 28 nodes in ln z, from values alone, with the
derivatives from the differential equations in √y. The poles of the integrand lie at a fixed distance from the real axis of ln z, so that the
error stays below 6e-9 up to √y = 1e10 for β from 0.004 to 5; that of the trapezoidal rule reaches 3e-6 at √y = 1e5 for β = 0.05.

**erf and erfc.** In Float64 and Float32 they are `_math_erf` and `_math_erfc`, without a loop and without a branch:
erfc(x) = t·exp(−x² + g(2t − 1)) with t = 2/(2 + x) for x ≥ 0, where g is one Chebyshev series on the whole half
axis (30 terms in Float64, 14 in Float32), and erf(x) = x·q(x²) below 1 and 1 − erfc(|x|) above. The 256-bit
context keeps the functions of PureTaylor.

**The exponential integral.** `expint_e1x(x)` = exp(x)·E₁(x) is `_math_expint_e1x` in Float64 (`src/special.jl`), also without a
loop and without a branch: three ranges with a Chebyshev series each, and the recurrence of the E_n for the derivatives. Hints may call
`expint_e2x(x)` = exp(x)·E₂(x) = 1 − x·exp(x)·E₁(x), which has no cancellation at large x: `ft97_c` needs no expansion with it.

## Hints

`gen/hints/<name>.toml` changes the form of a formula, never its value. Tables `[constants]`, `[spin]`, `[define]` and
`[result]` replace or add entries. The energy of a hint, `energy_per_volume` or `energy_per_particle`, takes the place of the file's under either key. In the frame `lda_x` a hint may give `energy_per_volume`, n·ε(n), in place of
`energy_per_particle`: a constant part of n·ε(n) then has no second derivative, not one made of rounding errors. `[limit.<entry>]` gives an expansion:

```toml
[limit.F]
variable = "s"
switch = "1//100"
series = "1 + mu * s^2 - alpha * s^4"
```

The entry is the series for s < switch (`side = "above"`: for s > switch) and its own expression elsewhere, evaluated
with the variable held at the switch, so that the branch not taken stays finite. With `from = "2"` the limit holds only for
derivatives of order 2 and above, and the expression of the entry is evaluated everywhere below: in `ak13_x` and `cap_x` the first
derivative of s·log(1 + s) with respect to s² is a sum of two positive terms, and only the second one subtracts equal terms. Hints may call `attenuation_erf(a)`,
`attenuation_yukawa(a)`, `attenuation_j2(a)` and `attenuation_j3(a)` of `src/attenuation.jl`, a = ω/(2k), which hold
the series at large a, and `attenuation_erf_scaled(a)` and `attenuation_yukawa_scaled(a)`, the first two times 4a². Where
k² = c·n^(2/3)/F depends on the gradient through the enhancement F, att·F is written as the scaled function times
c·n^(2/3)/ω²: at low density att·F no longer depends on the gradient, and the product rule for its derivatives with respect
to σ would subtract equal terms. ω is held at 1e-60 or more there, so that ω = 0 gives F. The converter tests compare the hinted with the plain result of every hint file in 512 bits
(`result_value`), at points on both sides of the switches.

The hints of the TPSS-like correlations form the energy per particle less that of the larger channel alone from the share of
the smaller channel, near full polarization: that difference is much smaller than its terms, and it multiplies the derivatives
of C(ζ, ξ), which are large there. The gap interpolation of `kcis_c` and `gaploc_c` has c₁ = ε₀c₂ + d₁, and c₂ is large at low
density: at small g the hint subtracts ε₀ before the division. In functionals that take τ from a kinetic energy functional the hint
forms α from its terms without τ_W. A hints file may name further components under `use`. With
`plain = "restricted"` the functional carries its formula without the hints and evaluates it at restricted points at order 2, on
aarch64 at order 1 as well (`_PLAIN_FORM_FROM`): the two channels are equal there, no energy of a nearly empty one is subtracted,
and the shorter formula has the digits too.

Hints also keep the derivatives finite and accurate in the uniform gas. An even function of s formed from exponentials (`lkt_k`)
has a slope at s = 0 that is a difference of two equal terms, and the derivative with respect to σ divides it by s; the hint is
a series in s². In `bpccac_x` and `pbetrans_x` a weight has a slope at s = 0 that multiplies a factor of order s² or s⁴ known
only to a rounding error; below s = 1e-5 the weight is held at its value for s = 0. In `mvsb_x` β is infinite in the uniform
gas, and the hint multiplies the denominator of β out.

A hint may also save operations. In `meyer_k` f(1/y) = 1 − f(y), so that one logarithm at min(y, 1/y) serves both ends.

## Not generated

The converter names the file and goes on with the others. These cases stop a file:

- a component that has neither a math file nor a hand-written functional, or that is itself not generated;
- the Airy functions, which PureTaylor does not have (no file uses them);
- a channel value or a call of a component with replaced inputs, and a component's energy inside `[spin]`;
- a call of a component of frame `mix`, or of `general` with other results than an energy per particle;
- `[thresholds]`; a potential from total inputs that uses `[spin]`.

An `XC` cannot hold a functional of the Laplacian, and `xc_potential` has no array form.

## Reference rows

The nightly test compares with stored numbers, `math/rows/<name>.toml`, one file per functional or variant:

```toml
[closed]
e = ["-0.41", "-0.12"]
vrho = ["-0.55", "-0.31"]
[open]
e = ["-0.40", "-0.11"]
vrho = ["-0.60", "-0.50", "-0.33", "-0.29"]
```

`math/rows/points.toml` holds the points once, in the same two tables with the keys `rho`, `sigma`, `lapl` and `tau`. A
key is a list of decimal strings, the components of a point together (1, 1, 1, 1 closed; 2, 3, 2, 2 open), and in a
functional's file in the order of the fields of `xc_derivatives`; `e` is per particle. Orders 0 and 1 are
enough, and second derivatives are compared where given. Four closed and four open points above every threshold suffice.

## Running it

All commands start in the root of the repository, with Julia 1.13.

| command | what it does |
|---|---|
| `julia --project=PureXC/test PureXC/gen/check_math.jl FILE...` | checks the format of math files |
| `julia --project=PureXC/test PureXC/gen/convert.jl` | writes `src/generated/`; names a file that is not converted, and why |
| `julia --project=PureXC/test PureXC/gen/convert.jl --check` | writes nothing; fails if `src/generated/` is not what it would write |
| `julia --project=PureXC/test PureXC/gen/check_generated.jl DIR [K/N or NAME...]` | checks the values of all, a part or the named functionals; one line each in DIR |
| `julia --project=PureXC/test PureXC/gen/explain_differences.jl NAME...` | tells for a difference from a stored value whether the rounding of the plain formula explains it |
| `julia --project=PureXC/test PureXC/gen/reference_rounding.jl` | compares the differences that `known_differences.toml` calls rounding of the reference with that rounding |
| `PUREXC_GENERATED=1 julia --project=PureXC/test PureXC/test/runtests.jl` | tests the converter, the hints, and orders 3 and 4 against BigFloat |

After a change of a math file, a hint or the converter: convert, check the functionals it touches, and commit the generated files
with the change. `calibrate_accuracy.jl` and `calibrate_time.jl` compare the generated `slater_x` and `pbe_x` with the functionals
written by hand.

A difference found by `check_generated.jl` has one of these causes:

| Float64 = 256 bits | 256 bits = `result_value` | cause |
|---|---|---|
| no | – | rounding: the formula cancels at that point and needs a hint |
| yes | no | the converter or the runtime: shorten the math file until the difference has one cause, and add that as a test |
| yes | yes | the math file, or a threshold, a cutoff or the rounding of the reference. The question goes to the reader of the math files (room 1), and is not looked up in Libxc by the one who asks. A difference whose cause is shown is listed in `test/known_differences.toml`; one without stays `off` |

`result_value` stands in arbitrary numbers for components, so a file with components has its components compared on their own first.
