# Math file format

One TOML file per formula: `PureXC/math/<family>/<name>.toml`, `<family>` one of `lda`, `gga`,
`mgga`, `hyb`. Functionals that differ only in numbers share the file as variants. A file holds
numbers, equations and our own names only. It holds no comments (no `#` anywhere in the file, not
even inside a string; write `%23` in a DOI), no code structure and no names taken from another code
base. `PureXC/gen/check_math.jl` rejects a file that breaks a rule it can see; the prefactors of the
inputs, the most likely error, it cannot see.

Units are Hartree atomic units throughout. ln is `log`. Every density, gradient and energy density is
real and per volume (per area in 2D, per length in 1D).

## Keys

| key | value |
|---|---|
| `format` | the integer `1` |
| `name` | our name of the functional, `[a-z][a-z0-9_]*`, equal to the file name without `.toml` |
| `libxc` | the public Libxc name (as in `xc_funcs.h`, lower case, without the `XC_` prefix) |
| `id` | the public Libxc number (integer) |
| `frame` | `general`, `lda_x`, `lda_c`, `gga_x`, `gga_c`, `gga_k`, `mgga_x` or `mix` |
| `dimension` | optional integer `1`, `2` or `3` (the default): the dimension of space |
| `use` | optional array of names of components used as they are (see Components) |
| `external` | optional array of names from `[params]` that a caller may set at run time; the value in `[params]` is the default |

Tables, in any order:

| table | content |
|---|---|
| `[source]` | required: where the numbers come from |
| `[constants]` | name = number derived from other constants |
| `[params]` | name = parameter of the functional; a variant may override it |
| `[params.arrays]` | name = array of coefficients; a variant may override it |
| `[component.<alias>]` | another functional with changed parameters or changed inputs |
| `[spin]` | frame `general`: quantities of one spin channel |
| `[define]` | intermediate quantities |
| `[thresholds]` | name = decimal string. What happens below a threshold is PureXC's own rule, not part of the file |
| `[result]` | what the frame requires |
| `[exact_exchange]` | exact exchange that a caller adds |
| `[nonlocal]` | nonlocal correlation that a caller adds |
| `[variant.<name>]` | another functional of the same formula |

`[define]` and `[spin]` entries may come in any order; the converter sorts them by dependency. A name
is defined once in a file and may not be the name of an input of the file's frame, of a raw input (the
list under Components), of a function or of a component, and not `inf`, `of`, `libxc`, `id`, `doi` or `checked`.

Every non-integer number is a decimal string in `[constants]`, `[params]` or `[params.arrays]` (for
example `"0.804"`), so that it can be rebuilt to any precision, or a rational of integers
(`"10//81"`). Integers and rationals may also appear in an expression directly. A value in
`[constants]`, `[params]`, `[params.arrays]` or a variant is a decimal literal or an expression; one
in `[params]`, `[params.arrays]` or a variant uses no names (only numbers, `pi` and functions), one in
`[constants]` only other constants. A quantity computed from parameters belongs in `[define]`, so that
it follows a variant.

`[source]` holds `doi`, an array of strings, and `checked`, which is `"paper"` if the numbers and the
equations were compared with the opened paper and `"libxc"` if they were taken from the Libxc source
alone. `doi` may be empty only with `"libxc"`.

## Arrays

`[params.arrays]` holds arrays of value strings, or arrays of such arrays (rows of equal length). An
array may span lines.

```toml
[params.arrays]
cx = ["0.8094", "0.5073", "0.7481"]
cij = [
  ["1.0", "0.2"],
  ["0.3", "0"],
]
```

An array name is used only as an argument of these functions (counting from 0):

| function | value |
|---|---|
| `poly(x, C)` | Σ_k C_k x^k; also `poly(x, c0, c1, c2, ...)` with expressions instead of an array |
| `poly2(x, y, C)` | Σ_ij C_ij x^i y^j, i the row and j the position in the row |
| `legendre(x, C)` | Σ_k C_k P_k(x), P_k the Legendre polynomials with P_k(1) = 1 |
| `legendre2(x, y, C)` | Σ_ij C_ij P_i(x) P_j(y), i the row |
| `sum(expr, A, B, ...)` | Σ_k of `expr`, in which the listed array names stand for their k-th elements; all listed arrays are one-dimensional and of one length |

`sum` covers series over any powers: `sum(C * u^I * w^J, C, I, J)` with the exponents in the arrays
`I` and `J`. There x^0 = 1 also for x = 0. A variant's array has the shape of the array it overrides:
pad with `"0"`.

## Expressions

An expression is a string in Julia syntax. Allowed nodes only:

- integer literals, rationals `a//b`, the name `pi`, and names;
- binary and unary `+ - *`, binary `/`, `^` (`a^b` with a non-integer `b` needs a ≥ 0);
- `ifelse(condition, a, b)` with a comparison `< <= > >= ==` as the condition; comparisons occur nowhere else;
- the calls of the table below, the array functions above, `root`, `integral`, and calls of components.

| calls | meaning |
|---|---|
| `sqrt cbrt exp expm1 log log1p` | expm1(x) = e^x − 1, log1p(x) = ln(1 + x) |
| `sin cos tan asin acos atan` | |
| `sinh cosh tanh asinh acosh atanh` | |
| `abs min max` | `min` and `max` take two arguments |
| `erf erfc erfcx` | erf(x) = (2/√π) ∫_0^x e^(−t²) dt, erfc = 1 − erf, erfcx(x) = e^(x²) erfc(x) |
| `expint_e1 expint_e1x` | E₁(x) = ∫_x^∞ e^(−t)/t dt for x > 0, and e^x E₁(x). Ei(−x) = −E₁(x) |
| `lambertw` | the principal branch W₀: W e^W = x, x ≥ −1/e |
| `airyai airyaiprime airybi airybiprime` | Ai, Ai′, Bi, Bi′ |
| `besseli0 besseli1 besselk0 besselk1` | modified Bessel functions I₀, I₁, K₀, K₁ |
| `dilog` | Li₂(x) = Σ_{k≥1} x^k/k², x ≤ 1 |

`root(v, lo, hi, expr)` is the zero of `expr` in the unknown `v` between `lo` and `hi`. There is
exactly one, a simple one, for every admissible input. `integral(v, lo, hi, expr)` is ∫ `expr` d`v`
from `lo` to `hi`. In both, `v` is a new name known only inside `expr`, `lo` and `hi` are expressions,
and `hi` may be `inf` and `lo` may be `-inf`. Use `integral` only where no closed form exists.

No other calls, no assignments, no indexing, no strings, no floating-point literals. Both branches of
`ifelse` are evaluated, so each branch must be finite wherever the other is selected; write the
arguments so that this holds: for `ifelse(u < 1, exp(-1 / (1 - u)), 0)` write
`ifelse(u < 1, exp(-1 / (1 - min(u, uc))), 0)` with a constant `uc` just below 1.

## Inputs

σ stands for one spin channel, α or β. The raw inputs are the spin densities nσ, their gradients
∇nσ, their Laplacians ∇²nσ and the kinetic energy densities τσ = ½ Σᵢ |∇ψᵢσ|², **with the factor ½**.
A source whose τ is Σᵢ |∇ψᵢσ|² has twice this value: replace its τ by `2 * tau`. A source whose
gradient variable is the square root or the square of ours is converted in the same way.

### One spin channel

Names end in `_s` in `[spin]`; the same quantities are `_a` (spin α) and `_b` (spin β) in `[define]`
and `[result]`. Each is made from nσ, ∇nσ, ∇²nσ, τσ of that channel only. The third column holds in 3D.

| name | definition | in 3D |
|---|---|---|
| `n_s` | nσ | |
| `sigma_s` | σσσ = ∇nσ·∇nσ (the square of the gradient) | |
| `lapl_s` | ∇²nσ | |
| `tau_s` | τσ, with the factor ½ | |
| `x_s` | \|∇nσ\| / nσ^((d+1)/d), d the dimension | \|∇nσ\| / nσ^(4/3) |
| `s_s` | \|∇nσ\| / (2 kσ nσ), kσ the Fermi wave number of the channel | x_s / (2 (6π²)^(1/3)) |
| `u_s` | ∇²nσ / nσ^((d+2)/d) | ∇²nσ / nσ^(5/3) |
| `q_s` | ∇²nσ / (4 kσ² nσ) | u_s / (4 (6π²)^(2/3)) |
| `y_s` | τσ / nσ^((d+2)/d) | τσ / nσ^(5/3) |
| `ex_s` | exchange energy per volume of the uniform gas of the channel | −(3/4) (6/π)^(1/3) nσ^(4/3) |
| `tau_tf_s` | Thomas-Fermi kinetic energy per volume of the channel | (3/10) (6π²)^(2/3) nσ^(5/3) |
| `tau_w_s` | von Weizsäcker: σσσ / (8 nσ) | same |
| `alpha_s` | (τσ − tau_w_s) / tau_tf_s | |
| `z_s` | tau_w_s / τσ | |

kσ = (6π² nσ)^(1/3) in 3D and (4π nσ)^(1/2) in 2D. In 2D: `s_s` = x_s / (4 √π), `ex_s` =
−(8/(3√π)) nσ^(3/2), `tau_tf_s` = π nσ². In 1D, `s_s`, `q_s`, `ex_s`, `tau_tf_s` and `alpha_s` do not
exist. Wherever 3D is meant, `s_s`, `q_s`, `alpha_s` and `z_s` are also the s, q, α and z of the
unpolarized gas with density 2nσ, gradient 2∇nσ, Laplacian 2∇²nσ and kinetic energy density 2τσ;
`x_s`, `u_s` and `y_s` are not: for that gas |∇n|/n^(4/3) = 2^(−1/3) x_s, ∇²n/n^(5/3) =
2^(−2/3) u_s and τ/n^(5/3) = 2^(−2/3) y_s.

### Total density

| name | definition |
|---|---|
| `n` | nα + nβ |
| `zeta` | (nα − nβ)/n |
| `rs` | Wigner-Seitz radius of the total density: (3/(4πn))^(1/3) in 3D, (πn)^(−1/2) in 2D, 1/(2n) in 1D |
| `sigma_ab` | ∇nα·∇nβ, once (the total has 2σαβ) |
| `sigma` | \|∇n\|² = σαα + 2σαβ + σββ |
| `lapl` | ∇²nα + ∇²nβ |
| `tau` | τα + τβ, with the factor ½ |
| `x` | \|∇n\| / n^(4/3); 3D only |
| `s` | \|∇n\| / (2 (3π²)^(1/3) n^(4/3)); 3D only |
| `q` | ∇²n / (4 (3π²)^(2/3) n^(5/3)); 3D only |
| `phi` | ((1 + ζ)^(2/3) + (1 − ζ)^(2/3)) / 2; 3D only |
| `t` | \|∇n\| / (2 φ k_s n) with k_s = √(4 k_F/π), k_F = (3π²n)^(1/3), **with φ**; equal to (1/4) (π/3)^(1/6) \|∇n\| / (φ n^(7/6)); 3D only |
| `tau_w` | σ / (8n), of the total density |
| `tau_tf` | (3/10) (3π²)^(2/3) n^(5/3) in 3D, π n²/2 in 2D, without a spin factor |

There is no input for a total α or z: papers differ in the spin factor, so write it out, for example
`(tau - tau_w) / (tau_tf * ((1 + zeta)^(5//3) + (1 - zeta)^(5//3)) / 2)`. At ζ = 0, `n_a` = `n_b` = n/2,
`sigma_a` = `sigma_b` = `sigma_ab` = σ/4, `lapl_a` = `lapl_b` = ∇²n/2, `tau_a` = `tau_b` = τ/2,
`x` = 2^(−1/3) `x_a`.

For a functional of two species (electron-proton correlation), `n_a` is the density of the first
argument of the functional and `n_b` that of the second.

## Frames

A frame fixes the input names and the keys of `[result]`. `general` can hold every functional; the
others are short forms for frequent shapes. Use a short form where the formula fits it.

| frame | inputs | `[result]` | total energy per volume |
|---|---|---|---|
| `general` | the two tables above | see below | see below |
| `lda_x` | `n` | `energy_per_particle` ε(n) of the unpolarized gas | Σσ nσ ε(2nσ) |
| `lda_c` | `rs`, `zeta` | `energy_per_particle` | n ε(rs, ζ) |
| `gga_x` | `s`; derived `x_s` | `enhancement` F | Σσ `ex_s` F(`s_s`) |
| `gga_k` | `s`; derived `x_s` | `enhancement` F | Σσ `tau_tf_s` F(`s_s`) |
| `mgga_x` | `s`, `alpha`; derived `x_s`, `y_s`, `z_s` | `enhancement` F | Σσ `ex_s` F(`s_s`, `alpha_s`) |
| `gga_c` | `rs`, `zeta`, `t` | `energy_per_particle` | n ε(rs, ζ, t) |
| `mix` | none | `[result.weights]` | Σ weight × component |

In `gga_x`, `gga_k` and `mgga_x`, `s` and `alpha` are the channel's `s_s` and `alpha_s`: the spin
scaling is applied by the frame and is not written in the file. `x_s`, `y_s` and `z_s` are the
channel quantities of the table above. In `lda_x` the density `n` is 2nσ, likewise.

### `general`

`[spin]` names end in `_s`. An entry is an expression in the one-channel inputs, the constants, the
parameters, other `[spin]` names and the components; it is evaluated once for each spin. `[define]`
and `[result]` see it as `<stem>_a` and `<stem>_b`, and see the total inputs and the one-channel inputs
with `_a` and `_b`. `[spin]` does not see total inputs; `[define]` and `[result]` do not see `_s` names,
except in `spin_energy`, `spin_enhancement_x`, `spin_enhancement_k` and `spin_potential`, which are
expressions like those of `[spin]`.

`[result]` holds one or more of the energy keys; the energy per volume of the functional is the sum of
all keys given:

| key | contributes to the energy per volume |
|---|---|
| `energy_per_particle` | n × value |
| `energy_per_volume` | value |
| `spin_energy` | Σσ value |
| `spin_enhancement_x` | Σσ `ex_s` × value |
| `spin_enhancement_k` | Σσ `tau_tf_s` × value |

A functional defined by a potential only has the single key `spin_potential`: the value is the
potential vσ = "∂E/∂nσ" that multiplies ψᵢσ, as the source defines it, and no energy exists. If that
potential is the same for both spins and depends on total inputs, the single key is `potential`, an
expression like those of `[define]`.

### `mix`

`[result.weights]` gives for each name in `use` and each component alias its weight: a value or an
expression in the constants and parameters, so that a variant can change it. The weights are final: a
functional with the fraction a of exact exchange has the weight `1 - a` on its exchange where that is
the definition.

## Components

`use` and `[component.<alias>]` refer to other functionals by name: a math file, a variant in a math
file, or a PureXC kernel (the `kernel` names in `worklists/existing.toml`). The names of functionals
not yet written are those of the work lists. An alias does not end in `_s`, `_a` or `_b`.

```toml
[component.sr]
of = "wpbeh_x"
omega = "omega"
```

`of` is the functional. Every other key is either a parameter of that functional, with a value or
an expression in this file's constants and parameters, or one of the raw inputs `n_a n_b sigma_a
sigma_ab sigma_b lapl_a lapl_b tau_a tau_b`, with an expression in this file's inputs, constants,
parameters and `[define]` names that replaces the input (frame `general` only). A component gives its
semilocal part only: its exact exchange and nonlocal term are not inherited. The parameters of a kernel
can be changed only if it has a math file.

A component `c` (a name in `use` or an alias) appears in expressions as:

| form | where | value |
|---|---|---|
| `c` | `[define]`, `[result]` | its energy per particle at this file's inputs |
| `c_s` | `[spin]` | its energy per volume in the gas that holds this spin channel alone, the other channel empty |
| `c_a`, `c_b` | `[define]`, `[result]` | the same for spin α, spin β |
| `c(args...)` | everywhere | its `[result]` value (an energy per particle or an enhancement) at the given inputs of its frame, in the order of the table of frames: `(n)`, `(rs, zeta)`, `(s)`, `(s, alpha)` or `(rs, zeta, t)`. Not for the frames `general` and `mix`, unless the component depends on `rs` and `zeta` only, when it takes `(rs, zeta)` |

The partition of a correlation energy into parallel and opposite spins (Stoll) is thus `c_a`, `c_b`
and `n * c - c_a - c_b`. For an exchange or kinetic functional `c_a + c_b` is its whole energy.

A component's parameters have the names of its file. These names are fixed, so that files can
refer to each other before both exist: `omega` (range separation, everywhere), `temperature`,
`electrons` (particle number), `kappa`, `mu` (PBE-form exchange), `beta`, `gamma` (PBE-form correlation:
β and γ = (1 − ln 2)/π; B88-form exchange: β and the 6 of 6 β x arcsinh x), `a b c d` (LYP), `c_os`,
`c_ss` (BC95 opposite and same spin).

## Exact exchange

`[exact_exchange]` describes the exact exchange a caller adds; no weight or result includes it. Its keys
are values or expressions in the constants and parameters:

| key | value |
|---|---|
| `alpha` | α, the fraction at every distance |
| `beta` | β, the additional fraction of the attenuated, short-range operator; absent means 0 |
| `omega` | ω in inverse bohr; absent means 0 |
| `kind` | the string `erf`, `erfgau` or `yukawa`; required with `beta` |

The electron-electron operator is [α + β a(ωr)]/r: the fraction is α + β at r → 0 and α at r → ∞. The
short-range function a is

| kind | a(ωr) |
|---|---|
| `erf` | erfc(ωr) |
| `erfgau` | erfc(ωr) + (2ωr/√π) exp(−ω²r²/3) |
| `yukawa` | exp(−ωr) |

Convert the source's convention: a long-range corrected functional with the full fraction at long
range and none at short range has α = 1, β = −1; a screened hybrid with the fraction a at short range
only has α = 0, β = a; the CAM form α' + β' erf(ωr) has α = α' + β' and β = −β'. More than one attenuated
term: add `[exact_exchange.<name>]` tables with the same keys; the operators add up. An attenuation that
is none of the three is not expressible: report it.

## Nonlocal correlation

`[nonlocal]` has `kind` (the string `vv10` or `rvv10`) and the parameters `b` and `C`, values or
expressions in the constants and parameters. The term itself is not part of the file. An added
dispersion correction (D2, D3) is not recorded.

## Variants

`[variant.<name>]` holds `libxc` and `id` of the variant, the parameters and arrays it overrides, and,
where its numbers come from another source, `doi` and `checked` as in `[source]`. Nothing else: a
variant that needs another equation, component, attenuation kind or table is another file. To let one
variant have exact exchange and another none, make the fraction a parameter with the default `"0"`.

## Example 1: Slater exchange

```toml
format = 1
name = "slater_x"
libxc = "lda_x"
id = 1
frame = "lda_x"
[source]
doi = []
checked = "libxc"
[constants]
ax = "-(3//4) * cbrt(3 / pi)"
[define]
eps = "ax * cbrt(n)"
[result]
energy_per_particle = "eps"
```

## Example 2: PBE exchange and a variant

`use` names a file whose result the formula refers to.

```toml
format = 1
name = "pbe_x"
libxc = "gga_x_pbe"
id = 101
frame = "gga_x"
use = ["slater_x"]
[source]
doi = []
checked = "libxc"
[params]
kappa = "0.804"
mu = "0.2195149727645171"
[define]
x = "mu * s^2 / kappa"
F = "1 + kappa - kappa / (1 + x)"
[result]
enhancement = "F"
[variant.pbe_sol_x]
libxc = "gga_x_pbe_sol"
id = 116
mu = "10//81"
```

## Example 3: the shape of a B97-type hybrid

An illustration of `general` with invented numbers, not a functional.

```toml
format = 1
name = "series_xc"
libxc = "illustration"
id = 0
frame = "general"
use = ["lda_c_pw_mod"]
[source]
doi = []
checked = "libxc"
[params]
a0 = "0.2"
gx = "0.004"
gss = "0.2"
gos = "0.006"
[params.arrays]
cx = ["0.8", "0.5"]
css = ["0.2", "2.3"]
cop = ["0.9", "0.7"]
[spin]
Fx_s = "poly(gx * x_s^2 / (1 + gx * x_s^2), cx)"
ess_s = "lda_c_pw_mod_s * poly(gss * x_s^2 / (1 + gss * x_s^2), css)"
[define]
xav2 = "(x_a^2 + x_b^2) / 2"
eos = "n * lda_c_pw_mod - lda_c_pw_mod_a - lda_c_pw_mod_b"
[result]
spin_enhancement_x = "Fx_s"
energy_per_volume = "ess_a + ess_b + eos * poly(gos * xav2 / (1 + gos * xav2), cop)"
[exact_exchange]
alpha = "a0"
```

## Example 4: the shape of a screened hybrid

An illustration of `mix` with a component whose parameter is set.

```toml
format = 1
name = "screened_xc"
libxc = "illustration"
id = 0
frame = "mix"
use = ["pbe_x", "pbe_c"]
external = ["a0", "omega"]
[source]
doi = []
checked = "libxc"
[params]
a0 = "0.25"
omega = "0.11"
[component.sr]
of = "wpbeh_x"
omega = "omega"
[result.weights]
pbe_x = "1"
sr = "-a0"
pbe_c = "1"
[exact_exchange]
alpha = "0"
beta = "a0"
omega = "omega"
kind = "erf"
```
