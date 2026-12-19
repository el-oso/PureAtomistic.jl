# Math file format

One TOML file per functional: `PureXC/math/<family>/<name>.toml`, `<family>` one of `lda`, `gga`,
`mgga`, `hyb`. A file holds numbers, equations and our own names only. It holds no comments (no `#`
anywhere in the file, not even inside a string), no code structure and no names taken from another
code base. `PureXC/gen/check_math.jl` rejects a file that breaks any rule below.

## Keys

Top-level keys (all required unless marked optional):

| key | value |
|---|---|
| `format` | the integer `1` |
| `name` | our name of the functional, `[a-z][a-z0-9_]*`, equal to the file name without `.toml` |
| `libxc` | the public Libxc name (as in `xc_funcs.h`, lower case, without the `XC_` prefix) |
| `id` | the public Libxc number (integer) |
| `frame` | one of `lda_x`, `lda_c`, `gga_x`, `gga_c`, `mgga_x`, `mix` |
| `use` | optional array of names of other math files or of existing PureXC kernels (for example `"pw92"`) whose results this file refers to |

Tables:

- `[constants]`: name = expression string. Numbers derived from other numbers.
- `[params]`: name = decimal string. Parameters of the functional; a `[variant.*]` table may override them.
- `[define]`: name = expression string. Intermediate quantities, in any order; the converter sorts them by dependency. A name is defined once.
- `[thresholds]`: name = decimal string. Numbers only. What happens below a threshold is PureXC's own rule of the frame, not part of the file.
- `[result]`: the outputs the frame requires (see Frames).
- `[variant.<name>]`: optional, one per variant of the functional. It holds `libxc` and `id` of the variant and the parameters it overrides, nothing else.

Every non-integer number is written as a decimal string in `[constants]` or `[params]` (for example
`"0.804"`), so that it can be rebuilt to any precision, or as a rational of integers (`"10//81"`).
Integers and rationals may also appear in an expression directly. A string in `[constants]`, `[params]`
or a variant override is either a decimal literal or an expression; one in `[thresholds]` is a decimal literal.

## Expressions

An expression is a string in Julia syntax. Allowed nodes only:

- integer literals, rationals `a//b`, the name `pi`;
- names: inputs of the frame, names from `[constants]`, `[params]`, `[define]`, and the names listed in `use`; a used name stands for that component's result (its `energy_per_particle`) at this file's inputs;
- binary and unary `+ - *`, binary `/`, `^`;
- calls: `sqrt cbrt exp log atan erf min max ifelse`;
- comparisons `< <= > >= ==` (only as the first argument of `ifelse`);
- `poly(x, c0, c1, c2, ...)` = c0 + c1 x + c2 x^2 + ...

No other calls, no assignments, no indexing, no strings, no floating-point literals. Piecewise
definitions use `ifelse(condition, a, b)` only. Both branches of `ifelse` are evaluated, so each
branch must be finite wherever the other is selected; write the arguments so that this holds.

## Frames

A frame fixes the input names and the result keys. Every input name is available in `[define]` and
`[result]`.

| frame | inputs | `[result]` keys |
|---|---|---|
| `lda_x` | `n` density (spin-scaled where the frame says so) | `energy_per_particle` |
| `lda_c` | `rs` Wigner-Seitz radius, `zeta` spin polarization | `energy_per_particle` |
| `gga_x` | `s` reduced gradient | `enhancement` (F_x(s), multiplying the `lda_x` energy per particle) |
| `gga_c` | `rs`, `zeta`, `t` reduced gradient | `energy_per_particle` |
| `mgga_x` | `s`, `alpha` iso-orbital indicator | `enhancement` |
| `mix` | none | `weights` table: a use-name = weight string for each component |

For `mix`, `[result.weights]` lists components named in `use`, each with its weight as a decimal string.

## Example 1: Slater exchange

```toml
format = 1
name = "slater_x"
libxc = "lda_x"
id = 1
frame = "lda_x"
[constants]
ax = "-(3//4) * cbrt(3 / pi)"
[define]
eps = "ax * cbrt(n)"
[result]
energy_per_particle = "eps"
```

## Example 2: PBE exchange and a variant

```toml
format = 1
name = "pbe_x"
libxc = "gga_x_pbe"
id = 101
frame = "gga_x"
use = ["slater_x"]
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
