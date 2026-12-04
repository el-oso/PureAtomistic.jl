# Outputs and layout

PureXC names its inputs and outputs as Libxc does, so code that moves from Libxc needs no
renaming. The one difference is the energy: PureXC returns the energy per volume `e`, Libxc the
energy per particle `zk`.

## Inputs

| case | LDA | GGA |
|---|---|---|
| restricted | `ρ` | `ρ, σ` with σ = ∇ρ·∇ρ |
| polarized | `(ρα, ρβ)` | `(ρα, ρβ), (σαα, σαβ, σββ)` with σαβ = ∇ρα·∇ρβ |

ρ and the σ components can be real numbers of any type. The results have the wider of the
functional's number type and the input types.

## Output names

`xc_derivatives(f, Val(k), ...)` returns a `NamedTuple` holding the energy per volume `e` and
every partial derivative up to order k. Here e = ρ·ε, where ε is Libxc's energy per particle
`zk`; [`zk`](@ref) converts.

A derivative of order j is taken a times with respect to the densities and b times with respect
to the σ components, a + b = j. It is named `v[j]rho[a]sigma[b]`: a number is written only when
it is above 1, and `rho` or `sigma` is left out when its count is 0. Within an order, the fields
are listed from the most density derivatives to the fewest.

| order | LDA | GGA |
|---|---|---|
| 0 | `e` | `e` |
| 1 | `vrho` | `vrho`, `vsigma` |
| 2 | `v2rho2` | `v2rho2`, `v2rhosigma`, `v2sigma2` |
| 3 | `v3rho3` | `v3rho3`, `v3rho2sigma`, `v3rhosigma2`, `v3sigma3` |
| j | `vjrhoj` | `vjrhoj`, `vjrho(j-1)sigma`, …, `vjsigmaj` |

Libxc provides orders 0 to 2.

## Polarized layout

A spin-restricted field is one number. A spin-polarized field is a tuple with one component for
each distinct combination of spin labels. Mixed derivatives do not depend on the order of
differentiation, so αβ and βα are one component. The combinations of density labels (α, β) are
listed in dictionary order, and each is followed by the combinations of σ labels (αα, αβ, ββ) in
dictionary order. This is Libxc's order:

| field | components |
|---|---|
| `vrho` | α, β |
| `vsigma` | αα, αβ, ββ |
| `v2rho2` | αα, αβ, ββ |
| `v2rhosigma` | α·αα, α·αβ, α·ββ, β·αα, β·αβ, β·ββ |
| `v2sigma2` | αα·αα, αα·αβ, αα·ββ, αβ·αβ, αβ·ββ, ββ·ββ |
| `v3rho3` | ααα, ααβ, αββ, βββ |

A field with a density derivatives and b σ derivatives has
binomial(a + 1, a)·binomial(b + 2, b) components.

## Array layout

[`xc_evaluate!`](@ref) takes the inputs of all points at once:

- restricted: vectors `ρ` (and `σ`) with the same axes;
- polarized: a `2 × n` matrix `ρ` and a `3 × n` matrix `σ`, with the spin components along
  dimension 1 in the order above and the points along dimension 2.

Every output field is a matrix with one row per component of the field (one row for a field
that is a single number) and one column per point. [`xc_outputs`](@ref) creates them with
`similar`, so the array type and the point axis follow `ρ`, including the offset axes of an
`OffsetArray`.
