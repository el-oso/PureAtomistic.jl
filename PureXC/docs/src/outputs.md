# Outputs and layout

PureXC names its inputs and outputs as Libxc does, so code that moves from Libxc needs no
renaming. The one difference is the energy: PureXC returns the energy per volume `e`, Libxc the
energy per particle `zk`.

## Inputs

| case | LDA | GGA | meta-GGA |
|---|---|---|---|
| restricted | `ρ` | `ρ, σ` with σ = ∇ρ·∇ρ | `ρ, σ, τ` |
| polarized | `(ρα, ρβ)` | `(ρα, ρβ), (σαα, σαβ, σββ)` with σαβ = ∇ρα·∇ρβ | `(ρα, ρβ), (σαα, σαβ, σββ), (τα, τβ)` |

ρ, the σ components and τ can be real numbers of any type. The results have the wider of the
functional's number type and the input types.

### The τ convention

τ is the kinetic-energy density of the occupied Kohn–Sham orbitals, with the factor ½:
τ_σ = ½ Σᵢ |∇ψᵢσ|² for spin σ, in hartree per cubic bohr. This is Libxc's convention, and Libxc
calls the quantity `tau`. The restricted τ is the total τα + τβ. A program that holds
Σᵢ |∇ψᵢσ|² without the ½ must halve it before the call: a τ that is twice too large changes
the ratios τ^W/τ and (τ − τ^W)/τ^unif that the TPSS and SCAN formulas use. τ below the von Weizsäcker
value τ^W = σ/(8ρ) is accepted (see [Thresholds and domain](thresholds.md)); a negative or
non-finite τ throws. PureXC functionals do not depend on the Laplacian of the density, so it is
not an input and no Laplacian field is returned.

## Output names

`xc_derivatives(f, Val(k), ...)` returns a `NamedTuple` holding the energy per volume `e` and
every partial derivative up to order k. Here e = ρ·ε, where ε is Libxc's energy per particle
`zk`; [`zk`](@ref) converts.

A derivative of order j is taken a times with respect to the densities, b times with respect
to the σ components and d times with respect to τ, a + b + d = j. It is named
`v[j]rho[a]sigma[b]tau[d]`: a number is written only when it is above 1, and `rho`, `sigma` or
`tau` is left out when its count is 0. Within an order, the fields are listed in descending
lexicographic order of (a, b, d): from the most density derivatives to the fewest, then the most
σ derivatives.

| order | LDA | GGA | meta-GGA |
|---|---|---|---|
| 0 | `e` | `e` | `e` |
| 1 | `vrho` | `vrho`, `vsigma` | `vrho`, `vsigma`, `vtau` |
| 2 | `v2rho2` | `v2rho2`, `v2rhosigma`, `v2sigma2` | `v2rho2`, `v2rhosigma`, `v2rhotau`, `v2sigma2`, `v2sigmatau`, `v2tau2` |
| 3 | `v3rho3` | `v3rho3`, `v3rho2sigma`, `v3rhosigma2`, `v3sigma3` | `v3rho3`, `v3rho2sigma`, `v3rho2tau`, `v3rhosigma2`, `v3rhosigmatau`, `v3rhotau2`, `v3sigma3`, `v3sigma2tau`, `v3sigmatau2`, `v3tau3` |
| j | `vjrhoj` | `vjrhoj`, `vjrho(j-1)sigma`, …, `vjsigmaj` | one field for each split a + b + d = j |

Libxc's public interface goes to order 4. The mixed fields of a meta-GGA are those with τ and another
variable: `v2rhotau`, `v2sigmatau` and, from order 3, `v3rho2tau`, `v3rhosigmatau`, and so on.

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
| `vtau` | α, β |
| `v2rhotau` | α·α, α·β, β·α, β·β |
| `v2sigmatau` | αα·α, αα·β, αβ·α, αβ·β, ββ·α, ββ·β |
| `v2tau2` | αα, αβ, ββ |

The τ labels (α, β) come last, in dictionary order, after the density and σ labels. A field with
a density derivatives, b σ derivatives and d τ derivatives has
binomial(a + 1, a)·binomial(b + 2, b)·binomial(d + 1, d) components.

## Array layout

[`xc_evaluate!`](@ref) takes the inputs of all points at once:

- restricted: vectors `ρ` (and `σ`, and `τ` for a meta-GGA) with the same axes;
- polarized: a `2 × n` matrix `ρ`, a `3 × n` matrix `σ` and, for a meta-GGA, a `2 × n` matrix `τ`,
  with the spin components along dimension 1 in the order above and the points along dimension 2.

Every output field is a matrix with one row per component of the field (one row for a field
that is a single number) and one column per point. [`xc_outputs`](@ref) creates them with
`similar`, so the array type and the point axis follow `ρ`, including the offset axes of an
`OffsetArray`.
