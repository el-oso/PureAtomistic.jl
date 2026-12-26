# Getting started

## Install

PureXC and PureTaylor, which it depends on, are not registered. Install both from the repository
with Julia 1.13 or later:

```julia
using Pkg
url = "https://github.com/el-oso/PureAtomistic.jl"
Pkg.add(url = url, subdir = "PureTaylor")
Pkg.add(url = url, subdir = "PureXC")
```

To work on the code, clone the repository and use `Pkg.develop(path = "<checkout>/PureTaylor")` and
`Pkg.develop(path = "<checkout>/PureXC")` instead. PureXC installs no precompiled binaries.

## The first calculation

The PBE functional at one point of a spin-restricted system, with the electron density
ρ = 0.3 and the squared density gradient σ = 0.1:

```@example start
using PureXC
f = pbe()
xc_derivatives(f, Val(1), 0.3, 0.1)
```

`Val(1)` asks for derivatives up to order 1. The result is a `NamedTuple`:

| field | meaning |
|---|---|
| `e` | the XC energy per volume at the point, e(ρ, σ) |
| `vrho` | ∂e/∂ρ, the part of the XC potential that comes from the density |
| `vsigma` | ∂e/∂σ, the derivative with respect to the squared gradient |

`Val(0)` gives `e` alone and `Val(2)` adds the second derivatives, the kernel. The names of all
fields are in [Outputs and layout](outputs.md).

## Units

All quantities are in Hartree atomic units.

| quantity | symbol | unit |
|---|---|---|
| electron density | ρ | electrons per bohr³ |
| squared density gradient | σ = ∇ρ·∇ρ | (electrons per bohr⁴)² |
| kinetic-energy density | τ | hartree per bohr³, with the factor ½ ([The τ convention](outputs.md#The-τ-convention)) |
| energy per volume | `e` | hartree per bohr³ |
| energy per particle | `zk` = `e`/ρ | hartree |

The XC energy of a system is the integral of `e` over space. A program that integrates on a
grid sums wᵢ·eᵢ over the grid points, with the weights wᵢ in bohr³.

`zk(e, ρ)` turns the energy per volume into the energy per particle that Libxc returns:

```@example start
r = xc_derivatives(f, Val(1), 0.3, 0.1)
zk(r.e, 0.3)
```

## What PureXC does not compute

PureXC returns the part of a functional that depends on the density at one point. A calling
program adds what depends on the orbitals: exact exchange for a hybrid, second-order
perturbative correlation for a double hybrid, and any dispersion correction. The
[Examples](examples.md) show where the numbers for these come from.

Invalid input throws an `ArgumentError` whose message starts with `"xc: "`: a negative density,
for instance, or a point outside the domain of the functional ([Thresholds and domain](thresholds.md)).

```@example start
try
    xc_derivatives(f, Val(1), -0.3, 0.1)
catch err
    err
end
```

## Where to go next

- [Examples](examples.md): complete programs for one point, a whole grid, spin-polarized input,
  meta-GGAs, hybrids, derivatives with respect to a parameter and more.
- [Outputs and layout](outputs.md): the names and the order of every output.
- [API](api.md): every public name.
