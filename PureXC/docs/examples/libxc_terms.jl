# # The same call in Libxc terms
#
# PureXC names its outputs as Libxc does (`vrho`, `vsigma`, `v2rho2`, and so on). This example
# shows the differences for a program that moves from Libxc. All quantities are in atomic
# units.
#
# | | Libxc | PureXC |
# |---|---|---|
# | energy | `zk`, per particle | `e`, per volume; `zk(e, ρ)` converts |
# | identifier | `gga_x_pbe` | `pbe_x()`, or `math_functional(Val(:name))` for a generated functional |
# | polarized components | the order of the polarized layout | the same order, as rows of a matrix with one column per point |
# | derivative orders | 0 to 4 (`exc`, `vxc`, `fxc`, `kxc`, `lxc`) | any order |

using PureXC

# `gga_x_pbe` at ρ = 0.3, σ = 0.1. The energy per volume and the energy per particle:

r = xc_derivatives(pbe_x(), Val(1), 0.3, 0.1)
r.e, zk(r.e, 0.3)

# For spin-polarized points the energy per particle is `e` divided by the total density of
# each point:

ρ2 = [0.2 0.15 0.3; 0.1 0.15 0.05]
σ2 = [0.05 0.04 0.06; 0.02 0.04 0.01; 0.03 0.04 0.02]
out = xc_outputs(pbe_x(), Val(1), ρ2, σ2)
xc_evaluate!(out, pbe_x(), Val(1), ρ2, σ2)
vec(out.e) ./ vec(sum(ρ2; dims = 1))

# The components of `vrho`, `vsigma` and the other fields are the rows of the output matrices,
# in the order that the manual gives:

out.vrho
