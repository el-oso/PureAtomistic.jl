# # One point, a grid and spin polarization
#
# This example evaluates PBE at one point, over a radial grid and for a spin-polarized density.
# All quantities are in atomic units.

using PureXC

# ## One point
#
# `xc_derivatives` takes the density at one point and returns a `NamedTuple`. It allocates no
# memory, so it can run inside your own loop over grid points.

f = pbe()                                  # exchange and correlation of Perdew, Burke and Ernzerhof
xc_derivatives(f, Val(1), 0.3, 0.1)        # ρ = 0.3, σ = 0.1

# `energy_density` returns the energy per volume alone, and `zk` divides it by the density:

e = energy_density(lda_x(), 0.3)
e, zk(e, 0.3)

# ## A whole grid
#
# `xc_outputs` creates the output arrays and `xc_evaluate!` fills them. Every output is a matrix with
# one column per point, so `vec(out.e)` is the vector of the energies per volume.
# This program integrates the PBE energy of the density of the hydrogen atom, treated as
# spin-restricted, on a radial grid. Each shell has the volume 4πr² Δr.

n = 2000
r = range(1.0e-3, 12; length = n)
w = 4π .* r .^ 2 .* step(r)
ρ = @. exp(-2r) / π                        # density of the hydrogen atom
σ = @. (2ρ)^2                              # σ = (dρ/dr)², and dρ/dr = -2ρ
out = xc_outputs(f, Val(1), ρ, σ)
xc_evaluate!(out, f, Val(1), ρ, σ)
(Exc = sum(w .* vec(out.e)), N = sum(w .* ρ), size_vrho = size(out.vrho))

# `N` is the electron number of the grid, close to 1. A point outside the domain of the
# functional makes `xc_evaluate!` throw an error that names it.

# ## Spin-polarized input
#
# For spin-polarized input the densities are tuples: `(ρα, ρβ)` and `(σαα, σαβ, σββ)`. The
# outputs are tuples too, with the components in the order of the polarized layout.

xc_derivatives(f, Val(1), (0.2, 0.1), (0.05, 0.02, 0.03))

# Over arrays the spin components lie along the first dimension and the points along the second:

ρ2 = [0.2 0.15 0.3; 0.1 0.15 0.05]
σ2 = [0.05 0.04 0.06; 0.02 0.04 0.01; 0.03 0.04 0.02]
out2 = xc_outputs(f, Val(1), ρ2, σ2)
xc_evaluate!(out2, f, Val(1), ρ2, σ2)
size(out2.vrho), size(out2.vsigma)
