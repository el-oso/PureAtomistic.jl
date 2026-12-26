# Examples

Each page below is generated from a script in `PureXC/docs/examples/`, which the documentation
build runs, so the output shown is the output of the code. Every script also runs on its own, in
an environment that has PureXC, PureTaylor and KernelAbstractions, such as the documentation
environment `PureXC/docs`.

| Page | Shows |
|:-----|:------|
| [One point, a grid and spin polarization](examples/one_point_and_grid.md) | PBE at one point, the energy of the hydrogen atom on a radial grid with `xc_evaluate!`, and spin-polarized input |
| [Meta-GGAs, hybrids, sums and generated functionals](examples/functionals.md) | TPSS and M06-L, what the calling program adds for a hybrid, a weighted sum, and `math_functional` |
| [Higher derivatives, Float32 and parameter derivatives](examples/derivatives.md) | second derivatives, a `Float32` functional, and the derivative of the energy with respect to a parameter |
| [A graphics processor](examples/device.md) | `xc_evaluate!` with a device, run here on the CPU backend of KernelAbstractions |
| [The same call in Libxc terms](examples/libxc_terms.md) | names, the energy per particle and the polarized layout for a program that comes from Libxc |

All quantities are in atomic units ([Getting started](getting-started.md#Units)).
