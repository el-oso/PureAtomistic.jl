# PureAtomistic.jl

Molecular dynamics on top of PureMLIP potentials, in pure Julia.

The package is organized in layers: `Systems` holds the atomic configuration, `Potentials`
evaluates energies and forces, `Integrators`, `Thermostats` and `Barostats` advance it, `Analysis`
reads the results, and `IO` reads and writes configurations.

The [example gallery](gallery.md) shows the validation runs of the molecular-dynamics driver:
energy conservation, canonical sampling with the Bussi thermostat, and a vacancy at 1300 K.

[Trajectory analysis](analysis.md) covers `g(r)`, coordination numbers, the mean-square
displacement and diffusion coefficient, and RMSD, with the atomic diffusion of a vacancy at
1200 K as an example.

## Temperature coupling

A `Simulation` takes one thermostat, or none for constant energy:

| thermostat | samples the canonical distribution | random numbers |
|---|---|---|
| `BussiThermostat(T, τ)`: stochastic velocity rescaling | yes | yes |
| `LangevinBAOAB(T, γ)`: friction and noise on every atom | yes | yes |
| `NoseHooverChain(T, τ, state)`: a chain of `length(state) ÷ 2` thermostats, reversible, with the conserved quantity `total_energy(sim) + extended_energy(thermostat, sim.system)` | yes, for a system that is not a few harmonic oscillators | no |
| `BerendsenThermostat(T, τ)`: weak coupling | no: the fluctuations of the kinetic energy are too small; for equilibration | no |

The degrees of freedom are `3n - removed_dof`, 3 by default for the momentum of the center of mass. For an
isolated molecule `maxwell_boltzmann!(sys, T, rng; remove_rotation = true)` or `remove_rotation!(sys)` also
removes the angular momentum, which forces without an external field conserve; `removed_dof` is then 6, or
5 for two atoms.

```@docs
PureAtomistic.Thermostats.NoseHooverChain
PureAtomistic.Thermostats.extended_energy
PureAtomistic.Thermostats.BussiThermostat
PureAtomistic.Thermostats.BerendsenThermostat
PureAtomistic.Systems.temperature
PureAtomistic.Systems.remove_rotation!
PureAtomistic.Systems.maxwell_boltzmann!
```

## Molecular dynamics on a GPU

With KernelAbstractions and a vendor package loaded, the velocity Verlet step, the Bussi and
Langevin thermostats and the Berendsen barostat run on the device; see [GPU](gpu.md).
