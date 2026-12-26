# Dynamics

Born–Oppenheimer molecular dynamics: at every step the energy and gradient of a self-consistent field move the
nuclei as classical particles. QuantumEngine gives the energies and gradients, and `PureAtomistic` integrates the
equations of motion. Everything in this module is in `PureAtomistic`'s units: Å, eV, fs, amu and K.

```julia
using QuantumEngine
using QuantumEngine.Dynamics, QuantumEngine.Gradients
using QuantumEngine.SCF: HartreeFock, PackedJK

mol = Molecule([Atom("H", [0.0, 0.0, -0.7]), Atom("H", [0.0, 0.0, 0.7])])   # bohr
evaluator = Evaluator(HartreeFock(PackedJK()), "sto-3g")
result = run_md(evaluator, mol; options = MDOptions(; dt_fs = 0.5, nsteps = 1000, temperature_K = 300, thermostat = :nhc))
result.frames[end].positions, result.temperature, result.conserved
```

[`run_md`](@ref QuantumEngine.Dynamics.run_md) takes any evaluator `(mol) -> (E, G)` in Ha and Ha/bohr;
[`EvaluatorPotential`](@ref QuantumEngine.Dynamics.EvaluatorPotential) and
[`molecule_system`](@ref QuantumEngine.Dynamics.molecule_system) make it a potential and a system for any other
simulation of `PureAtomistic`. [`md_from_input`](@ref QuantumEngine.Dynamics.md_from_input) runs an input file with
`run md` ([Input](input.md)).

| `thermostat` | equations | conserved quantity | canonical sampling |
|---|---|---|---|
| `:nve` | velocity Verlet | potential plus kinetic energy | no: constant energy |
| `:nhc` | a Nosé–Hoover chain around each step | the same plus the energy of the chain | yes, but not for a few harmonic oscillators |
| `:csvr` | stochastic velocity rescaling | none | yes |
| `:berendsen` | weak coupling | none | no: the fluctuations of the kinetic energy are too small; for equilibration |

What limits a run:

- **Time step.** The energy error of velocity Verlet grows as the square of the step. H2 in RHF/STO-3G keeps its
  energy to 2.0e-6 Ha over 20 fs at 0.1 fs per step and to 8.2e-6 Ha at 0.2 fs.
- **Convergence of the SCF.** The gradient of a density that is not fully converged has a small torque, which adds
  to the angular momentum. Water over 20 steps of 0.5 fs ends at 4.9e-9 atomic units with a commutator threshold
  of 1e-8 and at 6.5e-11 with 5e-12; the difference to zero is the time integral of the torque to 1e-12.
- **Restarts.** Each SCF starts from the density of the step before ([SCF](scf.md)).
- **Degrees of freedom.** Without drift they are `3n − 6`, or 1 for two atoms. A linear molecule of three atoms or
  more counts as `3n − 6` too, because it bends.

## Agreement with the reference program

The items `md reference program: …` of `test/dynamics_oracle_tests.jl` run the captures below with their masses and first
velocities, as a `PureAtomistic` simulation of the evaluator; the chain takes the reference program's three equal substeps. The bound is the displacement that a gradient difference of
2e-7 Ha/bohr, the largest closed-shell residual in [Parity with the reference program](parity.md), makes in the time of the run.

| Capture | Frames | Largest energy difference (Ha) | Largest position difference (bohr) | Bound (bohr) |
|---|---|---|---|---|
| `h2_nve` | 100 | 9.2e-9 | 1.1e-7 | 2.3e-4 |
| `water_nve` | 20 | 3.1e-9 | 1.6e-7 | 8.4e-6 |
| `water_nhc` | 20 | 1.5e-8 | 3.5e-7 | 8.4e-6 |
| `water_berendsen` | 20 | 1.4e-8 | 3.4e-7 | 8.4e-6 |

The autocorrelation function and the spectrum of the synthetic trajectory agree to 1e-10 of their largest value
(the spectrum to 9e-14), after negative intensities are set to 0 as the reference program does.

