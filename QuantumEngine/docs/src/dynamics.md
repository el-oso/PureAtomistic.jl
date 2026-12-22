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

## Agreement with the oracle

The items `md oracle: …` of `test/dynamics_oracle_tests.jl` run the captures below with their masses and first
velocities, as a `PureAtomistic` simulation of the evaluator; the chain takes the oracle's three equal substeps. The bound is the displacement that a gradient difference of
2e-7 Ha/bohr, the largest closed-shell residual in [Parity with the oracle](parity.md), makes in the time of the run.

| Capture | Frames | Largest energy difference (Ha) | Largest position difference (bohr) | Bound (bohr) |
|---|---|---|---|---|
| `h2_nve` | 100 | 9.2e-9 | 1.1e-7 | 2.3e-4 |
| `water_nve` | 20 | 3.1e-9 | 1.6e-7 | 8.4e-6 |
| `water_nhc` | 20 | 1.5e-8 | 3.5e-7 | 8.4e-6 |
| `water_berendsen` | 20 | 1.4e-8 | 3.4e-7 | 8.4e-6 |

The autocorrelation function and the spectrum of the synthetic trajectory agree to 1e-10 of their largest value
(the spectrum to 9e-14), after negative intensities are set to 0 as the oracle does.

## Speed against the oracle

QuantumEngine against the oracle's cached times on the Linux timing host (`bench/oracle_gate.jl measure`, raw samples in
`bench/results/oracle_gate_dynamics_2026-12-22.json`), clock held at 2000 MHz and verified before and after. The QuantumEngine
arm runs in a warm process per thread count, 3 rounds of 10 calls; a time is the median of the calls, and the oracle's is the faster
of its release and native builds. Speed-up is the oracle's time divided by QuantumEngine's. Timed at commit 1a5174936 (the record
names a snapshot of it that adds only the job's script), except the `md_total` rows: the record of H2 is
`bench/results/oracle_gate_md_total_h2_small_work_2026-12-22.json`, timed at the tag `archive/qe07b-small-cells`, that of water
`bench/results/oracle_gate_md_total_water_threaded_2026-12-22.json`, timed at 8cf8fba2.

| Kernel | Case | Threads | QuantumEngine | Oracle | Speed-up |
|:-------|:-----|--------:|--------------:|-------:|---------:|
| `md_total` | H2, `:nve`, 100 steps | 1 | 32 ms | 611.0 ms | 19.1 |
| `md_total` | H2, `:nve`, 100 steps | 4 | 32.2 ms | 443.6 ms | 13.8 |
| `md_total` | water, `:nve`, 20 steps | 1 | 128 ms | 18.01 s | 141 |
| `md_total` | water, `:nve`, 20 steps | 4 | 69.9 ms | 6.11 s | 87.4 |
| `md_total` | water, `:nhc`, 20 steps | 1 | 129 ms | 17.98 s | 139 |
| `md_total` | water, `:nhc`, 20 steps | 4 | 70.6 ms | 6.12 s | 86.7 |
| `md_total` | water, `:berendsen`, 20 steps | 1 | 129 ms | 18.01 s | 140 |
| `md_total` | water, `:berendsen`, 20 steps | 4 | 72.3 ms | 6.16 s | 85.3 |
| `vacf` | 2000 frames of 3 atoms, 1000 lags | 1 | 2.26 ms | 7.78 ms | 3.44 |
| `vdos` | 1000 lags, 801 wavenumbers | 1 | 3.65 ms | 27.46 ms | 7.52 |

`md_total` is a whole RHF/STO-3G run with its evaluator; both arms evaluate the same number of geometries and end at the same
energy within 1e-7 Ha. Molecules of this size have little work to share: 4 threads gain 1.8 times on water,
and H2 takes one worker at every thread count ([`run_workers`](@ref QuantumEngine.SCF.run_workers)).

A frame holds positions, velocities and forces, `72 N` bytes in Float64: 864 bytes for benzene and 7.2 kB for 100 atoms, so
100,000 steps of 100 atoms take 720 MB in memory. `vacf` adds a buffer of a third of that.

## The oracle's dynamics code

What the oracle at commit 8871d5f1 does, and how QuantumEngine treats each part: "same", "differs", or
"defect" (a row under "Known oracle defects" in [Parity with the oracle](parity.md)). Line numbers are of
that commit.

| Oracle code | What it does | QuantumEngine |
|---|---|---|
| `dynamics/bomd.rs:25-38` | Defaults: 0.5 fs, 1000 steps, 298.15 K, thermostat `nhc`, relaxation time 100 fs, chain length 3, drift removal and velocity spectrum on | Same values |
| `dynamics/bomd.rs:49-54` | 1822.888486209 electron masses per amu, 41.341374575751 atomic time units per fs, 3.166811563e-6 Ha/K | Same to the constants' digits: `Units` holds the CODATA 2018 values |
| `dynamics/bomd.rs:70-78`, `system/periodic_table.rs:36-50` | Masses from a table that ends at Ne (H 1.007825, O 15.9994); every heavier element gets 1 amu | Defect; QuantumEngine takes `Vibrations.masses` |
| `dynamics/bomd.rs:84-108` | Degrees of freedom: `3N − 5` for two atoms or a start geometry collinear to 1e-4 bohr, `3N − 6` otherwise, `3N` without drift removal | Differs for a linear start geometry of three atoms or more: `3N − 6`, since the molecule bends |
| `dynamics/bomd.rs:110-140` | Maxwell–Boltzmann velocities, scaled to the target temperature, only for a thermostat other than NVE and `T > 1e-6` K | Differs: an NVE run at a positive temperature starts from them too |
| `dynamics/bomd.rs:146-177` | Each SCF starts from the last density, with at least 100 iterations allowed | Same: the evaluator keeps the density |
| `dynamics/bomd.rs:180` | Relaxation times below 5 fs are raised to 5 fs without a message | Differs: the value given is used |
| `dynamics/bomd.rs:203-292` | Step: record the frame, half a chain step, half kick and drift, drift removal, forces, half kick, half a chain step, then CSVR or Berendsen. The run evaluates one geometry more than it stores | Same order; drift is removed once, from the start velocities, and the last frame is kept |
| `dynamics/thermostat.rs:20-34` | An unknown thermostat word means the chain of length 3 | Differs: an error |
| `dynamics/thermostat.rs:50-63` | Chain masses `Q₁ = N_f k_B T τ²`, `Q_k = k_B T τ²`; at least two links, so `nose_hoover` is a chain of 2 | Same masses |
| `dynamics/thermostat.rs:67-141` | Chain step in three equal substeps, without higher-order weights | Same formulas; the default is one substep with the three weights of Martyna et al., Mol. Phys. 87, 1117 (1996), eq. (29) |
| `dynamics/thermostat.rs:148-197` | CSVR: one stochastic rescaling after the step | Differs: `BussiThermostat`, two half steps around the step, another random sequence |
| `dynamics/thermostat.rs:208-226` | The sum of `N_f − 1` squared normal numbers is drawn from the Wilson–Hilferty approximation from 30 terms on | Defect |
| `dynamics/bomd.rs:274-289` | Berendsen: `λ² = 1 + (Δt/τ)(T₀/T − 1)`, negative values set to 0 | Same factor; a negative `λ²` is an error |
| `dynamics/analysis.rs:13-107` | Drift removal: the momentum always, the angular momentum for three atoms or more and an inertia determinant above 1e-12 | Defect for a thermostatted diatomic: its rotation stays, although the count `3N − 5` leaves it out |
| `dynamics/analysis.rs:141-190` | Velocity autocorrelation, mass-weighted, each lag averaged over its own origins, divided by its value at 0 | Same |
| `dynamics/analysis.rs:203-245` | Its cosine transform with a Hann window and half weight at both ends, negative values set to 0 | Same rule; negative values are returned |
| `gui/runner.rs:612` | The only caller of `run_bomd`; the input parser has no dynamics keyword although `MANUAL.md:592-596` lists them, and no trajectory file is written | Differs: an input path and trajectory files |

## Captured trajectories

`[md.<name>]` in `test/oracle/references.toml`, RHF/STO-3G at 0.5 fs, SCF converged to 1e-10. Every trajectory moves
the atoms; the last frame of a run of `n` steps is at `(n − 1) · 0.5` fs.

| Name | Start | Frames | Potential energy, first and last (Ha) | Motion |
|---|---|---|---|---|
| `h2_nve` | H at ±0.75 bohr, at rest | 100 | −1.111696, −1.115121 | z between 0.6063 and 0.7500 bohr |
| `water_nve` | `water.xyz`, at rest | 20 | −74.962940, −74.965141 | 0 to 516.0 K |
| `water_nhc` | `water.xyz`, 300 K, τ = 20 fs, chain of 3 | 20 | −74.962940, −74.963381 | 123.1 to 733.9 K |
| `water_berendsen` | `water.xyz`, 300 K, τ = 20 fs | 20 | −74.962940, −74.963413 | 131.3 to 716.6 K, from the start velocities of `water_nhc` |

The cells `vacf` (1000 lags) and `vdos` (801 wavenumbers) of the synthetic trajectory hold their arrays in
`bench/results/oracle_cache/`.
