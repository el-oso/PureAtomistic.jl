# Molly reference

Molecular dynamics of four atoms on springs, computed once by Molly 1.0.1 (MIT license, copyright 2018–2026 Joe
Greener and contributors) and stored in `values.toml` for the items `molly: …` of `test/thermostats_tests.jl`.
This environment is a comparison target outside PureAtomistic's dependencies, so binary packages are allowed in it.

Run from the repository root to write `values.toml` again:

    julia --project=PureAtomistic/test/reference/molly PureAtomistic/test/reference/molly/generate.jl

## The system

Four atoms of 35 amu, springs of 9.07 eV/Å² and 2 Å between all pairs, and one spring of 0.5 to 1.4 eV/Å² from each
atom to a site of its own, so that no momentum is conserved. Lengths are in Å, energies in eV and times in fs, given
to Molly as plain numbers with PureAtomistic's constants. The atoms stay far from the boundary, and the removal of
the center-of-mass motion is off. Molly counts `3n − 3 = 9` degrees of freedom; the thermostats of
PureAtomistic take `removed_dof = 3` to match.

All 12 degrees of freedom move, since the sites hold the atoms, but both codes count 9. So the averages test that the
two thermostats do the same with the same count, not that they sample the canonical distribution at 300 K: the mean
kinetic energy is `9 k_B T / 2`, and under the chain its variance is 5% below the canonical `9 (k_B T)² / 2`.

## What is compared

- `verlet`: velocity Verlet, 100 steps of 0.5 fs, every tenth step: positions, velocities and energies to 1e-10.
- `chain`: the update of a Nosé–Hoover chain of 3 with three substeps and one weight, after 1 and 10 calls: the
  factor of the velocities and the state of the chain to 1e-12.
- `nhc`, `csvr`: 10⁶ steps of 1 fs at 300 K with a coupling time of 20 fs, by the chain (7 weights in Molly, 3 in
  PureAtomistic) and by stochastic velocity rescaling: the mean and variance of the kinetic energy within 4 standard
  errors, from 50 blocks each. The first tenth is left out. `conserved_spread` is not compared:
  in the leapfrog scheme the logged velocities belong to a time half a step before the logged positions.

## What is not comparable

The trajectories of the chain: Molly applies the chain in the middle of a leapfrog step, PureAtomistic half of it
before and half after a velocity Verlet step, and Molly's three weights (0.829, −0.658, 0.829) differ from those of
Martyna et al. (1996).
