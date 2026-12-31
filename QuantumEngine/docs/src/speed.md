# Speed

Three plots of the stored timings. The full tables are in
[Notes on the reference program](reference-notes.md) and in [Graphics processors](gpu.md).

A speed-up is the time of the reference program divided by the time of QuantumEngine, each the median of the
timed calls. Above 1, QuantumEngine is faster. The axes are logarithmic.

What the numbers do not show:

- The molecules are small: H₂, water, O₂, benzene and, for a few parts, tetraglycine. The plots say nothing about large molecules.
- The time of the first call, which Julia spends compiling, is not in any number. See
  [Installation time and the first calculation](index.md).
- QuantumEngine needs much more memory. A run from an input file in 6-31G, from water with Hartree–Fock to benzene with MP2, peaks at
  544 to 645 MiB on Linux with 2 threads, of which Julia with the loaded package takes 530 MiB and Julia alone 193 MiB. The reference
  program peaks at 8 to 15 MiB in whole SCF runs on the Apple M6. The larger peaks in the tables are those of the timing process.

## Whole calculations

![Speed-up of QuantumEngine over the reference program for whole calculations at 4 threads](assets/speed_whole.svg)

Each marker is one molecule with one method, at 4 threads. The Linux times are from an AMD Ryzen AI 7 350 with its
clock held at 2 GHz, measured from 2026-12-18 to 2026-12-23. The Apple M6 was timed on 2026-12-18 to 2026-12-20, for the
SCF runs only; its clock cannot be held.

Some rows compare different algorithms for the same result. The reference program computes the polarizability, the
Raman activities and the Hessian in a solvent by finite differences. The two reaction paths do not end at the same
point: QuantumEngine follows the path to its end with 57 evaluations, and the reference program stops after 7.

## Parts of a calculation

![Speed-up of QuantumEngine over the reference program for the parts of a calculation at 1 and 4 threads](assets/speed_parts.svg)

The rows carry the kernel names of the tables. Every timed case of a kernel is drawn, at 1 thread and at 4. The
Apple M6 times of the integrals and the Linux times of four derivative integrals of benzene are of 2026-12-04, the
other times of the dates above.

Four cases are below 1:

- `grid` of water on the Apple M6: 0.55 and 0.59 at 4 threads and 0.66 at 1 thread. QuantumEngine's time includes the
  point batches and their shell lists, which the reference program does not form in this call. These cells were
  timed before a change that made the water cells about 4 times faster on Linux, and were not timed again.
- `g_dh` of H₂ at 1 thread: 0.61. The reference program's double-hybrid gradient has no functional and no grid
  ([Parity with the reference program](parity.md)), so it does less work.

The last group holds kernels where the two programs do not do the same work, so its ratios, up to 55,564, are
not speed-ups of the same calculation. The reference program's MP2 gradients use other integrals and a wrong
density, and its `cds_gradient` differentiates other areas.

Left out of both plots: `scf_rik`, which the reference program cannot run and which the tables compare with its
exact run, and the variants of the optimization, the transition-state search, the elastic band and the reaction
path that take other steps than the reference program.

## Graphics card against processor

![Speed-up of a graphics card over the processor of its host](assets/speed_gpu.svg)

Here the speed-up is the time of QuantumEngine on the processor divided by its time with the card, on the same
host. The filled markers compare with 4 workers. For the AMD card the open markers compare with the best of 4, 8
and 12 workers on the 12 cores of its host: against all cores the whole runs gain 1.14.

The AMD card and its host were timed on 2026-12-23 and 24, before the device stored the orbitals, and the card has
not been timed since. The NVIDIA card and the potential on the Apple GPU were timed on 2026-12-26, the densities on
the Apple GPU on 2026-12-24. Only the potential was timed on the NVIDIA card. Water is too small to gain from a card.

The plots are made from the records in `bench/results` by `bench/figures/speed_plot.jl`.
