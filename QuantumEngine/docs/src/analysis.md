# Real-space analysis

QuantumEngine finds the critical points of the density with their bond paths, divides the density into
atomic basins with their integrals and the localization and delocalization indices, and computes the
electron localization function (ELF) with its basins and HOMA; the other analyses of the density in
real space (NCI, IGMH, the dual descriptor) are not written yet. This page records the oracle's
analysis code and the data captured from it.

## The oracle's analysis code

What the oracle at commit 8871d5f1 does, and how QuantumEngine treats each part: "same", "differs", or
"defect" (a row under "Known oracle defects" in [Parity with the oracle](parity.md)). Line numbers are of
that commit.

| Oracle code | What it does | QuantumEngine |
|---|---|---|
| `dft/density_eval.rs:16-27` | Density at points; the GPU only when asked for | Same values, evaluated in blocks |
| `analysis/qtaim.rs:211-245` | Grid from the smallest coordinate minus 4.5 bohr, `⌈extent/h⌉` points per axis, x slowest | Same |
| `analysis/qtaim.rs:283-334` | Basins: each point climbs to its highest neighbor of 26, without dividing by the distance, and the end belongs to the nearest atom; points with ρ < 1e-6 are left out | Differs: the near-grid method is the default; the oracle's rule stays as `method = :grid_bader` |
| `analysis/qtaim.rs:336-420` | Populations, volumes (all, ρ ≥ 0.001, ρ ≥ 0.002), dipoles, traceless quadrupoles, entropy; energy `−∫G` with the exact orbital kinetic energy density | Same |
| `analysis/qtaim.rs:422-473` | `δ(A, B) = tr(P S_A P S_B)`, `λ(A) = ½ δ(A, A)` from the points with ρ > 1e-5, one in `n/200000` above 500,000 points | Same for a closed shell with every point; defect for an open shell (the total density is used) |
| `analysis/qtaim.rs:475-498` | Lagrangian `−¼ ∫∇²ρ` with the Laplacian by differences on the grid | Differs: `basin_lagrangian`, the flux of the analytic `∇ρ` through the faces between the basins |
| `analysis/qtaim.rs:504` | Charge `Z − N(A)`; the net charge is printed as if the molecule were neutral | Differs: the molecule's charge is reported |
| `analysis/qtaim.rs:671-717` | Seeds: every inner point with ρ ≥ 1e-4 and `|∇ρ|² < 0.05`, and the midpoints of all pairs | Differs: the local minima of `|∇ρ|`, the nuclei and the midpoints first |
| `analysis/qtaim.rs:719-745`, `:646-669` | Newton's method, 50 iterations, given up at a step above 0.5 bohr; Hessian by differences of the gradient (1e-4 bohr) | Differs: step length limited to 0.3 bohr, analytic Hessian |
| `analysis/qtaim.rs:785-802` | Points closer than 0.01 bohr are one, sorted by density | Same |
| `analysis/qtaim.rs:808-908` | Bond paths: steps of 0.07 bohr along `∇ρ`, at most 120, ending within 0.35 bohr of a nucleus; one path per seed that reaches a bond point | Differs: the midpoint rule with the same step and radius; a nucleus ends a path only when the path points toward it, and a path that turns back stops; one path per bond point |
| `analysis/qtaim.rs:49-58` | Kinetic energy density of a critical point by Abramov's approximation, negative at a nucleus | Differs: the exact one; the approximation is kept as `G_abramov` |
| `analysis/qtaim.rs:134-140` | Bond order `exp(1.8 (ρ − 0.25))`, without a source | Not ported |
| `analysis/qtaim.rs:540-557` | Poincaré–Hopf sum with every nucleus counted as an attractor | Same count from the points found |
| `analysis/aim.rs:133-362`, `:366-525`, `:527-728` | The `.ext`, `.int`, `.sum` and `.sumviz` reports; `aimqb` runs the whole analysis twice | Same layouts from one analysis |
| `io/cube.rs:7-87` | Cube file: `{:5} {:12.6}` header, values `{:13.5e} `, six per line, a line break after each z run | Same bytes in the header |
| `analysis/elf.rs:166-198` | ELF, 0 for ρ < 1e-10 and for D_h < 1e-12 (ρ below about 3.4e-8), times `1 − exp(−(ρ/0.002)²)`; the closed-shell formula on the one density matrix given, also for an open shell | Differs: 0 for ρ < 1e-10 only; one field per spin for an open shell; the damping is an option. Same formula for a closed shell |
| `analysis/elf.rs:207-430` | "Basins" as fixed spheres and distance rules | Not ported: basins from the partition of the ELF field |
| `analysis/nci.rs:73-83`, `:305-327` | Reduced gradient and sign(λ₂)ρ with gradient and Hessian by differences of ρ (1e-4 bohr) | Same definitions, analytic derivatives |
| `analysis/nci.rs:329-425` | Classes below −0.01, within ±0.01 and above 0.01 of sign(λ₂)ρ | Same |
| `analysis/igmh.rs:130-153` | Free atoms as one exponential of norm 1 for every element | Defect: a carbon atom weighs as much as a hydrogen; QuantumEngine takes the atomic SCF densities |
| `analysis/igmh.rs:157-181` | λ₂ from the three diagonal second differences alone | Defect: the off-diagonal elements are missing |
| `analysis/igmh.rs:183-221` | Fragments: atoms closer than 3.8 bohr (2.01 Å) are connected | Defect: a hydrogen bond shorter than that joins two molecules. The S22 water dimer (H···O 1.95 Å) is one fragment, so its `δg_inter` is 0 |
| `analysis/igmh.rs:293-313` | Integrals of `δg` by atom pair | Defect: the search for the pair leaves its inner loop only, so every pair holds the last pair's integral |
| `analysis/dual_descriptor.rs:101-300` | `|φ_LUMO|² − |φ_HOMO|²` at the fixed spacing 0.20 bohr, and Mulliken-type atomic indices, from one orbital each | Same for nondegenerate orbitals; differs for a degenerate level, which is averaged |
| `analysis/homa.rs:66-70`, `:114-123` | HOMA with CC, CN, CO and NN parameters and its EN and GEO parts, for the bonds given; the result is the last ring's | Same formulas, with CS and NO, one result per ring |

## Captured analyses

`aimqb` on RHF densities (`[case.<name>]` in `test/oracle/references.toml`; the four report files are in `test/oracle/captured/`). Every
Poincaré–Hopf sum is 1.

| Case | Spacing (bohr) | Attractors, bond, ring points | Integrated electrons | Seen |
|---|---|---|---|---|
| `water_rhf_631g_aimqb` | 0.15 | 3, 2, 0 | 10.0192 of 10 | O–H ρ 0.348857, ∇²ρ −1.672923; the two equivalent H hold 0.5361 and 0.5485 electrons |
| `benzene_rhf_sto3g_aimqb` | 0.30 | 12, 12, 1 | 44.0689 of 42 | ring point ρ 0.023667; the six equivalent C hold 5.84 to 6.95 electrons |
| `water_dimer_rhf_sto3g_aimqb` | 0.30 | 6, 5, 0 | 19.6414 of 20 | H···O ρ 0.022754, ∇²ρ 0.105995; three of the four H get no grid point at all |

The Lagrangian of a basin whose surface has zero flux of `∇ρ` is 0. For O in water (RHF/6-31G, the geometry of `water_rhf_631g_aimqb`) the flux
gives, in atomic units:

| Spacing (bohr) | 0.20 | 0.15 | 0.10 | 0.075 |
|---|---|---|---|---|
| `:near_grid`, the default | −0.0252 | −0.0150 | −0.0131 | −0.0082 |
| `:grid_bader`, the oracle's partition | 0.1033 | 0.1113 | 0.1185 | 0.1094 |

With the oracle's partition it stays at about 0.11 at every spacing, a second and independent sign that this partition
is biased, while that of the default falls from 0.025 to 0.008.

At 0.30 bohr the basin numbers test the port of the oracle's ascent only; the critical points do not depend on the grid.
`water_rhf_631g_cube` stores the header and every 97th value of the 40³ density cube.

The cells in `bench/results/oracle_cache/` hold the full-precision results of each kernel: critical points, populations, `λ`, `δ`, NCI
classes, condensed Fukui indices, and ELF, NCI, IGMH and orbital densities at 50 grid points. Water has no point in the NCI
window; the dimer has 16, all attractive, and benzene 114, all repulsive.
