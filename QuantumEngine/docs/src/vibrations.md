# Vibrations

`QuantumEngine.Vibrations` holds the nuclear Hessian, the harmonic vibrational analysis,
thermochemistry and infrared intensities.

## Conventions

- Geometries are `3 × natom` matrices in bohr; a Cartesian vector is the column-major `vec` of such a
  matrix: atom `a`, axis `k` is entry `3 (a − 1) + k`. The Hessian is in Ha/bohr², so entry `(i, j)` is
  the derivative of gradient component `i` with respect to coordinate `j`.
- Masses are in amu. [`masses`](@ref QuantumEngine.Vibrations.masses) returns the mass of each atom
  (the most abundant isotope unless the atom carries another), or with `average = true` the standard
  atomic weight of its element; a ghost atom has no mass and throws.
- [`principal_moments`](@ref QuantumEngine.Vibrations.principal_moments) returns the three moments of
  inertia in amu bohr², ascending, about the center of mass of the masses given. A molecule is linear
  when the smallest moment is at most `linear_tol` times the largest; with `linear_tol = sqrt(eps(T))`
  a rotated linear molecule in `Float32` is still linear. A single atom has all
  moments zero and no rotation.
- The Hessian with fitted exchange (`RIJK`, `RIK`) leaves out, as the gradient does, the derivative of the metric's
  eigenvectors that the fit discards (`RI_RELATIVE_CUTOFF`): on water RHF/STO-3G this is 2.3e-8 Ha/bohr² and at most
  4e-5 cm⁻¹ in a frequency at a cutoff of 1e-7, and at the default 1e-10, where
  rounding hides it, the two together reach 1.1e-6 Ha/bohr², 1.1e-3 cm⁻¹ and 2.9e-8 e in the polar tensor; the fit
  itself moves the frequencies by 0.02 to 0.19 cm⁻¹.
- The argument errors of the module start with `vibrations:`; those of the SCF, the gradient and the optimization it runs keep their own prefix.

## The oracle's vibrations code

What the oracle at commit 8871d5f1 does, file by file, and how QuantumEngine treats each part. Line
numbers are of that commit.

| Oracle code | What it does | QuantumEngine |
|---|---|---|
| `vibrations/hessian.rs:46` | Step `h = 0.001` bohr | Not needed: the Hessian is by automatic differentiation |
| `vibrations/hessian.rs:63-94` | Central difference `(G(R+h) − G(R−h)) / 2h` by rows (forward with `--forward-hessian`, `:63-78`) | Not needed (AD); `test/fd_hessian.jl` keeps a central difference as the test oracle |
| `vibrations/hessian.rs:53` | The `6N` displaced gradients run in parallel (rayon, one row per task) | Not needed (AD) |
| `vibrations/hessian.rs:134-140` | Each displaced SCF at `conv_tol = 1e-10`, started from the reference density | Not needed (AD) |
| `vibrations/hessian.rs:104-111` | Symmetrization `(H + Hᵀ)/2` | Ported; the Hessian of a generic evaluator is checked for asymmetry first |
| `vibrations/hessian.rs:20-31`, `runners/mod.rs:56-62` | `--analytical-hessian` calls `src/hessian/`; `--forward-hessian` | `src/hessian/` is not ported; the flags have no counterpart |
| `vibrations/mod.rs:33-35` | Masses from `units.rs` standard atomic weights | Ported with `average_masses = true`; the default is the most abundant isotope |
| `vibrations/mod.rs:38-49` | Mass weighting `H_ij / √(m_i m_j)` | Ported (`_mass_weight!`) |
| `vibrations/mod.rs:63-92` | Translations, and rotations about the x, y and z axes through the center of mass | Deviates: rotations about the principal axes, so a linear molecule drops exactly one |
| `vibrations/mod.rs:94-106` | Gram–Schmidt, vectors of norm below 1e-6 dropped | Deviates: the principal-axis rotations are orthogonal already; the linear test is `_islinear` |
| `vibrations/mod.rs:108-113` | `P K P`, `P = I − Σ u uᵀ` | Ported (`_project!`) |
| `vibrations/mod.rs:116-120` | All `3N` eigenpairs of the projected matrix, ascending (faer) | Deviates: the `3N − 6` (`3N − 5`) vibrations are the eigenpairs farthest from the rigid motions; the others are `tr_eigenvalues` |
| `vibrations/mod.rs:125-138` | `ν = sign(λ) √|λ| √(E_h / (a₀² amu)) / (2π c · 100)` | Ported (`FREQ_CM1`) |
| `vibrations/mod.rs:155-179` | Table labels: `|ν| < 50` is "T/R", negative is "Im"; a minimum when no mode is below −50 | Belongs to the table writer |
| `vibrations/frequencies.rs:50-58` | Reduced mass `1 / Σ_j q_j² / m_j` | The same convention in `analyze`; the file is not compiled into the oracle (no `mod frequencies`), so the oracle reports no reduced masses |
| `vibrations/thermo.rs:33` | `P = atm × 101325` Pa | Ported |
| `vibrations/thermo.rs:44`, `:86` | Modes above 1 cm⁻¹ count | Ported (`min_frequency = 1`) |
| `vibrations/thermo.rs:56-60` | Sackur–Tetrode translational entropy; `U_trans = 3/2 RT` | Ported |
| `vibrations/thermo.rs:66-77` | Rotor: linear when the smallest moment is below 1e-45 kg m², then the largest moment in the linear-rotor formula | Deviates (defect): water's moments are 1.0e-47, 2.1e-47 and 3.1e-47 kg m², so the oracle treats water as linear; QuantumEngine uses the relative test `_islinear` |
| `vibrations/thermo.rs:90-91` | A mode with `x = hν/kT ≥ 50` is dropped from `S_vib` and `U_vib` | Deviates: `expm1` and `log1p`, no cut (at `x = 50` a dropped term is about 1e-20 R in `S_vib` and 1e-20 RT in `U_vib`) |
| `vibrations/thermo.rs:98-111` | `S_elec = R ln(2S+1)`; `U = E + ZPE + U_thermal`; `H = U + RT`; `G = H − TS` | Ported |
| `vibrations/thermo.rs:156-185` | Moments of inertia in kg m² from the standard atomic weights | Ported (`principal_moments`, amu bohr²) |
| `spectroscopy/ir.rs:39-64` | `dμ/dQ` by central differences along the mass-weighted mode, `δ = 0.01`, two SCFs per mode at the user's convergence from the default guess | Deviates: `dμ/dQ` from the polar tensor of the Hessian computation (`hessian` returns it, for a generic evaluator and, by the SCF route, for Hartree–Fock and Kohn–Sham) |
| `spectroscopy/ir.rs:45` | Modes below 50 cm⁻¹, imaginary ones included, get intensity 0 | Deviates: every mode gets its intensity |
| `spectroscopy/ir.rs:71-72` | `I = 974.8801 |dμ/dQ|²` km/mol | Ported with `IR_KM_PER_MOL = 974.8801118` from CODATA 2018 (1.2e-8 relative) |
| `spectroscopy/dipole.rs:139-166` | `μ = Σ Z_a R_a − tr(P r)`, origin at the coordinate origin | Ported (`SCF.dipole_moment`) |
| `runners/vibrations.rs:11-82` | `run_frequency`: reference SCF, Hessian from it, frequencies, thermochemistry | Ported by `freq_from_input` in the same order |
| `runners/vibrations.rs:93-115` | `run_opt_freq`: `optimize_geometry` with `grad_tol 5e-4` and the default `RedundantInternalBFGS` (`optimization/optimizer.rs:46`, dispatch `:190-191`); stops on non-convergence | Ported by `freq_from_input` through `Geometry.optimize` |
| `runners/vibrations.rs:117-131` | A final SCF at the optimized geometry | Ported by `freq_from_input` |
| `runners/spectroscopy.rs:180-203` | IR after the Hessian and frequencies | Ported by `freq_from_input` in the same order |
| `input/parser.rs:104-111`, `input/types.rs:253-255` | `temperature` (298.15 K), `pressure` (1 atm), `symmetry_number`/`sigma` (1) | `thermochemistry` has the same defaults (`temperature`, `P_atm`, `symmetry_number`) |
| `system/units.rs:39-68`, `:132-144` | Standard atomic weights H–Zn; a ghost (`Bq`) gets its element's mass | Deviates for ghosts: `masses` throws. The weights equal `Units.element(Z).mass_average` for H, Li, B, C, N, O, Mg, Si, S, Cl, Ca, Ti, Fe, Cu, Zn; they differ in the last digits for He, Be, F, Ne, Na, Al, P, Ar, K, Sc, V, Cr, Mn, Co, Ni (Ar: 39.948 against 39.95) |

## Speed of the analysis and the thermochemistry

Linux timing host locked at 2000 MHz, 1 thread, `bench/oracle_gate.jl measure --kernels
frequencies,thermo,hessian_total,freq_ir_total` (`bench/results/oracle_gate_vibrations_2026-12-22.json`, raw samples
included): QuantumEngine's median over 3 rounds of 10 calls in one warm process against the cached
oracle cell, the faster of its two builds. The inputs are the harness's: `frequencies` analyzes the
fixed Hessian `1/(1 + |i − j|) + 3N δ_ij`, `thermo` the frequencies `500 + 100 k` cm⁻¹. Speed-up is
oracle / QuantumEngine.

| Kernel | Case | 3N | Oracle | QuantumEngine | Speed-up |
|---|---|---|---|---|---|
| `frequencies` | water | 9 | 12.3 µs | 10.1 µs | 1.21 |
| `frequencies` | benzene | 36 | 115.5 µs | 103.1 µs | 1.12 |
| `frequencies` | tetraglycine | 93 | 977.7 µs | 859.6 µs | 1.14 |
| `thermo` | water | 9 | 3.22 µs | 0.30 µs | 10.7 |
| `thermo` | benzene | 36 | 8.96 µs | 1.23 µs | 7.3 |

The eigensolver takes most of `analyze`: on these Hessians the QL solver of `SCF`
(`symmetric_eigen!`) takes 6.2, 77 and 676 µs, LAPACK's `eigen` through LinearAlgebra 15.7, 223 and
1705 µs, so `analyze` uses the former. The oracle's thermochemistry treats water as a linear rotor
(`docs/src/parity.md`, "Known oracle defects"); its water `thermo` cell is timed and its `G` not
compared.

## Speed of the Hessian

`bench/results/oracle_gate_hessian_2026-12-22.json`, on the same machine and clock. `hessian_total` is [`hessian`](@ref QuantumEngine.Vibrations.hessian) without the polar
tensor, `freq_ir_total` the Hessian with it, the harmonic analysis and the infrared intensities. QuantumEngine's time
includes the SCF and the gradient; the oracle's `hessian_total` starts from its converged SCF. A call above 2 s is
timed once (water PBE at 1 thread, benzene), as the oracle's calls above 2 s are.

| Kernel | Case | Threads | Oracle | QuantumEngine | Speed-up | Peak memory, QuantumEngine |
|---|---|---|---|---|---|---|
| `hessian_total` | H2 RHF/STO-3G | 1 | 68.3 ms | 3.90 ms | 17.5 | 2398 MB |
| `hessian_total` | H2 RHF/STO-3G | 4 | 21.4 ms | 3.90 ms | 5.5 | 2579 MB |
| `hessian_total` | water RHF/STO-3G | 1 | 14.4 s | 21.6 ms | 668 | 2120 MB |
| `hessian_total` | water RHF/STO-3G | 4 | 3.80 s | 18.2 ms | 209 | 2569 MB |
| `hessian_total` | water PBE/6-31G | 1 | 99.4 s | 2.85 s | 34.8 | 2081 MB |
| `hessian_total` | water PBE/6-31G | 4 | 25.1 s | 1.38 s | 18.2 | 2629 MB |
| `freq_ir_total` | water RHF/STO-3G | 1 | 16.8 s | 21.5 ms | 783 | 2120 MB |
| `freq_ir_total` | water RHF/STO-3G | 4 | 4.40 s | 18.4 ms | 239 | 2569 MB |
| `freq_ir_total` | water PBE/6-31G | 1 | 118 s | 2.88 s | 41.1 | 2053 MB |
| `freq_ir_total` | water PBE/6-31G | 4 | 30.2 s | 1.38 s | 21.9 | 2363 MB |
| `hessian_total` | benzene RHF/6-31G | 1 | ≥ 47 462 s (derived) | 63.9 s | ≥ 742 (not gated) | 2141 MB |
| `hessian_total` | benzene RHF/6-31G | 4 | ≥ 14 832 s (derived) | 19.0 s | ≥ 781 (not gated) | 2414 MB |

The derived bound of benzene is that of "Timing" below: 72 gradients without their SCFs. The peak memory of
QuantumEngine is that of the benchmark process, which holds Julia and all compiled code of the run. The oracle's is not
given: its stored value is `ru_maxrss`, which on Linux a process takes over from the one that starts it, here the
measuring Julia process.

The benzene Hessian adds 59 MB at 1 thread and 95 MB at 4 to the loaded and compiled package, the peak of one call above the
process before it, while the whole process, with the Julia runtime and all compiled code, peaked at 1.33 to 1.41 GB
(`bench/hessian_memory.jl`, `bench/results/hessian_memory_benzene_2026-12-22.jsonl`, measured on another machine than the
times). The script fails above 100 MB.

The parts of the water PBE/6-31G* Hessian, medians of 5 calls (`bench/results/hessian_ks_phases_2026-12-22.json`):

| Part | 1 thread | 4 threads |
|---|---|---|
| SCF | 663 ms (17%) | 234 ms (12%) |
| Energy and gradient | 130 ms (3%) | 53 ms (3%) |
| One-electron terms at fixed density | 5 ms | 5 ms |
| Two-electron terms at fixed density | 44 ms (1%) | 18 ms (1%) |
| Exchange-correlation terms at fixed density | 588 ms (15%) | 296 ms (16%) |
| Perturbed matrices | 493 ms (12%) | 247 ms (13%) |
| Coupled-perturbed response | 2088 ms (52%) | 1050 ms (55%) |
| All | 4018 ms | 1909 ms |

The exchange-correlation terms, the perturbed matrices and the response hold their worker pools open together, so at 4
threads each has 2 workers, and each is 2.0 times faster than at 1 thread.

## AD through the SCF: the probe

The nuclear Hessian of a self-consistent field needs the response of the orbitals to each nuclear
displacement. Two ways of getting it by automatic differentiation, without finite differences, were
built for RHF/`PackedJK` and measured against each other:

- **Route A** runs the SCF itself on positions that are first-order PureTaylor numbers until the
  values and the first-order parts are converged, and assembles the Hessian from the resulting
  density derivative. It is kept under the tag `archive/qe08-probe-dual`; it needs the element-type
  bounds of the basis, the packed integral store and the SCF state loosened, a perturbation-theory
  eigensolver for Taylor matrices, and no integral screening on Taylor centers.
- **Route B** differentiates the converged SCF implicitly (`test/scans/ad_scf_probe_b.jl`). Every
  integral derivative is by PureTaylor through the package's generic kernels: second-order Taylor
  shell centers in the coordinates of up to four atoms for the two-electron second derivatives
  (a quartet on one atom does not change when that atom moves, so one-atom sets are skipped),
  first-order centers for `S^x`, `h^x`, `G^x[P]` and the dipole integrals. The density derivatives
  come from the coupled-perturbed Hartree–Fock equations, all `3N` right-hand sides solved together
  by preconditioned conjugate gradients with one multi-density J/K pass per iteration.

Both assemble

    H_xy = V_nn^{xy} + tr(P h^{xy}) − tr(W S^{xy}) + E_2e^{xy}[P] + tr(F^x P^y) − tr(S^x W^y)

with `W = ½ P F P`, `W^y = ½ (P^y F P + P F^(y) P + P F P^y)` and `F^(y) = F^y + G[P^y]`; the polar
tensor is `∂μ_k/∂x = Z_a δ_{k,axis(x)} − tr(P^x D_k) − tr(P D_k^x)`. For
Hartree–Fock these equations agree term by term with J. A. Pople, R. Krishnan, H. B. Schlegel and J. S. Binkley, Int. J. Quantum
Chem. Symp. 13, 225 (1979), doi:10.1002/qua.560160825, which writes them in spin orbitals: the second derivative with its eq. (23)
(the polar tensor is not in the paper), `P^y` with eqs. (54) and (55), `W^y` with eqs. (57) and (58) in the orbital basis, and the response
equations and their right-hand side with eqs. (50) and (51). The numerator of its eq. (41) is misprinted: the first `S^(1)` must be `F^(1)`, as
its eq. (36) requires. The Kohn–Sham terms
agree with B. G. Johnson and M. J. Frisch, J. Chem. Phys. 100, 7429 (1994), doi:10.1063/1.466887, for functionals of the density and its
gradient: the second derivative with its eq. (14), the response equations with eqs. (26) and (27), the kernel term (`xc_kernel_contract!`) with
eq. (37), the derivative of the potential matrix at fixed density (`xc_potential_derivative!`) with eqs. (38) and (40), and the
exchange-correlation energy at fixed density (`xc_hessian_fixed!`) with eqs. (41) to (46). As there, the grid points move with their atoms and the
first and second derivatives of the grid weights are included. The paper does not print the second derivatives of the weights, and it has no
`τ` terms; both rest on the numerical checks. Every term is also checked numerically: for Hartree–Fock both routes match central
differences of the analytic gradient on every entry, below, and the Kohn–Sham Hessians do so in the
items "scf hessian: rks … fd" and "scf hessian: uks … fd" of `test/vibrations_scf_tests.jl`.

### Orientation of the molecule

On the default grid a Kohn–Sham frequency depends slightly on how the molecule is oriented, because the atomic grids do not turn with it: for
hydrogen peroxide (PBE/6-31G*, one optimized geometry in three orientations) the torsion at 349 cm⁻¹ varies by 1.3 cm⁻¹ and every
other mode by less than 0.8 cm⁻¹, and on `AtomicGridSpec(99, 770)` no mode varies by more than 0.02 cm⁻¹
(`bench/acceptance/grid_orientation.jl`, 2026-12-23).

### Correctness

RHF/STO-3G at the 1e-10 mapping, against central differences of step 06's gradient and of the SCF
dipole at `h = 1e-3`, `2h` and `4h`: every entry of the Hessian and the polar tensor lies within the
bound of `fd_reference` around the Richardson extrapolate `(4D_h − D_2h)/3`, and the Hessian moved by
ten times that bound fails on every entry (measured with the prototype `test/scans/ad_scf_probe_b.jl`). Route
B, CPHF to a relative residual of 1e-10:

| Case | CPHF iterations | max \|H − Richardson\| (Ha/bohr²) | max \|apt − Richardson\| (e) | asymmetry before symmetrization |
|---|---|---|---|---|
| H2 at its minimum | 1 | 2.9e-12 | 1.1e-12 | below 1e3 eps ‖H‖ |
| Water at its minimum | 8 | 3.4e-9 | 2.3e-9 | below 1e3 eps ‖H‖ |
| N2 (degenerate π orbitals) | 4 | 4.7e-8 | 7.5e-11 | below 1e3 eps ‖H‖ |

Route A matches route B to about 1.4 times its response tolerance (1.2e-10 at 1e-10) on the same
three cases, also within the finite-difference bound; its SCF on Taylor positions takes 5
iterations on H2 and 63 to 137 on water as the tolerance goes from 1e-6 to 1e-12 (16 for the
Float64 SCF). Route A does not carry over to Kohn–Sham without changes to PureXC, whose driver calls
`ldexp` and `floatmin` on the density type.

### Timing

Linux timing host locked at 2000 MHz, one warm process per thread count, Chairmarks medians,
`--check-bounds=auto`. The oracle arm is the cached `hessian_total` cell (its central-difference
Hessian, `6N` SCFs and gradients from the reference density); QuantumEngine's time is the Hessian
from the converged SCF. Speed-up is oracle / QuantumEngine.

| Case | Threads | Oracle | Route B | Speed-up | Route A (response tolerance 1e-8) |
|---|---|---|---|---|---|
| H2 RHF/STO-3G | 1 | 68.3 ms | 2.48 ms | 27.6 | 5.9–6.8 ms |
| H2 RHF/STO-3G | 4 | 21.4 ms | 2.14 ms | 10.0 | 6.5–6.8 ms |
| Water RHF/STO-3G | 1 | 14.41 s | 87.3 ms | 165 | 100.9–102.3 ms |
| Water RHF/STO-3G | 4 | 3.80 s | 85.1 ms | 44.6 | 100.5–100.7 ms |
| Benzene RHF/6-31G | 1 | ≥ 47 400 s (derived) | 125.5 s | ≥ 378 (derived lower bound) | not run |
| Benzene RHF/6-31G | 4 | ≥ 14 800 s (derived) | 125.2 s | ≥ 118 (derived lower bound) | not run |

The oracle has no benzene `hessian_total` cell; the benzene row is a derived lower bound, not a
measured cell, and is not counted among the gated cells. Its
derivation: the oracle's Hessian of 12 atoms is the central difference of the gradient along each
of the `3N = 36` coordinates, two displaced points each, so 72 gradients, each after its own SCF.
One oracle `g_total` call of benzene RHF/6-31G, recorded in Gradients (no cached cell), takes
659 s (1 thread) and 206 s (4 threads) without its SCF, so 72 times it, 47 400 s and 14 800 s, leaves out the 72 SCFs
and understates the oracle's Hessian time. The probe is serial: its 4-thread times equal its 1-thread times.

Route B's parts (seconds, 1 thread):

| Part | H2 | Water | Benzene |
|---|---|---|---|
| Nuclear and one-electron fixed-density terms | 0.00020 | 0.0032 | 2.27 |
| Two-electron fixed-density terms (Taylor-2 quartets) | 0.0016 | 0.0737 | 111.4 |
| First-order one-electron matrices | 0.00004 | 0.0005 | 0.15 |
| First-order two-electron Fock matrices | 0.00055 | 0.0081 | 7.78 |
| Response solves, `P^x` and `W^x` | 0.00003 | 0.0003 | 3.23 |
| Response contraction | <0.00001 | <0.00001 | 0.003 |
| Polar tensor, density term | <0.00001 | <0.00001 | 0.0001 |
| Dipole-derivative term | 0.00004 | 0.0004 | 0.022 |

The two-electron second derivatives on Taylor-2 centers take 84% of water's time and 89% of
benzene's. On benzene/6-31G shell classes one Taylor{9,2} quartet costs 33–43 times the Float64
quartet for `(ss|ss)` and 104–330 times for `(pp|pp)` (two runs of the same bench differed by up to
1.6 times on the `(pp|pp)` classes).

### Verdict

Route B. It is correct on every probe item and faster than route A on every case measured (H2 2.4
times, water 1.16 times at 1 thread); route A spends 85% of its time in route B's fixed-density
terms and replaces only the response solve, with an SCF that needs 4 to 9 times the Float64
iteration count on Taylor positions. Route B is the AD through the SCF that the Hessian uses:
implicit differentiation, with every derivative of an integral by AD.
The default response tolerance stays 1e-8 relative (D9). On water at its minimum the
conjugate-gradient solve needs 6, 7 and 8 iterations at 1e-6, 1e-7 and 1e-8, and the Hessian at
1e-8 equals the Hessian at 1e-12 bit for bit (both stop after 8 iterations); at 1e-6 the
frequencies differ from those at 1e-12 by 1.4e-5 cm⁻¹. Route A's Hessian moves by 0.1 cm⁻¹ at
1e-8, because its tolerance applies to the SCF on Taylor positions.
