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

RHF/STO-3G at the 1e-10 mapping, against central differences of the gradient and of the SCF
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
`--check-bounds=auto`. The reference program arm is the cached `hessian_total` cell (its central-difference
Hessian, `6N` SCFs and gradients from the reference density); QuantumEngine's time is the Hessian
from the converged SCF. Speed-up is reference program / QuantumEngine.

| Case | Threads | Reference program | Route B | Speed-up | Route A (response tolerance 1e-8) |
|---|---|---|---|---|---|
| H2 RHF/STO-3G | 1 | 68.3 ms | 2.48 ms | 27.6 | 5.9–6.8 ms |
| H2 RHF/STO-3G | 4 | 21.4 ms | 2.14 ms | 10.0 | 6.5–6.8 ms |
| Water RHF/STO-3G | 1 | 14.41 s | 87.3 ms | 165 | 100.9–102.3 ms |
| Water RHF/STO-3G | 4 | 3.80 s | 85.1 ms | 44.6 | 100.5–100.7 ms |
| Benzene RHF/6-31G | 1 | ≥ 47 400 s (derived) | 125.5 s | ≥ 378 (derived lower bound) | not run |
| Benzene RHF/6-31G | 4 | ≥ 14 800 s (derived) | 125.2 s | ≥ 118 (derived lower bound) | not run |

The reference program has no benzene `hessian_total` cell; the benzene row is a derived lower bound, not a
measured cell, and is not counted among the gated cells. Its
derivation: the reference program's Hessian of 12 atoms is the central difference of the gradient along each
of the `3N = 36` coordinates, two displaced points each, so 72 gradients, each after its own SCF.
One reference program `g_total` call of benzene RHF/6-31G, recorded in Gradients (no cached cell), takes
659 s (1 thread) and 206 s (4 threads) without its SCF, so 72 times it, 47 400 s and 14 800 s, leaves out the 72 SCFs
and understates the reference program's Hessian time. The probe is serial: its 4-thread times equal its 1-thread times.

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
