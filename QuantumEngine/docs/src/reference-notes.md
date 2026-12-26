# Notes on the reference program

These notes are for developers. They collect what the guides leave out: how the reference program
(the Rust program `quantum_engine`, whose results the tests compare with) computes a quantity, where
QuantumEngine differs from it, the speed gates and the runs that were captured from it. For the
differences that matter to a user, see the guide of each area; for the parity tests, see
[Parity with the reference program](parity.md).

## Self-consistent field

##### The reference program's form

This record covers the reference program's Hubbard code (115 lines; one call each for RHF and UHF).
Its occupation matrices come from
symmetric (Löwdin) orthogonalization, Löwdin, *J. Chem. Phys.* **18**, 365 (1950),
doi:10.1063/1.1747632 (checked against Crossref): `P′ = S^{1/2} P S^{1/2}` is the density in the
Löwdin-orthogonalized atomic orbitals, and `n_A` is its block on atom A's correlated orbitals.

Every item was read in the source:

- Projection set: on each atom whose geometry symbol is a key of the `hubbard` map, the atomic
  orbitals of its shells with `l = 2` or `l = 3`, Cartesian components (6 per d shell, 10 per f
  shell). s, p and `l ≥ 4` shells are not projected, so an atom with no d or f
  shell contributes nothing. The map's keys are compared with `Atom.symbol` as written, case
  included (the parser keeps the case); a ghost atom's symbol (`Bq…`,
  `…@`) never matches an element.
- Units: `U` is read in eV and divided by 27.211386245988, which is `Units.HARTREE_TO_EV`.
  An atom with `|U| < 1e-10` eV is skipped; a negative `U` is accepted.
- `S^{1/2}`: `faer_symmetric_orthogonalizer(S, 1e-12).1`, rebuilt on every Fock build
. Each eigenvalue `λ < −1e-12` panics; each `λ ∈ [−1e-12, 1e-12)` is replaced by 1e-12, so
  its square root is 1e-6. `lowdin_population` uses the same call with the
  same floor and panic.
- Restricted spin factor: with one density (the total `P`), both spins take `n = ½ (S^{1/2} P S^{1/2})_AA`; with two, `n^σ = (S^{1/2} P_σ S^{1/2})_AA`.
- Energy: `E_U = Σ_A Σ_σ (U_A/2)(tr n_A^σ − tr(n_A^σ n_A^σ))`, so restricted
  `E_U = Σ_A U_A (tr n_A − tr n_A²)`.
- Fock: `V_A^σ = U_A(½ I − n_A^σ)` on the block, zero elsewhere, mapped back as
  `S^{1/2} V^σ S^{1/2}`. Restricted adds the α potential once to `F`,
  which is `∂E_U/∂P` (both spins' `½ S^{1/2} V S^{1/2}`). Unrestricted adds `V^σ` to `F_σ`
, `∂E_U/∂P_σ`.
- Total energy, unrestricted: `½ Σ_σ tr(P_σ (H + F_σ)) − ½ Σ_σ tr(P_σ V^σ) + E_U`,
  the Dudarev energy.
- Total energy, restricted: `½ tr(P (H + F)) + E_U` with the +U potential inside `F`
, with no `−½ tr(P V)` term. The printed energy therefore exceeds the Dudarev
  energy of the same density by `½ tr(P S^{1/2} V S^{1/2}) = Σ_A U_A (½ tr n_A − tr n_A²)`. The Fock
  matrix is the derivative of the Dudarev energy, so the converged density is the Dudarev one;
  only the printed restricted energy carries the extra term. This is an reference program defect.

`WithHubbard(method, U; projection = :cartesian)` takes `symbol => U` pairs in hartree and
has the projection set, the spin factors, `E_U` and the Fock terms above, for both references,
returning `E_U` in the `hubbard` energy component; an atom with `U = 0` adds nothing. The input
conversion applies the eV conversion and the `|U| < 1e-10` eV skip, and logs a warning naming the
symbol and the basis for a U that selects no orbital (the reference program applies such a U silently, to no
effect). Its
[`HubbardBuilder`](@ref QuantumEngine.SCF.HubbardBuilder) forms the occupations `Qᵀ P Q` and the potential `Q V Qᵀ` from the `K`
correlated columns `Q` only (`O(n² K)` per spin, not the `O(n³)` products of the whole matrices). Two departures:

- The total energy is the Dudarev energy under both references, as the reference program's at 8871d5f1; at
  be9ed6b the restricted reference program energy carried the term above (`parity.md`, "Known reference program defects").
- `lowdin_orthogonalizer!` forms the Löwdin orbitals once per geometry for the run.
  An overlap eigenvalue below its threshold throws a `NumericalError`, or is raised to the
  threshold with `lenient` and logged. The spherical projection applies the same threshold to `Tᵀ S T`, whose eigenvalues differ from
  those of `S`, and logs a raised one in a line of its own. The reference program's silent 1e-12 floor and its panic do not occur.
  For a well-conditioned basis the two `S^{1/2}` agree to rounding.

Parity is checked with the Cartesian projection, on an unrestricted case, whose reference program energy is the Dudarev energy at both commits: O2 triplet,
6-31G* (a Cartesian d shell on each O), `hubbard` with `O 4.0` (`test/scf_input_tests.jl`,
`energy_tol = 1e-10`): run minus the `o2_uhf_631gs_hubbard_1e10` capture -1.45e-9 Ha, within the
UHF tolerance 1e-7 Ha. The restricted energy is checked on water RHF/6-31G* with `O 4.0`: run
minus the `water_rhf_631gs_hubbard_1e10` capture −1.1e-12 Ha, within the HF tolerance 1e-9 Ha.

#### The reference program's open-shell paths

What the Rust reference program (`quantum_engine` at commit 8871d5f1) does for open-shell systems, read from
its source; each item is ported or deliberately not ported, with the QE counterpart.

| Reference program fact | QE |
|---|---|
| ROHF exists only as a GUI menu entry: the enum value, the sidebar item and the input-file writer, which writes `rohf` | `method rohf` (`Input.RestrictedOpen`), read and run (see `parity.md`) |
| The input parser maps `rhf`, `hf` and `uhf` to one `Method::RHF` and rejects every other name (`Unknown method`), so `rohf` written by the GUI cannot be read back | `rohf` is a method word; a row in `parity.md`: beyond the reference program |
| `scf_dispatch` runs the closed-shell cycle for multiplicity 1 and `uhf_cycle` for any other multiplicity; there is no restricted open-shell cycle | `RestrictedOpenReference` |
| `core_hamiltonian_guess` diagonalizes the core Hamiltonian | `CoreGuess` |
| `gwh_guess` (Wolfsberg–Helmholz, factor 1.75) | `GWHGuess` |
| `initial_density_guess` is the GWH guess; the file header calls the guesses "SAD-like" and the restart-failure message says "SAD guess", but no atomic densities are formed anywhere | `DefaultGuess` reproduces these starts; `SADGuess` is new and opt-in |
| UHF starts from the core guess in both channels, column 0 of the β orbitals scaled by 0.99 when `n_α ≠ n_β` (and in the restart fallback); a restart density is re-split by its trace | `beta_break` |
| UHF auto-stabilizer: on an energy jump or two sign flips the DIIS space is reset (size 6, or 4 after more than 3 flips), damping rises by 0.15 to at most 0.9, and the level shift by 0.1 to at most 2.0 Ha when `robust_convergence`, more than 2 jumps or an oscillation | the stabilizer (`stabilize.jl`) |
| UHF DIIS per channel from iteration 2, damping, then the level shift `apply_level_shift`; the Fock matrix is passed on unmixed (the RHF mixing schedule is RHF-only) | `scf_step!` for `UnrestrictedReference`, with one DIIS for both channels (deliberately not ported: see "Unrestricted runs") |
| Closed-shell stabilizer: damping raised by 0.20 to at most 0.6 after 8 sign flips with `| > 0.10`, with a cooldown of 8 iterations | ported |
| No stability analysis, orbital Hessian, second-order or Newton step, and no SAD guess exist under `src/scf`; the only "stability" strings are the auto-stabilizer messages above | `stability`, `SADGuess`: beyond the reference program |
| The element table of the input parser ends at argon: any geometry line with a symbol above Ar (`Cu`, `Zn`, …) is rejected as `Unknown element`, so the reference program runs no transition-metal case | the Zn and Cu target cases have no reference program arm (no reference program parity item and no reference program arm of a gate row exists for them); they are checked against the independent references and the convergence tests only |

#### Acceptance runs on Cu2(HCOO)4 and Zn4O(HCOO)6

The unrestricted runs below were measured with one DIIS per spin channel and have not been measured
again with the shared DIIS of "Unrestricted runs".

Two metal–organic framework node models, def2-SVP, neutral, `energy_tol = 1e-8` (`bench/acceptance/open_shell.jl`,
inputs in `bench/acceptance/inputs/`, geometries from `bench/acceptance/cut_clusters.jl`, raw results in
`bench/results/open_shell_acceptance_2026-12-19.toml`). Cu2(HCOO)4 (18 atoms, 272 AOs, Cu–Cu 2.490 Å) is the copper
paddlewheel of HKUST-1, Crystallography Open Database entry 4002052 (Peterson et al., Chem. Mater. 26, 4712
(2014)). Zn4O(HCOO)6 (29 atoms, 459 AOs) is the Zn4O(CO2)6 node of MOF-5, entry 1516287 (Lock et al., J. Phys.
Chem. C 114, 16181 (2010)). Both are cut from the Fm-3m crystal structures by symmetry expansion, and the ring
carbon bonded to each carboxylate carbon is replaced by a hydrogen at 1.09 Å along the same bond.

Unrestricted runs start from `SADGuess` with charge +2 on every Cu and Zn and spin +1 on each Cu (+1 and −1 for the
broken-symmetry singlet); restricted open-shell runs start from the default guess, since the superposition refuses
them. Hartree–Fock runs of open-shell states take Newton steps from `newton_below = 1e-2`; Kohn–Sham runs use DIIS
alone. Cu2(HCOO)4 runs on `PackedJK` (the in-core store needs 5.5 GB), Zn4O(HCOO)6 on `DirectJK` (its in-core store
would need about 44 GB) with four workers. Times are wall seconds on four threads; "stable" is the stability analysis
at its default tolerance. The runs were made on two machines (a 12-core Linux host: the Cu2 Hartree–Fock rows,
the Cu2 ROKS row and the 770-point singlet; a 12-core Apple-silicon Mac: the Zn4O rows, the level-1 UKS triplet and
the 770-point triplet), so times are not comparable between rows of different machines. The Cu d population is
the Mulliken population of the l = 2 shells of one Cu atom. The first Cu2 singlet run gave
−4029.8423245735 Ha (3.05e-7 Ha above the value tabled, the same iteration count); the UHF splitting is
good to that.

| Run | Iterations | Energy (Ha) | ⟨S²⟩ − S(S+1) | Cu d population | Stable | SCF s | Peak MiB |
|---|---|---|---|---|---|---|---|
| Cu2 triplet UHF | 18 | −4029.8421845431 | 0.006716 | 9.2219 | yes (λ₁ = +9.06e-2, 79 products) | 1077 | 6191 |
| Cu2 triplet ROHF | 64 | −4029.8353207607 | 0 | 9.2183 | yes (λ₁ = +8.93e-2, 102 products) | 3963 | 6424 |
| Cu2 singlet UHF (broken symmetry) | 13 | −4029.8423248788 | 1.007376 | 9.2222 | yes (λ₁ = +9.11e-2, 76 products) | 1035 | 6064 |
| Zn4O RHF | 25 | −8313.9035962271 | | Zn d 10.0482 | yes (λ₁ = +1.175, 129 products) | 733 | 1075 |
| Cu2 triplet UKS PBE | 103 | −4035.5878162729 | 0.002089 | 9.5189 | skipped | 449 | 6328 |
| Cu2 triplet ROKS PBE | 39 | −4035.5869525190 | 0 | 9.5189 | skipped | 453 | 6211 |
| Cu2 singlet UKS PBE, 770 points | 184 | −4035.5930143749 | 0.762740 | 9.5313 | skipped | 2681 | 6261 |
| Zn4O RKS PBE | 27 | −8324.0832047595 | | Zn d 10.0509 | skipped | 1342 | 1163 |

The triplet and singlet Hartree–Fock states have a Cu d population of about 9.22 (two Cu²⁺ ions, d⁹) and the
triplet is a pure spin state to 0.7 percent of a unit of ⟨S²⟩ in UHF. The broken-symmetry singlet has
⟨S²⟩ = 1.007 (an equal mixture of singlet and triplet gives 1). The triplet–singlet splitting is E(triplet) − E(broken-symmetry singlet) = +1.403e-4 Ha in UHF
(the singlet is lower) and +4.874e-3 Ha in UKS PBE, both states on the 770-point grid (triplet −4035.5881399978 Ha,
103 iterations, 738 s, 6385 MiB); no reference value is claimed. The ROHF energy lies 6.9e-3 Ha above the UHF triplet and the
ROKS energy 8.64e-4 Ha above the UKS triplet, as a restricted open-shell determinant must.

The stability analyses of the broken-symmetry singlet UHF state and of Zn4O(HCOO)6 RHF run with the default
`tol = sqrt(eps)` and `max_products = 200`; with the 64-vector Davidson subspace they converge in 76 and 129
products and both states are stable. Both analyses are made on the SCF result of a rerun (the singlet energy
agrees to the digits tabled, Zn4O to 3e-10 Ha).

One run does not reach its result at the tolerances stated, and no tolerance was changed:

- The singlet UKS PBE run on the default grid (level 1) did not converge in 200 iterations: the energy changed by
  1e-10 Ha per iteration, and the commutator fell from 5e-5 at iteration 147 to 1.2e-5 at iteration 200 against
  the threshold 1e-6. On the 75-shell, 770-point atomic grid the same run converges in 184 iterations. The
  triplet UKS and ROKS runs and the Zn4O RKS run converge on level 1.

  The grid error on the converged singlet density (`bench/acceptance/grid_probe.jl`; reference: 150 shells, 770
  points, the largest Lebedev rule in the table) is, for level 1 (75, 302): XC energy +3.30e-4 Ha, electron count
  −3.76e-4 per spin, largest potential-matrix entry error 2.98e-4; for (75, 770): +1.09e-5 Ha, +3.4e-5, 2.0e-6.
  The two converged runs differ by 3.19e-4 Ha, the level-1 XC energy error. The commutator falls by a few percent
  per iteration on both grids (the 770-point run needs 184 iterations, the triplet 103); the level-1 commutator
  was still falling at iteration 200. Started from the converged 770-point density, the level-1 run converges in
  13 iterations (200 s) to −4035.5926957229 Ha, ⟨S²⟩ − S(S+1) = 0.7625, Cu d population 9.5312, at the unchanged
  tolerances: level 1 has a converged state, and the default-start run's stall is slow convergence of DIIS on this
  broken-symmetry state, not a property of the grid.

The reference program's element table stops at Ar, so none of these runs has an reference program arm: only the
wall time and the peak memory of QuantumEngine are recorded. Zn4O(HCOO)6 on `DirectJK` takes 83 s per iteration on
one worker after the first iteration (24 s) and holds 1.0 GiB.

##### The reference program's DDAPC fit

The reference program's fit is a least-squares fit of atom-centered point charges to the electrostatic
potential, with the total charge as a constraint, on points around the molecule, not Blöchl's fit
(below). The two choices that changed at 8871d5f1 were compared with the literature:

- The radii. The reference program names its table "Bondi van der Waals radii". The
  values were compared with A. Bondi, "van der Waals Volumes and Radii", *J. Phys. Chem.* **68**,
  441 (1964), doi:10.1021/j100785a001, and M. Mantina, A. C. Chamberlin, R. Valero, C. J. Cramer and
  D. G. Truhlar, "Consistent van der Waals Radii for the Whole Main Group", *J. Phys. Chem. A*
  **113**, 5806 (2009), doi:10.1021/jp8111556, through the tables of Wikipedia's "Van der Waals
  radius" article, which cite both; the papers' full texts were not reachable. By that source the
  values of H 1.20, Li 1.82, C 1.70, N 1.55, O 1.52, F 1.47, Na 2.27, Mg 1.73, Si 2.10, P 1.80, S
  1.80, Cl 1.75, K 2.75, Cu 1.40, Zn 1.39 and Br 1.85 Å are Bondi's, and those of Be 1.53, B 1.92, Al
  1.84 and Ca 2.31 Å are Mantina's, not Bondi's. He 1.40, Ne 1.54, Ar 1.88 and Kr 2.02 Å match the
  article's main table, which it does not attribute to either paper, and Fe 2.00 Å is not confirmed by
  either source. Every other element takes 1.80 Å. The tests' molecules use H, C, N, O and F, whose
  values are Bondi's.
- The excluded points. The reference program's comment gives the reason, "to prevent 1/r nuclear
  singularities": a point near a nucleus samples the steep nuclear potential.
  No literature source for the rule was read. It drops a point inside another atom's sphere of 1
  times its radius, while each atom's own points lie at 1.4 to 2.0 times its radius, so a point that
  lies between 1 and 1.4 times another atom's radius is kept. This is the reference program's rule, ported as it
  is.

`OracleDDAPC` ports both. At be9ed6b the reference program used H 1.20, C 1.70, N 1.55, O 1.52 and 1.80 Å for
every other element, divided by 0.529177, and kept every point.

#### Parity

Each run at `energy_tol = 1e-10` (`DirectJK`, one thread), against Fermi.jl and against the reference program's
captures (`test/scf_rhf_tests.jl`):

| Case | Iterations | E − Fermi.jl (Ha) | E − capture (Ha) |
|---|---|---|---|
| water RHF/STO-3G | 16 | −1.6e-13 | +1.4e-13 |
| water RHF/6-31G | 18 | +7.1e-14 | −8.4e-13 |
| H2 RHF/STO-3G, 1.4 bohr | 2 | −2.0e-14 | +2.3e-13 |
| water RHF/6-31G with two point charges | 19 | — | −3.1e-12 |

The point-charge case is `water_rhf_631g_charges_1e10`, read from its `charges` block by `parse_inp`;
its point-charge terms add −1.2611 Ha to the nuclear term.

The O2 triplet UHF/6-31G, default guess, `DirectJK`, accurate Boys function, against the 1e-10
capture `o2_uhf_631g_1e10` (tolerance 1e-7 Ha): at `energy_tol = 1e-8` E − capture = −3.55e-9 Ha in
13 iterations, and at 1e-10 the same energy, −149.5455536891 Ha. The capture stops on `|ΔE| < 1e-10`
alone and lies 3.45e-9 Ha above the reference program's 1e-12 capture. ⟨S²⟩ − 2 = 0.03347. The core guess reaches the same state in 14 iterations.

The DIIS error is formed as `A − Aᵀ` with `A = (F P) S`, which equals `FPS − SPF` in exact
arithmetic but is rounded differently from the reference program's two products; this changes only the path,
and the converged energies above agree with the captures within 8.4e-13 Ha.

### Speed gate

Each SCF kernel and whole SCF run is timed against the Rust reference program `quantum_engine` through its
timing harness (`bench/oracle_gate.jl`, `bench/oracle_harness`). The speed-up is
`t_oracle / t_QE` (above 1: QuantumEngine is faster), each time the median of per-call times:
`t_QE` pooled over 7 rounds of 10 calls, `t_oracle` over the 10 cached calls of the reference program build
(`release`, or `native` with `-C target-cpu=native`) with the lower median. The reference is the
reference program at 8871d5f1; a kernel whose timed reference program call reaches no function changed since be9ed6b keeps
its be9ed6b timing (the commit column). The whole SCF runs stop at `scf_convergence` 1e-8 for the
reference program and at `energy_tol = 1e-8` with the other criteria at their defaults for QuantumEngine;
`scf_rik` (RI-K on exact J, which the reference program lacks) is timed against the reference program's exact `scf_rhf`
run. Each whole SCF run is guarded: an untimed QuantumEngine run at `energy_tol = 1e-10` agrees with
the reference program's 1e-10 capture within 1e-9 Ha (RHF, RI-J) or 1e-7 Ha (UHF), and the RI-J+RI-K and RI-K
energies lie within the RI fitting bound of the auxiliary set from QuantumEngine's exact-exchange run.
Every RI context of the gate is built with `relative_cutoff = 0`: the reference program drops metric eigenvalues
at the absolute cutoff 1e-10 alone.

Four whole-SCF rows have no reference program arm (`QE_ONLY_ROWS` in `bench/oracle_gate.jl`): the reference program stops at
argon and has no restricted open-shell SCF. They are the UHF run of [CuCl4]2- (def2-SVP, doublet, from the
`SADGuess` of Cu²⁺ with `newton_below = 1e-2`), its ROHF run (default guess, `newton_below = 1e-2`), the RHF run of
[ZnCl4]2- (def2-SVP) and the ROHF run of O2
triplet/6-31G, each on the in-core integral store at `energy_tol = 1e-8`. `measure` prints their median
time, iteration count and time per iteration, and for ROHF the ratio of that time per iteration to the
UHF run's of the same case; no speed-up and no verdict. The guard of the UHF run of [CuCl4]2- and of the RHF
run of [ZnCl4]2- is the recorded energy (−3476.3373037740 and −3615.2057937466 Ha) within 1e-8 Ha; a ROHF energy
must lie above the unrestricted energy of its case within 1e-7 Ha: the reference program's UHF capture
(−149.545553684343 Ha) for O2, the recorded UHF energy for [CuCl4]2-.

#### Linux gate host

AMD Ryzen AI 7 350, clock locked at 2000 MHz, Julia 1.13.5
(`bench/results/oracle_gate_scf_measure_2026-12-18.json`). Minimum speed-up of the 52 SCF cells:
1.197 (benzene `level_shift`, 1 thread). This run predates the peak-RSS columns.

| Case | Auxiliary set | Kernel | Threads | QuantumEngine | Reference program | Reference program build, commit | Speed-up | QE peak RSS | Reference program peak RSS |
|---|---|---|---|---|---|---|---|---|---|
| water | — | `orthogonalizer` | 1 | 14.4 µs | 20.23 µs | native, be9ed6b | 1.4 | — | — |
| water | — | `eigen` | 1 | 11.79 µs | 17.15 µs | native, be9ed6b | 1.46 | — | — |
| water | — | `roothaan_x` | 1 | 13.55 µs | 19.08 µs | native, be9ed6b | 1.41 | — | — |
| water | — | `roothaan` | 1 | 13.6 µs | 39.6 µs | native, be9ed6b | 2.91 | — | — |
| water | — | `density` | 1 | 386 ns | 636 ns | release, be9ed6b | 1.65 | — | — |
| water | — | `diis` | 1 | 1.95 µs | 21.25 µs | native, be9ed6b | 10.87 | — | — |
| water | — | `level_shift` | 1 | 15.59 µs | 19.93 µs | native, be9ed6b | 1.28 | — | — |
| water | — | `gwh` | 1 | 14.09 µs | 41.32 µs | native, be9ed6b | 2.93 | — | — |
| water | — | `populations` | 1 | 4.22 ms | 82.98 ms | native, 8871d5f | 19.67 | — | — |
| water | — | `orthogonalizer` | 4 | 14.37 µs | 20.37 µs | native, be9ed6b | 1.42 | — | — |
| water | — | `eigen` | 4 | 11.81 µs | 16.66 µs | native, be9ed6b | 1.41 | — | — |
| water | — | `roothaan_x` | 4 | 13.79 µs | 17.94 µs | native, be9ed6b | 1.3 | — | — |
| water | — | `roothaan` | 4 | 13.72 µs | 39.31 µs | native, be9ed6b | 2.87 | — | — |
| water | — | `density` | 4 | 355 ns | 676 ns | release, be9ed6b | 1.9 | — | — |
| water | — | `diis` | 4 | 1.94 µs | 21.2 µs | native, be9ed6b | 10.91 | — | — |
| water | — | `level_shift` | 4 | 15.68 µs | 19.69 µs | native, be9ed6b | 1.26 | — | — |
| water | — | `gwh` | 4 | 14.12 µs | 41.78 µs | native, be9ed6b | 2.96 | — | — |
| water | — | `populations` | 4 | 4.22 ms | 83.64 ms | native, 8871d5f | 19.81 | — | — |
| benzene | — | `orthogonalizer` | 1 | 346.39 µs | 540.49 µs | native, be9ed6b | 1.56 | — | — |
| benzene | — | `eigen` | 1 | 305.61 µs | 407.92 µs | native, be9ed6b | 1.33 | — | — |
| benzene | — | `roothaan_x` | 1 | 372.75 µs | 473.97 µs | native, be9ed6b | 1.27 | — | — |
| benzene | — | `roothaan` | 1 | 372.63 µs | 997.79 µs | native, be9ed6b | 2.68 | — | — |
| benzene | — | `density` | 1 | 5.67 µs | 8.89 µs | native, be9ed6b | 1.57 | — | — |
| benzene | — | `diis` | 1 | 17.16 µs | 468.73 µs | native, be9ed6b | 27.31 | — | — |
| benzene | — | `level_shift` | 1 | 437.21 µs | 523.5 µs | native, be9ed6b | 1.2 | — | — |
| benzene | — | `gwh` | 1 | 377.69 µs | 1.01 ms | native, be9ed6b | 2.67 | — | — |
| benzene | — | `populations` | 1 | 284.65 ms | 6.57 s | native, 8871d5f | 23.09 | — | — |
| benzene | — | `orthogonalizer` | 4 | 350.44 µs | 661.59 µs | native, be9ed6b | 1.89 | — | — |
| benzene | — | `eigen` | 4 | 305.27 µs | 490.59 µs | native, be9ed6b | 1.61 | — | — |
| benzene | — | `roothaan_x` | 4 | 376.04 µs | 578.07 µs | native, be9ed6b | 1.54 | — | — |
| benzene | — | `roothaan` | 4 | 378.11 µs | 1.21 ms | native, be9ed6b | 3.21 | — | — |
| benzene | — | `density` | 4 | 5.74 µs | 20.34 µs | release, be9ed6b | 3.54 | — | — |
| benzene | — | `diis` | 4 | 16.86 µs | 466.9 µs | native, be9ed6b | 27.7 | — | — |
| benzene | — | `level_shift` | 4 | 438.52 µs | 683.2 µs | native, be9ed6b | 1.56 | — | — |
| benzene | — | `gwh` | 4 | 380.65 µs | 1.21 ms | native, be9ed6b | 3.18 | — | — |
| benzene | — | `populations` | 4 | 284.48 ms | 6.76 s | native, 8871d5f | 23.75 | — | — |
| water | — | `scf_rhf` | 1 | 7.9 ms | 946.53 ms | native, 8871d5f | 119.87 | — | — |
| water | — | `scf_rhf` | 4 | 7.91 ms | 317.26 ms | native, 8871d5f | 40.09 | — | — |
| benzene | — | `scf_rhf` | 1 | 1.46 s | 422.22 s | native, 8871d5f | 288.59 | — | — |
| benzene | — | `scf_rhf` | 4 | 1.46 s | 112.9 s | native, 8871d5f | 77.09 | — | — |
| o2 | — | `scf_uhf` | 1 | 19.86 ms | 4.95 s | native, 8871d5f | 249.25 | — | — |
| o2 | — | `scf_uhf` | 4 | 19.79 ms | 1.54 s | native, 8871d5f | 77.83 | — | — |
| water | def2-universal-jkfit | `scf_rij` | 1 | 45.52 ms | 2.68 s | native, 8871d5f | 58.89 | — | — |
| water | def2-universal-jkfit | `scf_rij` | 4 | 21.54 ms | 907.17 ms | native, 8871d5f | 42.12 | — | — |
| water | def2-svp-jkfit | `scf_rij` | 1 | 38.28 ms | 1.36 s | native, 8871d5f | 35.57 | — | — |
| water | def2-svp-jkfit | `scf_rij` | 4 | 15.33 ms | 459.21 ms | native, 8871d5f | 29.96 | — | — |
| water | def2-universal-jkfit | `scf_rijk` | 1 | 16.7 ms | 4.16 s | native, 8871d5f | 249.01 | — | — |
| water | def2-universal-jkfit | `scf_rijk` | 4 | 14.4 ms | 1.66 s | native, 8871d5f | 115.57 | — | — |
| water | def2-svp-jkfit | `scf_rijk` | 1 | 7.54 ms | 1.02 s | native, 8871d5f | 135.78 | — | — |
| water | def2-svp-jkfit | `scf_rijk` | 4 | 6.55 ms | 443.99 ms | native, 8871d5f | 67.74 | — | — |
| water | def2-universal-jkfit | `scf_rik` | 1 | 51 ms | 946.53 ms | native, 8871d5f | 18.56 | — | — |
| water | def2-universal-jkfit | `scf_rik` | 4 | 25.03 ms | 317.26 ms | native, 8871d5f | 12.68 | — | — |

The RI-J gradient cell `g_ri_j` (water, def2-svp-jkfit) was re-timed alone on the same host, clock
locked at 2000 MHz before and after, at QuantumEngine commit b2548a4d, with the cached reference program arm
(`bench/results/oracle_gate_scf_measure_2026-12-18_g_ri_j_svp.json`; the re-timed `g_ri_k` cells are
in `..._g_ri_k.json`). Each cell is the median of 7 rounds of 10 calls.

| Case | Auxiliary set | Kernel | Threads | QuantumEngine | Reference program | Reference program build, commit | Speed-up | QE peak RSS | Reference program peak RSS |
|---|---|---|---|---|---|---|---|---|---|
| water | def2-svp-jkfit | `g_ri_j` | 1 | 5.94 ms | 484.95 ms | native, 8871d5f | 81.7 | — | — |
| water | def2-svp-jkfit | `g_ri_j` | 4 | 5.03 ms | 157.19 ms | native, 8871d5f | 31.23 | — | — |

#### Open-shell cells, Linux gate host

The whole-SCF rows of the open-shell work, timed alone on the Linux gate host at a clock locked at
2000 MHz (checked before and after), 7 rounds of 10 calls (`bench/results/oracle_gate_scf_measure_2026-12-18_open_shell.json`,
which holds every raw sample), at QuantumEngine commit baa5bb9f. Every row runs on the in-core
integral store (`jk` = `packed`, `nworkers = 1`), so the thread count changes only the BLAS and
population threads. No guard failed. The QuantumEngine arm of benzene, of the QE-only `cucl4` and
`zncl4` rows and of the O2 `scf_rohf` pair (one kernel group with the `cucl4` rows, whose warm-up call
exceeds 2 s) is a single call; the reference program arm uses its stored 10 calls. The reference program's peak resident memory is not recorded on this host
(its Mac rows are below).

The Julia runtime baseline, `using QuantumEngine` at `-t 4,0 --gcthreads=1,0`, is 332 MiB
([Reference program timing measurements](gradients.md)). The peak resident set size of a QuantumEngine row
(`Sys.maxrss`) is 1288 to 1369 MiB on every row below, the 8 ms water row and the 66 s `cucl4` row alike.

| Case | Kernel | Threads | QuantumEngine | Reference program | Speed-up | QE peak RSS |
|---|---|---|---|---|---|---|
| water | `scf_rhf` | 1 | 8.09 ms | 946.53 ms | 117.07 | 1310 MiB |
| water | `scf_rhf` | 4 | 7.98 ms | 317.26 ms | 39.78 | 1288 MiB |
| benzene | `scf_rhf` | 1 | 1.49 s | 422.22 s | 282.65 | 1315 MiB |
| benzene | `scf_rhf` | 4 | 1.47 s | 112.90 s | 76.99 | 1305 MiB |
| o2 | `scf_uhf` | 1 | 19.99 ms | 4.95 s | 247.59 | 1311 MiB |
| o2 | `scf_uhf` | 4 | 20.13 ms | 1.54 s | 76.51 | 1308 MiB |

The reference program stops at argon and has no restricted open-shell SCF, so these rows have no reference program arm, no
speed-up and no verdict: the time, the iteration count and the time per iteration. `vs UHF` is the time
per iteration of the ROHF run over that of the UHF run of the same case and threads.

| Case | Kernel | Threads | Time | Iterations | Time per iteration | vs UHF | QE peak RSS |
|---|---|---|---|---|---|---|---|
| [CuCl4]2- | `scf_uhf` | 1 | 55.86 s | 21 | 2.660 s | — | 1291 MiB |
| [CuCl4]2- | `scf_uhf` | 4 | 55.84 s | 21 | 2.659 s | — | 1367 MiB |
| [CuCl4]2- | `scf_rohf` | 1 | 65.17 s | 20 | 3.259 s | 1.225 | 1314 MiB |
| [CuCl4]2- | `scf_rohf` | 4 | 65.72 s | 20 | 3.286 s | 1.236 | 1360 MiB |
| [ZnCl4]2- | `scf_rhf` | 1 | 11.87 s | 20 | 0.593 s | — | 1292 MiB |
| [ZnCl4]2- | `scf_rhf` | 4 | 12.00 s | 20 | 0.600 s | — | 1369 MiB |
| O2 (6-31G) | `scf_rohf` | 1 | 16.58 ms | 12 | 1.382 ms | 1.452 | 1301 MiB |
| O2 (6-31G) | `scf_rohf` | 4 | 17.14 ms | 12 | 1.428 ms | 1.490 | 1288 MiB |

A ROHF iteration takes 1.23 to 1.49 times a UHF iteration on these cases; the whole ROHF run is
shorter than the UHF run on O2 (16.58 ms against 19.99 ms) and longer on [CuCl4]2- (65.17 s against 55.86 s).
The two runs of a case differ in iteration count and, for [CuCl4]2-, in guess.

The cells above are not re-timed after later commits because the code they run is unchanged in effect: since dc2d5f72
`resume_scf` calls `unpark!` and `park!` on the builder, which do nothing for a builder whose
`jk` is not a `JKWorkspace` (every row here: packed store); the `ChunkWorkers` changes are not reached
without a worker pool; `_newton_cg!` (the `[CuCl4]2-` rows) checks the same six lengths in two calls, once per
conjugate-gradient solve; `resume_scf` is split into a `try`/`finally` wrapper and `_resume_scf`, and the
state is built through `_assemble_state`, each once per run; `park!`/`unpark!` forwarders in the decorators and
the stability analysis are not called by these rows; the remaining source changes are in the gradient, DFT,
double-hybrid and RI paths, which these rows do not run.

The Mac `scf_rhf` and `scf_uhf` rows below were timed at commit 2bd37641, before the restricted open-shell,
SADGuess and Newton changes to `state.jl`, and the four QE-only rows have no Mac cell.

#### Open-shell cells re-timed at 06b28388

Every cell above ran code that later commits changed (the packed J/K build, `state.jl`, `fock.jl`, and for
`scf_roks` and `g_total` the XC and gradient paths), so each was re-timed at QuantumEngine commit 06b28388
on both hosts, 3 rounds of 10 calls in one warm process per thread count, medians of the per-call times,
reference program arms read from the cache (`bench/results/oracle_gate_open_shell_2026-12-19.json` holds every raw
sample and both hosts' rows). The Linux host ran at a clock locked at 2000 MHz, checked before and after;
the Apple M6 clock cannot be pinned. A call over 2 s is a single sample. The reference program's peak resident set
size is recorded on the Mac only. The Julia runtime baseline is 332 MiB ([Reference program timing measurements](gradients.md)).
No guard failed and no cell is at or below 1.

The `g_total` cells of O2 are timed at QuantumEngine commit d263b1e0 (Linux and Apple M6, 1 and 4 threads);
the timing arm closes the SCF state before the gradient workspace opens. `g_total` of O2 has no cached
reference program entry for the Apple M6, so its two Apple M6 cells are QuantumEngine only. The 4-thread `g_total`
time is slower than the 1-thread time on both hosts (Linux 53.81 vs 50.77 ms, Apple M6 16.29 vs 15.25 ms).

##### Linux gate host

| Case | Kernel | Threads | QuantumEngine | Reference program | Reference program build, commit | Speed-up | QE peak RSS | Reference program peak RSS |
|---|---|---|---|---|---|---|---|---|
| benzene | `scf_rhf` | 1 | 1.32 s | 422.22 s | native, 8871d5f | 320.73 | 1645 MiB | — |
| benzene | `scf_rhf` | 4 | 600.07 ms | 112.9 s | native, 8871d5f | 188.15 | 1529 MiB | — |
| O2 (6-31G) | `g_total` | 1 | 50.77 ms | 6.74 s | native, 8871d5f | 132.74 | — | — |
| O2 (6-31G) | `g_total` | 4 | 53.81 ms | 2.06 s | release, 8871d5f | 38.35 | — | — |
| O2 (6-31G) | `scf_uhf` | 1 | 19.59 ms | 4.95 s | native, 8871d5f | 252.67 | 1591 MiB | — |
| O2 (6-31G) | `scf_uhf` | 4 | 11.8 ms | 1.54 s | native, 8871d5f | 130.48 | 1544 MiB | — |
| water | `scf_rhf` | 1 | 7.81 ms | 946.53 ms | native, 8871d5f | 121.24 | 1592 MiB | — |
| water | `scf_rhf` | 4 | 6.18 ms | 317.26 ms | native, 8871d5f | 51.32 | 1559 MiB | — |

Rows with no reference program arm:

| Case | Kernel | Threads | Time | Iterations | Time per iteration | QE peak RSS |
|---|---|---|---|---|---|---|
| [CuCl4]2- | `scf_rohf` | 1 | 57.14 s | 19 | 3.01 s | 1657 MiB |
| [CuCl4]2- | `scf_rohf` | 4 | 18.06 s | 19 | 950.6 ms | 1391 MiB |
| [CuCl4]2- | `scf_uhf` | 1 | 48.52 s | 21 | 2.31 s | 1656 MiB |
| [CuCl4]2- | `scf_uhf` | 4 | 14.19 s | 21 | 675.86 ms | 1641 MiB |
| O2 (6-31G) | `scf_rohf` | 1 | 16.43 ms | 13 | 1.26 ms | 1155 MiB |
| O2 (6-31G) | `scf_rohf` | 4 | 10.39 ms | 13 | 799.38 µs | 1183 MiB |
| O2 (6-31G) | `scf_roks` | 1 | 446.36 ms | 9 | 49.6 ms | 1585 MiB |
| O2 (6-31G) | `scf_roks` | 4 | 173.34 ms | 9 | 19.26 ms | 1655 MiB |
| [ZnCl4]2- | `scf_rhf` | 1 | 9.38 s | 20 | 469.03 ms | 1571 MiB |
| [ZnCl4]2- | `scf_rhf` | 4 | 2.94 s | 20 | 146.76 ms | 1636 MiB |

##### Apple M6

| Case | Kernel | Threads | QuantumEngine | Reference program | Reference program build, commit | Speed-up | QE peak RSS | Reference program peak RSS |
|---|---|---|---|---|---|---|---|---|
| benzene | `scf_rhf` | 1 | 345.12 ms | 174.49 s | release, 8871d5f | 505.61 | 1637 MiB | 11 MiB |
| benzene | `scf_rhf` | 4 | 171.99 ms | 50.78 s | native, 8871d5f | 295.27 | 1648 MiB | 15 MiB |
| O2 (6-31G) | `scf_uhf` | 1 | 5.27 ms | 2.15 s | release, 8871d5f | 408.31 | 1543 MiB | 8 MiB |
| O2 (6-31G) | `scf_uhf` | 4 | 3.6 ms | 732.05 ms | release, 8871d5f | 203.53 | 1546 MiB | 15 MiB |
| water | `scf_rhf` | 1 | 1.96 ms | 388.93 ms | release, 8871d5f | 198.08 | 1571 MiB | 14 MiB |
| water | `scf_rhf` | 4 | 1.8 ms | 146.1 ms | release, 8871d5f | 81.04 | 1536 MiB | 15 MiB |

Rows with no reference program arm:

| Case | Kernel | Threads | Time | Iterations | Time per iteration | QE peak RSS |
|---|---|---|---|---|---|---|
| [CuCl4]2- | `scf_rohf` | 1 | 20.33 s | 19 | 1.07 s | 1850 MiB |
| [CuCl4]2- | `scf_rohf` | 4 | 9.13 s | 19 | 480.56 ms | 1852 MiB |
| [CuCl4]2- | `scf_uhf` | 1 | 17.29 s | 21 | 823.41 ms | 1848 MiB |
| [CuCl4]2- | `scf_uhf` | 4 | 6.72 s | 21 | 319.79 ms | 1851 MiB |
| O2 (6-31G) | `g_total` | 1 | 15.25 ms | — | — | 1543 MiB |
| O2 (6-31G) | `g_total` | 4 | 16.29 ms | — | — | 1530 MiB |
| O2 (6-31G) | `scf_rohf` | 1 | 4.28 ms | 13 | 328.86 µs | 1543 MiB |
| O2 (6-31G) | `scf_rohf` | 4 | 3 ms | 13 | 230.61 µs | 1546 MiB |
| O2 (6-31G) | `scf_roks` | 1 | 158.68 ms | 9 | 17.63 ms | 1658 MiB |
| O2 (6-31G) | `scf_roks` | 4 | 68.44 ms | 9 | 7.6 ms | 1671 MiB |
| [ZnCl4]2- | `scf_rhf` | 1 | 2.84 s | 20 | 142.03 ms | 1839 MiB |
| [ZnCl4]2- | `scf_rhf` | 4 | 1.23 s | 20 | 61.69 ms | 1853 MiB |

#### Cells of the step gate: reused and re-timed

A speed gate needs one machine: QuantumEngine faster than the reference program on the Linux gate host is the verdict, and
the Apple M6 is a second microarchitecture only, so the gate adds no Apple M6 cell. A cell is re-timed only when
code it runs changed after its measurement. The gate covers the SCF kernels, the whole-SCF rows and the integral
and Kohn–Sham rows that the SCF runs; the `g_*` rows belong to the gradient gate.

- Kernels `orthogonalizer`, `eigen`, `roothaan_x`, `roothaan`, `density`, `diis`, `level_shift` and `gwh`: measured at QuantumEngine commit 68f9f8af
  (`bench/results/oracle_gate_scf_measure_2026-12-18.json`), the code they run is unchanged at HEAD
  (`orthogonal.jl`, `eigen.jl`, `diis.jl`, `stabilize.jl`, `gwh_guess!`, `density!` and `occupations!` without
  smearing).
- `populations`: measured at 3b86ceff, whose `OracleDDAPC` takes the shared kernel of the electrostatic potential
  (`bench/results/oracle_gate_scf_measure_2026-12-22_populations.json`).
- `scf_rhf` and `scf_uhf`: measured at 06b28388 (`oracle_gate_open_shell_2026-12-19.json`, above); `src/` is
  identical at 06b28388 and at c2f283d9, and later commits change its formatting and one `public` declaration only.
- `scf_rij`, `scf_rijk` and `scf_rik`: measured at c2f283d9 on the Linux gate host, 3 rounds, reference program arms from the
  cache, `bench/results/oracle_gate_scf_measure_2026-12-19_scf_ri.json`. The clock lock read locked at 2000 MHz
  before the run and the check after it read 3995 MHz achieved under load, so the lock after the run is not
  verified; every speed-up is 13.4 or more. `scf_rijk` with `def2-universal-jkfit` takes 7.6 ms on one thread and
  14.1 ms on four, and is 546.6 and 117.8 times faster than the reference program's respective runs.
- The integral kernels `overlap`, `kinetic`, `nuclear_sweep`, `core_hamiltonian`, `h_overlap`, `h_kinetic`,
  `h_nuclear`, `eri_sweep`, `j`, `jk`, `k`, `ri_j`, `ri_j_direct`, `ri_k`, `ri_k_direct`, `ri_2c`, `ri_3c_sweep`,
  `ri_mo`, `mo_oovv` and `mo_ovov` (85 cells on water and benzene, 1 and 4 threads): measured at 28c2dad7, whose
  `src/` equals c2f283d9's apart from formatting and the evaluator's refusal of non-Hartree–Fock inputs
  (`bench/results/oracle_gate_scf_measure_2026-12-19_step03_kernels.json`). The smallest speed-up is 2.54
  (`overlap`, water, 4 threads).
- `scf_dft` on water with `pbe`, `pbe0`, `b3lyp` and `b2plyp` (`def2-svp-jkfit`), 1 and 4 threads: measured at
  28c2dad7 (`bench/results/oracle_gate_scf_measure_2026-12-19_scf_dft_<functional>.json`). The speed-ups are 8.37
  and 6.81 (`pbe`), 11.16 and 8.04 (`pbe0`), 12.56 and 7.02 (`b3lyp`), 8.84 and 7.07 (`b2plyp`).
- `scf_dft` on water with `tpss`, and on benzene and O2 with `pbe`: no stored reference program time; QuantumEngine only.
- The clock was locked at 2000 MHz before each run of this section; no reading was taken after a run.
- The Apple M6 cells of `oracle_gate_scf_mac_2026-12-18.json` stand as tabled above.

| Case | Auxiliary set | Kernel | Threads | QuantumEngine | Reference program | Speed-up |
|---|---|---|---|---|---|---|
| water/6-31G | def2-universal-jkfit | `scf_rij` | 1 | 42.254 ms | 2680.61 ms | 63.44 |
| water/6-31G | def2-universal-jkfit | `scf_rij` | 4 | 20.216 ms | 907.17 ms | 44.87 |
| water/6-31G | def2-svp-jkfit | `scf_rij` | 1 | 27.628 ms | 1361.65 ms | 49.29 |
| water/6-31G | def2-svp-jkfit | `scf_rij` | 4 | 15.319 ms | 459.21 ms | 29.98 |
| water/6-31G | def2-universal-jkfit | `scf_rijk` | 1 | 7.607 ms | 4158.06 ms | 546.62 |
| water/6-31G | def2-universal-jkfit | `scf_rijk` | 4 | 14.123 ms | 1663.95 ms | 117.82 |
| water/6-31G | def2-svp-jkfit | `scf_rijk` | 1 | 7.638 ms | 1023.27 ms | 133.97 |
| water/6-31G | def2-svp-jkfit | `scf_rijk` | 4 | 6.583 ms | 443.99 ms | 67.45 |
| water/6-31G | def2-universal-jkfit | `scf_rik` | 1 | 29.327 ms | 946.53 ms | 32.28 |
| water/6-31G | def2-universal-jkfit | `scf_rik` | 4 | 23.646 ms | 317.26 ms | 13.42 |

#### Apple M6

Apple M6, clocks not pinnable, Julia 1.13.5, OpenBLAS 0.3.30, reference program harnesses built on the Mac
with rustc 1.100.0 (`bench/results/oracle_gate_scf_mac_2026-12-18.json`). The rounds started at a
1-minute load average of 2.36 and ended at 3.08. Minimum speed-up of the 52 SCF cells: 1.13 (water
`level_shift`, 4 threads). A call over 2 s is timed once (the reference program's benzene `populations` and
whole SCF runs). The peak resident set size is that of the process running one whole-SCF row: for
QuantumEngine a Julia process, its runtime and compiled code included (`Sys.maxrss`); for the
reference program the harness process (`/usr/bin/time -l`).

| Case | Auxiliary set | Kernel | Threads | QuantumEngine | Reference program | Reference program build, commit | Speed-up | QE peak RSS | Reference program peak RSS |
|---|---|---|---|---|---|---|---|---|---|
| water | — | `orthogonalizer` | 1 | 4 µs | 5.42 µs | native, be9ed6b | 1.35 | — | — |
| water | — | `eigen` | 1 | 3.21 µs | 4.52 µs | release, be9ed6b | 1.41 | — | — |
| water | — | `roothaan_x` | 1 | 4 µs | 5.1 µs | native, be9ed6b | 1.28 | — | — |
| water | — | `roothaan` | 1 | 3.92 µs | 10.42 µs | native, be9ed6b | 2.66 | — | — |
| water | — | `density` | 1 | 84 ns | 167 ns | release, be9ed6b | 1.99 | — | — |
| water | — | `diis` | 1 | 584 ns | 6.5 µs | native, be9ed6b | 11.13 | — | — |
| water | — | `level_shift` | 1 | 4.79 µs | 5.54 µs | release, be9ed6b | 1.16 | — | — |
| water | — | `gwh` | 1 | 4.23 µs | 10.17 µs | release, be9ed6b | 2.4 | — | — |
| water | — | `populations` | 1 | 1.15 ms | 26.88 ms | release, 8871d5f | 23.27 | — | — |
| water | — | `orthogonalizer` | 4 | 3.96 µs | 5.48 µs | native, be9ed6b | 1.38 | — | — |
| water | — | `eigen` | 4 | 3.29 µs | 4.52 µs | native, be9ed6b | 1.37 | — | — |
| water | — | `roothaan_x` | 4 | 3.92 µs | 5.08 µs | native, be9ed6b | 1.3 | — | — |
| water | — | `roothaan` | 4 | 4.56 µs | 10.48 µs | native, be9ed6b | 2.3 | — | — |
| water | — | `density` | 4 | 84 ns | 167 ns | release, be9ed6b | 1.99 | — | — |
| water | — | `diis` | 4 | 583 ns | 6.52 µs | native, be9ed6b | 11.18 | — | — |
| water | — | `level_shift` | 4 | 4.88 µs | 5.5 µs | native, be9ed6b | 1.13 | — | — |
| water | — | `gwh` | 4 | 4.46 µs | 10.58 µs | native, be9ed6b | 2.37 | — | — |
| water | — | `populations` | 4 | 1.1 ms | 26.91 ms | native, 8871d5f | 24.52 | — | — |
| benzene | — | `orthogonalizer` | 1 | 111.46 µs | 196.35 µs | release, be9ed6b | 1.76 | — | — |
| benzene | — | `eigen` | 1 | 97.83 µs | 141.6 µs | release, be9ed6b | 1.45 | — | — |
| benzene | — | `roothaan_x` | 1 | 132.23 µs | 175.46 µs | release, be9ed6b | 1.33 | — | — |
| benzene | — | `roothaan` | 1 | 131.6 µs | 394.15 µs | release, be9ed6b | 2.99 | — | — |
| benzene | — | `density` | 1 | 2.21 µs | 4.92 µs | release, be9ed6b | 2.23 | — | — |
| benzene | — | `diis` | 1 | 8.67 µs | 146.98 µs | release, be9ed6b | 16.96 | — | — |
| benzene | — | `level_shift` | 1 | 165.5 µs | 197.96 µs | native, be9ed6b | 1.2 | — | — |
| benzene | — | `gwh` | 1 | 132.63 µs | 376.83 µs | release, be9ed6b | 2.84 | — | — |
| benzene | — | `populations` | 1 | 82.55 ms | 2.22 s | release, 8871d5f | 26.88 | — | — |
| benzene | — | `orthogonalizer` | 4 | 111.54 µs | 252.69 µs | native, be9ed6b | 2.27 | — | — |
| benzene | — | `eigen` | 4 | 97.1 µs | 207.17 µs | native, be9ed6b | 2.13 | — | — |
| benzene | — | `roothaan_x` | 4 | 130.17 µs | 236.52 µs | native, be9ed6b | 1.82 | — | — |
| benzene | — | `roothaan` | 4 | 130.21 µs | 542.13 µs | native, be9ed6b | 4.16 | — | — |
| benzene | — | `density` | 4 | 2.23 µs | 5.29 µs | release, be9ed6b | 2.37 | — | — |
| benzene | — | `diis` | 4 | 8.73 µs | 155.94 µs | native, be9ed6b | 17.86 | — | — |
| benzene | — | `level_shift` | 4 | 166.79 µs | 278.58 µs | native, be9ed6b | 1.67 | — | — |
| benzene | — | `gwh` | 4 | 133.31 µs | 563.5 µs | native, be9ed6b | 4.23 | — | — |
| benzene | — | `populations` | 4 | 91.93 ms | 2.21 s | native, 8871d5f | 24 | — | — |
| water | — | `scf_rhf` | 1 | 2.15 ms | 388.93 ms | release, 8871d5f | 181.07 | 1124 MiB | 14 MiB |
| water | — | `scf_rhf` | 4 | 2.17 ms | 146.1 ms | release, 8871d5f | 67.36 | 1056 MiB | 15 MiB |
| benzene | — | `scf_rhf` | 1 | 401.33 ms | 174.49 s | release, 8871d5f | 434.79 | 1138 MiB | 11 MiB |
| benzene | — | `scf_rhf` | 4 | 413.85 ms | 50.78 s | native, 8871d5f | 122.71 | 1122 MiB | 15 MiB |
| o2 | — | `scf_uhf` | 1 | 5.88 ms | 2.15 s | release, 8871d5f | 366.08 | 1120 MiB | 8 MiB |
| o2 | — | `scf_uhf` | 4 | 5.83 ms | 732.05 ms | release, 8871d5f | 125.57 | 1054 MiB | 15 MiB |
| water | def2-universal-jkfit | `scf_rij` | 1 | 12.39 ms | 971.81 ms | native, 8871d5f | 78.44 | 1052 MiB | 16 MiB |
| water | def2-universal-jkfit | `scf_rij` | 4 | 9.07 ms | 348.18 ms | release, 8871d5f | 38.41 | 1088 MiB | 17 MiB |
| water | def2-svp-jkfit | `scf_rij` | 1 | 10.21 ms | 522.75 ms | release, 8871d5f | 51.2 | 1055 MiB | 15 MiB |
| water | def2-svp-jkfit | `scf_rij` | 4 | 4.98 ms | 193.58 ms | release, 8871d5f | 38.91 | 1074 MiB | 16 MiB |
| water | def2-universal-jkfit | `scf_rijk` | 1 | 5.49 ms | 1.4 s | release, 8871d5f | 254.28 | 1060 MiB | 16 MiB |
| water | def2-universal-jkfit | `scf_rijk` | 4 | 6.17 ms | 563.45 ms | release, 8871d5f | 91.25 | 1081 MiB | 18 MiB |
| water | def2-svp-jkfit | `scf_rijk` | 1 | 2.16 ms | 355.63 ms | native, 8871d5f | 165 | 1139 MiB | 15 MiB |
| water | def2-svp-jkfit | `scf_rijk` | 4 | 1.92 ms | 156.99 ms | release, 8871d5f | 81.57 | 1054 MiB | 17 MiB |
| water | def2-universal-jkfit | `scf_rik` | 1 | 14.35 ms | 388.93 ms | release, 8871d5f | 27.1 | 1124 MiB | 14 MiB |
| water | def2-universal-jkfit | `scf_rik` | 4 | 11.31 ms | 146.1 ms | release, 8871d5f | 12.91 | 1152 MiB | 15 MiB |

#### `jk!` at converged densities

`jk!` takes within 10% of the same time at a converged RHF density as at the densities of the
integral gate (`bench/jk_bench.jl`, Apple M6, medians of 7 rounds, `bench/results/jk_mac_2026-12-18.json` and
`jk_scfdensity_mac_2026-12-18.json`). The converged runs use the geometry of `bench/oracle_cases`;
the captured PBE density of water is on the molden file's own, rotated geometry.

| Case | Workers | Gate density | Converged RHF density | Ratio |
|---|---|---|---|---|
| water/6-31G | 1 | 0.824 ms (captured PBE) | 0.830 ms | 0.99 |
| water/6-31G | 4 | 0.338 ms (captured PBE) | 0.353 ms | 0.96 |
| benzene/6-31G | 1 | 251.9 ms (core guess) | 253.6 ms | 0.99 |
| benzene/6-31G | 4 | 86.2 ms (core guess) | 78.9 ms | 1.09 |

The ratio is the gate density's time over the converged density's.

On the Linux timing host (AMD Ryzen AI 7 350, clock locked at 2000 MHz, medians of 7 rounds,
`bench/results/jk_linux_2026-12-19.json` and `jk_scfdensity_linux_2026-12-19.json`) the two densities
agree within 1%:

| Case | Workers | Gate density | Converged RHF density | Ratio |
|---|---|---|---|---|
| water/6-31G | 1 | 2.226 ms (captured PBE) | 2.206 ms | 1.01 |
| water/6-31G | 4 | 0.716 ms (captured PBE) | 0.714 ms | 1.00 |
| benzene/6-31G | 1 | 682.6 ms (core guess) | 678.6 ms | 1.01 |
| benzene/6-31G | 4 | 173.2 ms (core guess) | 173.9 ms | 1.00 |


## Density functional theory

### The reference program's DFT

This section records the reference program (`quantum_engine` at commit 8871d5f1) as read file by file, with
what QuantumEngine does for each item: it ports it, deviates from it, or does not need it. A deviation is listed in [Parity with the reference program](parity.md) from the commit that
builds it. All paths are relative to `src/`, and all coordinates and radii are in bohr.

#### 1. Grid levels

- `get_grid_params`: 0 → (50 radial, L110); 1 → (75, L302); 2 → (99, L302); 3 → (150, L302); 4 → (250, L302); any other value → (75, L302) with no message.
- The input default is level 1. The parser maps coarse/standard (also medium)/fine/ultrafine/superfine to 0/1/2/3/4 and a number that fails to parse to 1.
- `build_vxc` called without a grid builds 150 radial points with L302. The SCF builds its grid from `get_grid_params`.
- Verdict: **deviates**. QuantumEngine throws a `dft:` `ArgumentError` for a level outside 0-4.

#### 2. Mura-Knowles radial grid and Bragg-Slater radii

- Per atom: `r_mk = 5.0 * bragg_slater_radius`. The factor 5 is confirmed.
- Nodes are a midpoint rule in x: `x_i = (2i-1)/(2n)`, `dx = 1/n`, i = 1..n.
- `r = -r_mk ln(1 - x^3)`, `dr/dx = 3 r_mk x^2/(1 - x^3)`, radial weight `r^2 (dr/dx) dx`. A node with `x^3 >= 1 - 1e-14` is skipped.
- Angular weights carry the factor 4π, so they sum to 4π and the total weight is `radial * w_ang * w_becke`.
- Radii table: Z = 1..18 only. H and He 0.661, Li 2.740, Be 2.079, B 1.512, C 1.417, N 1.323, O 1.228, F and Ne 1.134, Na 3.402, Mg 2.740, Al 2.268, Si 2.079, P 1.984, S 1.890, Cl and Ar 1.795. The source has no unit comment; the values are bohr numerically (H 0.661 = 0.35 Å x 1.8897).
- Beyond Z = 18, `_ => 2.079`, silently, with no warning. A ghost atom (Z = 0) takes its radius from the symbol after stripping `Bq`/`@`, and an unknown symbol falls back to Z = 6.
- Verdict: **ported** for the formula, the factor 5 and the Z <= 18 values. **deviates** beyond Z = 18: QuantumEngine uses Slater 1964 values to Z = 36 and throws an error naming Z beyond that, where the reference program silently uses 2.079 (including the Z = 19-36 range).

#### 3. Becke partition

- Cell function: three iterations of `s <- 0.5 s (3 - s^2)`.
- `mu_AB = (r_A - r_B)/R_AB`; pairs with `R_AB < 1e-10` are skipped, as is the atom itself, identified by equal position.
- Size adjustment: `chi = R_A/R_B` from the Bragg-Slater radii of the two atoms; applied only when `|chi - 1| > 1e-5`; `u = (chi - 1)/(chi + 1)`, `a = u/(u^2 - 1)` clamped to [-0.5, 0.5], `nu = mu + a (1 - mu^2)`.
- `P_A = prod_B 0.5 (1 - s(nu_AB))`; `w_A = P_A / sum_C P_C`, and the weight is 0 when `sum < 1e-14`.
- Dropped points: Becke weight `< 1e-14` is dropped (kept when `>= 1e-14`); `|total weight| <= 1e-20` is dropped.
- Verdict: **ported**, with one difference: the size adjustment is applied to every pair, where the reference program skips it for `|chi - 1| <= 1e-5`. At `chi = 1` it is exactly 0, and at the skipped ratios `|a| <= 2.5e-6`.

#### 4. AO cutoff and density skip

- AO cutoff: a basis function is active at a point when `|chi_mu(r)| > 1e-15` (in the restricted and the unrestricted path), tested for every AO at every point. The gradient is computed only for active AOs.
- Density skip: a point is dropped when `rho_total < 1e-12` or, unrestricted, `rho_a + rho_b < 1e-12`. The test is one-sided, so a negative density is also dropped.
- Verdict, cutoff: **deviates** in form. QuantumEngine screens shells per batch: a shell enters a batch when its extent (the radius where its most diffuse primitive times its contraction falls below 1e-15 relative to the norm) reaches the batch's bounding sphere.
- Verdict, skip: **not needed**. PureXC returns exact zeros below its own density threshold.

#### 5. clip_rho, sigma, tau

- `clip_rho(r)`: returns `r` if finite and `> 1e-14`, otherwise `1e-14`. It is applied only in the unrestricted path, to rho_a and rho_b. The restricted path passes `rho_total` unclipped and relies on the `1e-12` skip. Negative densities are therefore replaced by 1e-14, not set to zero.
- `max(0)`: applied to sigma_aa and sigma_bb and to tau_a and tau_b. It is not applied to sigma_ab (pushed unchanged), which may legitimately be negative. The restricted path applies no clamp: sigma is a squared norm and tau is passed as computed.
- Tau convention: the raw tau is `sum_mu,nu P_mu,nu grad(phi_mu).grad(phi_nu)`, that is `sum_i n_i |grad psi_i|^2` with no factor 1/2 (the restricted coefficient path gives `2 sum_i |grad psi_i|^2`). The buffers receive `0.5 * tau`, which gives `tau = 1/2 sum_i n_i |grad psi_i|^2`. The comments describe this loosely, but the arithmetic is as stated.
- Verdict, clip_rho: **deviates**. QuantumEngine does not clip; tiny negative round-off within a rounding bound is set to 0, and a larger negative value throws `NumericalError`.
- Verdict, sigma: **ported** in effect (QuantumEngine has no clamp on sigma_ab; sigma_aa and sigma_bb are squared norms).
- Verdict, tau: **deviates** in convention only. QuantumEngine passes tau in PureXC's convention, `tau = 1/2 sum |grad psi|^2`, with no extra halving step.

#### 6. Potential assembly

- Restricted: `Z_mu = w (1/2 v_rho phi_mu + 2 v_sigma grad(rho).grad(phi_mu))` with `grad(rho) = 2 sum_mu,nu P phi_nu grad(phi_mu)`; `A = Phi^T Z`; `V += A + A^T`. Meta-GGA adds `K = G^T W` with `W = (1/2) w v_tau grad(phi)` (`:405,430-432,471`), that is `(1/2) w v_tau grad(phi_mu).grad(phi_nu)`.
- Unrestricted (`:897-943,996-1000`): `Z_a = (1/2) w v_rho_a phi + w (2 v_sigma_aa grad(rho_a) + v_sigma_ab grad(rho_b)).grad(phi)` and `Z_b` by the exchange a <→ b; `V^s += A^s + (A^s)^T`; meta-GGA adds `(1/2) w v_tau_s grad(phi_mu).grad(phi_nu)` per spin.
- Energy accumulators: `E_xc += w rho eps` (`:400,894`); `int rho v_rho += w rho v_rho` and `w (rho_a v_rho_a + rho_b v_rho_b)`.
- Verdict: **ported**. The reference program's form is the same as QuantumEngine's: restricted `B = w (1/2 v_rho phi + 2 v_sigma grad(rho).grad(phi))`, `V += phi B^T + B phi^T`; unrestricted from `v_rho_alpha`, `2 v_sigma_aa grad(rho_a) + v_sigma_ab grad(rho_b)`.

#### 7. exchange_scale and correlation scale

- `exchange_scale`: split hybrids (`HybridGGASplit`, `HybridMetaGGASplit`) return `1 - exx` when `id_x < 400` and 1.0 when `id_x >= 400` (the comment at  says ids from 400 already contain the factor, so M06-2X, id 450, is not scaled); double hybrids return `1 - exx` unconditionally; every other method returns 1.0 (full-XC hybrid ids such as B3LYP 402 and PBE0 406 are not scaled).
- Correlation scale: `1 - c_mp2` for `DoubleHybridGGA` and `DoubleHybridMetaGGA`, else 1.0. Both scales multiply eps, v_rho, v_sigma and v_tau.
- Verdict: **not needed** in the assembly. QuantumEngine's functional objects carry their weights, and PureXC `b2plyp` has correlation weight 1 - c.

#### 8. Method tables

- Table A: lda (1, 7); pbe (101, 130); blyp (106, 131); scan (263, 267); tpss (202, 231); m06l (203, 233); m062x split (450, 236) exx 0.54; b3lyp 402 exx 0.20; pbe0 406 exx 0.25; rpa 406 exx 0.25; b88-vdw (106, 131); pbe-vdw (101, 130); b97x-d 471 exx 0.222036; wb97m-v 531 exx 0.15 (meta); b2plyp (106, 131) exx 0.53 c 0.27; mpw2plyp (106, 131) exx 0.55 c 0.25; dsd-pbep86 (101, 132) exx 0.68 c 0.46. User-supplied Libxc ids and hybrid ids pass through. The wiring for MP2, CCSD, PWDFT, CASSCF, BWs2, DLPNO and EOM-CCSD is `None`.
- Table B, in the options reader: the same ids and fractions for every entry. It differs in two entries: `Rpa` is absent, so it falls to `_ => None` (Table A gives 406/0.25); `Pwdft` maps to `LDA` (Table A gives `None`). It also folds `PBE_VDW` and `B88_VDW` into the pbe and blyp arms.
- Which one a command-line run uses: `run_calculation` builds `xc_method` from Table A and assigns it with `scf_opts.xc_method = xc_method.clone()` right after calling `ScfOptions::from_input`. Table A therefore wins for the CLI. Table B's `xc_method` is used only by callers of `from_input` that do not override it: (`run_scf_standard`, called) and.
- Verdicts: QuantumEngine's registry follows published definitions. b3lyp is PureXC `b3lyp()` (VWN-RPA); the reference program names Libxc 402 and the source read here does not state the VWN variant, so equivalence is not verified from this source: **ported** by id. mpw2plyp uses mPW91 exchange where the reference program uses B88 (106): **deviates**, parity row. dsd-pbep86 uses parameter set B (exx 0.70, correlation weight 0.43, c_os 0.53, c_ss 0.25); the reference program uses exx 0.68, correlation weight 1 - 0.46 = 0.54 and a single PT2 coefficient 0.46 for both spin components: **deviates**, parity row. tpss: **ported** (PureXC `tpss()`). scan, m06l, m062x: **not available**: PureXC has the functionals and the registry has no entry for them, so `resolve_functional` throws `FunctionalUnavailable`. b97x-d and wb97m-v: **not available**: QuantumEngine has no range-separated exact exchange (and, for wb97m-v, no VV10 call on the grid), so `resolve_functional` throws `FunctionalUnavailable` naming Track B steps B10–B12. pbe-vdw and b88-vdw are plain PBE and BLYP in the reference program (no vdW kernel is applied): **deviates**: QuantumEngine builds them as vdW-DF (PBE or B88 exchange, PW92 correlation and the nonlocal correlation of Dion et al.), and until PureXC has the nonlocal correlation `resolve_functional` throws `FunctionalUnavailable`; parity row. lda, pbe, blyp, pbe0, b2plyp: **ported**.

#### 9. Double hybrids

- Lines printed by the CLI path: `Starting Double-Hybrid PT2 Correlation...`, then `Full MP2 Correlation`, `Scaled PT2 (c=..)`, `Total Double-Hybrid E`. The MP2 routine also prints its own mode, frozen-core count and `Total MP2 Correlation`.
- The SCF energy is printed separately: `SCF converged in N iterations  E = ...`, and `Total Energy` in the final results block. That value is the SCF energy alone, without the PT2 term, because `result.energy` is not modified in the single-point path. The PT2 term appears only in the `Total Double-Hybrid E` line.
- PT2: `c_mp2 * calculate_mp2_ri(...)` on the KS result, with `c_mp2` hard-coded as 0.27 / 0.25 / 0.46. The auxiliary basis defaults to `def2-SVP-JKFIT`. The scaling is one coefficient on the whole E_MP2.
- A second PT2 path exists only for `run_scf_standard` (BSSE): it uses `crate::scf::mp2` and adds the term to `scf_res.energy`. The CLI single point does not use it.
- Frozen core: Z <= 2 gives 0, Z <= 10 gives 1, Z <= 18 gives 5, Z <= 36 gives 9; the table has two more rows, Z <= 54 gives 18 and Z > 54 gives 0. When `n_frozen >= min(occupied)` (alpha and beta for UHF) a warning is printed and frozen core is disabled.
- Verdict: **ported**, except: frozen >= occupied **deviates** (QuantumEngine throws); the reference program also freezes 18 orbitals for 36 < Z <= 54 and none above. PT2 in QuantumEngine is spin-component scaled (c_os E_os + c_ss E_ss), which equals `c_MP2 E_MP2` when c_os = c_ss.

#### 10. Grid AO values

- changed between 4a78a1d and 8871d5f1 (107 lines; plus, 16 lines). `Shell::value`, `gradient`, `evaluate` and `value_second_derivative` now normalize each Cartesian component `[lx, ly, lz]` by its own `norm_for_ang`, via the new `Primitive::radial_for_ang` and `coef_phys_for_ang`. `evaluate` computes the exponent-dependent radial sum and multiplies by `1/sqrt((2lx-1)!!(2ly-1)!!(2lz-1)!!)`. Before, every component of a shell used the normalization of the shell's `[L,0,0]` primitive (for example d_xy was normalized like d_xx), so off-diagonal Cartesians were not normalized to match the analytic integrals. A new test checks that `value`, `evaluate` and the contracted AOs agree to 1e-14 and that the gradient matches finite differences.
- changed only in how the GPU path is gated (the `gpu` feature cfg was removed); it does not change AO values.
- Verdict: **not needed**. QuantumEngine evaluates AOs in its own Cartesian order and normalization, those of its integrals.

#### 11. Unchanged files and the Lebedev tables

- and: `git diff 4a78a1d 8871d5f1 --stat` reports no change for either.
- (74 lines changed): the L110 and L302 tables are rewritten. In L302 the six orbits listed as `gen_b` `(a, sqrt(1-a^2), 0)` are now `gen_d` `(a, a, sqrt(1-2a^2))`, and the two orbits listed as `gen_d` are now `gen_b`; the `a` value `0.9618308522614784` is now `0.9618308522614784e-1`, and the other `a` values and the weights are unchanged. In L110, the 24-point orbits are split as three `gen_d` and one `gen_b`: `0.4950341775791724` is replaced by `0.3956894730559419`, and `0.4783690288121502` moves to the `gen_b` orbit. The L50 constants are now `FRAC_1_SQRT_2`, and a polynomial-exactness test (degrees 6, 8, 12, tolerance 1e-12) is added.
- Verdict: **not needed**. QuantumEngine takes its Lebedev rules from a source of its own and checks them against exact sphere integrals; whether the reference program's 8871d5f1 tables are exact is measured against the same integrals.

### Reference program speed gate

`bench/oracle_gate.jl measure` on the DFT rows (`DFT_ROWS`), on the Linux gate host (AMD Ryzen AI 7 350,
Julia 1.13.5), in two runs. The clock lock read `locked at 2000 MHz` before and after each run (achieved
under load: 1968 MHz before and after the first run, 1969 MHz before and 1971 MHz after the second, which
timed the `xc_mp2` part). Each cell is the median of per-call times: QuantumEngine
pooled over 3 rounds of 10 calls in one process per thread count, the reference program from its cached arm
(`bench/results/oracle_cache/`, harness built on 8871d5f1), the faster of its `release` and `native`
builds. Speed-up = t_oracle / t_QE. The raw samples are in
`bench/results/oracle_gate_dft_2026-12-20_<part>.json`, parts `xc_mp2`, `scf_dft_benzene` and `scf_dft_o2`,
and for the `grid` rows in the third run described below the table. The `grid` cells time `build_grid` against the reference program's
`DftGrid::new`; QuantumEngine's time includes forming the point batches and their shell lists, which the
reference program does not do in this call. The `vxc_rks` and `vxc_uks` cells time one `xc_energy_potential!` on the density of the
converged Kohn–Sham SCF. In all of these the SCF is untimed setup.

| Case | Kernel | Functional | Grid level | Threads | QuantumEngine | Reference program | Speed-up |
|---|---|---|---|---|---|---|---|
| water/6-31G | `grid` | | 1 | 1 | 7.65 ms | 13.28 ms | 1.74 |
| water/6-31G | `grid` | | 1 | 4 | 2.91 ms | 3.92 ms | 1.34 |
| water/6-31G | `grid` | | 3 | 1 | 17.81 ms | 26.71 ms | 1.50 |
| water/6-31G | `grid` | | 3 | 4 | 5.89 ms | 7.64 ms | 1.30 |
| benzene/6-31G | `grid` | | 1 | 1 | 62.64 ms | 729.37 ms | 11.64 |
| benzene/6-31G | `grid` | | 1 | 4 | 18.53 ms | 184.62 ms | 9.96 |
| benzene/6-31G | `grid` | | 3 | 1 | 127.07 ms | 1456.99 ms | 11.47 |
| benzene/6-31G | `grid` | | 3 | 4 | 39.65 ms | 369.27 ms | 9.31 |
| O2/6-31G | `grid` | | 1, 3 | 1, 4 | not timed | no stored reference program time | |
| water/6-31G | `vxc_rks` | lda | 1 | 1 | 28.64 ms | 213.04 ms | 7.44 |
| water/6-31G | `vxc_rks` | lda | 1 | 4 | 7.30 ms | 54.69 ms | 7.49 |
| water/6-31G | `vxc_rks` | pbe | 1 | 1 | 30.60 ms | 219.18 ms | 7.16 |
| water/6-31G | `vxc_rks` | pbe | 1 | 4 | 7.78 ms | 56.68 ms | 7.28 |
| water/6-31G | `vxc_rks` | tpss | 1 | 1 | 49.23 ms | 385.55 ms | 7.83 |
| water/6-31G | `vxc_rks` | tpss | 1 | 4 | 12.44 ms | 98.17 ms | 7.89 |
| benzene/6-31G | `vxc_rks` | pbe | 1 | 1 | 576.75 ms | 4863.41 ms | 8.43 |
| benzene/6-31G | `vxc_rks` | pbe | 1 | 4 | 185.97 ms | 1236.55 ms | 6.65 |
| O2/6-31G | `vxc_uks` | pbe | 1 | 1 | 51.65 ms | 240.92 ms | 4.66 |
| O2/6-31G | `vxc_uks` | pbe | 1 | 4 | 13.57 ms | 64.00 ms | 4.72 |
| benzene/6-31G | `scf_dft` | pbe | 1 | 1 | 9346.19 ms | 470555.76 ms | 50.35 |
| benzene/6-31G | `scf_dft` | pbe | 1 | 4 | 3569.65 ms | 128407.11 ms | 35.97 |
| O2/6-31G | `scf_dft` | pbe | 1 | 1 | 801.35 ms | 9633.45 ms | 12.02 |
| O2/6-31G | `scf_dft` | pbe | 1 | 4 | 279.38 ms | 2892.20 ms | 10.35 |
| water/6-31G | `scf_dft` | tpss | 1 | 1, 4 | not timed | no stored reference program time | |

The `grid` cells were re-timed at a0bb92cd in a third run (`bench/results/oracle_gate_dft_2026-12-21_grid_<case>.json`),
with the measuring processes kept off CPUs 0 and 8: the clock lock read `locked at 2000 MHz` before the run,
and the check after it found core 8 at 3221 MHz, so core 0 (CPUs 0 and 8) does not hold the cap on this
host. A run on CPU 0 alone took a water octree in 0.5 to 0.8 ms where the other cores take 1.2 ms. An
earlier run of the same cells, with the same exclusion, gave speed-ups within 3% of these. The reference program's
cached times were measured without that exclusion.
The O2 `grid` rows and the water TPSS `scf_dft` row have no reference program entry in the cache on either host. The
reference program is not run for them, so they have no cell.

The XC matrix cells' `check` (E_xc on the density of each arm's own converged SCF) is a known reference program
defect, listed in `ORACLE_DEFECT_CHECKS` and not compared ([Parity with the reference program](parity.md), "Known
reference program defects"); their verdicts come from the stored samples (`oracle_gate.jl rederive`). QuantumEngine
minus the reference program, at 1 thread: water LDA −2.93e-7 Ha, PBE −6.88e-6 Ha, TPSS +8.27e-4 Ha, benzene PBE
−1.44e-4 Ha, O2 PBE −3.06e-4 Ha. A replica of the reference program's restricted SCF cycle with its AO screening
reproduces the reference program's E_xc within 7.4e-11 Ha for the four restricted rows: the gaps are the screening
defect and the reference program's stopping point. The O2 value also carries the reference program's UHF stopping rule.

Reused cells, whose code is unchanged in effect since their measurement on the same host:
- water `scf_dft` with `pbe`, `pbe0`, `b3lyp` and `b2plyp` (`def2-svp-jkfit`), 1 and 4 threads, measured at
  28c2dad7 (`bench/results/oracle_gate_scf_measure_2026-12-19_scf_dft_<functional>.json`): speed-ups 8.37
  and 6.81 (`pbe`), 11.16 and 8.04 (`pbe0`), 12.56 and 7.02 (`b3lyp`), 8.84 and 7.07 (`b2plyp`). The later
  `src/` commits remove methods that have no caller, build `BRAGG_SLATER` and `KOHN_SHAM_WORDS` to the same
  values, change exports and docstrings, and change the loop exit of the stability analysis.
- the step-04 SCF rows, as listed in [the SCF gate](scf.md) ("Cells of the step gate: reused and
  re-timed"). Since that list, `src/` has changed only by the commits named above.

Apple M6 check (clocks not pinnable, run alone through the job queue, the Mac's cache entries;
`bench/results/oracle_gate_dft_mac_2026-12-20_<part>.json`):

| Case | Kernel | Functional | Grid level | Threads | QuantumEngine | Reference program | Speed-up |
|---|---|---|---|---|---|---|---|
| water/6-31G | `grid` | | 1 | 1 | 4.03 ms | 4.17 ms | 1.04 |
| water/6-31G | `grid` | | 1 | 4 | 1.82 ms | 1.08 ms | **0.59** |
| water/6-31G | `grid` | | 3 | 1 | 8.30 ms | 5.45 ms | **0.66** |
| water/6-31G | `grid` | | 3 | 4 | 3.72 ms | 2.07 ms | **0.55** |
| benzene/6-31G | `grid` | | 1 | 1 | 67.13 ms | 146.71 ms | 2.19 |
| benzene/6-31G | `grid` | | 1 | 4 | 27.74 ms | 47.73 ms | 1.72 |
| benzene/6-31G | `grid` | | 3 | 1 | 135.08 ms | 293.62 ms | 2.17 |
| benzene/6-31G | `grid` | | 3 | 4 | 44.85 ms | 96.75 ms | 2.16 |
| water/6-31G | `vxc_rks` | lda | 1 | 1 | 10.47 ms | 46.47 ms | 4.44 |
| water/6-31G | `vxc_rks` | lda | 1 | 4 | 3.48 ms | 15.07 ms | 4.33 |
| water/6-31G | `vxc_rks` | pbe | 1 | 1 | 12.14 ms | 46.46 ms | 3.83 |
| water/6-31G | `vxc_rks` | pbe | 1 | 4 | 4.05 ms | 15.38 ms | 3.80 |
| water/6-31G | `vxc_rks` | tpss | 1 | 1 | 19.54 ms | 85.98 ms | 4.40 |
| water/6-31G | `vxc_rks` | tpss | 1 | 4 | 6.48 ms | 27.61 ms | 4.26 |
| benzene/6-31G | `vxc_rks` | pbe | 1 | 1 | 228.62 ms | 1081.00 ms | 4.73 |
| benzene/6-31G | `vxc_rks` | pbe | 1 | 4 | 86.81 ms | 373.72 ms | 4.30 |
| O2/6-31G | `vxc_uks` | pbe | 1 | 1 | 16.64 ms | 53.68 ms | 3.23 |
| O2/6-31G | `vxc_uks` | pbe | 1 | 4 | 5.53 ms | 17.74 ms | 3.21 |
| benzene/6-31G | `scf_dft` | pbe | 1 | 1 | 5160.00 ms | 178774.61 ms | 34.65 |
| benzene/6-31G | `scf_dft` | pbe | 1 | 4 | 1746.67 ms | 53419.89 ms | 30.58 |
| O2/6-31G | `scf_dft` | pbe | 1 | 1 | 261.46 ms | 3604.63 ms | 13.79 |
| O2/6-31G | `scf_dft` | pbe | 1 | 4 | 112.64 ms | 1183.95 ms | 10.51 |

The XC matrix rows carry the same reference program defect on the Apple M6. The water and benzene differences match
the Linux ones to 1e-9 Ha, and the O2 difference is −3.06e-4 Ha there too: the reference program's O2 value differs
by 4.6e-7 Ha between the two hosts. The O2 grid rows and the water TPSS `scf_dft` row have no Apple M6 reference program
entry either. Every Apple M6 cell at or below 1 (bold) is a water `grid` cell, timed before a0bb92cd; the
Apple M6 `grid` rows were not re-timed.

## Geometry

### The PureQP gate

The constrained step of every optimizer is `min ½ dᵀ H d + gᵀ d` subject to `C d = −r`. The solver that
ships is chosen by the gate in `bench/geometry_qp/`, in an environment of its own (never a
dependency of a package). Its candidates are PureDAQP's `ActiveSet()` and PureIPM's `InteriorPoint()` (the
PureQP arms, the rows `l = u = −r`), the direct KKT solve `[H Cᵀ; C 0] [d; λ] = [−g; −r]` by `lu!`
(`kkt_lu_step`), by LAPACK's `getrf!` in preallocated buffers (`kkt_getrf_step!`) and by
`bunchkaufman!` (`kkt_bk_step`), and Optimization.jl's `IPNewton` (`ipnewton_step`). The arms that
call `update!`, `lu!`, `bunchkaufman!` or `solve` allocate and have no `!`. The kernels are in
`test/scans/constrained_step_scan.jl` and, for the direct solves, `test/scans/constrained_step_kernels.jl`.

The closure of the gate's environment (PureDAQP 0.1.12, PureIPM 0.1.9, PureQPBase 0.1.10,
Optimization 5.9.1, OptimizationOptimJL 0.4.25, Optim 2.3.2, Chairmarks 1.3.1) resolved in a fresh
environment has no `_jll` package outside the standard libraries (CompilerSupportLibraries_jll,
OpenBLAS_jll, OpenLibm_jll, SuiteSparse_jll, libblastrampoline_jll) and no `Artifacts.toml`.

**Problems.** Water, benzene and tetraglycine (C₈H₁₄N₄O₅, 31 atoms, a Z-matrix extended strand with
the glycine bond lengths and angles of Engh and Huber, Acta Cryst. A47, 392 (1991);
`bench/geometry_qp/peptide.jl`), with `n = 3N = 9, 36, 93`. `H` is the `:lindh_simplified` model Hessian
at the geometry, and the Hessian after three damped BFGS updates on a Morse run (`De = 0.2` Ha,
`a = 1.1`, `re = 2.3` bohr over all pairs, steps of at most 0.1 bohr per atom) with the gradient and
the constraint rows at the last geometry of the run. `C` has 1, 3, 6 or 12 rows: the B-matrix rows of
stretches, bends and torsions in turn, and from 6 rows the three unit rows of a frozen atom; `r` is
nonzero. Water has no 12-row problem (three internal coordinates), so the gate has 22 cells.

**Agreement.** Every arm's step is compared with the `kkt_getrf` step and its residual `‖C d + r‖∞`
is computed, in units of `κ(KKT) eps`. The class (b) bound is `c = 10` (measured over the 22 cells:
PureDAQP at most 0.42, PureIPM at most 1.63 at its tolerance 1e-12, Bunch–Kaufman 0.42). IPNewton
stops where its step is zero, up to 1.3e6 `κ eps` from the KKT step (3.6e-9 on water with one
constraint), so it does not meet the bound. Changing `g_tol` (1e-10 to 1e-15), `x_reltol` (0 or
1e-16) or the barrier start `μ0` (1e-3, 1, 1e-8) does not help: the worst deviation over the cells is
1.3e6 `κ eps` at the defaults, 3.7e6 at `μ0 = 1e-3` and 5.3e3 at `μ0 = 1e-8`, all above the bound.

**Proofs.** Each timed kernel must pass StrictModeTest `test_signatures` for `(:typestable, :noboxing)`
(and `:noalloc` for a name ending in `!`) before it is timed. `daqp_step` and the three KKT arms pass.
`ipm_step` does not: `PureIPM.solve!` 0.1.9 has a boxing finding (SM0003, a runtime tuple index at
`tuple.jl:33`) and `ipm_workspace` returns a union of workspace types (SM0108), so PureIPM is
recorded as unproven and not timed. `ipnewton_step` has about 172 runtime dispatches inside
Optimization.jl and Optim.jl and fails agreement, so it is not timed either. The arms that allocate
have no `!` in the name; a `!` name must not allocate.

**Code shape.** The code-shape check applies to `kkt_rhs!`, the only kernel with a vectorized
arithmetic point loop; the other kernels call LAPACK or copy a matrix and have no such loop.

**Timing and verdict.** One warm process per thread count; in each of 7 rounds every arm is timed in
turn (a warm-up call, then `time_calls`), with an A/A pair of each PureQP arm in the same rounds. A
candidate replaces PureQP only if on every cell its median is below the faster PureQP arm's by more
than the A/A band of that arm (the relative difference of the two identical arms' medians) and its
step meets the bound; otherwise the faster PureQP algorithm ships. `gate.jl verdict` prints, per cell,
the time ratio candidate / PureQP and its reciprocal.

**Result.** The direct KKT solve ships. Timed on an AMD Ryzen AI 7 350 at a locked 2000 MHz, Julia
1.13.5, `--check-bounds=auto`, with 1 and with 4 threads (`bench/results/geometry_qp_2026-12-19_t1.json`
and `_t4.json`, raw samples kept), the fastest KKT arm beats PureDAQP (the faster PureQP arm on all 44
rows) by more than the A/A band (at most 0.038) on every cell, with a step within the agreement bound.
Only PureDAQP was timed: PureIPM and IPNewton fail the proofs above. Speed-up is PureDAQP time divided
by KKT time; the fastest KKT arm is `getrf!` on water and Bunch–Kaufman on benzene and tetraglycine.

The gate timed one PureQP solver, PureDAQP, because PureIPM and IPNewton failed the proofs; it ran on one
Linux machine (the Ryzen above), as the QuantumEngine speed gate needs one machine and the Mac, a second
microarchitecture, is not required. [`constrained_step`](@ref QuantumEngine.Geometry.constrained_step) and
[`constrained_step!`](@ref QuantumEngine.Geometry.constrained_step!) have no `solver` argument: the gate
chose the direct KKT solve, so the step is always that solve.

| molecule | n | speed-up, 1 thread | speed-up, 4 threads | fastest KKT arm |
|---|---|---|---|---|
| water | 9 | 3.2 to 3.4 | 3.2 to 3.5 | `kkt_getrf` |
| benzene | 36 | 1.7 to 1.8 | 1.8 | `kkt_bk` |
| tetraglycine | 93 | 1.2 to 1.3 | 1.2 to 1.3 | `kkt_bk` |

### The reference program's geometry code

Read at the reference program commit 8871d5f1; paths are relative to its `src/`. Each fact is cited by file and
line there, with what QuantumEngine does with it; a deviation names its row in
[Parity with the reference program](parity.md).

| reference program fact | QuantumEngine |
|:--|:--|
| `OptimizationMethod` has `SteepestDescent`, `BFGS`, `LBFGS { m }`, `RedundantInternalBFGS` | ports `RICOptimizer`, `CartesianBFGS`, `CartesianLBFGS`; no steepest-descent type |
| `SteepestDescent` runs as BFGS | not needed (no such name) |
| defaults: redundant-internal method, 100 steps, `grad_tol` 4.5e-4, `energy_tol` 1e-6, `step_tol` 1.8e-3 (never read) | ports the numbers (`OptimizationOptions`); `step_tol` is read when `require_all = true` |
| the `optimize` command runs Cartesian BFGS, 100 steps, `grad_tol` 4.5e-4 | ports `CartesianBFGS`; `RICOptimizer` is the default (row "a constrained optimization") |
| convergence of the redundant-internal arm: `f < 1e11 && ((g_max < grad_tol && g_rms < grad_tol) \|\| (step > 1 && \|ΔE\| < energy_tol))` at the top of each pass | ports with `require_all = false`; deviates by default (row "the convergence test") |
| convergence of the Cartesian arm: `f < 1e11 && norm(g) < grad_tol` before and after each step | ports with `require_all = false` |
| a failed SCF returns the penalty (1e12, 1e6 per component); `f < 1e11` guards the test | deviates (row "an evaluator that fails during `optimize`") |
| the restore inside the energy closure on every evaluation (5 iterations, 1e-6 absolute), 20 at the start and the end | ports the restore of each line-search trial; deviates in the tolerance (row "the restore of a constraint without a target") |
| the restore after each redundant-internal step reads constraints that were never initialized | not needed (QuantumEngine solves a constrained step) |
| the gradient projected onto the constraints in the closure | ports for the convergence test and the log (rows "a constrained optimization", "… with `CartesianBFGS`") |
| frozen atoms in the Cartesian path: their rows and columns of `H0⁻¹` zeroed | deviates: three unit constraint rows per frozen atom (row "a constrained optimization with `CartesianBFGS`") |
| the net translation removed from the gradient when no atom is frozen | deviates (row "the net force of an evaluator's gradient in `optimize`") |
| D3 added inside the optimizer with the `pbe` parameters | deviates: the evaluator adds it with the parameters of the functional in use |
| the PT2 gradient of MP2 and double-hybrid runs added inside the optimizer | deviates: `MP2Evaluator` gives the gradient of the energy it returns ([Correlation](correlation.md), "The reference program's double-hybrid gradient") |
| primitives: stretch, bend (vertex `j`), torsion; values by `eval` | ports (`Primitive`, `primitive_values!`) |
| stretch and bend rows in closed form, bend clamp and skip; torsion rows by central differences (step 1e-5) | deviates (row "the B-matrix rows of the primitives") |
| radii (Å) H 0.31, C 0.76, N 0.71, O 0.66, F 0.57, S 1.05, Cl 1.02, otherwise 1.0 | ports (`_bond_radius`) |
| a pair is bonded below `1.30 (R_i + R_j)` | ports |
| a bend is kept for 20° < θ < 175° | ports |
| torsions are never generated | deviates (row "the primitives of the redundant internals") |
| all pairs as stretches when nothing else was generated | ports |
| `G = B Bᵀ`, SVD pseudo-inverse with the absolute cutoff 1e-7, `B⁺ = Bᵀ G⁺` | ports (a Cholesky inverse first when it is accepted) |
| a rank-deficient `B` used without a test | deviates (row "a molecule whose primitives span fewer …") |
| the inverse Hessian 2.0 / 5.0 / 8.0 per kind, installed only when the count differs from `3N` | ports the values; deviates in the restart (row "the inverse Hessian of `RICOptimizer` …") |
| step caps 0.30 (stretch) and 0.50, the step scaled by the largest ratio | ports |
| the back-transformation: at most 10 iterations, `B` rebuilt each iteration, `‖Δq‖ < 1e-6` | ports (`back_transform!`) |
| the line search along the back-transformed Cartesian direction from α = 1 | ports |
| the primitives rebuilt each step; the update skipped unless `sᵀy > 1e-8` | ports |
| the simplified Lindh Hessian `0.45 exp(−0.529177 (r − R_i − R_j))`, translational invariance, `+0.05` on the diagonal | ports (`:lindh_simplified`) |
| the Lindh radii (Å, Z ≤ 48, 1.5 above), converted with 0.529177210903; the `0.529177` of the exponent is per bohr | ports |
| the Lindh (1995) model with its parameter tables | not implemented |
| BFGS: reset when `gᵀp ≥ 0`, 0.10 bohr per-atom cap, update when `sᵀy > 1e-10` | ports (`CartesianBFGS`) |
| L-BFGS: two-loop recursion, `H₀ = I`, no curvature check, no cap, `m` without a default | ports; `m = 10` by default (row "the L-BFGS history length") |
| Armijo line search, c₁ = 1e-4, quadratic backtracking clamped to [0.1 α, 0.5 α], stop below α = 1e-4 | ports |
| constraint kinds and targets (bond in bohr, angles in degrees in the input) | ports |
| a constraint without a target takes the current value at every call | deviates (row "the restore of a constraint without a target") |
| the restore: Newton step `−Bᵀ (B Bᵀ)⁻¹ r`, dihedral residual wrapped into (−π, π] | ports (`restore_constraints!`) |
| `penalty_energy_and_grad`, called by nothing | not needed |
| NEB: `spring_k` 0.1, 7 images, climbing image on | ports |
| the improved tangent with energy weighting | ports (`neb_force!`) |
| perpendicular true force plus spring `k (d_next − d_prev) τ`; climbing image `F − 2 (F·τ) τ` at the highest interior energy | ports |
| images evaluated in parallel, each SCF warm-started from its image | ports with one evaluator per image (row "the NEB of an input") |
| the driver: 30 steps of 0.1, per-atom cap 0.25 bohr, `max \|F\| < 1e-3` after the move, a final SCF of every image | ports (`NEBOptions`) |
| the initial band by linear interpolation (`linear_synchronous_transit`; `interpolate_geometries` is the same formula and has no caller) | ports (`interpolate_images`) |
| `[OPT] Step %3d: E = %17.10f \|grad\| = %.3e` on every evaluation | ports the bytes; deviates in writing one line per step (row "the `[OPT] Step` line") |
| output files: no trajectory; the NEB path `<base>.neb.xyz` | ports the NEB file; adds a trajectory (row "the files of `optimize_from_input`") |

#### Transition states and the IRC

The same commit, same conventions. "Port", "deviation" and "not needed" refer to `saddle_point`,
`irc` and `lst_maximum`; a deviation names its row in [Parity with the reference program](parity.md).

| reference program fact | QuantumEngine |
|:--|:--|
| the TS search starts from the simplified Lindh Hessian (the model, not its inverse) of the input geometry, projected `P H P` with `P` the complement of the 3 translations and 3 rotations about the unweighted centroid (Gram–Schmidt, columns below 1e-8 dropped) | `hessian = :model` ports the start Hessian; the reduction replaces the projection (row "rigid motions in the TS search and the IRC") |
| trust radius 0.1 at the start | ports |
| ratio `ΔE_actual / ΔE_predicted`, `ΔE_predicted = gᵀh + ½ hᵀHh` with the Cartesian model `H` | ports, the predicted change formed in the reduced eigenbasis (the same number) |
| trust update: halve if the ratio is below 0.25 or above 2; double (at most 0.3) if it lies in (0.75, 1.25) and the step is longer than 0.9 times the trust radius; otherwise unchanged | ports (`_trust_update`) |
| every step accepted; no rejection or retry | ports |
| convergence: `‖g‖ < grad_tol` on the unprojected Cartesian gradient, tested before each step; no index check | ports with `require_all = false`; adds the index check (row "TS index check") |
| near-zero modes: eigenvalues with `\|b\| ≤ 1e-7` dropped, both in the driver and in the step | deviates: the rigid motions are removed by rank, not by an eigenvalue cutoff (row "rigid motions in the TS search and the IRC") |
| mode choice: the lowest kept mode at step 0, then the kept mode of largest `\|overlap\|` with the previous followed eigenvector | ports (D2 of the plan) |
| maximized mode: `σ = (b + √(b² + 4F²))/2`, `h = −F/(b − σ)`, skipped when `\|b − σ\| ≤ 1e-14` | ports the root in its cancellation-free form; `|F_p| ≤ τ_F` takes the climbing kick only when the caller asks for it (`saddle_point` with `hessian = :exact`) |
| minimized modes: `α` the lowest eigenvalue of the bordered matrix of the other kept modes, `h_i = −F_i/(b_i − α)`, skipped when `\|b_i − α\| ≤ 1e-14` | ports; `α` from its secular equation, not a dense eigensolve |
| the step scaled to the trust radius when longer | ports |
| a NaN step or one shorter than 1e-12 ends the search unconverged | deviates: a zero step at an index-one point is convergence of the step; the evaluator result decides (row "TS index check") |
| the Hessian update: `ξ = Δg − H s`, `ζ = 1 − (ξᵀs)²/((sᵀs)(ξᵀξ))`, `H ← (1 − ζ) H_P + ζ H_PSB` with `H_P = H + ξξᵀ/(ξᵀs) − (Hs)(Hs)ᵀ/(sᵀHs)` and the PSB update; unchanged when `sᵀs < 1e-12`, `\|ξᵀs\| < 1e-12`, `ξᵀξ < 1e-12`, `\|sᵀHs\| < 1e-12` or the result holds a NaN | deviates: Bofill's mix of SR1 and PSB with weight `φ = 1 − ζ` on SR1 (S3); the reference program's first term is SR1 minus `(Hs)(Hs)ᵀ/(sᵀHs)` (row "the Hessian update of the TS search") |
| the update is skipped after the last step | not needed (the last update is never read) |
| each SCF of the search starts from the core guess, not the previous density | QuantumEngine's evaluator decides (06) |
| `run ts`: `max_steps` = the input's `max_iterations` (default 50), `grad_tol` 5e-4, the other options at their defaults; no LST step; the final SCF and the exports only when converged; no trajectory file | ports the options; adds the trajectory (row "the files of `ts_from_input`") |
| `find_lst_maximum`: the highest energy of a given path (all points, endpoints included), each SCF from the previous density, grid level 0 | `lst_maximum` ports the maximum over the interior points of a `npoints` band; no caller in the reference program |
| IRC defaults: step 0.10 amu^½ bohr, 30 points per direction, `grad_tol` 5e-4, both directions | ports |
| IRC masses from the element symbol (`atomic_mass`) | ports through `atom.mass` (D7) |
| the transition vector: the lowest eigenvector of the mass-weighted simplified Lindh model at the start, unprojected, its sign as the eigensolver returns it | deviates: the reduced mass-weighted exact Hessian by default, the model with `hessian = :model`, the sign fixed (row "the IRC transition vector") |
| the first point at `±s M^{-1/2} v`; then `x ← x − s g/(m ‖M^{-1/2} g‖)` | ports the first point; the later steps with `rule = :euler` (`irc_step!`), the default is the quadratic rule (row "the IRC step rule") |
| stop rules, tested at each point from point 1: `‖M^{-1/2} g‖ < grad_tol`; from point 3, the energy more than 0.1 kcal/mol above the previous point (`points[step − 2]` is point `step − 1`); at most `max_points` | ports (D7) |
| each IRC SCF starts from the previous point's density | QuantumEngine's evaluator decides (06) |
| the path: backward points reversed, the TS, forward points | ports (D8) |
| `run irc` files `<base>_irc_path.xyz` (Å, `"{:2} {:14.8} {:14.8} {:14.8}"`, comment `IRC Step …`) and `<base>_irc_profile.csv` (header `step,s_amu_half_bohr,energy_hartree,delta_energy_kcal_mol,grad_norm_mw`, rows `"{},{:.6},{:.12},{:.6},{:.8e}"`) | ports (`write_irc_xyz`, `write_irc_csv`) |
| the P-RFO unit test: `E = −x² + y²` at (1, 1), `g = (−2, 2)`, `H = diag(−2, 2)`, mode 0, trust 1.0, both step components −0.61803 ± 1e-4 | `"prfo: oracle 2d model"` |
| no TS test on a molecule; the IRC test runs H2 at 1.6 bohr forward only | not needed; the H3 items cover both |

#### Sources of the transition-state and IRC formulas

The primary papers below are behind paywalls and were not read; each formula rests on the open
secondary source named with it and on the closed-form tests of `test/geometry_prfo_tests.jl`.

- **S1, P-RFO.** A. Banerjee, N. Adams, J. Simons, R. Shepard, J. Phys. Chem. 89, 52–57 (1985),
  doi:10.1021/j100247a015; J. Baker, J. Comput. Chem. 7, 385–395 (1986),
  doi:10.1002/jcc.540070402. Read: the Q-Chem manual, section "Eigenvector-Following"
  (manual.q-chem.com/5.1/sect-ef.html), Eqs. (A.10)–(A.13): `λ_p` the highest root of the 2 × 2
  bordered problem (A.11) of the maximized mode, `(b_p + √(b_p² + 4F_p²))/2`, and `λ_n` the lowest
  root of the bordered problem (A.12) of the minimized modes. The manual's (A.13) prints the
  minimized-mode sum with a sign whose Newton limit is uphill; the step used is `−F_i/(b_i − λ_n)`,
  the reference program's.
- **S2, mode following by maximum overlap.** Baker 1986; read in the same manual section. The
  reference program follows the same rule.
- **S3, Bofill update.** J. M. Bofill, J. Comput. Chem. 15, 1–11 (1994),
  doi:10.1002/jcc.540150102. Read: `H + φ ΔH_SR1 + (1 − φ) ΔH_PSB`,
  `φ = (ξᵀs)²/((ξᵀξ)(sᵀs))`, `ξ = y − Hs`, in the documentation source of pysisyphus
  (`optimizers/hessian_updates.py`, `bofill_update`) and in the inverse form of Levi et al.,
  arXiv:2006.15922 (equations `eq:Bofill1`, `eq:Bofill2`), which agree.
- **S4, IRC.** K. Fukui, Acc. Chem. Res. 14, 363–368 (1981), doi:10.1021/ar00072a001: the
  steepest-descent path in mass-weighted Cartesians from the saddle. `s` is in amu^½ bohr with
  `atom.mass` in amu; 0.1 kcal/mol is converted with `Units.HARTREE_TO_KCAL`.
- **S5, trust radius.** The reference program's constants; no
  outside source.

### Speed against the reference program

`oracle_gate.jl measure --kernels lindh,ric_build,ric_backtransform,constraint_step,opt_total` times
QuantumEngine's geometry kernels against the reference program's cached timings of the same kernels
(`bench/oracle_harness`, kept in `bench/results/oracle_cache`). The statistic is the median of
per-call times, QuantumEngine pooled over 3 rounds of 10 calls in one warm process per thread count
(Chairmarks, a warm-up call first, `--check-bounds=auto`, one BLAS thread for the serial kernels), the
reference program's from the cached process of the build with the lower median. The raw samples are in
`bench/results/oracle_gate_geometry_2026-12-21.json`; the clock was locked at 2000 MHz on every CPU of
the Linux timing host (AMD Ryzen AI 7 350), verified before and after. The speed-up is the reference program's
median over QuantumEngine's. Each kernel's `check` agrees with the reference program's within the gate's
`TOL_CHECK` (a relative 1.256e-8), except `opt_total`, whose two optimizers stop at
different points: their final energies agree within 1e-6 Ha, the energy change both stopping rules
accept (measured 2.4e-9 Ha apart).

What each QuantumEngine call does (`bench/geometry_arm.jl`, strict under `StrictModeTest`):

  - `lindh`: `model_hessian!` with `Val(:lindh_simplified)` and the Cholesky inverse of it;
    the count is `3N`.
  - `ric_build`: `internals(mol; torsions = false)` (the reference program's primitives, `count` the number of
    primitives), with B and B⁺. The reference program's `RedundantInternalCoordinates::build` does the same work:
    it generates the primitives, their values and B-matrix, and the pseudo-inverse of `G = B Bᵀ` (an
    SVD, cutoff 1e-7), allocating all of them in the call. `ginverse!` tries a Cholesky inverse of `G`
    first when the primitives are no more than the internal degrees of freedom, and accepts it when
    `1 / ‖G⁻¹‖_F` exceeds the cutoff (a lower bound on the smallest eigenvalue); otherwise the
    eigendecomposition runs. `RedundantInternals` takes its eleven arrays from one block of memory.
  - `ric_backtransform`: `back_transform!` of `dq = B dx`, `dx_k = 0.01 sin(k + 1)` bohr, on a fresh
    copy of the starting geometry, 10 iterations at most.
  - `constraint_step`: `constraint_rows!`, `range_space_step!` (the constrained step from the inverse
    Lindh Hessian, an `m × m` solve) and `restore_constraints!` (10 iterations, 1e-6) on the geometry
    displaced by `0.02 sin(k + 1)` bohr, with the gradient `0.01 cos(k + 1)`; the reference program projects the
    gradient and restores.
  - `opt_total`: `optimize` of H2 RHF/STO-3G from ±0.8 bohr on z with `scf_convergence` 1e-6, against the
    reference program's Cartesian BFGS. `RICOptimizer` and `CartesianBFGS` at their default criteria are gated;
    `CartesianLBFGS` is reported; `CartesianBFGS` with `require_all = false` is reported and must take the
    5 evaluations of the reference program's run (checked on every call).

| kernel | case | n | threads | QuantumEngine median | reference program median | speed-up | status |
|:--|:--|--:|--:|--:|--:|--:|:--|
| lindh | water | 9 | 1 | 1.79 µs | 1.9 µs | 1.06 | gated |
| lindh | water | 9 | 4 | 1.53 µs | 1.83 µs | 1.19 | gated |
| lindh | benzene | 36 | 1 | 25.17 µs | 45.05 µs | 1.79 | gated |
| lindh | benzene | 36 | 4 | 25.41 µs | 42.8 µs | 1.68 | gated |
| lindh | tetraglycine | 93 | 1 | 183.97 µs | 414.72 µs | 2.25 | gated |
| lindh | tetraglycine | 93 | 4 | 184.62 µs | 422.99 µs | 2.29 | gated |
| ric_build | water | 3 | 1 | 2.1 µs | 2.26 µs | 1.08 | gated |
| ric_build | water | 3 | 4 | 2.14 µs | 2.27 µs | 1.06 | gated |
| ric_build | benzene | 30 | 1 | 82.3 µs | 106.73 µs | 1.3 | gated |
| ric_build | benzene | 30 | 4 | 84.09 µs | 106.59 µs | 1.27 | gated |
| ric_build | tetraglycine | 79 | 1 | 807.37 µs | 1.32 ms | 1.63 | gated |
| ric_build | tetraglycine | 79 | 4 | 792.37 µs | 1.36 ms | 1.72 | gated |
| ric_backtransform | water | 3 | 1 | 4.88 µs | 7.24 µs | 1.48 | gated |
| ric_backtransform | water | 3 | 4 | 4.82 µs | 7.25 µs | 1.5 | gated |
| ric_backtransform | benzene | 30 | 1 | 700.84 µs | 1.12 ms | 1.6 | gated |
| ric_backtransform | benzene | 30 | 4 | 703.11 µs | 1.12 ms | 1.6 | gated |
| ric_backtransform | tetraglycine | 79 | 1 | 6.54 ms | 13.06 ms | 2.0 | gated |
| ric_backtransform | tetraglycine | 79 | 4 | 6.61 ms | 12.74 ms | 1.93 | gated |
| constraint_step | water | 1 | 1 | 496 ns | 682 ns | 1.38 | gated |
| constraint_step | water | 1 | 4 | 641 ns | 696 ns | 1.09 | gated |
| constraint_step | water | 3 | 1 | 1.81 µs | 1.97 µs | 1.09 | gated |
| constraint_step | water | 3 | 4 | 1.78 µs | 1.9 µs | 1.07 | gated |
| constraint_step | benzene | 1 | 1 | 997 ns | 1.54 µs | 1.55 | gated |
| constraint_step | benzene | 1 | 4 | 961 ns | 1.59 µs | 1.65 | gated |
| constraint_step | benzene | 3 | 1 | 2.02 µs | 4.15 µs | 2.05 | gated |
| constraint_step | benzene | 3 | 4 | 1.98 µs | 4.06 µs | 2.05 | gated |
| constraint_step | benzene | 6 | 1 | 3.63 µs | 6.46 µs | 1.78 | gated |
| constraint_step | benzene | 6 | 4 | 3.55 µs | 6.63 µs | 1.87 | gated |
| constraint_step | benzene | 12 | 1 | 8.12 µs | 12.63 µs | 1.56 | gated |
| constraint_step | benzene | 12 | 4 | 8.41 µs | 12.43 µs | 1.48 | gated |
| constraint_step | tetraglycine | 1 | 1 | 2.68 µs | 3.62 µs | 1.35 | gated |
| constraint_step | tetraglycine | 1 | 4 | 2.57 µs | 4 µs | 1.56 | gated |
| constraint_step | tetraglycine | 3 | 1 | 3.96 µs | 10.27 µs | 2.6 | gated |
| constraint_step | tetraglycine | 3 | 4 | 3.8 µs | 10.16 µs | 2.67 | gated |
| constraint_step | tetraglycine | 6 | 1 | 5.82 µs | 11.98 µs | 2.06 | gated |
| constraint_step | tetraglycine | 6 | 4 | 6.05 µs | 11.72 µs | 1.94 | gated |
| constraint_step | tetraglycine | 12 | 1 | 12.26 µs | 23.08 µs | 1.88 | gated |
| constraint_step | tetraglycine | 12 | 4 | 12.22 µs | 22.7 µs | 1.86 | gated |
| opt_total (opt_total_ric) | h2 | 6 evaluations | 1 | 3.35 ms | 29.6 ms | 8.84 | gated |
| opt_total (opt_total_bfgs) | h2 | 6 evaluations | 1 | 3.39 ms | 29.6 ms | 8.72 | gated |
| opt_total (opt_total_lbfgs) | h2 | 6 evaluations | 1 | 3.37 ms | 29.6 ms | 8.79 | reported |
| opt_total (opt_total_bfgs_any) | h2 | 5 evaluations | 1 | 3.12 ms | 29.6 ms | 9.47 | reported |
| opt_total (opt_total_ric) | h2 | 6 evaluations | 4 | 3.36 ms | 22.11 ms | 6.57 | gated |
| opt_total (opt_total_bfgs) | h2 | 6 evaluations | 4 | 3.29 ms | 22.11 ms | 6.72 | gated |
| opt_total (opt_total_lbfgs) | h2 | 6 evaluations | 4 | 3.27 ms | 22.11 ms | 6.77 | reported |
| opt_total (opt_total_bfgs_any) | h2 | 5 evaluations | 4 | 3.07 ms | 22.11 ms | 7.21 | reported |
| opt_total (opt_total_ric) | water PBE/6-31G | 4 evaluations | 1 | 1.57 s | 24.5 s | 15.5 | gated |
| opt_total (opt_total_bfgs) | water PBE/6-31G | 5 evaluations | 1 | 2.03 s | 24.5 s | 12.1 | gated |
| opt_total (opt_total_lbfgs) | water PBE/6-31G | 8 evaluations | 1 | 3.05 s | 24.5 s | 8.02 | reported |
| opt_total (opt_total_bfgs_any) | water PBE/6-31G | 4 evaluations | 1 | 1.70 s | 24.5 s | 14.4 | reported |
| opt_total (opt_total_ric) | water PBE/6-31G | 4 evaluations | 4 | 577 ms | 6.65 s | 11.5 | gated |
| opt_total (opt_total_bfgs) | water PBE/6-31G | 5 evaluations | 4 | 743 ms | 6.65 s | 8.95 | gated |
| opt_total (opt_total_lbfgs) | water PBE/6-31G | 8 evaluations | 4 | 1.11 s | 6.65 s | 6.00 | reported |
| opt_total (opt_total_bfgs_any) | water PBE/6-31G | 4 evaluations | 4 | 624 ms | 6.65 s | 10.7 | reported |
| neb_total (neb_total_serial) | h3 | 5 images, 30 steps | 1 | 80.8 ms | 2.30 s | 28.4 | gated |
| neb_total (neb_total_images) | h3 | 5 images, 30 steps | 1 | 85.9 ms | 2.30 s | 26.7 | gated |
| neb_total (neb_total_serial) | h3 | 5 images, 30 steps | 4 | 81.9 ms | 700 ms | 8.54 | gated |
| neb_total (neb_total_images) | h3 | 5 images, 30 steps | 4 | 39.8 ms | 700 ms | 17.6 | gated |
| ts_total (ts_total_exact) | h3 | 9 steps | 1 | 13.2 ms | 502 ms | 38.1 | gated |
| ts_total (ts_total_exact) | h3 | 9 steps | 4 | 13.5 ms | 278 ms | 20.6 | gated |
| ts_total (ts_total_model) | h3 | 9 steps | 1 | 8.87 ms | 502 ms | 56.6 | not comparable |
| ts_total (ts_total_model) | h3 | 9 steps | 4 | 8.91 ms | 278 ms | 31.2 | not comparable |
| irc_total (irc_total_exact) | h3 | 57 evaluations | 1 | 75.9 ms | 175 ms | 2.31; 26.8 per evaluation | gated |
| irc_total (irc_total_exact) | h3 | 57 evaluations | 4 | 77.9 ms | 99.7 ms | 1.28; 15.0 per evaluation | gated |
| irc_total (irc_total_euler) | h3 | 45 evaluations | 1 | 47.1 ms | 175 ms | 3.71; 25.6 per evaluation | reported |
| irc_total (irc_total_euler) | h3 | 45 evaluations | 4 | 46.6 ms | 99.7 ms | 2.14; 14.9 per evaluation | reported |
| irc_total (irc_total_points) | h3 | 3 points per branch | 1 | 17.7 ms | 175 ms | 9.87 | reported |
| irc_total (irc_total_points) | h3 | 3 points per branch | 4 | 17.6 ms | 99.7 ms | 5.65 | reported |
| irc_total (irc_total_model) | h3 | 3 points per branch | 1 | 14 ms | 175 ms | 12.5 | not comparable |
| irc_total (irc_total_model) | h3 | 3 points per branch | 4 | 14 ms | 99.7 ms | 7.14 | not comparable |

The `irc_total` rows are `bench/results/oracle_gate_irc_quadratic_2026-12-22.json` (tag `archive/qe07b-quad-cells`), the `ts_total` and `neb_total` rows `bench/results/oracle_gate_ts_small_work_2026-12-22.json` and the H₂ `opt_total` rows
`bench/results/oracle_gate_opt_total_h2_small_work_2026-12-22.json`, timed at the tag `archive/qe07b-small-cells`; the water `opt_total` rows are `bench/results/oracle_gate_opt_total_water_threaded_2026-12-22.json`, timed at 8cf8fba2 (same host and clock lock, one warm process per thread count; the reference program's water run is one call, its H3 band one call at one thread). QuantumEngine's process peaks at 2.36 to 2.42 GB of resident memory on the water `opt_total` rows, 2.34 to 2.39 GB on the `neb_total`, 1.92 to 1.97 GB on the `ts_total` and 2.37 to 2.39 GB on the `irc_total` rows. The reference program's peak is not given for any row here: the stored value is `ru_maxrss`, which on Linux a process takes over from the one that starts it, here the Julia process that ran the harness. The `CartesianBFGS` water run takes 5 evaluations at QuantumEngine's criteria and `CartesianLBFGS` 8; the energies of the arms agree with the reference program's within the `dft_closed.energy` row (1e-5 Ha) and the band's energy sums within 2e-4 Ha.

`n` is the matrix dimension `3N` (`lindh`), the number of primitives (`ric_build`,
`ric_backtransform`), the number of constraints (`constraint_step`) or the number of evaluations
(`opt_total`, whose reference program run takes 5 steps). The H₂ `opt_total` rows peak at 2.41 to 2.44 GB of resident
memory in QuantumEngine's process, which includes the Julia runtime and compiled code.

`ts_total` is the transition-state search from the capture's start. From the exact Hessian (4.3 ms of the call at one thread) at the
default criteria it ends 4.8e-7 Ha below the reference program's end point, in 9 steps against 19. The variants that start from the Lindh model
take other steps than the reference program ("[Parity with the reference program](parity.md)", row "the start Hessian of the TS search"), so their rows are no comparison.

The two programs' `irc_total` runs do not give the same result. The reference program's path starts along a bend of the Lindh model, rises on both sides and stops by the
energy-rise rule after three points per branch, at −1.546352 Ha, 0.48 kcal/mol above the transition state (−1.547122 Ha): 7 evaluations.
`irc_total_exact` follows the reaction by the quadratic rule for 27 points per branch to the end of both branches, −1.583942 Ha: 57 evaluations, three of them at the
transition state, and five exact Hessians. `irc_total_euler` takes the reference program's Euler rule for 21 points per branch, down to −1.577119 Ha: 45 evaluations and one
Hessian. There is no common end point, so several rows stand side by side: the whole paths, the time per evaluation (the
Hessians taken out), and `irc_total_points`, the same reaction path cut to the reference program's number of points.

The H₂ and H₃ runs (2 and 3 shells) take one worker at every thread count ([`run_workers`](@ref QuantumEngine.SCF.run_workers)), so 4 threads take as long as
1, except for the band whose images run as tasks.

The `lindh`, `ric_build` and `ric_backtransform` rows are a run of `measure --kernels
lindh,ric_build,ric_backtransform` on the code of the step's final kernels
(`bench/results/oracle_gate_geometry_final_2026-12-21.json`, same host and clock lock); their smallest
margins are the `water` cells, 1.06 to 1.19.
The `constraint_step` rows are a separate run of
`measure --kernels constraint_step,opt_total` (`bench/results/oracle_gate_constraint_step_2026-12-21.json`,
same host and clock lock). The water `constraint_step` cells have the smallest margins: 1.07 to 1.09
except n = 1 at one thread (1.38).

#### Where the time goes

Median times of the sub-steps in one warm process, the same clock lock:

| cell | step | time |
|:--|:--|--:|
| `ric_build` water | whole call (before: 3.08 µs) | 2.10 µs |
| | `ginverse!` (Cholesky inverse of `G = B Bᵀ`, `B⁺`; before: eigendecomposition, 1.86 µs) | 0.88 µs |
| | primitives, values, `B`, workspace construction (28 allocations; before 38) | 0.19, 0.06, 0.20, 0.35 µs |
| `constraint_step` water n = 1 / 3 | rows, step and restore | 0.42 / 1.50 µs |
| | `range_space_step!` | 0.19 / 0.47 µs |
| | `restore_constraints!` (1 / 2 Newton iterations) | 0.20 / 0.89 µs |
| `constraint_step` benzene n = 1 / 12 | rows, step and restore | 0.80 / 8.34 µs |
| | `range_space_step!` | 0.55 / 3.27 µs |
| | restore | 0.21 / 4.59 µs |
| `constraint_step` tetraglycine n = 1 / 12 | rows, step and restore | 2.34 / 12.4 µs |
| | `range_space_step!` (of which `H⁻¹ g`: 1.65 / 1.68 µs) | 2.19 / 6.65 µs |
| | restore | 0.21 / 5.00 µs |

The sub-steps are timed over repeated calls without the per-call setup of the gate, so they sum to
less than the gate's medians. `range_space_step!` forms `H⁻¹ g` (an `n²` product, BLAS above 16
rows) and `H⁻¹ Bcᵀ` from the columns of each constraint's atoms, then solves the `m × m` system
`Bc H⁻¹ Bcᵀ`; the restore rebuilds the rows in closed form and solves `Bc Bcᵀ` at each Newton
iteration. Neither forms a `(3N + m)` matrix.
Bounds checks were a third of the water calls on the Linux timing host (a diagnostic run with
`--check-bounds=no`: water n = 1 722 to 511 ns, n = 3 2254 to 1663 ns), so the inner loops of the
constraint rows, the range-space step, the `L D Lᵀ` solve and the restore run with `@inbounds` behind
entry checks of every size and atom index; the tests run with `--check-bounds=yes`.

## Nuclear gradients

### The reference program's gradients

The reference program's analytic gradient at commit 8871d5f1, read from its source, with file and line for
each part (paths under `src/` of the reference program), and what QuantumEngine does with each: ports it,
deviates from it (the deviation is listed in [Parity with the reference program](parity.md) with the code
that makes it), or does not need it. The gradient is `+dE/dR` in Ha/bohr throughout.

#### Assembly

| reference program | QuantumEngine |
|---|---|
| `compute_gradient_result` sums nuclear repulsion, one-electron (T + V), Pulay, XC, two-electron, PCM and SMD-CDS terms | ports the sum, the SMD surface term inside `solvation`; the components are kept apart (`GradientResult`) |
| a result with a β density is sent to `uhf::uhf_gradient` | ports: restricted and unrestricted share one assembly with `W^α + W^β` and both spin densities |
| the XC gradient is computed before the restricted/unrestricted branch, with the total density passed as the α density; for an unrestricted result it is discarded and `uhf_gradient` computes it again with `P_α = P − P_β` | not needed: one XC gradient per call. The reference program's unrestricted DFT gradient time holds two XC gradients |
| `n_occ = Σ Z / 2` (integer division) for the restricted W, ignoring the charge | deviates: W from the SCF result's occupations and orbital energies. The reference program's W is wrong for a closed-shell anion (Σ Z odd, one orbital short) and a dication (Σ Z even, one orbital too many); for a closed-shell monocation such as H3O⁺, Σ Z is odd and `(Σ Z) ÷ 2` equals the occupied count, so its gradient is not affected |
| exact-exchange fraction of the restricted path: `xc.exx()`, or 1 without a functional; the unrestricted path reads `options.exchange_fraction()` | ports: one fraction, read from the Fock builder. The two reference program reads agree for every CLI input, which sets `exact_exchange` from the functional |
| RI-J and RI-K each fall back silently to the 4-center gradient when the auxiliary basis does not build (RI-K: `(exx = x) − (exx = 0)`, two 4-center passes) | deviates: a missing auxiliary basis throws; exact K alone is one pass of `eri_gradient_contract!` with the J factor 0 |
| default auxiliary basis `def2-SVP-JKFIT` | deviates: `def2-universal-jkfit` |
| `uhf_gradient` runs the 4-center UHF two-electron gradient whatever the RI options | deviates: every J/K path, restricted and unrestricted |
| no PT2 term for double hybrids or MP2 in `compute_gradient_result`; the optimizer alone adds `c_MP2 · compute_mp2_correlation_gradient` when its auxiliary basis builds | deviates: the PT2 gradient of MP2 and of a double hybrid is in the total of `gradient_from_input` and of the optimizer, and the other jobs of an input file refuse both (`docs/src/correlation.md`). The reference program's NEB, IRC, BOMD and numerical Hessian, which call `compute_gradient_result`, omit the term |
| D3 dispersion only inside the optimizer, with the functional fixed to `"pbe"` | deviates: the component `dispersion` of `gradient`, of the evaluators and of `gradient_from_input`, with the functional in use |
| no electric-field or Hubbard term | deviates: a gradient of a run under `WithField` or `WithHubbard` throws `NotImplemented` |
| the optimizer removes the mean force (`Σ_A G_A / natom` from each atom) before it prints `|` | | not needed in the gradient; the optimization comparison states it |

#### Terms

| reference program | QuantumEngine |
|---|---|
| nuclear repulsion `−Σ_B Z_A Z_B (R_A − R_B)/R³`, point charges included, pairs with `R < 1e-12` skipped | ports. is not compiled (not) |
| one-electron T + V over unique shell pairs with weight 2 off the diagonal, all atoms per pair, `rayon` fold and reduce | ports through the one-electron derivative kernels |
| restricted W `= 2 Σ_{i<n_occ} ε_i c_i c_iᵀ`, else `½ P F P`; the Pulay term is subtracted | ports, with W from the occupations |
| unrestricted W `= P_α F_α P_α + P_β F_β P_β`, atoms matched to shells by position equality | deviates: `W^σ = Σ_i n_i^σ ε_i^σ c_i c_iᵀ` (equal at convergence); atoms matched by index |
| 4-center derivative loop: unique quartets, Schwarz bounds rebuilt per call with threshold 1e-11, 8-fold weights, every atom differentiated per quartet | deviates: `eri_gradient_contract!` (four centers, the fourth by translational invariance) |
| restricted 2-e weight `½ w (P_ij P_kl D − ¼ a_x (P_ik P_jl + P_il P_jk) D)` | ports |
| unrestricted 2-e weight with `P = P_α + P_β` in J and `½ a_x` on each spin's K | ports |
| `grad_ri_j`: fit `d = V⁺ r` (eigenvalues of the metric above 1e-10 kept), 3-center term `Σ d_P P_μν ∇(μν|Q)` | | ports, with the pseudo-inverse metric of `RIContext` |
| `grad_ri_k`: the exact derivative of the closed-shell `E_K = −Σ_ij r_ijᵀ V⁻¹ r_ij` over the doubly occupied orbitals: 2-center weight `+1.0` on `G = d dᵀ`, 3-center weight `−2.0` on `P' = C d_Q Cᵀ`; metric eigenvalues above 1e-12 kept; `n_occ` = the count of positive occupations | ports; added as `a_x · g_K`, as the reference program adds `ex_frac · gk`. Compared with the reference program directly, with no factor |

#### Exchange-correlation term

`grad_xc_rks` and `grad_xc_udft`:

| reference program | QuantumEngine |
|---|---|
| the grid is rebuilt from `grid_level` inside the call (`get_grid_params`, `DftGrid::new`) | deviates: the SCF's own `MolecularGrid` is reused |
| restricted: shells within 20 bohr of the point are evaluated | not needed: the batch screening of the SCF grid |
| unrestricted: no distance cut; each AO with `| > 1e-15` at the point is kept | | not needed: the batch screening of the SCF grid |
| density pairs with `| < 1e-22` (restricted) or `|P^α_μν| + |P^β_μν| < 1e-18` (unrestricted) skipped | | not needed |
| points with `ρ < 1e-15` skipped | ports PureXC's low-density rule of the SCF path |
| scalar Libxc call per point; `½ τ` passed to the meta-GGA | deviates: batched PureXC on the SCF batches, in PureXC's τ convention |
| exchange scaled by `exchange_scale()`, correlation by `1 − c_MP2` for double hybrids | ports through the `XCSpec` weights |
| Becke weight term for `w_host > 1e-12`: `Σ_{a ≠ host} (w/w_host) ∂w_host/∂R_a ρ ε`, added to atom `a` and subtracted from the host | ports, one point at a time, without the 4-D weight-gradient array |
| basis term with AO Hessians, each contribution added to the AO's atom and subtracted from the host when they differ | ports: every point moves with its host atom, so `Σ_A G_A = 0` term by term |
| `rayon` fold and reduce, summation order not fixed | deviates: per-worker accumulators reduced in worker order, so the result is the same on every run at a fixed worker count |


#### Not ported

| reference program | why |
|---|---|
| MP2 relaxed-density gradient, with a finite-difference fallback (steps of 1e-4 bohr) when the analytic one fails | deviates: the relaxed density of the fitted, frozen-core energy, from its own equations; the reference program's analytic gradient is a defect ([Parity with the reference program](parity.md)). No finite-difference fallback |
| TDDFT excited-state "gradient": a difference-density scheme without the Z-vector, called only from the reference program's tests | step 21 |
| `rhf_gradient`, a second assembly with grid level 1 and the `½ P F P` W, not called by `compute_gradient_result` | not needed |

The CLI prints no gradient vector; `optimize` prints the norm of the mean-force-free gradient per
step.

### Reference program timing measurements

The `gradients` groups of the speed gate (`bench/oracle_gate.jl`) are timed on the reference program alone, on
the Linux timing host at a locked 2000 MHz clock (checked before and after each job).

- Julia runtime baseline: `using QuantumEngine` at `-t 4,0 --gcthreads=1,0` takes 0.92 s wall and
  332 MiB peak resident memory (`Sys.maxrss()`); the whole-run rows' memory is read against it.
- Benzene/6-31G `g_total` (RHF, direct 4-center, `scf_convergence` 1e-10), one call, release build:
  659.2 s at 1 thread and 206.0 s at 4 threads. It has no gate row: a gate row's reference program call is at most
  60 s.
- The release build's 4-thread cells that scale badly: benzene `g_xc_rks` takes 85.7 s at 4 threads
  against 88.2 s at 1 thread, and 21.6 s in the native build. The slow cells reproduce in a separate
  job (85.7 s, with 5 min 33 s of user time against 1 min 24 s for the native build), so it is not
  contention from another job; the pool holds 4 threads (`rayon_threads` 4) and all four are busy,
  and pinning the threads to other cores (water `g_total`), or changing glibc's tcache and arena settings, leaves the
  time unchanged. The 4-thread release build does about four times the CPU work of the native build
  on the same call; where that work goes is not identified. The gate takes the build with the lower
  median per cell, so the native build's value stands for these cells.

### Speed gate

QuantumEngine against the reference program's cached times on the Linux timing host (`bench/oracle_gate.jl measure`,
raw samples in `bench/results/oracle_gate_gradients_2026-12-21.json`, those of the `g_total` rows in
`bench/results/oracle_gate_g_total_threaded_2026-12-22.json`). Each run held the clock at 2000 MHz,
verified under load on core 3 before and after it (1970 to 1980 MHz achieved), and ran pinned to CPUs 1–7 and
9–15: CPUs 0 and 8 do not hold the 2 GHz cap. The QuantumEngine arm runs in a warm process per thread count,
3 rounds of 10 calls (one call for a kernel whose first and second calls both take over 2 s); a time is the median of the
per-call times, and the reference program's is the faster of its release and native builds. Speed-up is the reference program's
time divided by QuantumEngine's: above 1 means QuantumEngine is faster. "Timed at" is the QuantumEngine
commit of the measurement; the code each kernel runs is unchanged from that commit to the commit that adds
this table (`g_xc_rks` and `g_xc_uks` run `xc_gradient!` of the DFT module; `g_nuc` runs the `Gradients`
module), except that the density-fitted `g_total` rows were timed with a loop of the three-center derivative that read the fit weight once per chunk;
one pass replaces it, which is faster on benzene. The `g_xc_rks` cells run at the
orbitals file both arms share; grid level 1 is 67516 points on water and 260398 on benzene, level 3 134130
and 517090.

| Case | Kernel | Method | RI | Grid level | Threads | QuantumEngine | Reference program | Speed-up | Timed at |
|:-----|:-------|:-------|:---|:-----------|--------:|--------------:|-------:|---------:|:---------|
| water | `g_xc_rks` | PBE | — | 1 | 1 | 79.3 ms | 1.55 s | 19.53 | e3e485f1 |
| water | `g_xc_rks` | PBE | — | 1 | 4 | 19.8 ms | 397 ms | 20.1 | e3e485f1 |
| water | `g_xc_rks` | PBE | — | 3 | 1 | 157.1 ms | 3.11 s | 19.77 | e3e485f1 |
| water | `g_xc_rks` | PBE | — | 3 | 4 | 40.1 ms | 793.6 ms | 19.77 | e3e485f1 |
| benzene | `g_xc_rks` | PBE | — | 1 | 1 | 1.88 s | 84.2 s | 44.72 | e3e485f1 |
| benzene | `g_xc_rks` | PBE | — | 1 | 4 | 619.6 ms | 21.58 s | 34.83 | e3e485f1 |
| benzene | `g_xc_rks` | PBE | — | 3 | 1 | 3.67 s | 167.41 s | 45.58 | e3e485f1 |
| benzene | `g_xc_rks` | PBE | — | 3 | 4 | 1.09 s | 42.12 s | 38.78 | e3e485f1 |
| water | `g_xc_rks` | B3LYP | — | 1 | 1 | 80.9 ms | 1.56 s | 19.27 | e3e485f1 |
| water | `g_xc_rks` | B3LYP | — | 1 | 4 | 20.9 ms | 400.5 ms | 19.18 | e3e485f1 |
| water | `g_xc_rks` | B3LYP | — | 3 | 1 | 160.2 ms | 3.12 s | 19.48 | e3e485f1 |
| water | `g_xc_rks` | B3LYP | — | 3 | 4 | 41.8 ms | 780.8 ms | 18.66 | e3e485f1 |
| benzene | `g_xc_rks` | B3LYP | — | 1 | 1 | 1.87 s | 84.48 s | 45.28 | 34647422 |
| benzene | `g_xc_rks` | B3LYP | — | 1 | 4 | 606.1 ms | 21.58 s | 35.61 | 34647422 |
| benzene | `g_xc_rks` | B3LYP | — | 3 | 1 | 3.57 s | 167.58 s | 46.97 | 34647422 |
| benzene | `g_xc_rks` | B3LYP | — | 3 | 4 | 1.02 s | 42.88 s | 42.23 | 34647422 |
| water | `g_xc_rks` | TPSS | — | 1 | 1 | 97.5 ms | 1.58 s | 16.16 | ef713e5d |
| water | `g_xc_rks` | TPSS | — | 1 | 4 | 25.2 ms | 398.9 ms | 15.8 | ef713e5d |
| o2 | `g_xc_uks` | UKS PBE | — | 1 | 1 | 102.5 ms | 1.39 s | 13.53 | ef713e5d |
| o2 | `g_xc_uks` | UKS PBE | — | 1 | 4 | 26.5 ms | 348 ms | 13.12 | ef713e5d |
| o2 | `g_xc_uks` | UKS PBE | — | 3 | 1 | 199.8 ms | 2.75 s | 13.76 | ef713e5d |
| o2 | `g_xc_uks` | UKS PBE | — | 3 | 4 | 51.3 ms | 691.5 ms | 13.47 | ef713e5d |
| o2 | `g_xc_uks` | UKS B3LYP | — | 1 | 1 | 105.3 ms | 1.42 s | 13.44 | ef713e5d |
| o2 | `g_xc_uks` | UKS B3LYP | — | 1 | 4 | 27.4 ms | 356.1 ms | 13.01 | ef713e5d |
| o2 | `g_xc_uks` | UKS B3LYP | — | 3 | 1 | 206.8 ms | 2.81 s | 13.59 | ef713e5d |
| o2 | `g_xc_uks` | UKS B3LYP | — | 3 | 4 | 53.1 ms | 707.7 ms | 13.34 | ef713e5d |
| water | `g_nuc` | — | — | — | 1 | 80 ns | 110 ns | 1.38 | 92afbe06 |
| benzene | `g_nuc` | — | — | — | 1 | 586 ns | 801 ns | 1.37 | 92afbe06 |
| water | `g_total` | RHF | — | — | 1 | 17.3 ms | 1.55 s | 89.4 | 8cf8fba2 |
| water | `g_total` | RHF | — | — | 4 | 5.34 ms | 411.3 ms | 77.1 | 8cf8fba2 |
| water | `g_total` | RHF | RI-J + RI-K | — | 1 | 10.7 ms | 4.64 s | 434 | 8cf8fba2 |
| water | `g_total` | RHF | RI-J + RI-K | — | 4 | 4.73 ms | 1.46 s | 309 | 8cf8fba2 |
| o2 | `g_total` | UHF | — | — | 1 | 53.5 ms | 6.74 s | 126 | 8cf8fba2 |
| o2 | `g_total` | UHF | — | — | 4 | 15.1 ms | 2.06 s | 137 | 8cf8fba2 |
| water | `g_total` | PBE | — | 1 | 1 | 95.5 ms | 3.08 s | 32.2 | 8cf8fba2 |
| water | `g_total` | PBE | — | 1 | 4 | 35.5 ms | 799.6 ms | 22.5 | 8cf8fba2 |
| water | `g_total` | PBE | RI-J | 1 | 1 | 88 ms | 3.89 s | 44.3 | 8cf8fba2 |
| water | `g_total` | PBE | RI-J | 1 | 4 | 32.8 ms | 1.12 s | 34.1 | 8cf8fba2 |
| o2 | `g_total` | UKS PBE | — | 1 | 1 | 155 ms | 9.58 s | 61.9 | 8cf8fba2 |
| o2 | `g_total` | UKS PBE | — | 1 | 4 | 61.9 ms | 2.62 s | 42.3 | 8cf8fba2 |
| water | `g_total` | PBE0 | — | 1 | 1 | 95.8 ms | 3.09 s | 32.2 | 8cf8fba2 |
| water | `g_total` | PBE0 | — | 1 | 4 | 35.4 ms | 794.8 ms | 22.5 | 8cf8fba2 |
| water | `g_total` | B3LYP | — | 1 | 1 | 98 ms | 3.08 s | 31.5 | 8cf8fba2 |
| water | `g_total` | B3LYP | — | 1 | 4 | 36.3 ms | 786.1 ms | 21.6 | 8cf8fba2 |
| water | `g_total` | TPSS | — | 1 | 1 | 115 ms | 3.15 s | 27.4 | 8cf8fba2 |
| water | `g_total` | TPSS | — | 1 | 4 | 42.7 ms | 809.4 ms | 19.0 | 8cf8fba2 |

The smallest speed-up is 1.37 (`g_nuc`, benzene). The `g_nuc` time is taken behind a function barrier in the
harness: the same code timed inside `_arm`'s closure measured 160 ns on water, below the reference program's 110 ns.
The TPSS `g_xc_rks` rows were timed on 2026-12-21 with the reference program's TPSS entries cached in the same job, under
the timing queue's clock cap (2000 MHz, every CPU checked at or below 2100 MHz before and after) and pinned to
CPUs 1–7 and 9–15 as the other rows.

Guards. Every cell's `check` (Σg²) agrees with the reference program's within `TOL_CHECK` or with the reference of its
row in `bench/oracle_overrides.toml`:

- The Kohn–Sham `g_total` rows (water PBE, PBE0, B3LYP, TPSS, RI-J PBE; O2 UKS PBE) are guarded by
  QuantumEngine's own converged Σg² on this CPU. The reference program's AO screening (`|φ| > 1e-15`,
  [Parity](parity.md), "Known reference program defects") moves its value by 0.08 % to 0.5 %, and by 1.9 % for TPSS,
  whose SCF also builds τ from the unscreened orbitals: QuantumEngine's SCF converged with that screening
  gives the reference program's TPSS energy within 2.6e-12 Ha and its Σg² within 1.2e-8 relative (PBE: 1.1e-11 Ha and
  1.1e-6). QuantumEngine's gradient agrees with the 4th-order central difference (step 0.005 bohr) of its
  own energy within 1.7e-10 to 9.1e-10 Ha/bohr over every component.
- The `g_xc_uks` O2 rows: the reference program's `check` is a known reference program defect (`ORACLE_DEFECT_CHECKS`; [Parity](parity.md),
  "Known reference program defects"), its spin gradient dropping the AOs with `|φ| ≤ 1e-15` with their derivatives; the
  point count is still compared. QuantumEngine's gradient on these densities agrees with the 4th-order central
  difference of its E_xc within 1.4e-9 Ha/bohr.
- The B3LYP `g_xc_rks` rows on water and benzene are guarded by QuantumEngine run with Libxc 7.2.0's B3LYP,
  which reproduces QuantumEngine's Σg² within 3e-15 relative; the reference program's is lower by 3.4e-7 to 9.8e-7
  relative.

Peak resident memory of QuantumEngine on the `g_total` rows: the arm process's peak since the row's group
began, Julia's runtime and compiled code included (the runtime alone is 332 MiB, above). All rows are water and O2, so none is a
scaling row. The reference program's peak is not given: the stored value (`peak_rss_bytes`) is `ru_maxrss`, which on Linux a process takes over from
the one that starts it, here the Julia process that ran the harness.

| Case | Method | RI | QuantumEngine, 1 thread | QuantumEngine, 4 threads |
|:-----|:-------|:---|------------------------:|-------------------------:|
| water | RHF | — | 1614 MiB | 1664 MiB |
| water | RHF | RI-J + RI-K | 1191 MiB | 1220 MiB |
| o2 | UHF | — | 1191 MiB | 1218 MiB |
| water | PBE | — | 1598 MiB | 1814 MiB |
| water | PBE | RI-J | 1344 MiB | 1416 MiB |
| o2 | UKS PBE | — | 1344 MiB | 1417 MiB |
| water | PBE0 | — | 1631 MiB | 1617 MiB |
| water | B3LYP | — | 1622 MiB | 1872 MiB |
| water | TPSS | — | 1657 MiB | 1645 MiB |

The `g_xc_uks` cells are derived from the samples of their timing at ef713e5d, after the O2 check joined
`ORACLE_DEFECT_CHECKS`. The `g_total` rows were timed under the timing queue's clock cap; the TPSS rows use the converged SCF of their
override row.

No Apple M6 cell was re-timed; the Apple M6 is a second microarchitecture and not a gate machine.

## Integrals

#### The reference program's algorithm (parity runs)

`MDEngine` and `OneElectronWorkspace` take the Boys function as the keyword `boys`. The test
module `OracleBoys` (`test/reference/oracle_boys.jl`) supplies `oracle_boys!`, the reference program's
algorithm with this package's `erf`: `1/(2m + 1)` for `t < 1e-10`; the leading asymptotic term for
`t > 60`; for `t < 15`, `F_0 = 0.5 * sqrt(π / t) * erf(sqrt(t))` and the upward recurrence
`F_m = ((2m − 1) F_{m−1} − e^{−t}) * (0.5 / t)`; otherwise the downward recurrence from `F = 0` at
order `max(nmax + ⌊t⌋ + 45, 50)`. The item "oracle boys: implements the algorithm" checks it
against a `BigFloat` run of the same recurrences. It reproduces the reference program's algorithm, not the
reference program's numbers: where this `erf` and the reference program's `libm::erf` round `F_0` differently, the
upward recurrence amplifies the difference by `(2m − 1)!!/(2t)^m`.

All figures below are estimates of the reference program's defect, measured with `oracle_boys!` by
`bench/oracle_boys_defects.jl`, which prints them.

Relative error of `F_m` against the `BigFloat` series, beside the predicted error (which
assumes a correctly rounded `F_0`), the relative change of `F_m` per ulp of `F_0`, and the error
of the computed `F_0` in ulp:

| t | m | `oracle_boys!` | predicted | per ulp of `F_0` | `F_0` error (ulp) |
|---|---|---|---|---|---|
| 1e-4 | 2 | 1.01e-8 | 1.0e-8 | 4.16e-8 | 0.23 |
| 1e-4 | 4 | 16.0 | 16 | 65.6 | 0.23 |
| 1e-3 | 4 | 1.30e-2 | 1.0e-4 | 6.56e-3 | −1.71 |
| 0.01 | 6 | 0.228 | 8.3e-3 | 0.236 | 1.45 |
| 0.1 | 8 | 3.38e-3 | 1.1e-4 | 1.63e-3 | 1.55 |
| 1 | 8 | 2.05e-11 | 2.0e-11 | 3.64e-11 | −0.33 |

At three points the computed `F_0` (this `erf` and the roundings of the `F_0` expression) is
1.4 to 1.7 ulp from the exact value, and the error of `F_m` follows the gain, not the predicted
error. The reference program's own `F_0` may differ again, by the same gain per ulp.

Largest absolute differences from `boys!` on water/6-31G and water/6-31G* (`Fixtures.water_eri()`,
every screen off; `J`, `K` at a random symmetric density with entries in [−1, 1)):

| basis | V | ERI | J | K |
|---|---|---|---|---|
| 6-31G | 1.40e-8 | 1.14e-10 | 1.88e-10 | 6.13e-11 |
| 6-31G* | 1.40e-8 | 2.20e-5 | 9.56e-6 | 1.12e-5 |

Relative changes of `½ tr(P J)` and `½ tr(P K)` on 6-31G with `n_occ = Σ Z / 2`, each variant at
its own core-Hamiltonian guess density (default thresholds), and both at the `boys!` density:

| molecule | own density: J | own density: K | `boys!` density: J | `boys!` density: K | guess gap (Ha) |
|---|---|---|---|---|---|
| water | 1.01e-10 | 1.09e-10 | 8.6e-15 | 1.2e-15 | 3.84 |
| benzene | 1.30e-10 | 1.28e-9 | 3.4e-13 | 6.7e-13 | 1.79e-6 |

With its own density, almost all of the change comes from `V` moving the guess density; the
`J`/`K` integrals at a fixed density change by less than 1e-12 relative. On benzene,
`n_occ = 21` falls on a nearly degenerate pair (gap 1.79e-6 Ha), so that figure belongs to this
`n_occ` only.

#### Reference program speed gate

Reference program commit `be9ed6b` (rustc 1.97.1 (8bab26f4f 2026-07-14)), QE commit `79fb80d`, Julia 1.13.4, AMD Ryzen AI 7 350 w/ Radeon 860M; clock: ✅ locked at 2000 MHz — safe to benchmark. 7 rounds of 10 calls; t = median of per-call times: t_QE pooled over 7 rounds of 10 calls; t_oracle over the 10 calls of the cached process of the build with the lower median (each after a warm-up call); speed-up = t_oracle / t_QE; speed-up = t_oracle / t_QE.

| case | aux | kernel | threads | t_QE | t_oracle | build | speed-up |
|---|---|---|---|---|---|---|---|
| water | – | overlap | 1 | 37 µs | 113 µs | native | 3.0 |
| water | – | kinetic | 1 | 62 µs | 477 µs | release | 7.7 |
| water | – | nuclear_sweep | 1 | 57.8 µs | 1.3 ms | native | 22.4 |
| water | – | core_hamiltonian | 1 | 121 µs | 1.79 ms | native | 14.8 |
| water | – | eri_sweep | 1 | 2.03 ms | 66.3 ms | native | 32.6 |
| water | – | jk | 1 | 2.2 ms | 66.5 ms | native | 30.3 |
| water | – | j | 1 | 2.12 ms | 67.9 ms | release | 32.0 |
| water | – | k | 1 | 2.17 ms | 67.9 ms | release | 31.2 |
| water | def2-universal-jkfit | ri_2c | 1 | 967 µs | 9.72 ms | native | 10.1 |
| water | def2-universal-jkfit | ri_3c_sweep | 1 | 5.14 ms | 48.7 ms | native | 9.5 |
| water | def2-universal-jkfit | ri_j | 1 | 10.9 µs | 98 ms | native | 8970.0 |
| water | def2-universal-jkfit | ri_j_direct | 1 | 10.3 ms | 98.4 ms | native | 9.5 |
| water | def2-universal-jkfit | ri_k | 1 | 154 µs | 95.7 ms | native | 619.8 |
| water | def2-universal-jkfit | ri_k_direct | 1 | 5.36 ms | 96 ms | native | 17.9 |
| water | def2-universal-jkfit | ri_mo | 1 | 5.57 ms | 84.6 ms | native | 15.2 |
| water | def2-svp-jkfit | ri_2c | 1 | 122 µs | 648 µs | native | 5.3 |
| water | def2-svp-jkfit | ri_3c_sweep | 1 | 1.64 ms | 12.7 ms | native | 7.7 |
| water | def2-svp-jkfit | ri_j | 1 | 2.79 µs | 25.4 ms | native | 9137.1 |
| water | def2-svp-jkfit | ri_j_direct | 1 | 3.3 ms | 25.5 ms | native | 7.7 |
| water | def2-svp-jkfit | ri_k | 1 | 32.9 µs | 22.6 ms | native | 686.9 |
| water | def2-svp-jkfit | ri_k_direct | 1 | 1.74 ms | 22.9 ms | native | 13.2 |
| water | def2-svp-jkfit | ri_mo | 1 | 1.73 ms | 22.1 ms | native | 12.8 |
| water | – | overlap | 4 | 25.3 µs | 48.3 µs | native | 1.9 |
| water | – | kinetic | 4 | 29.9 µs | 208 µs | native | 7.0 |
| water | – | core_hamiltonian | 4 | 60.3 µs | 817 µs | release | 13.6 |
| water | – | jk | 4 | 645 µs | 18.2 ms | native | 28.3 |
| water | – | j | 4 | 623 µs | 18 ms | release | 28.8 |
| water | – | k | 4 | 644 µs | 17.4 ms | native | 27.0 |
| water | def2-universal-jkfit | ri_j | 4 | 11.1 µs | 31.4 ms | native | 2835.1 |
| water | def2-universal-jkfit | ri_j_direct | 4 | 3.19 ms | 34.6 ms | native | 10.8 |
| water | def2-universal-jkfit | ri_k | 4 | 154 µs | 44.3 ms | native | 286.9 |
| water | def2-universal-jkfit | ri_k_direct | 4 | 1.78 ms | 48.2 ms | native | 27.1 |
| water | def2-universal-jkfit | ri_mo | 4 | 5.5 ms | 34 ms | native | 6.2 |
| water | def2-svp-jkfit | ri_j | 4 | 2.79 µs | 8.5 ms | native | 3047.9 |
| water | def2-svp-jkfit | ri_j_direct | 4 | 870 µs | 9 ms | native | 10.3 |
| water | def2-svp-jkfit | ri_k | 4 | 32.8 µs | 9.94 ms | native | 302.7 |
| water | def2-svp-jkfit | ri_k_direct | 4 | 504 µs | 9.95 ms | native | 19.7 |
| water | def2-svp-jkfit | ri_mo | 4 | 1.71 ms | 10.6 ms | native | 6.2 |
| water | – | h_overlap | 1 | 163 µs | 2.13 ms | release | 13.1 |
| water | – | h_kinetic | 1 | 381 µs | 5.2 ms | release | 13.7 |
| benzene | – | overlap | 1 | 828 µs | 2.63 ms | native | 3.2 |
| benzene | – | kinetic | 1 | 1.38 ms | 11.1 ms | release | 8.0 |
| benzene | – | nuclear_sweep | 1 | 2.55 ms | 122 ms | native | 48.0 |
| benzene | – | core_hamiltonian | 1 | 3.94 ms | 136 ms | release | 34.5 |
| benzene | – | eri_sweep | 1 | 603 ms | 42.3 s | release | 70.1 |
| benzene | – | jk | 1 | 677 ms | 41.1 s | native | 60.7 |
| benzene | – | j | 1 | 635 ms | 41.8 s | release | 65.7 |
| benzene | – | k | 1 | 661 ms | 41.7 s | native | 63.1 |
| benzene | def2-universal-jkfit | ri_2c | 1 | 24.4 ms | 466 ms | native | 19.1 |
| benzene | def2-universal-jkfit | ri_3c_sweep | 1 | 501 ms | 12.8 s | native | 25.6 |
| benzene | def2-universal-jkfit | ri_j | 1 | 758 µs | 25.6 s | native | 33767.3 |
| benzene | def2-universal-jkfit | ri_j_direct | 1 | 1 s | 25.6 s | native | 25.5 |
| benzene | def2-universal-jkfit | ri_k | 1 | 61.8 ms | 25.4 s | native | 411.0 |
| benzene | def2-universal-jkfit | ri_k_direct | 1 | 596 ms | 25.4 s | native | 42.6 |
| benzene | def2-universal-jkfit | ri_mo | 1 | 683 ms | 25.2 s | native | 36.8 |
| benzene | def2-svp-jkfit | ri_2c | 1 | 2.5 ms | 29.7 ms | native | 11.9 |
| benzene | def2-svp-jkfit | ri_3c_sweep | 1 | 160 ms | 3.23 s | native | 20.3 |
| benzene | def2-svp-jkfit | ri_j | 1 | 207 µs | 6.47 s | native | 31291.4 |
| benzene | def2-svp-jkfit | ri_j_direct | 1 | 320 ms | 6.48 s | native | 20.2 |
| benzene | def2-svp-jkfit | ri_k | 1 | 9.37 ms | 6.33 s | native | 676.0 |
| benzene | def2-svp-jkfit | ri_k_direct | 1 | 181 ms | 6.33 s | native | 35.0 |
| benzene | def2-svp-jkfit | ri_mo | 1 | 192 ms | 6.36 s | native | 33.2 |
| benzene | – | overlap | 4 | 243 µs | 1.13 ms | native | 4.6 |
| benzene | – | kinetic | 4 | 382 µs | 4.11 ms | native | 10.8 |
| benzene | – | core_hamiltonian | 4 | 1.06 ms | 39.6 ms | native | 37.4 |
| benzene | – | jk | 4 | 173 ms | 10.3 s | native | 59.6 |
| benzene | – | j | 4 | 163 ms | 10.4 s | native | 64.0 |
| benzene | – | k | 4 | 170 ms | 10.3 s | native | 60.5 |
| benzene | def2-universal-jkfit | ri_j | 4 | 353 µs | 7.34 s | native | 20816.8 |
| benzene | def2-universal-jkfit | ri_j_direct | 4 | 272 ms | 7.34 s | native | 27.0 |
| benzene | def2-universal-jkfit | ri_k | 4 | 25.4 ms | 7.78 s | native | 306.8 |
| benzene | def2-universal-jkfit | ri_k_direct | 4 | 167 ms | 7.94 s | native | 47.7 |
| benzene | def2-universal-jkfit | ri_mo | 4 | 579 ms | 7.6 s | native | 13.1 |
| benzene | def2-svp-jkfit | ri_j | 4 | 78.8 µs | 1.86 s | native | 23582.7 |
| benzene | def2-svp-jkfit | ri_j_direct | 4 | 93.6 ms | 1.85 s | native | 19.7 |
| benzene | def2-svp-jkfit | ri_k | 4 | 5.55 ms | 1.94 s | native | 349.2 |
| benzene | def2-svp-jkfit | ri_k_direct | 4 | 54.4 ms | 2.05 s | native | 37.7 |
| benzene | def2-svp-jkfit | ri_mo | 4 | 179 ms | 2.08 s | native | 11.6 |
| benzene | – | h_overlap | 1 | 10.2 ms | 277 ms | release | 27.2 |
| benzene | – | h_kinetic | 1 | 21.8 ms | 467 ms | release | 21.4 |
| water | – | mo_ovov | 1 | 2.22 ms | 498 ms | native | 223.9 |
| water | – | mo_oovv | 1 | 2.21 ms | 498 ms | native | 225.0 |
| water | – | mo_ovov | 4 | 2.22 ms | 146 ms | release | 66.0 |
| water | – | mo_oovv | 4 | 2.2 ms | 138 ms | native | 62.4 |
| water | – | h_nuclear | 1 | 5.63 ms | 789 ms | native | 140.3 |
| water | – | g_one | 1 | 794 µs | 30.5 ms | release | 38.4 |
| water | – | g_pulay | 1 | 51 µs | 1.49 ms | native | 29.2 |
| water | – | g_eri | 1 | 16.7 ms | 1.18 s | release | 70.8 |
| water | – | g_eri_uhf | 1 | 16.9 ms | 1.17 s | native | 69.4 |
| water | def2-universal-jkfit | g_ri_j | 1 | 19.8 ms | 1.25 s | native | 63.4 |
| water | def2-universal-jkfit | g_ri_k | 1 | 20.1 ms | 1.3 s | native | 64.5 |
| water | def2-svp-jkfit | g_ri_j | 1 | 5.89 ms | 282 ms | native | 47.8 |
| water | def2-svp-jkfit | g_ri_k | 1 | 5.99 ms | 289 ms | native | 48.3 |
| water | – | g_one | 4 | 792 µs | 11.2 ms | release | 14.2 |
| water | – | g_pulay | 4 | 50.9 µs | 1.57 ms | release | 30.8 |
| water | – | g_eri | 4 | 16.7 ms | 308 ms | native | 18.5 |
| water | – | g_eri_uhf | 4 | 16.7 ms | 312 ms | native | 18.7 |
| water | def2-universal-jkfit | g_ri_j | 4 | 17.8 ms | 380 ms | native | 21.4 |
| water | def2-universal-jkfit | g_ri_k | 4 | 16.8 ms | 432 ms | native | 25.7 |
| water | def2-svp-jkfit | g_ri_j | 4 | 4.91 ms | 92.5 ms | native | 18.8 |
| water | def2-svp-jkfit | g_ri_k | 4 | 5.17 ms | 110 ms | native | 21.2 |
| benzene | – | g_one | 1 | 148 ms | 2.68 s | release | 18.2 |
| benzene | – | g_pulay | 1 | 2.2 ms | 42.4 ms | native | 19.2 |
| benzene | – | g_one | 4 | 148 ms | 690 ms | native | 4.7 |
| benzene | – | g_pulay | 4 | 2.2 ms | 42.7 ms | native | 19.4 |

#### Reference program speed gate on the Mac

Reference program commit `be9ed6b` (rustc 1.100.0 (0ef1bc386 2026-11-09)), QE commit `79fb80d`, Julia 1.13.4, Apple M6; clock: none: Apple M6 clocks cannot be pinned. 7 rounds of 10 calls; t = median of per-call times: t_QE pooled over 7 rounds of 10 calls; t_oracle over the 10 calls of the cached process of the build with the lower median (each after a warm-up call); speed-up = t_oracle / t_QE; speed-up = t_oracle / t_QE.

| case | aux | kernel | threads | t_QE | t_oracle | build | speed-up |
|---|---|---|---|---|---|---|---|
| water | – | overlap | 1 | 9.88 µs | 58.7 µs | release | 5.9 |
| water | – | kinetic | 1 | 16.8 µs | 264 µs | release | 15.8 |
| water | – | nuclear_sweep | 1 | 15.6 µs | 402 µs | release | 25.8 |
| water | – | core_hamiltonian | 1 | 31.8 µs | 635 µs | native | 20.0 |
| water | – | eri_sweep | 1 | 491 µs | 26.8 ms | release | 54.6 |
| water | – | jk | 1 | 543 µs | 26.5 ms | release | 48.8 |
| water | – | j | 1 | 520 µs | 28 ms | native | 53.8 |
| water | – | k | 1 | 533 µs | 27 ms | native | 50.7 |
| water | def2-universal-jkfit | ri_2c | 1 | 250 µs | 3.94 ms | release | 15.7 |
| water | def2-universal-jkfit | ri_3c_sweep | 1 | 1.27 ms | 19.1 ms | release | 15.0 |
| water | def2-universal-jkfit | ri_j | 1 | 6.71 µs | 38.4 ms | release | 5724.4 |
| water | def2-universal-jkfit | ri_j_direct | 1 | 2.55 ms | 38.3 ms | release | 15.0 |
| water | def2-universal-jkfit | ri_k | 1 | 91.5 µs | 37.2 ms | release | 406.5 |
| water | def2-universal-jkfit | ri_k_direct | 1 | 1.39 ms | 37.2 ms | release | 26.9 |
| water | def2-universal-jkfit | ri_mo | 1 | 1.44 ms | 32.9 ms | release | 22.9 |
| water | def2-svp-jkfit | ri_2c | 1 | 29.8 µs | 274 µs | release | 9.2 |
| water | def2-svp-jkfit | ri_3c_sweep | 1 | 411 µs | 4.82 ms | release | 11.7 |
| water | def2-svp-jkfit | ri_j | 1 | 1.42 µs | 9.93 ms | release | 7010.6 |
| water | def2-svp-jkfit | ri_j_direct | 1 | 820 µs | 9.61 ms | release | 11.7 |
| water | def2-svp-jkfit | ri_k | 1 | 15.1 µs | 8.52 ms | release | 562.5 |
| water | def2-svp-jkfit | ri_k_direct | 1 | 432 µs | 8.49 ms | release | 19.7 |
| water | def2-svp-jkfit | ri_mo | 1 | 445 µs | 8.26 ms | release | 18.6 |
| water | – | overlap | 4 | 17.3 µs | 32.3 µs | native | 1.9 |
| water | – | kinetic | 4 | 17.5 µs | 152 µs | native | 8.7 |
| water | – | core_hamiltonian | 4 | 37.9 µs | 340 µs | release | 9.0 |
| water | – | jk | 4 | 200 µs | 8.61 ms | release | 43.2 |
| water | – | j | 4 | 193 µs | 8.95 ms | native | 46.5 |
| water | – | k | 4 | 197 µs | 8.76 ms | native | 44.6 |
| water | def2-universal-jkfit | ri_j | 4 | 9.92 µs | 13.5 ms | native | 1362.1 |
| water | def2-universal-jkfit | ri_j_direct | 4 | 1.42 ms | 13.1 ms | release | 9.2 |
| water | def2-universal-jkfit | ri_k | 4 | 91.7 µs | 15.7 ms | release | 171.6 |
| water | def2-universal-jkfit | ri_k_direct | 4 | 690 µs | 15.9 ms | release | 23.1 |
| water | def2-universal-jkfit | ri_mo | 4 | 1.41 ms | 11.8 ms | release | 8.4 |
| water | def2-svp-jkfit | ri_j | 4 | 1.42 µs | 3.79 ms | release | 2672.2 |
| water | def2-svp-jkfit | ri_j_direct | 4 | 298 µs | 3.76 ms | release | 12.6 |
| water | def2-svp-jkfit | ri_k | 4 | 15 µs | 3.3 ms | release | 219.2 |
| water | def2-svp-jkfit | ri_k_direct | 4 | 165 µs | 3.39 ms | release | 20.5 |
| water | def2-svp-jkfit | ri_mo | 4 | 445 µs | 3 ms | release | 6.7 |
| water | – | h_overlap | 1 | 47.4 µs | 612 µs | release | 12.9 |
| water | – | h_kinetic | 1 | 108 µs | 2.41 ms | release | 22.3 |
| benzene | – | overlap | 1 | 196 µs | 816 µs | release | 4.2 |
| benzene | – | kinetic | 1 | 366 µs | 5.24 ms | release | 14.3 |
| benzene | – | nuclear_sweep | 1 | 630 µs | 38.7 ms | native | 61.5 |
| benzene | – | core_hamiltonian | 1 | 996 µs | 44.3 ms | release | 44.5 |
| benzene | – | eri_sweep | 1 | 148 ms | 14.9 s | native | 100.3 |
| benzene | – | jk | 1 | 168 ms | 15.3 s | release | 90.8 |
| benzene | – | j | 1 | 157 ms | 15.5 s | native | 98.4 |
| benzene | – | k | 1 | 164 ms | 15.2 s | native | 92.9 |
| benzene | def2-universal-jkfit | ri_2c | 1 | 6.18 ms | 149 ms | release | 24.2 |
| benzene | def2-universal-jkfit | ri_3c_sweep | 1 | 126 ms | 3.97 s | release | 31.5 |
| benzene | def2-universal-jkfit | ri_j | 1 | 407 µs | 7.97 s | release | 19587.7 |
| benzene | def2-universal-jkfit | ri_j_direct | 1 | 254 ms | 7.98 s | release | 31.5 |
| benzene | def2-universal-jkfit | ri_k | 1 | 25.2 ms | 7.9 s | release | 313.7 |
| benzene | def2-universal-jkfit | ri_k_direct | 1 | 157 ms | 7.9 s | release | 50.4 |
| benzene | def2-universal-jkfit | ri_mo | 1 | 200 ms | 7.85 s | release | 39.4 |
| benzene | def2-svp-jkfit | ri_2c | 1 | 653 µs | 9.39 ms | release | 14.4 |
| benzene | def2-svp-jkfit | ri_3c_sweep | 1 | 40.8 ms | 989 ms | release | 24.3 |
| benzene | def2-svp-jkfit | ri_j | 1 | 120 µs | 1.98 s | release | 16529.9 |
| benzene | def2-svp-jkfit | ri_j_direct | 1 | 81.7 ms | 1.98 s | release | 24.3 |
| benzene | def2-svp-jkfit | ri_k | 1 | 3.93 ms | 1.92 s | release | 489.5 |
| benzene | def2-svp-jkfit | ri_k_direct | 1 | 46.5 ms | 1.92 s | release | 41.3 |
| benzene | def2-svp-jkfit | ri_mo | 1 | 52.8 ms | 1.95 s | release | 36.8 |
| benzene | – | overlap | 4 | 114 µs | 308 µs | release | 2.7 |
| benzene | – | kinetic | 4 | 166 µs | 1.74 ms | release | 10.5 |
| benzene | – | core_hamiltonian | 4 | 561 µs | 14.5 ms | native | 25.9 |
| benzene | – | jk | 4 | 54.9 ms | 4.57 s | native | 83.2 |
| benzene | – | j | 4 | 51.8 ms | 4.49 s | native | 86.7 |
| benzene | – | k | 4 | 53.8 ms | 4.49 s | native | 83.5 |
| benzene | def2-universal-jkfit | ri_j | 4 | 243 µs | 2.51 s | native | 10334.0 |
| benzene | def2-universal-jkfit | ri_j_direct | 4 | 84.8 ms | 2.45 s | release | 28.9 |
| benzene | def2-universal-jkfit | ri_k | 4 | 11 ms | 2.56 s | release | 231.5 |
| benzene | def2-universal-jkfit | ri_k_direct | 4 | 61.1 ms | 2.57 s | release | 42.1 |
| benzene | def2-universal-jkfit | ri_mo | 4 | 185 ms | 2.49 s | release | 13.5 |
| benzene | def2-svp-jkfit | ri_j | 4 | 62.5 µs | 619 ms | release | 9905.9 |
| benzene | def2-svp-jkfit | ri_j_direct | 4 | 35.6 ms | 621 ms | release | 17.4 |
| benzene | def2-svp-jkfit | ri_k | 4 | 2.24 ms | 619 ms | release | 276.5 |
| benzene | def2-svp-jkfit | ri_k_direct | 4 | 21.3 ms | 616 ms | release | 28.9 |
| benzene | def2-svp-jkfit | ri_mo | 4 | 56.8 ms | 621 ms | native | 11.0 |
| benzene | – | h_overlap | 1 | 2.46 ms | 57.6 ms | release | 23.4 |
| benzene | – | h_kinetic | 1 | 5.49 ms | 170 ms | release | 31.0 |
| water | – | mo_ovov | 1 | 538 µs | 226 ms | release | 420.2 |
| water | – | mo_oovv | 1 | 531 µs | 233 ms | release | 438.7 |
| water | – | mo_ovov | 4 | 538 µs | 71.8 ms | native | 133.4 |
| water | – | mo_oovv | 4 | 532 µs | 75.2 ms | release | 141.4 |
| water | – | h_nuclear | 1 | 1.44 ms | 253 ms | release | 176.0 |
| water | – | g_one | 1 | 195 µs | 10.3 ms | release | 53.0 |
| water | – | g_pulay | 1 | 12 µs | 476 µs | release | 39.6 |
| water | – | g_eri | 1 | 4.45 ms | 550 ms | release | 123.4 |
| water | – | g_eri_uhf | 1 | 4.48 ms | 549 ms | release | 122.5 |
| water | def2-universal-jkfit | g_ri_j | 1 | 5.25 ms | 509 ms | release | 97.0 |
| water | def2-universal-jkfit | g_ri_k | 1 | 5.23 ms | 508 ms | release | 97.2 |
| water | def2-svp-jkfit | g_ri_j | 1 | 1.56 ms | 108 ms | release | 69.6 |
| water | def2-svp-jkfit | g_ri_k | 1 | 1.58 ms | 108 ms | release | 68.5 |
| water | – | g_one | 4 | 196 µs | 4.19 ms | release | 21.4 |
| water | – | g_pulay | 4 | 12 µs | 473 µs | release | 39.4 |
| water | – | g_eri | 4 | 4.46 ms | 158 ms | native | 35.5 |
| water | – | g_eri_uhf | 4 | 4.48 ms | 160 ms | release | 35.6 |
| water | def2-universal-jkfit | g_ri_j | 4 | 6.26 ms | 188 ms | release | 30.0 |
| water | def2-universal-jkfit | g_ri_k | 4 | 6.22 ms | 208 ms | release | 33.5 |
| water | def2-svp-jkfit | g_ri_j | 4 | 1.38 ms | 43 ms | release | 31.1 |
| water | def2-svp-jkfit | g_ri_k | 4 | 1.38 ms | 47.9 ms | release | 34.8 |
| benzene | – | g_one | 1 | 34.9 ms | 866 ms | native | 24.8 |
| benzene | – | g_pulay | 1 | 545 µs | 13 ms | release | 23.8 |
| benzene | – | g_one | 4 | 34.8 ms | 268 ms | native | 7.7 |
| benzene | – | g_pulay | 4 | 547 µs | 13.4 ms | release | 24.4 |

#### Derivative integrals against the reference program

One window per run, AMD Ryzen AI 7 350 w/ Radeon 860M, clock ✅ locked at 2000 MHz, verified under load before and after each window; median of each arm's reps calls (one process per arm, after a warm-up call); reference program = the build with the lower median; speed-up = t_oracle / t_QE. These cells were timed by hand (3 calls per arm, before the gate used Chairmarks and Criterion). The benzene RI and ERI gradients and the benzene nuclear-attraction second derivatives take the reference program 37 s to 11 min per call, too long for seven rounds, and are judged here; the gate above repeats the water cells. The QE source at the two commits the rows name differs in one comment. Gradients read the same core-guess orbitals on both sides. Check differences above 1.26e-8 relative are the reference program's, against 512-bit BigFloat references: RI gradients with def2-universal-jkfit, g_ri_k with def2-svp-jkfit on benzene.

| case | aux | kernel | threads | t_QE | t_oracle | build | speed-up | check difference |
|---|---|---|---|---|---|---|---|---|
| water | – | g_one | 1 | 820 µs | 30.6 ms | native | 37.3 | 1.5e-09 |
| water | – | g_pulay | 1 | 51.9 µs | 1.48 ms | native | 28.5 | 1.4e-15 |
| water | def2-svp-jkfit | g_ri_j | 1 | 5.91 ms | 288 ms | native | 48.7 | 9.2e-12 |
| water | def2-svp-jkfit | g_ri_k | 1 | 6.1 ms | 294 ms | native | 48.3 | 1.7e-11 |
| water | def2-universal-jkfit | g_ri_j | 1 | 19.8 ms | 1.25 s | native | 63.0 | 1.1e-07 |
| water | def2-universal-jkfit | g_ri_k | 1 | 19.9 ms | 1.27 s | native | 64.0 | 1.9e-06 |
| water | – | g_eri | 1 | 16.7 ms | 1.22 s | release | 73.4 | 2.0e-12 |
| water | – | g_eri_uhf | 1 | 16.7 ms | 1.18 s | native | 70.4 | 2.0e-12 |
| water | – | g_one | 4 | 795 µs | 13.2 ms | release | 16.6 | 1.5e-09 |
| water | – | g_pulay | 4 | 57.1 µs | 1.5 ms | native | 26.2 | 1.4e-15 |
| water | def2-svp-jkfit | g_ri_j | 4 | 5.17 ms | 97.1 ms | release | 18.8 | 9.2e-12 |
| water | def2-svp-jkfit | g_ri_k | 4 | 5.44 ms | 103 ms | native | 19.0 | 1.7e-11 |
| water | def2-universal-jkfit | g_ri_j | 4 | 17.4 ms | 377 ms | native | 21.7 | 1.1e-07 |
| water | def2-universal-jkfit | g_ri_k | 4 | 18.6 ms | 432 ms | native | 23.2 | 1.9e-06 |
| water | – | g_eri | 4 | 16.4 ms | 310 ms | native | 18.9 | 2.0e-12 |
| water | – | g_eri_uhf | 4 | 16.6 ms | 299 ms | native | 18.0 | 2.0e-12 |
| benzene | – | g_one | 1 | 147 ms | 2.67 s | native | 18.2 | 1.2e-10 |
| benzene | – | g_pulay | 1 | 2.2 ms | 41.6 ms | native | 18.9 | 1.6e-14 |
| benzene | def2-svp-jkfit | g_ri_j | 1 | 695 ms | 91.7 s | native | 131.9 | 7.0e-09 |
| benzene | def2-svp-jkfit | g_ri_k | 1 | 709 ms | 92.5 s | native | 130.5 | 1.7e-08 |
| benzene | def2-universal-jkfit | g_ri_j | 1 | 2.09 s | 359 s | native | 172.2 | 2.7e-08 |
| benzene | def2-universal-jkfit | g_ri_k | 1 | 2.2 s | 357 s | native | 162.6 | 2.3e-03 |
| benzene | – | g_one | 4 | 148 ms | 691 ms | native | 4.7 | 1.2e-10 |
| benzene | – | g_pulay | 4 | 2.22 ms | 58.3 ms | native | 26.3 | 1.6e-14 |
| benzene | def2-svp-jkfit | g_ri_j | 4 | 566 ms | 23.9 s | native | 42.1 | 7.0e-09 |
| benzene | def2-svp-jkfit | g_ri_k | 4 | 584 ms | 30 s | native | 51.4 | 1.7e-08 |
| benzene | def2-universal-jkfit | g_ri_j | 4 | 1.8 s | 90.3 s | native | 50.1 | 2.7e-08 |
| benzene | def2-universal-jkfit | g_ri_k | 4 | 1.89 s | 112 s | native | 59.3 | 2.1e-03 |
| water | – | h_overlap | 1 | 161 µs | 2.17 ms | release | 13.5 | 2.7e-15 |
| water | – | h_kinetic | 1 | 382 µs | 5.31 ms | release | 13.9 | 4.6e-15 |
| water | – | h_nuclear | 1 | 5.7 ms | 779 ms | native | 136.7 | 2.4e-09 |
| benzene | – | h_overlap | 1 | 10.4 ms | 276 ms | release | 26.6 | 2.9e-15 |
| benzene | – | h_kinetic | 1 | 22 ms | 489 ms | release | 22.2 | 3.1e-14 |
| benzene | – | h_nuclear | 1 | 2.31 s | 352 s | native | 152.3 | 3.6e-09 |
| benzene | – | g_eri | 1 | 7.55 s | 636 s | native | 84.3 | 4.4e-10 |
| benzene | – | g_eri_uhf | 1 | 7.52 s | 619 s | native | 82.2 | 4.4e-10 |
| benzene | – | g_eri | 4 | 7.56 s | 154 s | native | 20.4 | 4.4e-10 |
| benzene | – | g_eri_uhf | 4 | 7.62 s | 155 s | native | 20.3 | 4.4e-10 |

## Correlation

### The reference program's post-HF code

What the reference program at commit 8871d5f1 does beyond RI-MP2, and how QuantumEngine treats each part: "same", "differs", or "defect" (a
row under "Known reference program defects" in [Parity with the reference program](parity.md)). Line
numbers are of that commit.

| What it does | QuantumEngine |
|---|---|
| dRPA from the α orbitals and energies, with the frozen core of MP2 | Same for a closed shell; defect for an open one, which it treats as closed |
| 20 Gauss–Legendre points mapped by `ω = (1 + t)/(1 − t)`; `Π(ω)` diagonalized at each | Same grid; Cholesky factor instead of eigenvalues |
| `method rpa` runs on PBE0 orbitals and prints the Kohn–Sham energy plus E_c as the total | Same orbitals and E_c; the total with the exact-exchange energy of the orbitals is printed too |
| Brillouin–Wigner by pairs: Newton's method for `e_ij = Σ_ab M_ab/(Δ + e_ij)`, an `i ≠ j` pair with its spin-summed energy, then a global BW2 energy | Same as `variant = :pair`; the default is the published BW-s2 |
| The header claims size consistency | Defect: the pair equation changes under a rotation of degenerate occupied orbitals |
| Unrestricted: one shift per spin pair; no global BW2 energy | Same as `variant = :pair` |
| Closed-shell CCSD on RI integrals, each an `naux` dot product; MP2 start; stops at an energy change of 1e-7 after iteration 3 or after 50 iterations, without a message in the latter case | Differs: matrix products, energy and residual tests, an error when not converged |
| Residuals with `F_me`, `F_ae`, `F_mi`, `W_mnij`, two ring terms and the ladder; two damped updates (0.4 old, 0.6 new), then DIIS of 8 | Defect: seven wrong or missing terms, 5.55e-3 Ha below the CCSD energy of water/6-31G on the same integrals |
| (T) always runs, for `ccsd` as well | Differs: `ccsd(t)` only |
| Closed-shell (T) over unique occupied triples | Same formula |
| `ccsd`, `ccsd(t)` and `uccsd` are one method | Differs |
| Relaxed MP2 density: every orbital correlated, conventional integrals, one-particle blocks with a prefactor ½ where the spin-summed density has 2, Lagrangian integrals one at a time, α orbitals only | Defect: not the derivative of the RI, frozen-core energy the optimizer adds |
| A failed Z-vector solve is replaced by zeros | Differs: an error |
| The finite-difference fallback | Never reached for a closed shell |
| The only caller of the MP2 gradient | Differs: `gradient_from_input` takes it too |
| The gradient of a double hybrid: the Kohn–Sham gradient plus `c_mp2` times the function that computes the MP2 gradient, on the Kohn–Sham orbitals; an auxiliary set that does not load drops the correlation without a message | Defect: see below |
| The PT2 energy of a double hybrid with one factor for both spin parts (0.27, 0.25 and 0.46 for B2PLYP, mPW2PLYP and DSD-PBEP86) | Differs: `(c_os, c_ss)` of the functional |

#### The reference program's double-hybrid gradient

The orbital response of a double hybrid is that of its own Kohn–Sham matrix. The reference program's is the Hartree–Fock one on Kohn–Sham orbitals
: its matrix is `Δε + 4(ia|jb) − (ib|ja) − (ij|ab)`, with the full exchange and without an exchange-correlation
kernel, and a solve that fails gives zeros. Its derivative terms are the one-electron, overlap and two-electron ones, the exchange
part of the cross term again with the factor of Hartree–Fock, and the derivative of the exchange-correlation potential at fixed density is missing. So three kernel terms are absent and the
exact-exchange fraction is wrong, besides the defects of its MP2 gradient. It is no reference for QuantumEngine; finite differences of QuantumEngine's own energy are.
Because it calls one function for MP2 and for a double hybrid and that function reads nothing of the functional, its stored `g_mp2` cells are also its
times for the PT2 part of a double-hybrid gradient. It does less work than the gradient needs.

#### Captured post-HF runs

`[case.<name>]` in `test/oracle/references.toml`, 6-31G with def2-SVP-JKFIT, SCF converged to 1e-10.

| Case | Captured (Ha) |
|---|---|
| `water_rpa_631g` | dRPA on PBE0 orbitals −0.1711361745 |
| `water_bws2_631g` | MP2 −0.1280274249, BW2 −0.1235317175, pairs −0.1274857891, largest shift 0.0206929416 |
| `o2_bws2_631g` | MP2 −0.2387464364, pairs −0.2379670858 |
| `water_ccsd_1e10` | CCSD −0.1396486108 after 13 iterations, (T) −0.0010357751 |
| `h2_mp2_631g_opt` | −1.1441269246 at 0.74039 Å; defect |

The cells in `bench/results/oracle_cache/` hold each kernel's result in full precision. `drpa` runs on Hartree–Fock orbitals (water
−0.135621099, benzene −0.555291352), so it does not compare with `water_rpa_631g`. The `g_mp2` cell of water in STO-3G shows the wrong
gradient without a reference: on the oxygen it has the components (−0.017073, 0.009128, 0.006866) Ha/bohr, though the molecule lies in
the xz plane and is symmetric in x, so the first two must be 0.

### Reference program speed gate

The `mp2` rows of `bench/oracle_gate.jl measure` (RI-MP2 with def2-SVP-JKFIT and the reference program's frozen core,
on the converged Hartree–Fock result built untimed), measured as described in
[the DFT gate](dft.md) ("Reference program speed gate"): Linux gate host, clock locked at 2000 MHz before and after,
`bench/results/oracle_gate_dft_2026-12-20_xc_mp2.json`. Speed-up = t_oracle / t_QE, medians of per-call
times.

| Case | Threads | QuantumEngine | Reference program | Speed-up |
|---|---|---|---|---|
| water/6-31G | 1 | 2.37 ms | 36.86 ms | 15.54 |
| water/6-31G | 4 | 1.33 ms | 14.09 ms | 10.63 |
| benzene/6-31G | 1 | 188.92 ms | 6863.09 ms | 36.33 |
| benzene/6-31G | 4 | 72.68 ms | 2236.30 ms | 30.77 |
| O2/6-31G (UMP2) | 1 | 5.90 ms | 278.44 ms | 47.20 |
| O2/6-31G (UMP2) | 4 | 3.53 ms | 96.16 ms | 27.23 |

The O2 `check` is a known reference program defect, listed in `ORACLE_DEFECT_CHECKS` and not compared
([Parity with the reference program](parity.md), "Known reference program defects"): QuantumEngine's correlation energy
−0.2387426295 Ha lies 3.81e-6 Ha above the reference program's −0.2387464364 Ha, whose UHF stops on the energy change
alone; QuantumEngine's value agrees with NWChem's −0.238742629821 Ha (References, below). The O2 cells
come from the stored samples (`oracle_gate.jl rederive`).

Apple M6 check (clocks not pinnable, run alone through the job queue;
`bench/results/oracle_gate_dft_mac_2026-12-20_xc_mp2.json`): water 18.99 and 9.40, benzene 42.66 and
24.22, O2 56.81 and 19.82 (1 and 4 threads).

#### The methods beyond MP2

`bench/correlation_gate.jl measure` times the cells below on the Linux gate host, clock locked at 2000 MHz before and after, against the stored runs of both builds of the reference program; the
faster build counts (`bench/results/correlation_gate_2026-12-22.json`, with every sample; the package is that of aab0a0b0a). The `opt_mp2` rows are of e7590c6a4
(`bench/results/correlation_gate_2026-12-22_opt_mp2.json`). One warm process per thread count, seven rounds, medians of per-call times. 6-31G with def2-SVP-JKFIT and the
default frozen core where nothing else is said, on the converged Hartree–Fock result built untimed. Every cell but `ccsd_triples` and the optimization contains the fitted integrals.

| Cell | Case | Work | Threads | QuantumEngine (ms) | Reference program (ms) | Speed-up |
|---|---|---|---|---|---|---|
| `ri_mo3` | water | fitted integrals `ov`, `oo`, `vv` | 1 | 2.445 | 37.2 | 15.20 |
| `ri_mo3` | water | fitted integrals `ov`, `oo`, `vv` | 4 | 1.353 | 14.4 | 10.62 |
| `ri_mo3` | methane | the same | 1 | 5.858 | 90.7 | 15.48 |
| `ri_mo3` | methane | the same | 4 | 3.518 | 33.0 | 9.39 |
| `drpa` | water | direct RPA | 1 | 2.737 | 39.8 | 14.55 |
| `drpa` | water | direct RPA | 4 | 1.374 | 18.9 | 13.75 |
| `drpa` | benzene | the same | 1 | 225.6 | 7044 | 31.23 |
| `drpa` | benzene | the same | 4 | 83.3 | 2445 | 29.35 |
| `bws2` | water | `:bws2` against the pair-shift equation | 1 | 2.587 | 37.3 | 14.44 |
| `bws2` | water | `:bws2` against the pair-shift equation | 4 | 1.550 | 15.2 | 9.78 |
| `bws2` | benzene | the same | 1 | 371.8 | 6977 | 18.77 |
| `bws2` | benzene | the same | 4 | 124.7 | 2177 | 17.46 |
| `bws2` | O2 | the same | 1 | 8.248 | 280.5 | 34.01 |
| `bws2` | O2 | the same | 4 | 4.467 | 89.7 | 20.08 |
| `bws2_pair` | water | `:pair`, the reference program's equation | 1 | 2.400 | 37.3 | 15.56 |
| `bws2_pair` | water | `:pair`, the reference program's equation | 4 | 1.343 | 15.2 | 11.29 |
| `bws2_pair` | benzene | the same | 1 | 216.8 | 6977 | 32.18 |
| `bws2_pair` | benzene | the same | 4 | 80.0 | 2177 | 27.20 |
| `bws2_pair` | O2 | the same | 1 | 6.382 | 280.5 | 43.96 |
| `bws2_pair` | O2 | the same | 4 | 3.599 | 89.7 | 24.92 |
| `ccsd_t_total` | water | integrals, CCSD and (T) | 1 | 4.671 | 373.1 | 79.88 |
| `ccsd_t_total` | water | integrals, CCSD and (T) | 4 | 4.491 | 353.0 | 78.62 |
| `ccsd_t_total` | methane | the same | 1 | 10.5 | 2109 | 201 |
| `ccsd_t_total` | methane | the same | 4 | 7.855 | 2048 | 261 |
| `ccsd_iteration` | water | one CCSD iteration | 1 | 0.154 | 25.8 | 167 |
| `ccsd_iteration` | water | one CCSD iteration | 4 | 0.233 | 26.0 | 112 |
| `ccsd_iteration` | methane | the same | 1 | 0.354 | 167.8 | 475 |
| `ccsd_iteration` | methane | the same | 4 | 0.370 | 167.8 | 454 |
| `ccsd_triples` | water | (T) at given amplitudes | 1 | 0.224 | 1.074 | 4.81 |
| `ccsd_triples` | water | (T) at given amplitudes | 4 | 0.109 | 0.394 | 3.60 |
| `ccsd_triples` | methane | the same | 1 | 0.729 | 4.410 | 6.05 |
| `ccsd_triples` | methane | the same | 4 | 0.270 | 1.534 | 5.68 |
| `mp2_density_all` | H2 | MP2 density, all electrons | 1 | 0.230 | 36.7 | 159 |
| `mp2_density_all` | H2 | MP2 density, all electrons | 4 | 0.305 | 35.3 | 116 |
| `mp2_density_all` | water | the same, STO-3G | 1 | 1.666 | 65190 | 39139 |
| `mp2_density_all` | water | the same, STO-3G | 4 | 1.137 | 63176 | 55564 |
| `g_mp2_all` | H2 | MP2 gradient, all electrons | 1 | 0.922 | 45.3 | 49.12 |
| `g_mp2_all` | H2 | MP2 gradient, all electrons | 4 | 1.034 | 38.4 | 37.17 |
| `g_mp2_all` | water | the same, STO-3G | 1 | 13.3 | 64314 | 4822 |
| `g_mp2_all` | water | the same, STO-3G | 4 | 12.9 | 65301 | 5065 |
| `g_mp2` | H2 | MP2 gradient, frozen core | 1 | 0.925 | 45.3 | 48.95 |
| `g_mp2` | H2 | MP2 gradient, frozen core | 4 | 1.032 | 38.4 | 37.22 |
| `g_mp2` | water | the same, STO-3G | 1 | 13.3 | 64314 | 4843 |
| `g_mp2` | water | the same, STO-3G | 4 | 12.9 | 65301 | 5060 |
| `g_dh` | H2 | PT2 part of the B2PLYP gradient; shown only | 1 | 73.8 | 45.3 | 0.61 |
| `g_dh` | H2 | PT2 part of the B2PLYP gradient; shown only | 4 | 27.8 | 38.4 | 1.38 |
| `g_dh` | water | the same, STO-3G | 1 | 211 | 64314 | 305 |
| `g_dh` | water | the same, STO-3G | 4 | 79.4 | 65301 | 823 |
| `opt_mp2` | H2 | optimization of H2 from 1.40 bohr | 1 | 19.8 | 116.3 | 5.87 |
| `opt_mp2` | H2 | optimization of H2 from 1.40 bohr | 4 | 19.8 | 90.4 | 4.57 |
| `opt_mp2_evaluation` | H2 | one energy and gradient of it | 1 | 6.606 | 58.2 | 8.80 |
| `opt_mp2_evaluation` | H2 | one energy and gradient of it | 4 | 6.596 | 45.2 | 6.85 |
| `opt_dh` | H2 | the same optimization with B2PLYP | 1 | 509 | 1387 | 2.72 |
| `opt_dh` | H2 | the same optimization with B2PLYP | 4 | 201 | 434 | 2.15 |
| `opt_dh_evaluation` | H2 | one energy and gradient of it | 1 | 170 | 694 | 4.08 |
| `opt_dh_evaluation` | H2 | one energy and gradient of it | 4 | 67.0 | 217 | 3.23 |

- CCSD is gated twice, on the total time and per iteration, because the reference program solves other equations and takes another number of steps. The iteration's time is the total less the
  integrals and the triples, divided by the number of iterations.
- The reference program's gradient cells correlate every electron with conventional integrals, and their density is wrong, so the ratios compare the time to a gradient and
  not the same work ([Parity with the reference program](parity.md)). QuantumEngine is timed with its default frozen core and with every electron correlated.
- `g_dh` of H2 does not decide the gate. The reference program's gradient has no functional and no grid ("The reference program's double-hybrid gradient"); the part that both programs compute is `g_mp2`,
  0.9 ms, and the rest are the grid terms: one evaluation of the second derivatives of B2PLYP at 45,200 points, four contractions with the kernel and one traced gradient. The double-hybrid gradient is judged by
  `opt_dh`, which ends 3.7e-7 Ha below the reference program's energy, and by `g_dh` of water (`bench/results/correlation_gate_2026-12-22_double_hybrid.json`).
  Both time a `KohnSham` method; an input file runs the same steps on a `KohnShamWord`, which is not timed.
- Benzene in 6-31G, integrals, CCSD (15 iterations) and (T) with 15 active occupied and 45 virtual orbitals: 6.96 s at 1 thread and 2.21 s at 4, medians of seven calls, 157 and
  161 MB above the package (`bench/results/correlation_benzene_ccsd_2026-12-22.jsonl`). The reference program was not run on this case.
- `opt_mp2` runs in QuantumEngine's default set, def2-universal-jkfit, and ends 6.2e-6 Ha below the reference program's energy. The two fitting sets
  differ by 5.2e-7 Ha for H2 at 1.4 bohr. The reference program follows a gradient that is not the derivative of its energy; how much of the rest that explains is not measured.

Peak memory of one call above that of the loaded and compiled package, against the reference program's peak of the whole process. The whole QuantumEngine process, with
the Julia runtime and all compiled code, peaked at 1.05 to 1.19 GB:

| Cell | Case | Threads | QuantumEngine (MB) | Reference program (MB) |
|---|---|---|---|---|
| `drpa` | benzene | 1 | 21.4 | 51.1 |
| `drpa` | benzene | 4 | 26.0 | 202.9 |
| `bws2` | benzene | 1 | 22.0 | 51.0 |
| `bws2` | benzene | 4 | 21.6 | 190.1 |
| `bws2_pair` | benzene | 1 | 21.9 | 51.0 |
| `bws2_pair` | benzene | 4 | 23.0 | 190.1 |
| `ccsd_t_total` | water | 1 | 1.0 | 14.5 |
| `ccsd_t_total` | water | 4 | 1.4 | 13.7 |
| `ccsd_t_total` | methane | 1 | 1.8 | 10.9 |
| `ccsd_t_total` | methane | 4 | 2.3 | 11.6 |
| `opt_mp2` | H2 | 1 | 3.7 | 12.0 |
| `opt_mp2` | H2 | 4 | 3.7 | 11.6 |


## Vibrations

### The reference program's vibrations code

What the reference program at commit 8871d5f1 does, file by file, and how QuantumEngine treats each part. Line
numbers are of that commit.

| What it does | QuantumEngine |
|---|---|
| Step `h = 0.001` bohr | Not needed: the Hessian is by automatic differentiation |
| Central difference `(G(R+h) − G(R−h)) / 2h` by rows (forward with `--forward-hessian`) | Not needed (AD); `test/fd_hessian.jl` keeps a central difference as the test reference program |
| The `6N` displaced gradients run in parallel (rayon, one row per task) | Not needed (AD) |
| Each displaced SCF at `conv_tol = 1e-10`, started from the reference density | Not needed (AD) |
| Symmetrization `(H + Hᵀ)/2` | Ported; the Hessian of a generic evaluator is checked for asymmetry first |
| `--analytical-hessian` calls `src/hessian/`; `--forward-hessian` | `src/hessian/` is not ported; the flags have no counterpart |
| Masses standard atomic weights | Ported with `average_masses = true`; the default is the most abundant isotope |
| Mass weighting `H_ij / √(m_i m_j)` | Ported (`_mass_weight!`) |
| Translations, and rotations about the x, y and z axes through the center of mass | Deviates: rotations about the principal axes, so a linear molecule drops exactly one |
| Gram–Schmidt, vectors of norm below 1e-6 dropped | Deviates: the principal-axis rotations are orthogonal already; the linear test is `_islinear` |
| `P K P`, `P = I − Σ u uᵀ` | Ported (`_project!`) |
| All `3N` eigenpairs of the projected matrix, ascending (faer) | Deviates: the `3N − 6` (`3N − 5`) vibrations are the eigenpairs farthest from the rigid motions; the others are `tr_eigenvalues` |
| `ν = sign(λ) √|λ| √(E_h / (a₀² amu)) / (2π c · 100)` | Ported (`FREQ_CM1`) |
| Table labels: `|ν| < 50` is "T/R", negative is "Im"; a minimum when no mode is below −50 | Belongs to the table writer |
| Reduced mass `1 / Σ_j q_j² / m_j` | The same convention in `analyze`; the file is not compiled into the reference program (no `mod frequencies`), so the reference program reports no reduced masses |
| `P = atm × 101325` Pa | Ported |
| Modes above 1 cm⁻¹ count | Ported (`min_frequency = 1`) |
| Sackur–Tetrode translational entropy; `U_trans = 3/2 RT` | Ported |
| Rotor: linear when the smallest moment is below 1e-45 kg m², then the largest moment in the linear-rotor formula | Deviates (defect): water's moments are 1.0e-47, 2.1e-47 and 3.1e-47 kg m², so the reference program treats water as linear; QuantumEngine uses the relative test `_islinear` |
| A mode with `x = hν/kT ≥ 50` is dropped from `S_vib` and `U_vib` | Deviates: `expm1` and `log1p`, no cut (at `x = 50` a dropped term is about 1e-20 R in `S_vib` and 1e-20 RT in `U_vib`) |
| `S_elec = R ln(2S+1)`; `U = E + ZPE + U_thermal`; `H = U + RT`; `G = H − TS` | Ported |
| Moments of inertia in kg m² from the standard atomic weights | Ported (`principal_moments`, amu bohr²) |
| `dμ/dQ` by central differences along the mass-weighted mode, `δ = 0.01`, two SCFs per mode at the user's convergence from the default guess | Deviates: `dμ/dQ` from the polar tensor of the Hessian computation (`hessian` returns it, for a generic evaluator and, by the SCF route, for Hartree–Fock and Kohn–Sham) |
| Modes below 50 cm⁻¹, imaginary ones included, get intensity 0 | Deviates: every mode gets its intensity |
| `I = 974.8801 |dμ/dQ|²` km/mol | Ported with `IR_KM_PER_MOL = 974.8801118` from CODATA 2018 (1.2e-8 relative) |
| `μ = Σ Z_a R_a − tr(P r)`, origin at the coordinate origin | Ported (`SCF.dipole_moment`) |
| `run_frequency`: reference SCF, Hessian from it, frequencies, thermochemistry | Ported by `freq_from_input` in the same order |
| `run_opt_freq`: `optimize_geometry` with `grad_tol 5e-4` and the default `RedundantInternalBFGS`; stops on non-convergence | Ported by `freq_from_input` through `Geometry.optimize` |
| A final SCF at the optimized geometry | Ported by `freq_from_input` |
| IR after the Hessian and frequencies | Ported by `freq_from_input` in the same order |
| `temperature` (298.15 K), `pressure` (1 atm), `symmetry_number`/`sigma` (1) | `thermochemistry` has the same defaults (`temperature`, `P_atm`, `symmetry_number`) |
| Standard atomic weights H–Zn; a ghost (`Bq`) gets its element's mass | Deviates for ghosts: `masses` throws. The weights equal `Units.element(Z).mass_average` for H, Li, B, C, N, O, Mg, Si, S, Cl, Ca, Ti, Fe, Cu, Zn; they differ in the last digits for He, Be, F, Ne, Na, Al, P, Ar, K, Sc, V, Cr, Mn, Co, Ni (Ar: 39.948 against 39.95) |

### Speed of the analysis and the thermochemistry

Linux timing host locked at 2000 MHz, 1 thread, `bench/oracle_gate.jl measure --kernels
frequencies,thermo,hessian_total,freq_ir_total` (`bench/results/oracle_gate_vibrations_2026-12-22.json`, raw samples
included): QuantumEngine's median over 3 rounds of 10 calls in one warm process against the cached
reference program cell, the faster of its two builds. The inputs are the harness's: `frequencies` analyzes the
fixed Hessian `1/(1 + |i − j|) + 3N δ_ij`, `thermo` the frequencies `500 + 100 k` cm⁻¹. Speed-up is
reference program / QuantumEngine.

| Kernel | Case | 3N | Reference program | QuantumEngine | Speed-up |
|---|---|---|---|---|---|
| `frequencies` | water | 9 | 12.3 µs | 10.1 µs | 1.21 |
| `frequencies` | benzene | 36 | 115.5 µs | 103.1 µs | 1.12 |
| `frequencies` | tetraglycine | 93 | 977.7 µs | 859.6 µs | 1.14 |
| `thermo` | water | 9 | 3.22 µs | 0.30 µs | 10.7 |
| `thermo` | benzene | 36 | 8.96 µs | 1.23 µs | 7.3 |

The eigensolver takes most of `analyze`: on these Hessians the QL solver of `SCF`
(`symmetric_eigen!`) takes 6.2, 77 and 676 µs, LAPACK's `eigen` through LinearAlgebra 15.7, 223 and
1705 µs, so `analyze` uses the former. The reference program's thermochemistry treats water as a linear rotor
(`docs/src/parity.md`, "Known reference program defects"); its water `thermo` cell is timed and its `G` not
compared.

### Speed of the Hessian

`bench/results/oracle_gate_hessian_2026-12-22.json`, on the same machine and clock. `hessian_total` is [`hessian`](@ref QuantumEngine.Vibrations.hessian) without the polar
tensor, `freq_ir_total` the Hessian with it, the harmonic analysis and the infrared intensities. QuantumEngine's time
includes the SCF and the gradient; the reference program's `hessian_total` starts from its converged SCF. A call above 2 s is
timed once (water PBE at 1 thread, benzene), as the reference program's calls above 2 s are.

| Kernel | Case | Threads | Reference program | QuantumEngine | Speed-up | Peak memory, QuantumEngine |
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
QuantumEngine is that of the benchmark process, which holds Julia and all compiled code of the run. The reference program's is not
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


## Excited states and spectroscopy

### Speed against the reference program

Measured on the Linux gate host with its clock locked at 2000 MHz before and after, by `bench/response_gate.jl`; the samples are in `bench/results/response_gate_2026-12-22_*.json` (O2 and the Raman activities with Hartree–Fock) and `response_gate_2026-12-23_*.json`. Medians of the
time per call in ms at 1 \| 4 threads; speed-up = t_oracle / t_QuantumEngine. The states are timed from a converged self-consistent field, once with the default iteration and once with the dense matrix, as
the reference program does it; the polarizability from the geometry; the Raman activities from the geometry and the normal modes.

| Molecule | Method | Work | Solver | QuantumEngine | Reference program | Speed-up |
|---|---|---|---|---|---|---|
| water | LDA/STO-3G | 10 TDA states | default | 53.7 \| 19.1 | 211 \| 85.9 | 3.93 \| 4.49 |
| water | LDA/STO-3G | 10 TDA states | dense | 53.7 \| 19.3 | 211 \| 85.9 | 3.92 \| 4.45 |
| water | LDA/STO-3G | 10 states of the full response | default | 53.8 \| 19.4 | 210 \| 78.1 | 3.91 \| 4.01 |
| water | LDA/STO-3G | 10 states of the full response | dense | 53.8 \| 19.4 | 210 \| 78.1 | 3.91 \| 4.02 |
| water | PBE0/6-31G | 10 TDA states | default | 396 \| 137 | 1344 \| 399 | 3.39 \| 2.91 |
| water | PBE0/6-31G | 10 TDA states | dense | 373 \| 129 | 1344 \| 399 | 3.61 \| 3.10 |
| water | PBE0/6-31G | 10 TDA triplets | default | 423 \| 147 | 592 \| 186 | 1.40 \| 1.27 |
| water | PBE0/6-31G | 10 TDA triplets | dense | 400 \| 138 | 592 \| 186 | 1.48 \| 1.35 |
| water | HF/6-31G | polarizability | – | 5.44 \| 2.97 | 6775 \| 1769 | 1245 \| 595 |
| water | PBE/6-31G | polarizability | – | 749 \| 260 | 19093 \| 4894 | 25.5 \| 18.9 |
| O2 | HF/6-31G | 10 spin-flip states | default | 12.7 \| 10.1 | 2469 \| 645 | 194 \| 63.9 |
| O2 | HF/6-31G | 10 spin-flip states | dense | 6.23 \| 4.02 | 2469 \| 645 | 396 \| 160 |
| O2 | HF/6-31G | 10 TDA states | default | 17.2 \| 14.6 | 4900 \| 1354 | 285 \| 92.5 |
| O2 | HF/6-31G | 10 TDA states | dense | 14.8 \| 10.8 | 4900 \| 1354 | 331 \| 125 |
| benzene | PBE0/STO-3G | 10 TDA states | default | 7345 \| 2495 | 271597 \| 69001 | 37.0 \| 27.7 |
| benzene | PBE0/STO-3G | 10 TDA states | dense | 27282 \| 9173 | 271597 \| 69001 | 9.96 \| 7.52 |
| water | HF/STO-3G | Raman activities | – | 11.8 \| 6.64 | 14563 \| 3913 | 1239 \| 589 |
| water | PBE/6-31G | Raman activities | – | 1928 \| 631 | 116071 \| 29284 | 60.2 \| 46.4 |

The reference program's triplets hold no exchange-correlation kernel, so its row is the time of a smaller problem: without the kernel ours take 2.5 ms (default) and 1.7 ms (dense) at one thread. Its O2 states hold neither
exchange nor the coupling of the spins, and its Raman activities and polarizability come from finite differences.

### The reference program's excited-state and response code

What the reference program at commit 8871d5f1 does, and how QuantumEngine treats each part: "same", "differs", or "defect" (a row under
"Known reference program defects" in [Parity with the reference program](parity.md)). Line numbers are of that commit.

| What it does | QuantumEngine |
|---|---|
| Spin-flip TDA from the α occupied to the β virtual orbitals with exchange `c_x (ij\|ab)`, 0.5 for a functional without exchange; full diagonalization | Same matrix; iterative by default |
| ⟨S²⟩ of a spin-flip state from its amplitudes, open orbitals of α and β matched by index | Defect: the overlap of the α and β orbitals is missing, so their arbitrary signs enter |
| Open-shell TDA: `Δε + (ia\|jb)` within each spin | Defect: no coupling of the spins, no exchange, no kernel, and every oscillator strength is 0.01 |
| Closed-shell singlets: `A = Δε + 2(ia\|jb) − c_x (ij\|ab) + 2K_xc`; for `rpa` the matrix `B` is `A` without `Δε` | TDA same for LDA; `B` is a defect: its exchange integral is `(ib\|ja)` |
| `rpa`: the product `(A − B)(A + B)`, which is not symmetric, goes to a symmetric eigensolver; negative squares are dropped | Defect |
| The kernel holds the second density derivative only, on 50 × 110 points per atom | Same for LDA on the SCF grid; defect for a gradient-dependent functional |
| Rotatory strength with the magnetic factor `−1/(2c)`, in atomic units under a cgs heading | Defect in sign and unit: "tda: rotatory definition" derives both from the operators |
| Triplets: `Δε − c_x (ij\|ab)` | Defect for a functional: no kernel |
| `run tddft` with Hartree–Fock hands the solver a functional of ID 0 | Differs: CIS is a case of its own |
| `run_mode spectroscopy` with Hartree–Fock takes the LDA kernel and no exchange | Defect |
| Polarizability from dipoles of six SCFs at ±0.001 a.u. | Differs: from the response equations |
| Two polarizabilities per mode at ±0.01 along the mass-weighted mode; `45 α'² + 7 γ'²`; modes below 50 cm⁻¹ get 0 | Same formula; analytic derivatives, every mode |
| Uncoupled response | Not called by the polarizability or Raman code |
| Natural transition orbitals of the five largest singular values, overlap on a small grid, labels by thresholds | Same decomposition, all pairs |
| Spectra: Gaussians of width 15 nm from 200 to 800 nm at 601 points, 1239.84 eV nm; CSV files | Same files |

### Captured excited states and response properties

`[case.<name>]` in `test/oracle/references.toml`; all at `bench/oracle_cases/water.xyz` or the O2 triplet, SCF converged to 1e-10.

| Case | Quantity | Captured |
|---|---|---|
| `water_tda_lda_sto3g` | TDA singlets (Ha), first three | 0.422453, 0.507056, 0.519666 |
| `water_rpa_lda_sto3g` | "Full" response (Ha), first three | 0.419701, 0.506515, 0.526978: the third lies above TDA, which the right equations exclude; defect |
| `water_tda_pbe0_631g` | TDA singlets (Ha), first three | 0.302183, 0.379113, 0.384587; defect |
| `o2_sf_631g` | Spin-flip energies (eV), first four | 0.4554, 1.9674, 1.9674, 3.3516; ⟨S²⟩ is a defect |
| `water_pbe_631g_spectroscopy` | Polarizability, diagonal (a.u.) | 6.9832, 1.5411, 4.9456 |
| `water_pbe_631g_spectroscopy` | Raman activities (Å⁴/amu) | 14.4973, 83.1690, 43.0507 |

`run tddft` with `method rhf` stops: the exchange–correlation library refuses the functional of ID 0, exit code 101. The program
has no input for CIS that gives CIS values.

The `tddft`, `polarizability` and `raman` cells in `bench/results/oracle_cache/` hold the same quantities in full precision, also
for benzene (PBE0/STO-3G) and for water in RHF: polarizability 6.638699, 1.395080, 4.401905 (6-31G); Raman activities 9.277478,
47.799732, 21.550902 at the RHF/STO-3G minimum. The `tda` cell of O2 shows the open-shell defect: 0.01 for each strength.

## Solvation

### Speed

Linux timing host locked at 2000 MHz, `bench/oracle_gate.jl measure --kernels
scf_pcm,pcm_setup,pcm_first,pcm_iter,g_pcm,sasa,cds_gradient`
(`bench/results/oracle_gate_scf_measure_2026-12-22_solvation.json`, raw samples included): QuantumEngine's median
over 3 rounds of 10 calls in one warm process against the cached reference program cell, the faster of its two builds.
Speed-up is reference program / QuantumEngine; the reference program's `pcm_first` and `g_pcm` of benzene and its `hessian_total` are one sample each. Hard cavity, 110 points per sphere, HF/6-31G; `sasa` and `cds_gradient` run on
one thread.

| Kernel | Case | Reference program, 1 thread | QuantumEngine | Speed-up | Reference program, 4 threads | QuantumEngine | Speed-up |
|---|---|---|---|---|---|---|---|
| `scf_pcm`, a whole SCF | water | 1.129 s | 7.54 ms | 150 | 436 ms | 3.76 ms | 116 |
| `pcm_setup`, cavity and factorization | water | 0.962 ms | 0.281 ms | 3.4 | 0.959 ms | 0.262 ms | 3.7 |
| | benzene | 7.66 ms | 1.92 ms | 4.0 | 5.19 ms | 1.73 ms | 3.0 |
| `pcm_first`, integrals and first charges | water | 91.1 ms | 3.12 ms | 29 | 91.0 ms | 1.18 ms | 77 |
| | benzene | 5.40 s | 153 ms | 35 | 5.42 s | 41.3 ms | 131 |
| `pcm_iter`, charges and matrix of one iteration | water | 61.9 µs | 30.5 µs | 2.0 | 59.7 µs | 29.6 µs | 2.0 |
| | benzene | 4.12 ms | 0.421 ms | 9.8 | 4.16 ms | 0.203 ms | 21 |
| `g_pcm`, gradient | water | 1.498 s | 7.76 ms | 193 | 376 ms | 3.04 ms | 124 |
| | benzene | 128.5 s | 358 ms | 359 | 32.8 s | 106 ms | 311 |
| `sasa`, exposed areas | water | 1.60 µs | 1.24 µs | 1.30 | | | |
| | benzene | 12.1 µs | 6.92 µs | 1.75 | | | |
| `cds_gradient`, area gradient | water | 31.0 µs | 23.7 µs | 1.31 | | | |
| | benzene | 912 µs | 182 µs | 5.0 | | | |
| `hessian_total`, SCF, gradient and Hessian | water, STO-3G | 31.95 s | 37.8 ms | 846 | 8.22 s | 27.4 ms | 300 |

The `sasa` and `cds_gradient` cells are in `bench/results/oracle_gate_scf_measure_2026-12-23_smd_areas.json`, and the `hessian_total` cell
is in `bench/results/oracle_gate_scf_measure_2026-12-23_solvated_hessian.json`. The reference program's `hessian_total` starts from a
converged SCF and is that of central differences of solvated gradients; QuantumEngine's holds its own SCF.

The two `cds_gradient` arms do not compute the same number: the reference program differentiates the hard areas numerically and
gets 0 ("Known reference program defects" in [Parity with the reference program](parity.md)), QuantumEngine differentiates the smooth areas
analytically.

`pcm_first`, `pcm_iter` and `g_pcm` of the code that computes the integrals of several densities in
one pass are in `bench/results/oracle_gate_scf_measure_2026-12-22_solvation_stacks.json`: `g_pcm` of benzene takes 356 and 103 ms
at 1 and 4 threads.

### The reference program's solvation code

What the reference program at commit 8871d5f1 does, and how QuantumEngine treats each part: "same", "differs", or
"defect" (a row under "Known reference program defects" in [Parity with the reference program](parity.md)). Line numbers are of
that commit.

| What it does | QuantumEngine |
|---|---|
| Defaults: ε 78.39, van der Waals spheres times 1.2, 110 points per sphere | Same |
| Lebedev orders 6, 14, 26, 50, 110, 302; any other number means 110 | Differs: every order of `DFT.lebedev_orders`, and an error for another number |
| Radii: Bondi times the scale, `(Bondi + 1.4 Å)` times the scale (`sas`), or the SMD radii (`smd`) | Same |
| Radii of H to Ca; 1.50 Å for every heavier element, Zn and Cu included | Differs: Bondi's 1.39 and 1.40 Å for Zn and Cu, and an error for an element without a radius |
| A point is dropped when it lies inside another sphere by more than 1e-8 bohr² in the squared distance | Same for the hard cavity; a smooth cavity is an option |
| Area `w r²` | Same |
| `A_ii = 1.07 √(4π/a_i)`, `A_ij = 1/r_ij`; `B = −(1 − 1/ε) A⁻¹` by inversion, with a panic for a singular `A` | Same matrix, factorized instead of inverted; a singular `A` is an error |
| The integrals of every point as a full matrix per point, one thread, no use of the symmetry | Differs: packed matrices, or blocks when they do not fit the memory limit |
| Charges `q = B V` of the potential of nuclei and electrons at the points; energy ½ q·V | Same |
| Fock contribution `Σ_i q_i ⟨μ|−1/|r − s_i||ν⟩` | Same |
| Gradient at fixed charges, points moving with their atoms; no term for points that appear or vanish | Same for the hard cavity |
| One update of the charges per iteration from the total density; the same matrix is added to both spins | Same |
| Frequencies in solvent: central differences of solvated gradients | Differs: analytic second derivatives of the same energy |
| 19 solvents. The surface tension is stored as `x · 14.3932` with x in mN/m, as cal mol⁻¹ Å⁻² | Defect: 1 mN/m is 1.43932 cal mol⁻¹ Å⁻² (10⁻²³ J Å⁻² · 6.02214·10²³ mol⁻¹ / 4.184 J cal⁻¹), so every stored value is ten times too large (water 1036.17 against 103.62) |
| SMD radii per element, without the dependence of O on the solvent's acidity | Differs: the radii of M Table 3 and eq 16, those of the reference program in water |
| Surface areas on the SMD Coulomb radii plus 0.4 Å, with the hard cut | Differs: Bondi's radii plus 0.4 Å (M p. 6382), smooth areas; `surface_areas` gives the reference program's numbers on its radii |
| Surface tension per element from a linear table without a source and without the pair terms of the published model; the stored solvent tension divided by 100 | Defect; QuantumEngine has the published parameters |
| Gradient of the surface term by central differences (1e-4 bohr) of hard-cut areas | Defect: the areas are constant between jumps, so the differences see only points that cross a surface; QuantumEngine differentiates smooth areas and the surface tensions |
| The SMD surface term is added to the total energy after the SCF; the `SCF converged` line does not hold it | The captured converged energy is compared, the total is a defect |
| Report: `Solv Energy:` for C-PCM, the SMD table for SMD | Same layout, with ψ and `σ_M` added |

### Captured solvation runs

Water at `bench/oracle_cases/water.xyz` in 6-31G, ε = 78.39, 110 points per sphere unless stated (`[case.<name>]` in
`test/oracle/references.toml`). `Solvation` is ½ q·V.

| Case | Total energy (Ha) | Solvation (Ha) |
|---|---|---|
| `water_rhf_631g_pcm_1e10` | −75.997445075059 | −0.014617390969 |
| `water_rhf_631g_pcm302_1e10` (302 points, radii times 1.1) | −76.001236134978 | −0.019059908309 |
| `oh_uhf_631g_pcm_1e10` | −75.371619965816 | −0.009317036919 |
| `water_pbe_631g_pcm_1e10` | −76.309816563178 | −0.012869111769 |
| `water_rhf_631g_smd_1e10` (without its surface term, 9.577e-5) | −76.006347346936 | −0.02523889 |

`water_rhf_sto3g_pcm_freq` gives 2167.1555, 4136.7131 and 4374.5265 cm⁻¹, against 2175.9902, 4141.0987 and 4391.0278 in the gas
phase. In the same hard cavity and with the reference program's average atomic masses QuantumEngine gives
2167.1570, 4136.7125 and 4374.5299 cm⁻¹, 0.002, −0.001 and 0.003 cm⁻¹ from the reference program (item "solvation freq: input"). In the gas phase, at the same geometry and with the same masses, it gives 6.1, 1.5 and 0.4 cm⁻¹ less than
the capture, and central differences of its own gradient (0.001 bohr) agree with its analytic Hessian to 4e-7
Ha/bohr². `[gradient.water_rhf_631g_pcm]` and `[gradient.oh_uhf_631g_pcm]` hold the solvent's part as `solvation_gradient`
(`solvation` names the model).


## Real-space analysis

### Speed against the reference program

QuantumEngine against the reference program's cached times on the Linux timing host (`bench/oracle_gate.jl measure`), clock held at 2000 MHz and
verified before and after. The QuantumEngine arm runs in a warm process per thread count, 3 rounds of 10 calls; a time is the median of
the calls, and the reference program's is the faster of its release and native builds. Speed-up is the reference program's time divided by QuantumEngine's.
Water is in RHF/6-31G at 0.15 bohr, benzene and the water dimer in RHF/STO-3G at 0.30 bohr. The raw samples are in `bench/results/`:
`oracle_gate_scf_measure_2026-12-22_analysis.json`, `oracle_gate_qtaim_elf_nci_2026-12-22.json`, `oracle_gate_dual_aimqb_2026-12-22.json` and
`oracle_gate_igmh_2026-12-23.json`, timed at the tags `archive/qe13-cells-timed-final`, `archive/qe13-qtaim-elf-nci-timed`,
`archive/qe13-dual-aimqb-timed` and `archive/qe13-igmh-timed`.

| Kernel | Case | QuantumEngine, 1 and 4 threads (ms) | Reference program, 1 and 4 threads (ms) | Speed-up |
|:-------|:-----|------------------------------------:|-----------------------------:|---------:|
| `density_grid` | water | 83.5, 21.7 | 610, 154 | 7.3, 7.1 |
| `density_grid` | benzene | 72.0, 19.6 | 774, 198 | 10.8, 10.1 |
| `cube_total` | water | 23.4, 11.2 | 116, 115 | 5.0, 10.3 |
| `cube_total` | benzene | 49.0, 17.9 | 335, 335 | 6.8, 18.8 |
| `qtaim_total`, `:near_grid` | water | 807, 239 | 14055, 3825 | 17.4, 16.0 |
| `qtaim_total`, `:near_grid` | benzene | 420, 135 | 15629, 4186 | 37.2, 31.0 |
| `qtaim_total`, `:grid_bader` | water | 366, 113 | 14055, 3825 | 38.5, 33.9 |
| `qtaim_total`, `:grid_bader` | benzene | 325, 104 | 15629, 4186 | 48.1, 40.4 |
| `aimqb_total`, `:near_grid` | water | 811, 240 | 28029, 7659 | 34.6, 31.9 |
| `aimqb_total`, `:near_grid` | benzene | 422, 140 | 31449, 8401 | 74.4, 60.0 |
| `aimqb_total`, `:grid_bader` | water | 368, 113 | 28029, 7659 | 76.2, 67.9 |
| `aimqb_total`, `:grid_bader` | benzene | 325, 106 | 31449, 8401 | 96.6, 79.4 |
| `elf_total` | water | 267, 123 | 901, 271 | 3.4, 2.2 |
| `elf_total` | benzene | 163, 69.8 | 1085, 292 | 6.6, 4.2 |
| `nci_total` | water | 508, 367 | 14372, 3634 | 28.3, 9.9 |
| `nci_total` | benzene | 291, 166 | 16501, 4196 | 56.7, 25.3 |
| `nci_total` | water dimer | 125, 85.4 | 3740, 957 | 30.0, 11.2 |
| `igmh_total` | water | 756, 259 | 6453, 1924 | 8.5, 7.4 |
| `igmh_total` | benzene | 499, 173 | 7573, 2173 | 15.2, 12.6 |
| `igmh_total` | water dimer | 216, 74.3 | 1890, 608 | 8.7, 8.2 |
| `dual_total` | water | 62.0, 40.5 | 202, 113 | 3.3, 2.8 |
| `dual_total` | benzene | 311, 150 | 1279, 495 | 4.1, 3.3 |
| `homa` | benzene, 1 thread | 0.00254 | 0.00603 | 2.4 |

`cube_total` is the density on 40³ points with its cube file, and `density_grid` the density on the grid of the topology analysis. `qtaim_total` is
`analyze_density`, and `aimqb_total` also writes the four report files; the reference program's `aimqb` runs the analysis twice. `elf_total`, `nci_total`,
`dual_total` and `igmh_total` write one, three, three and four files on both sides. The values of `igmh_total` differ by definition ([Parity with the reference program](parity.md)):
the reference program takes the other sign and one exponential per free atom, and QuantumEngine all second derivatives and every pair index.

A grid point takes 8 bytes for each quantity in Float64 and 4 for the label of its basin. Benzene in STO-3G at 0.30 bohr has about 10⁵ points, less than 1 MB for
the density. The grid of a molecule of 100 atoms in a box of 40 × 40 × 40 bohr at 0.15 bohr has 1.9·10⁷ points: 152 MB for the density and 76 MB for the labels.
The overlaps of the atomic orbitals over the basins, from which `delocalization_indices` starts, take `10 natoms nao²` values: 500 MB for 100 atoms with
250 AOs. `analysis_from_input` refuses a grid or overlaps above `memory_limit_bytes` before the calculation starts.
The points are evaluated in blocks, so the atomic orbitals of the whole grid are never in memory.

Memory on benzene, in MiB, at 1 and 4 threads. The reference program's value is the peak of its whole process:

| Kernel | Allocated by one call | Growth over three calls | Reference program |
|:-------|----------------------:|------------------------:|-------:|
| `elf_total` | 12.0, 15.8 | 28.0, 1.3 | 18, 24 |
| `nci_total` | 8.9, 11.5 | 10.3, 5.8 | 16, 16 |
| `qtaim_total`, `:near_grid` | 17.9, 31.4 | 13.9, 17.4 | 24, 24 |
| `aimqb_total`, `:near_grid` | 19.5, 33.0 | 11.1, 48.8 | 25, 26 |
| `dual_total` | 7.0, 7.7 | 19.5, 22.0 | 33, 31 |
| `igmh_total` | 6.5, 12.4 | 6.2, 14.4 | 13, 16 |

One call of `aimqb_total` adds at most 8.5 MiB to a session that has run the kernel on H2 only, counted as in [the correlation cells](correlation.md), against 26 MiB of
the reference program; three calls in a row without a garbage collection between them can hold 49 MiB at 4 threads.

### The reference program's analysis code

What the reference program at commit 8871d5f1 does, and how QuantumEngine treats each part: "same", "differs", or
"defect" (a row under "Known reference program defects" in [Parity with the reference program](parity.md)). Line numbers are of
that commit.

| Reference program code | What it does | QuantumEngine |
|---|---|---|
| | Density at points; the GPU only when asked for | Same values, evaluated in blocks |
| | Grid from the smallest coordinate minus 4.5 bohr, `⌈extent/h⌉` points per axis, x slowest | Same |
| | Basins: each point climbs to its highest neighbor of 26, without dividing by the distance, and the end belongs to the nearest atom; points with ρ < 1e-6 are left out | Defect: equivalent atoms get different charges, and on a coarse grid an atom may get no point; the near-grid method is the default, and the reference program's rule stays as `method = :grid_bader` |
| | Populations, volumes (all, ρ ≥ 0.001, ρ ≥ 0.002), dipoles, traceless quadrupoles, entropy; energy `−∫G` with the exact orbital kinetic energy density | Same sums; the populations of the default partition are corrected for the error of the sum next to a nucleus (below) |
| | `δ(A, B) = tr(P S_A P S_B)`, `λ(A) = ½ δ(A, A)` from the points with ρ > 1e-5, one in `n/200000` above 500,000 points | Same for a closed shell with every point, except `λ` of the default partition, which follows from the corrected population (below); defect for an open shell (the total density is used) |
| | Lagrangian `−¼ ∫∇²ρ` with the Laplacian by differences on the grid | Differs: `basin_lagrangian`, the flux of the analytic `∇ρ` through the faces between the basins |
| | Charge `Z − N(A)`; the net charge is printed as if the molecule were neutral | Differs: the molecule's charge is reported |
| | Seeds: every inner point with ρ ≥ 1e-4 and `|∇ρ|² < 0.05`, and the midpoints of all pairs | Differs: the local minima of `|∇ρ|`, the nuclei and the midpoints first |
| | Newton's method, 50 iterations, given up at a step above 0.5 bohr; Hessian by differences of the gradient (1e-4 bohr) | Differs: step length limited to 0.3 bohr, analytic Hessian |
| | Points closer than 0.01 bohr are one; sorted by falling density | Same distance; differs in the order: by kind (attractors, bond, ring and cage points), then by x, y and z |
| | Bond paths: steps of 0.07 bohr along `∇ρ`, at most 120, ending within 0.35 bohr of a nucleus; one path per seed that reaches a bond point | Differs: the midpoint rule with the same step and radius; a nucleus ends a path only when the path points toward it, and a path that turns back stops; one path per bond point |
| | Kinetic energy density of a critical point by Abramov's approximation, negative at a nucleus | Differs: the exact one; the approximation is kept as `G_abramov` |
| | Interaction energies `E_HB = −½V` and `E_NCI = −0.429 V` for every critical point; we could open no source for the second factor | Differs: `E_HB = ½V`, negative for an attraction, for bond points only; `E_NCI` is not ported |
| | Bond order `exp(1.8 (ρ − 0.25))`, without a source | Not ported |
| | Poincaré–Hopf sum with every nucleus counted as an attractor | Same count from the points found |
| | The `.ext`, `.int`, `.sum` and `.sumviz` reports; `aimqb` runs the whole analysis twice | Same layouts from one analysis, with a line for the dispersion energy in the `.sum` of an input that asks for it; the differences in content are rows of [Parity with the reference program](parity.md) |
| | Cube file: `{:5} {:12.6}` header, values `{:13.5e} `, six per line, a line break after each z run | Same bytes in the header |
| | ELF, 0 for ρ < 1e-10 and for D_h < 1e-12 (ρ below about 3.4e-8), times `1 − exp(−(ρ/0.002)²)`; the closed-shell formula on the one density matrix given, also for an open shell | Differs: 0 for ρ < 1e-10 only; one field per spin for an open shell; the damping is an option. Same formula for a closed shell |
| | "Basins" as fixed spheres and distance rules | Not ported: basins from the partition of the ELF field |
| | Reduced gradient and sign(λ₂)ρ with gradient and Hessian by differences of ρ (1e-4 bohr) | Same definitions, analytic derivatives |
| | Classes below −0.01, within ±0.01 and above 0.01 of sign(λ₂)ρ | Same |
| | Free atoms as one exponential of norm 1 for every element | Defect: a carbon atom weighs as much as a hydrogen; QuantumEngine takes the atomic SCF densities |
| | λ₂ from the three diagonal second differences alone | Defect: the off-diagonal elements are missing |
| | Fragments: atoms closer than 3.8 bohr (2.01 Å) are connected | Defect: a hydrogen bond shorter than that joins two molecules. The S22 water dimer (H···O 1.95 Å) is one fragment, so its `δg_inter` is 0 |
| | Integrals of `δg` by atom pair | Defect: the search for the pair leaves its inner loop only, so every pair holds the last pair's integral |
| | `|φ_LUMO|² − |φ_HOMO|²` at the fixed spacing 0.20 bohr, and Mulliken-type atomic indices, from one orbital each | Same for nondegenerate orbitals; differs for a degenerate level, which is averaged |
| | HOMA with CC, CN, CO and NN parameters and its EN and GEO parts, for the bonds given; the result is the last ring's | Same formulas, with CS and NO, one result per ring |

### Captured analyses

`aimqb` on RHF densities (`[case.<name>]` in `test/oracle/references.toml`; the four report files are in `test/oracle/captured/`). Every
Poincaré–Hopf sum is 1.

| Case | Spacing (bohr) | Attractors, bond, ring points | Integrated electrons | Seen |
|---|---|---|---|---|
| `water_rhf_631g_aimqb` | 0.15 | 3, 2, 0 | 10.0192 of 10 | O–H ρ 0.348857, ∇²ρ −1.672923; the two equivalent H hold 0.5361 and 0.5485 electrons |
| `benzene_rhf_sto3g_aimqb` | 0.30 | 12, 12, 1 | 44.0689 of 42 | ring point ρ 0.023667; the six equivalent C hold 5.84 to 6.95 electrons |
| `water_dimer_rhf_sto3g_aimqb` | 0.30 | 6, 5, 0 | 19.6414 of 20 | H···O ρ 0.022754, ∇²ρ 0.105995; three of the four H get no grid point at all |

A uniform grid does not resolve the density next to a nucleus. `basin_properties` and `elf_basins` therefore add to the basin
that holds a nucleus the exact integral minus the grid sum of `ρ_atom(r) exp(−(r/1.5)⁴)`, with `ρ_atom` the density of the spherical free
atom in the same basis and `r` in bohr. This correction is QuantumEngine's own. The error of the total number of electrons in RHF/6-31G, in a box with a
margin of 10 bohr:

| Molecule | raw, 0.15 bohr | 0.10 | 0.07 | corrected, 0.15 bohr | 0.10 | 0.07 | outside the default box |
|---|---|---|---|---|---|---|---|
| HCl | −0.6648 | 2.0814 | 0.1549 | 0.0005 | −0.0006 | −0.0000 | 0.008 |
| H2S | −0.3815 | 0.5402 | 0.1362 | 0.0008 | −0.0003 | −0.0001 | 0.013 |
| NaH | −0.2031 | 0.3831 | 0.0291 | −0.0002 | −0.0002 | −0.0002 | 0.043 |
| water | −0.0446 | 0.0218 | 0.0028 | 0.0003 | −0.0001 | −0.0000 | 0.0001 |
| N2 | −0.0983 | 0.0787 | 0.0047 | 0.0003 | −0.0002 | −0.0000 | 0.001 |

The last column is another loss: the electrons outside a box with the default margin of 4.5 bohr (at 0.07 bohr), which the correction does not
restore. A larger `margin` of `cube_grid` does. For diffuse atoms it is not small: 0.34 electrons of Na2 and 0.66 of K2 (RHF/6-31G). Above 0.05 electrons `basin_properties`
and `elf_basins` write a warning with the missing number, because the populations of the outer atoms are then lower bounds. The size of a raw error also depends on where the nucleus lies between the points: in the default box
HCl has 8.62 electrons too many at 0.15 bohr. With 1.0 and 2.0 bohr instead of 1.5 every population is the same within 3e-5.

What remains in a charge is the border between the basins, which follows the cells of the grid. Between the three spacings the corrected
populations of HCl, H2S, NaH and water change by up to 0.016 electrons with a margin of 10 bohr, and by up to 0.021 in the default box. Those of N2, 7.000 for
each atom by symmetry, change more. In the default box the two atoms have 6.870 and 7.128 at 0.15 bohr, 7.026 and 6.973 at 0.10, and 7.058 and 6.941
at 0.07; with a margin of 10 bohr 6.975 and 7.025, 7.027 and 6.973, and 6.975 and 7.025. The N2 difference is
explained by the place of the bond midpoint alone: a distance `d` from the middle between two planes of grid points
moves `d ∫ρ dA` electrons, with 2.08 electrons per bohr for the integral over the dividing plane, and this holds within 2e-4 at all
three spacings. Midway both atoms have 7.000, and with the midpoint on a plane of points 6.84 and 7.16 at 0.15 bohr, 6.90 and 7.10 at 0.10, and 6.93 and
7.07 at 0.07. So this error is bounded by a constant times the spacing, but need not fall from one spacing to the next. A charge has
this uncertainty, up to about one electron times the spacing in bohr for a bond like that of N2, and more digits than that mean nothing.

`delocalization_indices` takes `δ(A, B) = 2 Σ_σ tr(P_σ S_A P_σ S_B)` from the sums over the grid for every partition. The formula of `λ` depends on the partition:

- `:near_grid`, the default: `λ(A) = N(A) − ½ Σ_{B≠A} δ(A, B)`, with the corrected populations `N(A)` of `basin_properties`, which the caller passes. This is an
  identity for a density of one determinant (Hartree–Fock and Kohn–Sham, both spins summed). Fractional occupations, as with smearing, are
  refused.
- `:grid_bader`, the reference program's partition, and any other with `raw = true`: `λ(A) = Σ_σ tr(P_σ S_A P_σ S_A)`, the reference program's formula for a closed shell.

The raw `λ` is quadratic in the overlap of the basin, so the error next to a nucleus is larger in it than in a population. RHF/6-31G, `:near_grid`, default box, at
0.15 / 0.10 / 0.07 bohr:

| | HCl, Cl | H2S, S |
|---|---|---|
| `λ`, from the corrected population | 16.63 / 16.64 / 16.65 | 14.78 / 14.78 / 14.77 |
| `λ`, raw | 71.52 / 22.97 / 16.56 | 25.78 / 15.99 / 14.69 |
| `δ` with one H | 1.053 / 1.052 / 1.045 | 1.094 / 1.094 / 1.094 |
| raw `λ(A) + ½ Σ δ(A, B)` | 72.05 / 23.49 / 17.08 | 26.88 / 17.09 / 15.78 |
| population, raw | 25.79 / 19.24 / 17.13 | 18.96 / 16.41 / 15.83 |
| population, corrected | 17.16 / 17.16 / 17.17 | 15.88 / 15.87 / 15.87 |

The raw `λ` of a third-row atom is not usable at these spacings; `δ` of these bonds changes by up to 0.01. On the grid the raw `λ(A) + ½ Σ δ(A, B)` is
`Σ_σ tr(P_σ S_A P_σ Σ_B S_B)`. That is the raw population only where the sum `Σ_B S_B` is close to the overlap of the AOs: within 1e-3 for the H atoms, but up to
46 electrons away for Cl and S. For O in water the raw `λ` is 8.30, 8.34 and 8.26.

The Lagrangian of a basin whose surface has zero flux of `∇ρ` is 0. For O in water (RHF/6-31G, the geometry of `water_rhf_631g_aimqb`) the flux
gives, in atomic units:

| Spacing (bohr) | 0.20 | 0.15 | 0.10 | 0.075 |
|---|---|---|---|---|
| `:near_grid`, the default | −0.0252 | −0.0150 | −0.0131 | −0.0082 |
| `:grid_bader`, the reference program's partition | 0.1033 | 0.1113 | 0.1185 | 0.1094 |

With the reference program's partition it stays at about 0.11 at every spacing, a second and independent sign that this partition
is biased, while that of the default falls from 0.025 to 0.008.

At 0.30 bohr only sums over all basins are compared with the reference program, and these do not depend on the partition. The items "basins: oracle" (water, 0.15 bohr)
and "basins: brute force" test the ascent. The critical points do not depend on the grid.
`water_rhf_631g_cube` stores the header and every 97th value of the 40³ density cube.

The cells in `bench/results/oracle_cache/` hold the full-precision results of each kernel: critical points, populations, `λ`, `δ`, NCI
classes, condensed Fukui indices, and ELF, NCI, IGMH and orbital densities at 50 grid points. Water has no point in the NCI
window; the dimer has 16, all attractive, and benzene 114, all repulsive.

## Dispersion

### Speed

Whole calls, a workspace of their own included, with the parameters of PBE, against the faster of the two builds of the reference program. The kernel runs on the calling thread; the reference program uses its threads.
Linux gate host, clock locked at 2000 MHz, medians of 30 calls in 3 rounds (`bench/results/oracle_gate_scf_measure_2026-12-22_d3.json`).

| Kernel | Case | Threads | QuantumEngine (µs) | Reference program (µs) | Speed-up |
|---|---|---|---|---|---|
| `d3_energy` | benzene | 1 | 5.1 | 23.0 | 4.48 |
| `d3_energy` | benzene | 4 | 5.3 | 16.9 | 3.16 |
| `d3_energy` | tetraglycine | 1 | 23.7 | 105.8 | 4.46 |
| `d3_energy` | tetraglycine | 4 | 23.9 | 41.7 | 1.74 |
| `d3_gradient` | benzene | 1 | 8.2 | 27.8 | 3.35 |
| `d3_gradient` | benzene | 4 | 8.3 | 19.7 | 2.37 |
| `d3_gradient` | tetraglycine | 1 | 42.6 | 125.7 | 2.95 |
| `d3_gradient` | tetraglycine | 4 | 43.3 | 57.0 | 1.31 |

The `C6` table is contracted with the weights of each atom once per element of the molecule, which leaves one product of two short vectors per pair.

### The reference program's dispersion code

What the reference program at commit 8871d5f1 does. Line numbers are of that commit. No value it computes is a reference.

| Reference program code | What it does | The published method |
|---|---|---|
| | Counts neighbors with `1/(1 + exp(16 (r/R − 1)))` | `1/(1 + exp(−16 (R/r − 1)))` |
| | Covalent radii without the factor 4/3 (C 1.32 bohr), and 1.50 for every element not listed | The factor 4/3 is part of the radius (C 1.89 bohr); without it a bonded neighbor counts as a fraction of one |
| | 18 reference `C6` values, for pairs of H, C, N, O and F | Other values, for all pairs of elements and up to five coordination numbers per atom |
| | `C6 = 10` for every other pair | |
| | Numbers from 1.0 to 2.5 in the place of `√Q` (C 1.6), and 2.0 for every element not listed | `√Q` from the element's `⟨r⁴⟩/⟨r²⟩` (C 3.10) |
| | B3LYP with `s8 = 1.7030` and `a2 = 4.4859`; SCAN with rounded values; an unknown functional gets `s8 = 0`, `a1 = 0.4`, `a2 = 3` without a message | B3LYP: `s8 = 1.9889`, `a2 = 4.4211` |
| | `dispersion true` prints the energy (`Disp Energy:`) and does not add it to the total; B3LYP's parameters for every method but PBE, PBE0 and SCAN | |
| | The optimizer adds the energy and its gradient with PBE's parameters, whatever the functional | |
| | `vdw_kernel d3bj`, `d3`, `d2` and `b97x-d` add the same energy to the SCF energy, with the word itself as the name of the functional, so with the parameters of an unknown one | |

The reference program has no charges fitted to the electrostatic potential by the CHELPG or RESP method; its has the fit that `OracleDDAPC` ports
([Self-consistent field](scf.md)).

## Dynamics

### Speed against the reference program

QuantumEngine against the reference program's cached times on the Linux timing host (`bench/oracle_gate.jl measure`, raw samples in
`bench/results/oracle_gate_dynamics_2026-12-22.json`), clock held at 2000 MHz and verified before and after. The QuantumEngine
arm runs in a warm process per thread count, 3 rounds of 10 calls; a time is the median of the calls, and the reference program's is the faster
of its release and native builds. Speed-up is the reference program's time divided by QuantumEngine's. Timed at commit 1a5174936 (the record
names a snapshot of it that adds only the job's script), except the `md_total` rows: the record of H2 is
`bench/results/oracle_gate_md_total_h2_small_work_2026-12-22.json`, timed at the tag `archive/qe07b-small-cells`, that of water
`bench/results/oracle_gate_md_total_water_threaded_2026-12-22.json`, timed at 8cf8fba2.

| Kernel | Case | Threads | QuantumEngine | Reference program | Speed-up |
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

### The reference program's dynamics code

What the reference program at commit 8871d5f1 does, and how QuantumEngine treats each part: "same", "differs", or
"defect" (a row under "Known reference program defects" in [Parity with the reference program](parity.md)). Line numbers are of
that commit.

| Reference program code | What it does | QuantumEngine |
|---|---|---|
| | Defaults: 0.5 fs, 1000 steps, 298.15 K, thermostat `nhc`, relaxation time 100 fs, chain length 3, drift removal and velocity spectrum on | Same values |
| | 1822.888486209 electron masses per amu, 41.341374575751 atomic time units per fs, 3.166811563e-6 Ha/K | Same to the constants' digits: `Units` holds the CODATA 2018 values |
| | Masses from a table that ends at Ne (H 1.007825, O 15.9994); every heavier element gets 1 amu | Defect; QuantumEngine takes `Vibrations.masses` |
| | Degrees of freedom: `3N − 5` for two atoms or a start geometry collinear to 1e-4 bohr, `3N − 6` otherwise, `3N` without drift removal | Differs for a linear start geometry of three atoms or more: `3N − 6`, since the molecule bends |
| | Maxwell–Boltzmann velocities, scaled to the target temperature, only for a thermostat other than NVE and `T > 1e-6` K | Differs: an NVE run at a positive temperature starts from them too |
| | Each SCF starts from the last density, with at least 100 iterations allowed | Same: the evaluator keeps the density |
| | Relaxation times below 5 fs are raised to 5 fs without a message | Differs: the value given is used |
| | Step: record the frame, half a chain step, half kick and drift, drift removal, forces, half kick, half a chain step, then CSVR or Berendsen. The run evaluates one geometry more than it stores | Same order; drift is removed once, from the start velocities, and the last frame is kept |
| | An unknown thermostat word means the chain of length 3 | Differs: an error |
| | Chain masses `Q₁ = N_f k_B T τ²`, `Q_k = k_B T τ²`; at least two links, so `nose_hoover` is a chain of 2 | Same masses |
| | Chain step in three equal substeps, without higher-order weights | Same formulas; the default is one substep with the three weights of Martyna et al., Mol. Phys. 87, 1117 (1996), eq. (29) |
| | CSVR: one stochastic rescaling after the step | Differs: `BussiThermostat`, two half steps around the step, another random sequence |
| | The sum of `N_f − 1` squared normal numbers is drawn from the Wilson–Hilferty approximation from 30 terms on | Defect |
| | Berendsen: `λ² = 1 + (Δt/τ)(T₀/T − 1)`, negative values set to 0 | Same factor; a negative `λ²` is an error |
| | Drift removal: the momentum always, the angular momentum for three atoms or more and an inertia determinant above 1e-12 | Defect for a thermostatted diatomic: its rotation stays, although the count `3N − 5` leaves it out |
| | Velocity autocorrelation, mass-weighted, each lag averaged over its own origins, divided by its value at 0 | Same |
| | Its cosine transform with a Hann window and half weight at both ends, negative values set to 0 | Same rule; negative values are returned |
| | The only caller of `run_bomd`; the input parser has no dynamics keyword although `MANUAL.md:592-596` lists them, and no trajectory file is written | Differs: an input path and trajectory files |

### Captured trajectories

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

## Embedding

### Speed

Linux timing host locked at 2000 MHz, `bench/oracle_gate.jl measure --kernels scf_field,scf_charges,scf_hubbard,bsse_total,oniom_total`
(`bench/results/oracle_gate_scf_measure_2026-12-22_embedding.json`, raw samples included): QuantumEngine's median over 3 rounds of 10 calls
in one warm process per thread count against the cached reference program cell, the faster of its two builds. Speed-up is reference program / QuantumEngine. The
reference program's `oniom_total` and `bsse_total`, and its `scf_hubbard` at one thread, are one sample each.

| Kernel | Reference program, 1 thread | QuantumEngine | Speed-up | Reference program, 4 threads | QuantumEngine | Speed-up |
|---|---|---|---|---|---|---|
| `oniom_total`, methanol B3LYP:RHF/6-31G, energy and gradient | 45.1 s | 914 ms | 49 | 12.0 s | 320 ms | 37 |
| `bsse_total`, water dimer RHF/6-31G | 35.1 s | 142 ms | 247 | 11.0 s | 56.7 ms | 194 |
| `scf_field`, water RHF/6-31G | 1.123 s | 8.12 ms | 138 | 367 ms | 6.63 ms | 55 |
| `scf_charges`, water RHF/6-31G | 1.125 s | 8.16 ms | 138 | 367 ms | 6.37 ms | 58 |
| `scf_hubbard`, water RHF/6-31G*, U = 4 eV on O | 2.730 s | 17.3 ms | 158 | 925 ms | 10.8 ms | 85 |

`scf_hubbard` runs the default projection on pure d and f functions, the reference program the Cartesian one; the energies are compared with
`projection = :cartesian`. The peak memory of the process is 3.1 GB for `oniom_total` and 3.2 GB for `bsse_total` at one thread, and 3.2 GB for both at four,
Julia's compiler and compiled code included; that of the reference program is 18 and 8 MB at one thread, 28 and 8 MB at four.

### The reference program's code

This section records what the reference program's embedding code does at 8871d5f1, the commit of every stored
reference program value. File names are relative to the reference program's `src/`; each item has the file and line it
rests on and a verdict:

- **same**: it agrees with the cited equation of the source;
- **differs**: a different choice that is not an error, and a reason to compare with care;
- **defect**: the code gives a wrong or silently different result.

The sources, with the equations compared:

- ONIOM: L. W. Chung et al., "The ONIOM Method and Its Applications", Chem. Rev. 115, 5678 (2015):
  eq. (19) link position with constant `g`, eq. (20) energy, eqs. (21) to (23) gradient with the
  Jacobian of the link positions.
- Counterpoise: C. D. Sherrill, "Counterpoise Correction and Basis Set Superposition Error"
  (2018): eqs. (1) to (3).
- Field: D. A. Lai and D. A. Matthews, arXiv:2604.01189: eqs. (4), (5) and (7), `H = H₀ − μ̂·F`
  with `μ̂ = Σ_A Z_A R_A − r̂`.
- DFT+U: M. Cococcioni and S. de Gironcoli, Phys. Rev. B 71, 035105 (2005): eq. (9),
  `E_U = (U/2) Σ_{I,σ} Tr[n(1 − n)]`.

The reference program's `E_BSSE` of Sherrill's text is negative; the reference program prints the correction with the
opposite sign.

#### Counterpoise

| Item | Verdict |
|---|---|
| The complex, the ghosted and the isolated fragments are three kinds of `run_scf_standard` run | same |
| `raw = E_AB − Σ E_i^i`, `correction = Σ (E_i^i − E_i^AB)`, `corrected = raw + correction` | same (eqs. (1) to (3)) |
| Every run takes the whole input's charge and multiplicity: `input.clone()` | defect: a charged or open-shell fragment is computed with the charge and multiplicity of the complex |
| A correlated method other than a double hybrid runs as Hartree–Fock without a message: `run_scf_standard` adds a second-order term only for a functional with `c_mp2 > 0`, and `ScfOptions::from_input` maps the functionals it lists and sends the correlated methods it does not list to no functional | defect |
| With external charges, the repulsion among them (`nuclear_repulsion`, the point-charge pairs) is in every run, so `raw` and `corrected` both contain `−(n − 1) V_qq` for `n` fragments | defect |
| A ghost keeps its element's symbol and gets `is_ghost = true` and `atomic_number = 0` | differs from a symbol-marked ghost |
| The Hubbard map is selected by symbol only, so a ghost carrying the symbol of an element with a U has that U applied to its d and f functions | defect |
| Atoms missing from every fragment, or in two, are accepted | defect |
| Indices are 1-based when no index is 0 and the largest equals the atom count | differs (0-based in files elsewhere) |
| `fragments` as a block with one fragment per line, the form of `MANUAL.md` section E: each line overwrites the list, so one fragment is left and the run stops with "BSSE requires at least two fragments" | defect |

#### ONIOM

| Item | Verdict |
|---|---|
| `E = E_high,model + E_low,real − E_low,model` | same (eq. (20)) |
| Gradient: the real low gradient, plus high minus low of the model atoms, plus the link columns distributed as `(1 − g)` to the model atom and `g` to the real atom | same (eqs. (22), (23)) |
| Link position `R_M + g (R_R − R_M)`, `g = (r_M + r_H)/(r_M + r_R)`, constant | same (eq. (19)); the ratio of covalent radii is the reference program's choice, the source gives no numbers |
| Covalent radii for eight elements (H 0.31, C 0.76, N 0.71, O 0.66, F 0.57, P 1.07, S 1.05, Cl 1.02 Å), 1.00 Å for every other element and for ghosts | differs (Si is 1.11 and Fe 1.32 in the tables of Cordero et al.) |
| A bond is cut when a model atom and an atom outside the model are closer than `1.2 (r_M + r_R)`; every outside atom is tested, ghosts included | differs |
| The bonds are searched again at every call, so the energy jumps when a distance crosses the threshold | differs |
| `method_to_xc` returns no functional, that is Hartree–Fock, without a message, for TPSS, MP2, coupled cluster and every method not listed | defect |
| Double hybrids get their exchange fraction but no second-order term: only `run_scf_standard` adds it, and ONIOM calls `scf_dispatch` | defect |
| A model index out of range is skipped when the model atoms are built but used by the gradient loop, which shifts or overruns the arrays | defect |
| The model's charge defaults to the input's charge; both model runs use it | same |
| The same basis, grid, field, point charges and Hubbard map act on all three runs | same |
| The optimization ignores the input's constraints, returns `converged: true` with 0 steps whatever happened, and panics (`expect`) when an ONIOM evaluation fails | defect |
| After the ONIOM optimization the final SCF runs with the input's own method on the whole system, not ONIOM | defect |

#### The energy in a field

| Item | Verdict |
|---|---|
| `+F·r` is added to the core Hamiltonian through the dipole integrals, before the cycle | same as the electronic part of eq. (4) |
| No term `−F·Σ_A Z_A R_A` anywhere: `nuclear_repulsion` has no field term, and `electric_field` is read nowhere else in the energy | defect: the density is that of the molecule in the field, the energy and `−dE/dF` are not |
| The open-shell cycles never read `electric_field`: `scf_dispatch` sends every multiplicity other than 1 to `uhf_cycle`, and neither nor mentions the field | defect |

#### DFT+U

| Item | Verdict |
|---|---|
| `E_U = (U/2) Tr[n − n²]` per spin, potential `U (½ − n)`, density projected by `S^{1/2} P S^{1/2}` | same (eq. (9)); the potential is the derivative of the energy |
| The occupation matrix is taken over every Cartesian function of every shell with `l = 2` or `3` of the atom, in one block | differs: eq. (9) projects on the `2l + 1` orbitals of one localized shell; a Cartesian d shell holds an s-type function and an f shell p-type functions |
| The U of an element is selected by the atom's symbol | defect for ghosts (counterpoise item above) |

#### Point charges

| Item | Verdict |
|---|---|
| Nucleus–charge and charge–charge repulsion are in the nuclear repulsion, and the charges' attraction is in the core Hamiltonian | same (captured) |

## Density functional theory: grid tuning

#### Exchange-correlation time

Time of one `xc_energy_potential!` call (energy and potential) for water, the O2 triplet and benzene in 6-31G,
the converged Hartree–Fock density (unrestricted for O2) and each method of the reference set; for a double
hybrid the Kohn–Sham part is timed (`bench/grid_xc_time.jl`). One process per thread count, Chairmarks with 20
samples of one evaluation; each round takes the median of its samples, the tables the median over 7 rounds that
interleave the grids. Clock locked at 2000 MHz on the timing host. The raw per-round medians are in
`bench/results/grid_xc_t1_2026-12-19.jsonl` and `bench/results/grid_xc_t4_2026-12-19.jsonl`
(`bench/grid_xc_table.jl` builds the tables). Each cell is the time in ms and, in brackets, the speed-up (time of
level 1 divided by the time of the grid, above 1 is faster). Points per grid: water 67516 (level 1), 54016
(`nwchem_default`), 21876 (SG-2-like), 50086 (SG-3-like); O2 45180, 36556, 16978, 37616; benzene 260398, 203678,
65396, 144472.

Non-meta functionals, 1 thread:

| molecule | method | level 1 | `nwchem_default` | SG-2-like | SG-3-like |
|---|---|---|---|---|---|
| water | lda | 28.718 (1.00) | 23.027 (1.25) | 9.277 (3.10) | 19.293 (1.49) |
| water | pbe | 30.584 (1.00) | 24.635 (1.24) | 9.875 (3.10) | 20.599 (1.48) |
| water | blyp | 32.196 (1.00) | 26.377 (1.22) | 15.591 (2.06) | 34.689 (0.93) |
| water | b3lyp | 33.130 (1.00) | 27.184 (1.22) | 17.076 (1.94) | 38.412 (0.86) |
| water | pbe0 | 30.669 (1.00) | 24.528 (1.25) | 9.896 (3.10) | 20.608 (1.49) |
| water | b2plyp | 32.167 (1.00) | 26.354 (1.22) | 15.609 (2.06) | 34.710 (0.93) |
| water | dsd_pbep86 | 31.135 (1.00) | 25.429 (1.22) | 10.868 (2.86) | 22.485 (1.38) |
| o2 | lda | 38.544 (1.00) | 31.022 (1.24) | 13.565 (2.84) | 28.563 (1.35) |
| o2 | pbe | 51.511 (1.00) | 41.565 (1.24) | 18.472 (2.79) | 39.497 (1.30) |
| o2 | blyp | 48.618 (1.00) | 40.469 (1.20) | 23.234 (2.09) | 50.326 (0.97) |
| o2 | b3lyp | 54.877 (1.00) | 46.004 (1.19) | 27.036 (2.03) | 58.843 (0.93) |
| o2 | pbe0 | 51.647 (1.00) | 41.606 (1.24) | 18.492 (2.79) | 39.464 (1.31) |
| o2 | b2plyp | 48.470 (1.00) | 40.567 (1.19) | 23.192 (2.09) | 50.353 (0.96) |
| o2 | dsd_pbep86 | 45.467 (1.00) | 37.496 (1.21) | 16.649 (2.73) | 35.115 (1.29) |
| benzene | lda | 554.138 (1.00) | 437.935 (1.27) | 143.274 (3.87) | 273.132 (2.03) |
| benzene | pbe | 562.867 (1.00) | 447.199 (1.26) | 145.646 (3.86) | 277.644 (2.03) |
| benzene | blyp | 568.755 (1.00) | 452.546 (1.26) | 161.511 (3.52) | 318.058 (1.79) |
| benzene | b3lyp | 571.561 (1.00) | 455.084 (1.26) | 165.037 (3.46) | 329.939 (1.73) |
| benzene | pbe0 | 563.603 (1.00) | 445.983 (1.26) | 145.762 (3.87) | 277.620 (2.03) |
| benzene | b2plyp | 570.730 (1.00) | 454.263 (1.26) | 161.265 (3.54) | 318.211 (1.79) |
| benzene | dsd_pbep86 | 562.604 (1.00) | 447.663 (1.26) | 148.626 (3.79) | 283.521 (1.98) |

Non-meta functionals, 4 threads:

| molecule | method | level 1 | `nwchem_default` | SG-2-like | SG-3-like |
|---|---|---|---|---|---|
| water | lda | 7.383 (1.00) | 6.019 (1.23) | 2.451 (3.01) | 5.082 (1.45) |
| water | pbe | 7.879 (1.00) | 6.404 (1.23) | 2.638 (2.99) | 5.446 (1.45) |
| water | blyp | 8.509 (1.00) | 6.852 (1.24) | 4.141 (2.05) | 9.158 (0.93) |
| water | b3lyp | 8.827 (1.00) | 7.116 (1.24) | 4.509 (1.96) | 10.065 (0.88) |
| water | pbe0 | 7.849 (1.00) | 6.384 (1.23) | 2.626 (2.99) | 5.438 (1.44) |
| water | b2plyp | 8.509 (1.00) | 6.827 (1.25) | 4.109 (2.07) | 9.205 (0.92) |
| water | dsd_pbep86 | 8.153 (1.00) | 6.697 (1.22) | 3.026 (2.69) | 5.905 (1.38) |
| o2 | lda | 10.165 (1.00) | 8.022 (1.27) | 3.689 (2.76) | 7.437 (1.37) |
| o2 | pbe | 13.511 (1.00) | 10.689 (1.26) | 4.953 (2.73) | 10.168 (1.33) |
| o2 | blyp | 12.751 (1.00) | 10.676 (1.19) | 6.292 (2.03) | 13.016 (0.98) |
| o2 | b3lyp | 14.428 (1.00) | 12.133 (1.19) | 7.339 (1.97) | 15.140 (0.95) |
| o2 | pbe0 | 13.508 (1.00) | 10.698 (1.26) | 4.948 (2.73) | 10.178 (1.33) |
| o2 | b2plyp | 12.733 (1.00) | 10.624 (1.20) | 6.282 (2.03) | 12.966 (0.98) |
| o2 | dsd_pbep86 | 11.961 (1.00) | 9.584 (1.25) | 4.469 (2.68) | 9.079 (1.32) |
| benzene | lda | 174.698 (1.00) | 146.020 (1.20) | 54.844 (3.19) | 101.251 (1.73) |
| benzene | pbe | 178.961 (1.00) | 146.402 (1.22) | 54.174 (3.30) | 103.826 (1.72) |
| benzene | blyp | 180.825 (1.00) | 147.171 (1.23) | 57.585 (3.14) | 112.623 (1.61) |
| benzene | b3lyp | 177.512 (1.00) | 148.926 (1.19) | 60.366 (2.94) | 112.797 (1.57) |
| benzene | pbe0 | 177.368 (1.00) | 146.450 (1.21) | 53.936 (3.29) | 102.145 (1.74) |
| benzene | b2plyp | 174.829 (1.00) | 149.455 (1.17) | 58.302 (3.00) | 107.898 (1.62) |
| benzene | dsd_pbep86 | 176.763 (1.00) | 150.609 (1.17) | 54.815 (3.22) | 103.552 (1.71) |

TPSS (meta-GGA), 1 and 4 threads:

| molecule | threads | level 1 | `nwchem_default` | SG-2-like | SG-3-like |
|---|---|---|---|---|---|
| water | 1 | 49.258 (1.00) | 39.374 (1.25) | 16.072 (3.06) | 33.829 (1.46) |
| o2 | 1 | 96.973 (1.00) | 78.292 (1.24) | 34.971 (2.77) | 74.547 (1.30) |
| benzene | 1 | 1048.204 (1.00) | 827.895 (1.27) | 266.678 (3.93) | 507.377 (2.07) |
| water | 4 | 12.581 (1.00) | 10.153 (1.24) | 4.216 (2.98) | 8.830 (1.42) |
| o2 | 4 | 25.327 (1.00) | 20.012 (1.27) | 9.330 (2.71) | 19.085 (1.33) |
| benzene | 4 | 348.125 (1.00) | 280.787 (1.24) | 103.154 (3.37) | 190.995 (1.82) |

`nwchem_default` is faster than level 1 in every cell (1.17 to 1.27); SG-2-like is faster in every cell (1.94 to
3.93); SG-3-like is slower than level 1 for BLYP, B3LYP and B2PLYP on water (0.86 to 0.93) and O2 (0.93 to 0.98)
and faster in the other cells. The energy errors above decide availability: no pruned grid is a named option.

```@docs
QuantumEngine.DFT.PruningScheme
QuantumEngine.DFT.nwchem_default
QuantumEngine.DFT.pruned_order
QuantumEngine.DFT.ShellPartition
QuantumEngine.DFT.sg2_like
QuantumEngine.DFT.sg3_like
QuantumEngine.DFT.sg2_like_specs
QuantumEngine.DFT.sg3_like_specs
QuantumEngine.DFT.lebedev_orders
QuantumEngine.DFT.lebedev_rule
QuantumEngine.DFT.AVAILABLE
QuantumEngine.DFT.orbit_points
QuantumEngine.DFT.orbit_points!
QuantumEngine.DFT.mura_knowles_radial
QuantumEngine.DFT.mura_knowles_radial!
QuantumEngine.DFT.AtomicGridSpec
```

### Tuned angular rules

A Lebedev rule integrates the spherical harmonics up to its degree exactly; the XC integrand on a radial shell
is not a polynomial. This section tests whether an octahedral rule with fewer points than the Lebedev rule of
the same level, its orbit parameters and weights fitted to molecular XC energies, reaches the same energy error.

#### Literature check

Searched on 2026-12-20 (web search) for angular rules fitted to molecular XC integrands rather than to
harmonic exactness. Queries:

1. "angular quadrature fitted to exchange-correlation integrand molecular grid instead of Lebedev spherical harmonic exactness"
2. "optimized spherical quadrature DFT grid trained on molecules fewer points than Lebedev"
3. "machine-learned DFT integration grid angular weights optimization exchange-correlation energy error"
4. "angular grid density functional theory integrand-adapted quadrature octahedral symmetry fewer points Lebedev Ahrens Beylkin"

Sources returned (judged from the search results, not read in full): Gill, Johnson & Pople, SG-1 (Chem.
Phys. Lett. 209, 506, 1993); Chien & Gill, SG-0 (ANU repository entry); Dasgupta & Herbert, SG-2/SG-3
(J. Comput. Chem. 38, 869, 2017); the Q-Chem manual (sections on DFT numerical quadrature); the ORCA manual
(numerical integration); the Lebedev-quadrature article of Wikipedia; Laikov's integration-grid preprint
(arXiv:2006.05881); a study of adaptive molecular grids on 408 molecules (Cardiff repository, `dftgrid.pdf`);
IntegratorXX (its documentation); work that fits the size of a reduced grid to the electron count and XC
energy of a converged grid with Gauss–Legendre angular parts (arXiv:2506.14665); and work on machine-learned
functionals (arXiv:2504.14961, arXiv:2311.00196).

Result: no angular rule fitted to molecular XC integrands was found. Every source uses Lebedev (or product)
angular rules defined by polynomial exactness; the reductions in the literature come from the radial rule,
pruning or adaptive refinement, and the learned work learns the functional, not the quadrature. The one
related remark (Wikipedia) is that rules invariant under other symmetry groups can need fewer points than
Lebedev at the same degree, which is still polynomial exactness.

#### Fit

`bench/grid_fit/angular_fit.jl` (Julia only; the kernels in the module `AngularFit`, which carries the package's
StrictMode policy and passes StrictModeTest `test_signatures` (`:typestable`, `:noboxing`) at the start of every fit
run; the log is `bench/results/grid_fit_2026-12-20.log`) fits two rules:

| rule | replaces | orbits | points | free parameters |
|---|---|---|---|---|
| T218 | the 302-point rule of SG-2-like | those of the 194-point Lebedev rule and one more (a, a, b) | 218 | 8 positions, 10 weights (9 free) |
| T458 | the 590-point rule of SG-3-like | those of the 434-point Lebedev rule and one more (a, a, b) | 458 | 18 positions, 17 weights (16 free) |

The start is the Lebedev rule with the extra orbit at the middle of the widest gap between its kind-4 parameters.
The data are the XC energies of the radial shells that carry the full rule in the SG-like partition (water 50 and
66 shells, O2 36 and 48), on the converged Hartree–Fock/6-31G density, for LDA, PBE, BLYP and TPSS; the target of each
shell is its energy with the 770-point Lebedev rule. For fixed positions the shell energies are linear in the
orbit weights, so the weights are the least-squares solution with their sum fixed at 1, plus a ridge term
λ ‖v − v₀‖² toward the start weights; Levenberg–Marquardt with forward-difference Jacobians moves the positions.
Training: water and O2. Held out: benzene (and with it carbon, which no training molecule has).

λ is chosen by two-fold cross-validation inside the training set (fit on one molecule, score on the other) over
λ = 0 and 1e-14 … 1e-8. T218 takes λ = 1e-8, the largest value tried (validation cost 1.3e-13 Eh², against
7.2e-11 at λ = 0 and 9.1e-15 for the unfitted 194-point rule on the same shells, 14 times less); T458 takes
λ = 1e-10 (2.4e-12, against 9.3e-12 at λ = 0 and 1.5e-17 for the unfitted 434-point rule). At every λ the two-fold
validation cost is larger than that of the unfitted start rule on the same shells. The final fits on both
molecules stop when no step lowers ‖r‖² by more than 1e-10 relative (‖r‖² 3.9e-16 → 2.6e-16 for T218 in 15 iterations,
3.8e-19 → 7.1e-20 for T458 in 16); the smallest weights are −3.7e-6 (T218) and −1.8e-6 (T458). Results in
`bench/results/grid_fit_2026-12-20.jsonl`, the rules in `bench/grid_fit/tuned_rules.jl`.

**Shell errors at the Hartree–Fock density** (sum over the shells of the error against the 770-point rule, in
1e-9 Eh; T218 and T458 on the same shells as the rule they replace):

| molecule | functional | L194 | T218 | L302 | L434 | T458 | L590 |
|---|---|---|---|---|---|---|---|
| water (training) | PBE | 18.9 | 3.4 | −5.6 | −1.5 | 0.02 | −0.02 |
| O2 (training) | PBE | 33.7 | −6.0 | 0.5 | −0.3 | 0.29 | −0.09 |
| benzene (held out) | LDA | 182 | 201 | −7.2 | 3.3 | −3.0 | −0.29 |
| benzene (held out) | PBE | 215 | 238 | −5.2 | 4.2 | −3.2 | −0.29 |
| benzene (held out) | BLYP | 558 | 626 | −100 | 0.8 | −19.9 | −0.31 |
| benzene (held out) | TPSS | 215 | 237 | −5.2 | 4.2 | −3.2 | −0.29 |

On the training molecules each tuned rule is better than the Lebedev rule it starts from and close to the full
rule. On benzene the gain is gone: T218 is 10–12% worse than the 194-point rule and 28 to 46 times worse than the
302-point rule it replaces (BLYP 6 times); T458 is about as good as the 434-point rule for LDA, PBE and TPSS and 25
times worse for BLYP, and 10 to 65 times worse than the 590-point rule. The rules do not transfer.

#### Point saving at fixed energy error

Kohn–Sham energies (`angular_fit.jl energies`, `bench/pruned_grid_table.jl --grids …`;
`bench/results/tuned_grids_2026-12-20.jsonl`, raw cells in `bench/results/grid_fit_raw_2026-12-20`) of the
SG-like grids, the same grids with the full rule replaced by the tuned rule, and, as control, replaced by the
Lebedev rule the tuned rule starts from; error against the QE limit grid / NWChem's limit, 1e-6 Eh (no NWChem run
exists at these settings). Points (water, O2, benzene): SG-2-like 21876, 16978, 65396; with T218 17952, 14058,
54308; with L194 16752, 13194, 50948; SG-3-like 50086, 37616, 144472; with T458 41828, 31288, 121984; with L434
40248, 30144, 117736.

| molecule | method | SG-2-like | with T218 | with L194 | SG-3-like | with T458 | with L434 |
|---|---|---|---|---|---|---|---|
| benzene | lda | −6014.77 / −6014.81 | −6014.59 / −6014.62 | −6014.60 / −6014.63 | −3325.93 / −3325.97 | −3325.93 / −3325.97 | −3325.93 / −3325.96 |
| benzene | pbe | −5249.88 / −5250.11 | −5249.67 / −5249.91 | −5249.69 / −5249.92 | −2561.48 / −2561.71 | −2561.48 / −2561.71 | −2561.47 / −2561.70 |
| benzene | blyp | −4541.10 / −4541.07 | −4540.39 / −4540.35 | −4540.41 / −4540.38 | −2345.97 / −2345.94 | −2345.99 / −2345.96 | −2345.97 / −2345.94 |
| benzene | b3lyp | −3883.43 / −3883.41 | −3882.88 / −3882.85 | −3882.91 / −3882.88 | −2035.64 / −2035.62 | −2035.66 / −2035.63 | −2035.64 / −2035.62 |
| benzene | pbe0 | −4322.63 / −4322.87 | −4322.47 / −4322.71 | −4322.48 / −4322.73 | −2124.14 / −2124.39 | −2124.14 / −2124.39 | −2124.14 / −2124.38 |
| benzene | b2plyp | −2265.45 / −2265.42 | −2265.08 / −2265.06 | −2265.11 / −2265.08 | −1179.44 / −1179.41 | −1179.45 / −1179.42 | −1179.44 / −1179.41 |
| benzene | dsd_pbep86 | −1805.48 / −1805.37 | −1805.35 / −1805.23 | −1805.36 / −1805.24 | −925.15 / −925.03 | −925.15 / −925.04 | −925.15 / −925.03 |

Meta-GGA (TPSS):

| molecule | SG-2-like | with T218 | with L194 | SG-3-like | with T458 | with L434 |
|---|---|---|---|---|---|---|
| water (training) | −136.76 / −136.75 | −136.74 / −136.74 | −136.72 / −136.71 | −22.87 / −22.87 | −22.87 / −22.87 | −22.87 / −22.87 |
| O2 (training) | −152.13 / −152.13 | −152.15 / −152.16 | −152.05 / −152.05 | −11.77 / −11.78 | −11.77 / −11.78 | −11.78 / −11.78 |
| benzene | −5903.79 / −5904.65 | −5903.59 / −5904.45 | −5903.60 / −5904.46 | −3154.72 / −3155.59 | −3154.73 / −3155.59 | −3154.72 / −3155.58 |

The water and O2 rows of the non-meta methods are in the JSON file. From the full-precision energies of the raw cells, on
every molecule and method the three grids of
each family agree to 0.13e-6 Eh on water and O2 and to 0.72e-6 Eh on benzene. So at the error of the SG-like grid
the tuned rule removes 17.0% (T218) and 15.6% (T458) of the benzene points, and the unfitted Lebedev rule of its
start removes 22.1% and 18.5% at the same error: the saving comes from the size of the valence rule, not from the
fit, because the SG-like errors (up to 6.0e-3 Eh) come from the pruning and the radial rule, not from the valence
rule (at most 0.63e-6 Eh for any rule in the shell table above).

**XC time on benzene** (`bench/grid_xc_time.jl … tuned`, the same procedure as "Exchange-correlation time":
run alone, clock locked at 2000 MHz, HF/6-31G density, Chairmarks, 7 rounds interleaving the grids,
median of the per-round medians; raw rounds in `bench/results/grid_xc_tuned_t{1,4}_2026-12-20.jsonl`). Milliseconds
per XC energy and potential, and the speed-up of the tuned grid (SG-like time / tuned time, above 1 is faster):

| method | threads | SG-2-like | with T218 | speed-up | SG-3-like | with T458 | speed-up |
|---|---|---|---|---|---|---|---|
| lda | 1 | 144.0 | 122.5 | 1.18 | 273.9 | 234.4 | 1.17 |
| pbe | 1 | 145.1 | 123.5 | 1.18 | 277.7 | 237.1 | 1.17 |
| blyp | 1 | 161.0 | 135.1 | 1.19 | 316.2 | 268.6 | 1.18 |
| b3lyp | 1 | 164.4 | 138.4 | 1.19 | 326.1 | 277.1 | 1.18 |
| pbe0 | 1 | 144.8 | 123.2 | 1.18 | 276.4 | 236.1 | 1.17 |
| b2plyp | 1 | 160.5 | 135.2 | 1.19 | 315.7 | 268.9 | 1.17 |
| dsd_pbep86 | 1 | 147.7 | 125.5 | 1.18 | 281.6 | 240.9 | 1.17 |
| lda | 4 | 58.6 | 47.6 | 1.23 | 108.4 | 94.3 | 1.15 |
| pbe | 4 | 58.2 | 50.1 | 1.16 | 107.4 | 90.1 | 1.19 |
| blyp | 4 | 60.6 | 51.5 | 1.18 | 121.3 | 102.9 | 1.18 |
| b3lyp | 4 | 64.1 | 51.8 | 1.24 | 121.8 | 103.1 | 1.18 |
| pbe0 | 4 | 58.0 | 48.6 | 1.19 | 106.0 | 97.2 | 1.09 |
| b2plyp | 4 | 62.0 | 50.6 | 1.23 | 117.4 | 102.9 | 1.14 |
| dsd_pbep86 | 4 | 59.2 | 49.1 | 1.20 | 107.8 | 92.9 | 1.16 |

Meta-GGA (TPSS): 1 thread 267.8 → 228.2 ms (1.17) and 508.0 → 433.4 ms (1.17); 4 threads 109.8 → 101.9 ms (1.08)
and 207.6 → 187.0 ms (1.11). The speed-ups are close to the point ratios (1.20 and 1.18). The grids with the unfitted 194-
and 434-point rules were not timed; they have 6.2% and 3.5% fewer benzene points than the tuned ones at the same
energy error.

#### Decision

Negative. The fitted rules do not transfer to the held-out molecule: on benzene T218 is 10–12% worse than the
unfitted 194-point rule and T458 is no better than the 434-point rule (25 times worse for BLYP). At the error of the
SG-like grids the point saving comes from using a smaller valence rule, which the unfitted Lebedev rules
give in full (22.1% and 18.5% of the benzene points against 17.0% and 15.6%). Every grid with a tuned rule misses
the 1e-6 Eh criterion of the pruned grids (worst 6.0e-3 Eh, benzene LDA), as the SG-like grids do. No rule enters
`src`; the result does not support a paper.

