# QuantumEngine step 10 (TDDFT and spectroscopy, polarizability, Raman) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add the module `QuantumEngine.Response`: excitation energies by TDA, full linear response (RPA) and spin-flip for Hartree–Fock and Kohn–Sham references, with oscillator and rotatory strengths, natural transition orbitals and spectra; the static polarizability from the response equations; Raman activities from analytic polarizability derivatives; the stability analysis of Kohn–Sham results; and the input runs `tddft` and `spectroscopy`. Faster than the Rust oracle on every timed cell at 1 and 4 threads.

**Architecture:**
- One linear operator serves the whole step: `(A + B)` and `(A − B)` applied to a block of trial vectors. `(A + B)` is the block product inside step 08's `solve_response!`, exported once from `SCF` and used by `stability`, by the response solves and here; `(A − B)` adds the exchange of antisymmetric densities.
- One eigensolver: the Davidson iteration that `SCF.stability` has had since step 04b, taken out of that file and given block products. No eigensolver package is added.
- Polarizability: three right-hand sides through step 08's `solve_response!`. Raman: the nuclear gradient differentiated twice with respect to the electric field, which needs six more solves however many atoms there are, and the gradient kernels of step 06.
- Per-item kernels under a thin CPU loop, ready for step 16.

**Tech Stack:** Julia 1.13 and the present `[deps]`; no new dependency.

**Spec:** `10-tddft-spectroscopy.md` of the QuantumEngine rewrite specs, with `PLAN.md` ("Roadmap order", "Gates between steps", "Derivatives by automatic differentiation", "Code the specs call placeholder", "Progress measure"). They live outside the repository; the coordinator hands them to each implementer and reviewer with this plan. Evidence E1 records the oracle at 8871d5f1 and binds.

## Spec 10 amendments

1. **CIS parity with the oracle is not available.** The spec's first acceptance test runs `run tddft` with `method rhf`. At 8871d5f1 that path asks the XC library for functional 0, which should abort (E1; the capture `water_cis_631g` confirms it). The other path, `run_mode spectroscopy`, uses the LDA kernel and no exchange on Hartree–Fock orbitals. CIS and RPA are checked against Crawford's published values instead (S1), and the oracle against QE's operator with the oracle's own terms, built densely in the test (D8).
2. **Most of the oracle's TDDFT is wrong or a stub** (E1): the `B` matrix copies `A`'s exchange, the RPA product is not symmetric but goes to a symmetric eigensolver, open shells have no αβ coupling, no exchange and `f = 0.01` for every state, triplets have no kernel, and the GGA kernel is ρρ only. These are built correctly and get "Known oracle defects" rows. TDA with LDA and spin-flip on Hartree–Fock are right.
3. **`xc_kernel_contract!` and the response solver exist** from step 08 (its amendment 6). This step adds no first-order XC code.
4. **Polarizability is analytic**, not a finite field (PLAN.md, "Derivatives by automatic differentiation"). `polarizability(evaluator, mol; field)` of the spec is not built; the finite field is the test reference.
5. **Raman activities are analytic** too: no displaced SCF.
6. KrylovKit is not evaluated against a hand-written Davidson as the spec suggests: the Davidson is in the repository, tested, and carries the preconditioner.
7. **Kohn–Sham stability** joins this step: `SCF.stability` throws `NotImplemented("10 §KS stability")` today.
9. **Changed types and signatures.** `Excitation{T, N}` holds one amplitude block per spin (`NTuple{N, Matrix{T}}`): the spec's single matrix cannot hold an unrestricted state. `raman_activities(dα, va)` takes the derivative tensor, `nto(exc, scf, bs, mol; grid)` a basis set and a grid for the overlap measure.
10. **The Raman tolerance against the oracle is measured in Task 9**, not stated here as the spec asks: it is the error of the oracle's two nested finite differences, known only when QE's analytic values exist.
8. The full solver uses the paired subspace method (S2) instead of the matrix square root `(A − B)^{1/2}` in the full space.

**Precondition.** Steps 04–06 are on `main`. From step 08: Task 8 Step 1 (`jk_response!`, `ri_exchange_density!`), Task 9 (`solve_response!` and its exported block product; step 09 Task 6 exports it if step 08 does not, and Task 1 here if neither has), Task 10 Step 3 (`xc_kernel_contract!`); for Raman also Task 8 (`dipole_derivative!`) and Task 11 (`hessian`).

## Task order and parallelism

| Task | Needs | Can start | Runs in parallel with |
|---|---|---|---|
| 0 oracle record, reference values, harness, cells | Step 4: user's approval (O9-10, in the step 09 plan) | Steps 1–3 **now** | all |
| 1 Davidson out of `stability`, block products | — | **now** | 0, 2, 7 |
| 2 exchange of antisymmetric densities | 08 T8 Step 1 | after it | 0, 1, 7 |
| 3 TDA, singlet, triplet, unrestricted; transition properties | 1, 2; the types from 7 (its first commit); 08 T9 (block product); 08 T10 Step 3 for Kohn–Sham | HF part when all but the last are there | 7, 8 |
| 4 RPA | 3 | after 3 | 5, 6, 8, 9 |
| 5 spin-flip | 1, 2 | after 2 | 3, 4, 6, 8 |
| 6 Kohn–Sham stability | 1; 3 (one test); 08 T9, T10 Step 3 | after them | 4, 5, 8 |
| 7 module, types; NTO, spectra, PES, writers | — | **now** (amplitudes built by hand) | all |
| 8 polarizability | 08 T9; 4 for one item | after 08 T9 | 3–7 |
| 9 Raman, Hartree–Fock | 8; 08 T8, T11 (`hessian`); 08 T4 (`VibrationalAnalysis`, on `main`) | after them; `∂α/∂x` itself without T11 | 4–7 |
| 10 Raman, Kohn–Sham | 9; 08 T10 | after 9 | 4–7 |
| 11 input paths | 3, 4, 5, 7; 10 for `spectroscopy` | `tddft` after 5 | 9, 10 |
| 12 speed table and step gate | all; 0 Step 4 | last | — |

Tasks 0, 1 and 7 can finish before step 08 does. Critical path: step 08 T9 → 8 → 9 → 10 → 11 → 12.

Progress measure (PLAN.md): this plan has 13 tasks (0–12).

## Decisions

| # | Question | Decision | Tasks |
|---|---|---|---|
| D1 | The operator | Per spin `σ`, `X_σ` a `nvir × nocc` block, `S = C_v X C_oᵀ + h.c.`, `N = C_v X C_oᵀ − h.c.`: `(A + B)X = (ε_a − ε_i)X + C_vᵀ G_σ[S] C_o`, with `G_σ` of step 08 E5; `(A − B)X = (ε_a − ε_i)X − c_x C_vᵀ K[N_σ] C_o`; `AX` is half their sum. Singlet: `S_α = S_β`. Triplet: `S_β = −S_α`, so J vanishes and the kernel is that of a spin density. A pure functional has `A − B` diagonal and skips K | 2–6 |
| D2 | Block products | All new trial vectors of one iteration go through one `jk_response!` and one `xc_kernel_contract!` pass | 1, 3 |
| D3 | Triplet kernel of a closed shell | `xc_kernel_contract!` in its unrestricted form at `P_α = P_β = P/2`. No new kernel | 3, 6 |
| D4 | Solver | `solver = :davidson` (default) or `:dense`, which applies the operator to unit vectors in blocks and diagonalizes; `:auto` picks dense when the space is not larger than the first subspace. A runtime value | 3, 4 |
| D5 | Convergence | Residual norm, default `tol = max(T(1e-6), sqrt(eps(T)))`, so that Float32 can reach it; the energy error is of order `tol²` over the gap. A state not converged within `max_iter` throws; nothing is returned as converged that is not | 1, 3, 4, 8 |
| D6 | RPA with an unstable reference | `A − B` or `A + B` with a non-positive eigenvalue in the subspace throws `NumericalError` naming the instability and `stability`. The oracle drops such states silently | 4 |
| D7 | Spin-flip with a pure functional | The collinear kernel vanishes; the oracle takes 0.5 exact exchange with a warning. `spin_flip_exchange` defaults to the functional's fraction; for a pure functional the Julia call without it throws, and the input path passes 0.5 and logs the oracle's warning | 5, 11 |
| D8 | How TDA parity is measured | The oracle's matrix is rebuilt in the test on QE's orbitals: `Δε + 2(ia\|jb) − c_x (ij\|ab) + 2(ia\|f_ρρ\|jb)`, on 50 × 110 points per atom. LDA (`water_tda_lda_sto3g`) also compares QE's own TDA, since the kernel is complete there; PBE0 compares the test matrix only. Whether `DFT.build_grid` can reproduce the oracle's radial rule and partition was not checked; the difference between grids is measured once and is the tolerance, the item is `:checks`, and Stop 3 does not bind on it until then. `src` never holds the reduced kernel | 3 |
| D9 | Rotatory strength | Length form, origin at zero as the oracle. With `μ̂ = −r`, `m̂ = (i/2c) r × ∇` and `Λ_ia = ⟨i\|r × ∇\|a⟩` (`angular_momentum`, row `i`, column `a`), `R = Im(⟨0\|μ̂\|n⟩·⟨n\|m̂\|0⟩) = +(1/2c) (√2 Σ X r_ia)·(√2 Σ X Λ_ia)`. The oracle uses `−1/(2c)` with the same index order (`tddft.rs:396`, `mo_transform.rs:321-349`), the opposite sign, and prints atomic units under a cgs heading: a defect row for each once the item `"tda: rotatory definition"` confirms the derivation. `R` is returned in atomic units; the conversion to 10⁻⁴⁰ cgs is computed from `Units` constants (about 6.46e4 for this definition of `m̂`). The origin dependence for approximate wave functions is stated in the docstring | 3, 11 |
| D10 | Raman route | `∂α_ij/∂x = −∂³E/∂F_i∂F_j∂x`, the gradient at fixed nuclei differentiated twice in the field (equations in Task 9). The basis does not depend on the field, so no overlap derivative enters the response, and six second-order solves replace `3N` first-order ones | 9, 10 |
| D11 | AD in the XC part of Raman | The pointwise XC terms are polynomials of second order in the field: `ρ, ∇ρ, τ` become PureTaylor numbers in two field variables and are composed with PureXC's `Val(3)` derivatives. Matrix-level equations are analytic, as in step 08 D13 | 10 |
| D12 | Raman for which modes | Every projected mode, no 50 cm⁻¹ cut (as step 08 amendment 4) | 9 |
| D13 | A cell at or below 1 | Stop and decompose: products and their count, kernel, subspace work, properties; fix the largest | 12 |

### What a fair speed cell is

As in step 07b's D9: the default run is gated on total time, and a per-unit ratio must be above 1 too where the work differs.

| Cell | Same work? | Gated on |
|---|---|---|
| `tddft` LDA and PBE0, 10 states, from a converged SCF | No: the oracle builds and diagonalizes the full matrix with a ρρ kernel on a small grid; QE iterates with the full kernel on the SCF grid | total of the default run; **and** `solver = :dense` with the full kernel against the oracle's total, the same task with a more expensive kernel |
| `tddft` spin-flip O2 | yes with `:dense` | total, both solvers |
| `polarizability` | Same quantity, other work: 6 SCFs against one SCF and one response solve | total; both arms start from the geometry. The common unit, one SCF, is gated since steps 04 and 05. Reported: QE's time against 6 QE SCFs |
| `raman` | Same quantity for given modes, other work: 12 SCFs per mode | total, QE's SCF and first-order solves counted. Reported: QE's time against `12 × modes` QE SCFs |
| `tddft` RPA (LDA water), triplets (PBE0 water), open-shell TDA (O2) | The oracle does less work and gets wrong numbers (E1) | total of QE's default run |
| `spectroscopy` | The oracle also runs VCD and ROA, which are step 24 | QE's measured `spectroscopy_from_input` against the sum of the oracle's stored cells for the same parts, `freq_ir_total + raman + polarizability + tddft`; the oracle side is marked "derived" |

Kohn–Sham stability has no oracle counterpart: QE-only time, reported.

**Stops.** (1) A timed cell at or below 1. (2) A new dependency. (3) A residual beyond its tolerance against S1, the finite-field or the finite-difference reference. (4) A StrictMode finding only an exemption would clear. (5) Clean room. (6) A finite difference in `src`. (7) A slower `stability` or stability product than before Task 1. A missing capture or cell is not a stop.

## Global Constraints

The Global Constraints of the step 09 plan (`2026-12-22-qe-09-post-hf.md`) apply word for word: speed, oracle, tests, StrictMode with the scan as judge and the prototype rule, derivatives, code, commits. In addition:

- Error messages of this module start with `response:`; AGENTS.md's module list and prefix line gain `Response` (`src/response/`), with a one-line notice to the PureAtomistic session.
- Layer graph: `Response → (Vibrations, Gradients, SCF, DFT, Integrals, Basis, Input, IO, System, Units, Errors)`. Nothing below it calls it; the Davidson and the stability code stay in `SCF`. `Response.jl` ends with the two `@strict_policy` lines, and `test/strict/check.jl` lists the module, without which the scan does not judge it.
- Modified files: `src/QuantumEngine.jl`, `src/{scf/SCF,scf/stability,dft/DFT,integrals/Integrals}.jl`, `test/{layers_tests,trim_tests}.jl`, `test/strict/{check,workload}.jl`, `test/enabled.toml`, `test/coverage/thresholds.toml`, `test/mutation/mutations.toml`, `docs/make.jl`, `docs/src/{api,parity}.md`, `AGENTS.md`.
- **Memory.** Budgets (6-31G): benzene `nao 66, nocc 21, nvir 45`; C32H66 `nao 420, nocc 129, nvir 291`. Checked against `memory_limit_bytes` before allocation; over budget the trial vectors go through the operator in smaller blocks, so the budget changes time, not the result.

| Item | benzene | C32H66 |
|---|---|---|
| Davidson, 10 states: subspace of 84 vectors, `V` and two products | 1.9 MB | 76 MB |
| Densities, J, K, kernel matrices, 14 vectors per block | 2 MB | 80 MB |
| `:dense`, full matrix | 7 MB | 11 GB: refused |
| Raman: `P^i`, `P^ij`, `F^i`, `W^ij` (9 pairs of matrices) | 0.7 MB | 28 MB |
| Raman: dipole derivatives, all coordinates at once | 3.8 MB | 1.2 GB: contracted in coordinate blocks instead |

## Review Focus

1. **More states than the space holds, or than one symmetry has.** H2/STO-3G has one pair: `nstates = 10` returns one state with a warning. Degenerate states come out complete: the last requested state's partners are not cut without notice. Task 3, `"tda: small space"`.
2. **A missed low root.** States of another symmetry than the starting vectors: the random seeds of the existing Davidson cover them. Task 3, `"tda: dense equals davidson"` on a symmetric molecule in its symmetric orientation.
3. **An unstable reference in RPA** (H2 stretched to 4 bohr, triplet): an error, not a NaN. Task 4.
4. **Raman of a mode that has none, and of a linear molecule.** N2 has one active mode; the bend and antisymmetric stretch of CO2 give zero to rounding. Task 9.
5. **Open shells in every function.** Each either computes them or throws `NotImplemented` before the SCF. Tasks 3, 7, 8, 9.

## File structure

```
QuantumEngine/
  src/scf/davidson.jl           davidson!, moved from stability.jl          ~170 lines (about 130 moved)
  src/response/Response.jl      module file
  src/response/operator.jl      ResponseOperator: the SCF product, K[N], the triplet sign  ~110
  src/response/excitations.jl   TDOptions, Excitation, tddft (TDA, dense)   ~220
  src/response/rpa.jl           paired subspace solver on the Davidson's parts  ~130
  src/response/spinflip.jl      spin-flip operator, ⟨S²⟩                    ~130
  src/response/nto.jl           nto                                         ~110
  src/response/spectra.jl       uv_spectrum, ecd_spectrum, koopmans_pes     ~90
  src/response/polarizability.jl cphf_electric, polarizability              ~90
  src/response/raman.jl         field_second_order!, polarizability_gradient, raman_activities  ~260
  src/integrals/field_contract.jl  one-pass bilinear gradient contraction   ~120
  src/dft/xc_field.jl           second-order XC potential and XC gradient   ~200
  src/response/input.jl         tddft_from_input, spectroscopy_from_input   ~220
  test/response_{operator,tda,rpa,spinflip,nto,spectra,polarizability,raman,input}_tests.jl, test/dft_xc_field_tests.jl
  docs/src/response.md
```

About 1,700 lines of new source and 1,000 of tests (estimates; the spec says 1,500 together, without analytic Raman). Reused: the Davidson, `StabilityWorkspace`'s block layout, `jk_response!`, `solve_response!`, `xc_kernel_contract!`, `dipole`, `angular_momentum`, `dipole_derivative!`, the gradient contractions, `ir_intensities`' mode convention, step 13's cube writer for NTO cubes.

---

### Task 0: Oracle record, reference values, harness, captures and cells

**Files:** `docs/src/{response,parity}.md`, `test/response_references.jl`, `bench/oracle_harness/src/main.rs`, `bench/oracle_gate.jl`, `test/oracle/{capture.jl,references.toml,tolerances.toml}`.

- [x] **Step 1 (any agent, now): the record** from E1. Commit `Record the oracle's excited-state code`.
- [x] **Step 2 (any agent, now): references.** Crawford's Project 12 values (S1: CIS and RPA, STO-3G water and methane, all roots) in a fixture. `capture.jl` extracts from the stored stdout of `water_rhf_sto3g_spectroscopy`, without a run: `raman_activities`, `polarizability`, `tda_energies`, `oscillator_strengths`. The last two get a `defects` entry and a "Known oracle defects" row: LDA kernel and no exchange on Hartree–Fock orbitals (`runners/spectroscopy.rs:244`), states 1.021946, 1.104574, 1.109049, 1.192281, 1.317268 Ha …; Task 3 adds the CIS values of the same input beside them. No item uses that table as a CIS reference. Commit `Add excited-state references`.
- [x] **Step 3 (any agent, now): harness and gate code**, compiled by the coordinator: `tddft` (`solve_tddft` from a converged SCF, TDA or spin-flip, 10 states), `polarizability` (`calculate_polarizability`), `raman` (`calculate_raman_activities` on the modes of the cached Hessian), each printing its values.
- [x] **Step 4 (coordinator): O9-10**, the combined request in the step 09 plan. Nothing else is asked for here. Its TDDFT captures and cells use `run tddft` or call `solve_tddft` directly, never `run_mode spectroscopy`; the one capture through that runner (`water_pbe_631g_spectroscopy`) is for Raman and polarizability only.

Task 0: complete (2026-12-22; 907a5276f, a4c7ed409, 174e01114, a5e03e254): the record, Crawford's values, the harness kernels, the captures and the cells of O9-10. `⟨S²⟩` of `o2_sf_631g` is a defect (`spin_flip_s2`): Task 5 compares its energies only and checks `⟨S²⟩` against determinants, with the overlap of the α and β orbitals. `run tddft` with `method rhf` stops with exit code 101, so no oracle CIS value exists.

### Task 1: The Davidson iteration on its own

**Interfaces.** In `SCF`: `davidson(op, diagonal::Vector{T}, nroots; tol, max_products, limit) -> (values, vectors, residuals, products)`, which calls `products!(AV::AbstractMatrix, op, V::AbstractMatrix)`, one method per operator type (`StabilityWorkspace`, `ROHFStabilityWorkspace`, later `ResponseOperator`), on all columns given. No closure, so the strict workload can name every signature. The subspace helpers (`_ritz`, `_append!`, the restart) stay separate functions for Task 4.

- [x] **Step 1: Failing tests.** `"davidson: matrix"` (random symmetric 200 × 200 with a clustered low end against `eigen`, 1 to 12 roots). `"davidson: degenerate"`. `"davidson: hidden block"` (block-diagonal matrix whose lowest root has no overlap with the unit seeds). `"davidson: not converged"`. The stability items pass unchanged.
- [x] **Step 2: Move and generalize**: `_product!` over a range of columns; nothing else changes in the iteration. A/B of `stability` before and after on water and benzene (Stop 7). Strict workload. Commit `Separate the Davidson iteration`.

Task 1: complete (2026-12-22; dd7476443): the four items, with 1, 3, 8 and 12 roots, a forced restart and Float32; the stability items pass unchanged. The scan passes 6426 specializations of `SCF`. Stop 7, clock locked, 1 thread, four alternating processes of 15 samples, medians before | after in ms: water singlet 3.99, 4.00 | 4.02, 4.10; triplet 4.56, 4.56 | 4.53, 4.66; benzene singlet 1224, 1230 | 1233, 1244; triplet 1232, 1231 | 1227, 1252, with the same number of products and the same eigenvalues to the last printed digit. The means are 0.7 to 1.6 % higher, less than the 1.5 to 3 % between the two processes of the new code.

### Task 2: Exchange of antisymmetric densities

The coordinator passed this request to step 08 Task 8 as optional. If the keyword is there when this task starts, the task adds the missing tests and closes; if not, it adds the keyword.

**Interfaces.** `jk_response!(J, K, ws, eng, D; want_K, antisymmetric::Bool = false)`: with `true`, `D[:, :, k] = −D[:, :, k]ᵀ`, `K` is antisymmetric and `J` is zero. `ri_exchange_density!` for a general square `D`.

- [x] **Step 1: Failing tests.** `"jk response: antisymmetric"` (water/STO-3G, random antisymmetric densities, against explicit loops over `eri_shell_quartet!` integrals in the test; every J/K path). `"jk response: symmetric unchanged"` (`==`).
- [x] **Step 2: Implement; strict workload; A/B** of the symmetric path. Commit `Add the exchange of antisymmetric densities`.

Task 2: complete (2026-12-22; 78f257a75): step 08 had added the keyword with its test, named `"jk response: antisymmetric exchange"`, and the workload calls. New here: `"jk response: symmetric unchanged"` (`==` after an antisymmetric call on the same workspace) and the fitted exchange of an antisymmetric density in `"ri exchange density: equals ri_exchange"`. No source changed, so there is no A/B.

### Task 3: TDA and transition properties

**Interfaces.** `ResponseOperator(scf, builder, mol, bs; triplet::Bool = false, nmax, nworkers, memory_limit_bytes)`: the number of spin blocks comes from the type of the `SCFResult`, `triplet` applies to a restricted one. `products!(ApB, AmB, op, X)`. `TDOptions` as in the spec plus `:auto`. `tddft(scf, builder, mol, bs; options = TDOptions()) -> Vector{Excitation{T, N}}` (types from Task 7; amendment 9).

`μ_n = √2 Σ_ia X_ia ⟨i|r|a⟩` (closed-shell singlet; the plain sum over both spins when unrestricted), `f = ⅔ ω |μ|²`, `R` by D9. Triplets have `f = R = 0` exactly.

- [x] **Step 1: Failing tests, Hartree–Fock.** `"tda: crawford"` (all CIS singlets and triplets of STO-3G water, `:dense` and Davidson for the lowest five, 1e-8; changed 2026-12-22, coordinator: water only, in the EMSL digits of the published values. Methane differs by up to 1.4e-7 Ha, Crawford's kinetic-energy integrals of carbon by 2e-6 Ha, cause not found. What it was to test, degenerate roots, is `"tda: degenerate"`: methane against a dense diagonalization of the same matrix at rounding level). `"tda: operator"` (`A` column by column against `mo_eri_ovov` and `mo_eri_oovv`). `"tda: dense equals davidson"` (1e-8; HF on each J/K path; PBE water/6-31G, the spec's item, added with Step 2; changed 2026-12-22, coordinator: it carries `:checks` instead of running per push, because it takes 43 s). `"tda: uhf equals rhf"` (a closed-shell result converted by `SCF._as_unrestricted` gives the union of singlets and triplets). `"tda: small space"`. `"tda: two-level strength"` (H2/STO-3G: `f` and `ω` in closed form). `"tda: rotatory definition"` (H2O2/STO-3G, one CIS state: `μ̂` and `m̂` as complex Hermitian matrices in the test, `Im(⟨0|μ̂|n⟩·⟨n|m̂|0⟩)` against `src`; fixes sign, factor and unit). `"tda: mirror"` (H2O2 and its mirror image: `R` changes sign, `f` does not; water: `R = 0`). `"tda: rotation"` (rotated molecule, same `f`, `R`).
- [x] **Step 2: Failing tests, Kohn–Sham.** Step 08 already tests the singlet kernel by finite differences; new here: `"tda: triplet kernel"` (LDA and PBE, water/STO-3G level 1: the unrestricted form at `P/2` against central differences of the Fock matrix along a spin density, spec tolerance 1e-6) and `"tda: pbe0 scaling"` (`c_x` and the MO projection, singlet and triplet). `"tda: oracle"` (D8, tolerance measured). Unrestricted O2 PBE against `:dense`, `:checks`.
- [x] **Step 3: Implement; strict workload; time** `tddft`. Commits `Add TDA excitations` and, once 08 T10 Step 3 is there, `Add the XC kernel to TDA`.

Task 3: complete (2026-12-22; e61806dc1; timed at the state of 1385e7c2d). Speed-ups at 1 and 4 threads: water LDA 3.9 and 4.5, PBE0 3.4 and 2.9, triplets 1.40 and 1.27 (0.57 and 0.52 before 7d4e55304), O2 285 and 92, benzene 37.0 and 27.7. Names that differ: `"tda: operator"` has a second item for the J/K paths and the open shell; `"tda: mirror"` and `"tda: rotation"` are one item; the two-level strength is in the `h2` items. `"tda: oracle"`: the oracle's matrix rebuilt on our orbitals agrees for LDA to 4.3e-7 Ha and our states to 2.9e-6 (bound 3.1e-6, from two of our grids); for PBE0 6.5e-4 Ha remain, cause not established, a broken test. Degenerate roots agree with a dense diagonalization to 4e-15 Ha, Crawford's water roots to 5e-11. A double hybrid is refused, since its PT2 part is not built.

### Task 4: Full linear response

`(A − B)(A + B)|X + Y⟩ = ω²|X + Y⟩` by the paired subspace method (S2, paper check open): one real subspace `b`; `M⁺ = bᵀ(A + B)b`, `M⁻ = bᵀ(A − B)b`; the small problem `M⁻^{1/2} M⁺ M⁻^{1/2} T = ω² T`; right and left vectors `X ± Y`, normalized by `(X + Y)ᵀ(X − Y) = 1`; both residuals, preconditioned by `ω − (ε_a − ε_i)`, extend `b`. Transition moments take `X + Y`, the magnetic one `X − Y`.

- [x] **Step 1: Failing tests.** `"rpa: crawford"` (S1: water 0.2851637170, 0.2997434467, 0.3526266606 (triplets), 0.3547782530 (first singlet), and the rest; changed 2026-12-22, coordinator: methane is `"rpa: degenerate"`, against a dense diagonalization at rounding level, as in Task 3). `"rpa: two level"` (H2/STO-3G: `ω² = (A − B)(A + B)`). `"rpa: below tda"` (each root). `"rpa: dense"` (HF, PBE, PBE0, TPSS). `"rpa: pure functional"` (`A − B` diagonal, no exchange call). `"rpa: thomas-reiche-kuhn"` (`Σ_n f_n = (4/3) Σ_k μ_kᵀ (A − B) μ_k` over the full dense spectrum, `μ_k` the occupied–virtual dipole blocks: exact in any basis). `"rpa: unstable"`.
- [x] **Step 2: Implement; strict workload.** Commit `Add full linear-response TDDFT`.

Task 4: complete (2026-12-22; e61806dc1). `"rpa: unstable"` is inside `"rpa: two level"`, `"rpa: thomas-reiche-kuhn"` and Task 8's `"polarizability: rpa sum"` are `"rpa: sums over states"`; new: `"rpa: degenerate"` and `"rpa: restart"`.

### Task 5: Spin-flip TDA

α → β excitations from a high-spin reference: `A_{ia,jb} = δ (ε_a^β − ε_i^α) − c_x (ij|ab)`, `i, j` α occupied, `a, b` β virtual; `K` of the general density `C_v^β X C_o^αᵀ` as the symmetric and antisymmetric parts of Task 2. `⟨S²⟩` as in `tddft.rs:141-165`.

- [x] **Step 1: Failing tests.** `"spin flip: dense"` against `(ij|ab)` built in the test. `"spin flip: oracle"` (`o2_sf_631g`: energies only; its `⟨S²⟩` is a defect). `"spin flip: h2 triplet"` (STO-3G, triplet reference: the four `M_S = 0` configurations `gg, uu` and `gu, ug` in two 2 × 2 blocks, all four energies in closed form, one of them exactly 0, the `M_S = 0` partner of the reference). `"spin flip: s2"` (the oracle's expression against `⟨S²⟩` from the determinants of the H2 case; it lacks the overlap of the α and β orbitals and depends on their signs, so the correct expression ships). `"spin flip: pure functional"` (D7).
- [x] **Step 2: Implement; strict workload; time.** Commit `Add spin-flip TDA`.

Task 5: complete (2026-12-22; e61806dc1). Speed-up of O2 194 and 64. `"spin flip: oracle"` is a broken test: all ten energies of O2 lie 2.9e-4 to 3.3e-4 eV above the oracle's against a bound of half a printed digit, 5e-5 eV; cause not established (`QuantumEngine/docs/src/parity.md`).

### Task 6: Stability of Kohn–Sham results

`stability`'s own response code (`_response_product!`, `_response_jk!`, `_response_potential!`) is replaced by the exported block product, which has the XC kernel and the exact-exchange fraction, so `StabilityWorkspace` accepts a `KSBuilder`; kinds `:rhf_singlet`, `:rhf_triplet`, `:uhf` as today. The Hartree–Fock stability cells are compared before and after (Stop 7). Restricted open-shell Kohn–Sham keeps throwing, with a message that says so.

- [x] **Step 1: Failing tests.** `"ks stability: second derivative"` (`κᵀHκ` against second differences of the Kohn–Sham energy along `exp(tX)`, LDA, PBE, PBE0, TPSS). `"ks stability: h2"` (PBE at 1.4 bohr stable; at 6 bohr RKS → UKS unstable). `"ks stability: tddft link"` (the lowest `:rhf_triplet` eigenvalue has the sign of the lowest eigenvalue of `A + B` triplet).
- [x] **Step 2: Implement**; `run_scf_follow` accepts Kohn–Sham; the two `NotImplemented` go. Strict workload. Commit `Analyze the stability of Kohn-Sham results`.

Task 6: complete (2026-12-22; b0b07c79b, 3e44edf08). `stability` takes the block product; the Newton iteration keeps the J and K of the running builder, whose workers hold the threads, and so does a Hartree–Fock result on fitted integrals beyond the memory limit. `"ks stability: tddft link"` lives with the tests of `Response`. Stop 7, clock locked, 1 thread, two rounds, medians in ms: b0b07c79b was slower by 5 to 22 %, because single vectors after the first block took the batched loops. After 3e44edf08, before | now: water singlet 4.13, 3.99 | 3.89, 3.99; triplet 4.64, 4.81 | 4.63, 4.48; benzene singlet 1238, 1234 | 1144, 1138; triplet 1240, 1229 | 1144, 1143; benzene with fitted J and K 1537, 1525 | 1466, 1485; water on `DirectJK`, singlet 38.9, 39.5 | 29.4, triplet 48.4, 48.6 | 39.1 (one round of the new code). The code was pushed before this timing; the timing has to come first.

### Task 7: The module and its types, natural transition orbitals, spectra, photoelectron lines

**Interfaces.** The module `Response` with `TDOptions` and `Excitation{T, N}` (`energy`, `amplitudes_X::NTuple{N, Matrix{T}}`, `amplitudes_Y`, `oscillator_strength`, `rotatory_strength`, `transition_dipole`, `spin::Symbol`), pushed first because Task 3 uses them. `nto(exc::Excitation, scf, bs, mol; grid) -> NTOResult` (weights, hole and particle orbitals, participation ratio `(Σλ)²/Σλ²`, centroids, distance, `∫|ψ_h||ψ_p|`); `uv_spectrum`, `ecd_spectrum(excitations, λ; broadening = :gaussian, width = 15.0)`, `broaden`; `koopmans_pes(scf)`; CSV writers in the oracle's format (`convolution.rs:70-98`). For RPA the weights are those of `X` and of `Y`, reported apart (S3, paper check open).

- [x] **Step 1: Failing tests** on hand-made amplitudes: `"nto: svd"` (rank one and rank two in closed form; `Σλ = 1`; ratio ≥ 1). `"nto: orthonormal"`. `"nto: sign and order"` (deterministic). `"spectrum: area"` (each line integrates to its intensity). `"pes: koopmans"`. `"csv: oracle bytes"`. The ad hoc transition labels are printed only by the input path, with the oracle's thresholds.
- [x] **Step 2: Implement; strict workload.** Commit `Add transition orbitals and spectra`.

Task 7: complete (2026-12-22; 1d9882291): all seven items under their names. A spin-flip state has two spin blocks, the second empty, so that `tddft` has one return type per reference. The captured UV and circular-dichroism curves are zero on the oracle's grid, so `"csv: oracle bytes"` checks the line shapes on its Raman (Lorentzian, 3.4e-6 of 3.3) and photoelectron (Gaussian, 2.2e-4 of 2.0) curves, within the rounding of the printed peaks. The scan passes 114 specializations of `Response` with no finding, after two boxing findings were fixed (`docs/strictmode-log.md`); every new file has coverage 1.0.

### Task 8: Polarizability

**Interfaces.** `cphf_electric(scf, builder, mol, bs; tol = 1e-8) -> FieldResponse{T}` (`U^i`, `P^i`, `F^i`; in Float32 the default is raised as in D5); `polarizability(…) -> SMatrix{3,3}`; `polarizability(ev::Evaluator, mol)`. `F(E) = F + Σ E_i D_i`; `U^i` solves step 08's equation with `Q = (D_i)_ai`; `α_ij = −Σ_σ tr(P_σ^j D_i)`.

- [x] **Step 1: Failing tests.** `"polarizability: finite field"` (against `fd_reference` of `SCF.dipole_moment` under `WithField`, within its bound and the spec's 1e-4 a.u.: water RHF/6-31G, LDA, PBE0; OH UHF). `"polarizability: oracle"` (`water_rhf_sto3g_spectroscopy` 0.0401, 5.5080, 2.5659 at half a printed digit plus the oracle's step error; `water_pbe_631g_spectroscopy`). `"polarizability: rpa sum"` (`Σ_n f_n/ω_n²` over Task 4's full spectrum equals a third of the trace of `α`; links the two solvers). `"polarizability: h2 closed form"`. `"polarizability: symmetric"` (`α = αᵀ` before symmetrization, to the response tolerance). `"polarizability: atom"` (He isotropic).
- [x] **Step 2: Implement; strict workload; time** `polarizability`. Commit `Add the static polarizability`.

Task 8: complete (2026-12-22; e61806dc1). Speed-ups 1245 and 595 (HF), 26 and 19 (PBE). `FieldResponse{T, N}` has one array per spin; in Float32 the default residual is `√eps/2`. `"polarizability: symmetric"` is inside `"polarizability: finite field"`, which also has distorted H3O+ and NH3+, so that every element is tested; the largest difference is 3.7e-7 a₀³. `"polarizability: oracle"` is asserted for Hartree–Fock and for y, z and the off-diagonal elements of PBE; x differs by 1.3e-3 a₀³ after the oracle's screening of orbitals is accounted for, cause not established, a broken test.

### Task 9: Raman activities, Hartree–Fock

**Interfaces.** `field_second_order!(fr2, fr::FieldResponse, …)`; `polarizability_gradient(ev, mol) -> Array{T,3}` (`3 × 3 × 3N`); `raman_activities(dα, va::VibrationalAnalysis) -> Vector{T}` in Å⁴/amu.

Per spin, from `P = P²` and `[F, P] = 0` in the orbital basis (derived here; checked by the items below):
- `P^ij_oo = −(P^iP^j + P^jP^i)_oo`, `P^ij_vv = +(P^iP^j + P^jP^i)_vv`;
- `P^ij_ai = U_ai`, step 08's equation with `Q_ai = G_σ[P^ij_oo + P^ij_vv]_ai + g_ai + ([F^i, P^j] + [F^j, P^i])_ai`, where `g` is the second-order XC potential (Task 10; zero here); `F^ij = G_σ[P^ij] + g`;
- `W = P F P`: `W^ij` is the sum of its nine second-order terms;
- `−∂α_ij/∂x = tr(P^ij h^x) + tr(P^i D_j^x) + tr(P^j D_i^x) + b^x(P^ij, P⁰) + b^x(P^i, P^j) + E_xc terms − tr(W^ij S^x)`, with `b^x(A, B) = Q^x[A + B] − Q^x[A] − Q^x[B]` and `Q^x` the two-electron gradient as a quadratic form in the spin densities.

`field_gradient_contract!(G, ws, eng, pairs; exx, coulomb)` computes the six sums `b^x(P^ij, P⁰) + b^x(P^i, P^j)` in one pass over the derivative quartets, as `jk_response!` does for J and K; the polarization identity would need 18 to 36 passes and subtract large numbers, and serves as its test. Fitted paths take the same sums as weights for `ri_three_center_gradient!`. `tr(P^i D_j^x)` is contracted in coordinate blocks.

`S_m = 45 α'² + 7 γ'²` from `dα/dQ_m = Σ_x (∂α/∂x) q_xm/√m_x` (`raman.rs:69-90`).

- [x] **Step 0: Evaluation form.** Passes over derivative quartets, cost per quartet against `eri_gradient_contract!`, bytes.
- [x] **Step 1: Failing tests.** `"field response: second order"` (`P^ij` against second differences of the SCF density in a field, water/STO-3G). `"field contract: polarization identity"` (random symmetric densities, restricted and unrestricted, each path). `"raman: gradient of alpha"` (`∂α/∂x` against `fd_reference` of Task 8's `α` over displaced geometries: H2/6-31G per push; water/STO-3G per push if within budget; OH and the RI paths `:checks`). `"raman: rigid motions"` (translation gives zero; rotation gives the commutator of `α` with the generator). `"raman: oracle"` (stored: 9.2775, 47.7997, 21.5509 at the captured frequencies; the tolerance measured once from the oracle's two finite differences and written down). Review Focus 4.
- [x] **Step 2: Implement; strict workload; time** `raman` on the water minimum. Commit `Add analytic Raman activities`.

### Task 10: Raman activities, Kohn–Sham

**Interfaces.** In `DFT`: `xc_second_potential!(V2, ws, P, P1)` (`g_ij`, six matrices) and `xc_gradient_field!(G, ws, P, P1, P2)` (the full second field derivative of `xc_gradient!(P(E))`: the basis terms with their mixed `P^i, P^j` parts, and the Becke-weight terms). Its first-order form, `tr(P2 V_xc^x)`, is `xc_potential_gradient!` of step 10b Task 1 (interface and tests in that plan): this task calls it if it exists and builds it as specified there if it comes first. Both tasks edit `dft/xc_second.jl` and `dft/xc_gradient.jl`. Per batch: `ρ, ∇ρ, τ` from `P⁰`, `P^i`, `P^ij` as second-order PureTaylor numbers; the XC derivatives by composition with PureXC's `Val(3)` outputs (D11); then the loops of `xc.jl` and `xc_gradient.jl`.

- [x] **Step 0: Evaluation form.** The cost of a two-variable second-order Taylor number per point, for three field pairs at a time, against `xc_gradient!`; bytes. The prototype lives in a module under `test/scans/` with the two policy lines and passes `test_signatures` and the code-shape check before it is timed.
- [x] **Step 1: Failing tests.** `"xc second potential: fd"` (second differences of the XC potential matrix along `P^i`, `P^j`; LDA, PBE, TPSS). `"xc gradient field: fd"` (second differences of `xc_gradient!` in the density). `"raman: ks translation"` (H2 PBE: the sum of `∂α/∂x` over the atoms is zero to the response tolerance; changed 2026-12-22, coordinator: that it is not zero without the weight term cannot hold, because each term of the grid is added to one atom and subtracted from another and so sums to zero by itself; the item tests instead that the derivative without the weight term misses the finite differences by more than 100 times their bound). `"raman: ks gradient of alpha"` (H2 PBE per push; water LDA and PBE0 `:checks`). `"raman: ks oracle"` (`water_pbe_631g_spectroscopy`, tolerance measured).
- [x] **Step 2: Implement; strict workload; time** `raman` PBE. Commit `Add Kohn-Sham Raman activities`.

### Task 11: Input paths

**Coming form (step 17 Task 1, after this task is on `main`):** `g(path; kw...)` calls a new method `g(inp::InputFile, path; echo = false, kw...)`, which holds the body; this concerns `tddft_from_input` and `spectroscopy_from_input`.

- [x] **Step 1: `tddft_from_input`.** `num_tddft_states`, `tddft_method`, `tddft_triplets`; the UV table, NTO summary, `.uv_peaks.csv`, `.uv_curve.csv`, `.ecd_peaks.csv`, `.ecd_curve.csv`, `.sf_states.csv` in the oracle's layout. NTO cubes, which the oracle's input path does not write, come with step 13's writer. `compute_soc` throws `NotImplemented` naming step 20, before the SCF.
- [x] **Step 2: `spectroscopy_from_input`.** One SCF, step 08's Hessian, IR, Raman, polarizability, PES, TDA of the input's own method, their tables, and `_peaks.csv` and `_curve.csv` for `.ir`, `.raman`, `.pes`, `.uv` and `.ecd` (`runners/spectroscopy.rs:256-343`). VCD and ROA: the report states that they are step 24's; `run nmr` throws naming step 24.
- [x] **Step 3: Tests** on H2 and water inputs, files read back; TrimCheck item per entry. Commits `Run TDDFT from input files`, `Run the spectroscopy input`.

### Task 12: Speed table and step gate

Task 12: complete (2026-12-23). The Kohn-Sham cells are timed again after the change of the kernel table in 252001b55; every cell is above 1, the smallest 1.27 (water PBE0 triplets at 4 threads, against an oracle without a kernel for triplets). CI run 51240180339 and Documentation run 51240180382 are green on c8f6008d3, which adds one assertion after the last source commit of the step, 1385e7c2d (the coverage gate of the run before it named a refusal that no per-push test called); the QuantumEngine test job took 22 min. The new source has no finite-difference step. All 19 mutation entries of the step are killed, each by its expected item, run before the last rebases. The review found no wrong result; its findings are fixed in f605d0783.

Open, in `QuantumEngine/docs/src/parity.md` with numbers and without an established cause: the spin-flip energies of O2 (2.9e-4 to 3.3e-4 eV) and the PBE Raman activity of water's antisymmetric stretch (39.06 against the oracle's 43.05 Å⁴/amu). Refused with an error: excited states in a solvent, in an electric field, with a Hubbard U, with a dispersion correction or with a double hybrid.

- [x] **Step 1:** Cells whose code changed since their timing are timed again; tables with both gates in `docs/src/response.md`, raw samples in `bench/results/`; D13 for any cell at or below 1.
- [x] **Step 2:** One full per-push suite; CI, Documentation and runic green; no finite-difference step in the new source; mutation run once. Commit `Complete QuantumEngine step 10`; one review against spec 10, PLAN.md and this plan.
- [x] **Step 3:** Report parity residuals, amendments, `parity.md` rows, and the handovers: step 20 (triplet states for spin–orbit coupling), 21 (excited-state gradients: `X ± Y` and the operator), 24 (`FieldResponse`).

Task 9: complete (2026-12-23; bef408bc3, f605d0783). `field_second_order` has no `!`: it returns its arrays. The open shells are the cations of water and ammonia: OH has no defined response to a field across its axis. `Response` uses `Geometry` and `Vibrations`. Speed-up on the water minimum 1239 and 589. Per push: "raman: gradient of alpha", "field contract: generic and errors"; the other items carry `:checks`.

Task 10: complete (2026-12-23; 2e83ec6af, f605d0783). Speed-up of water PBE/6-31G 60 and 46. Per push: "raman: ks h2", "xc field: workers, axes and errors". The prototype of Step 0 was removed after the choice; the cost of the chosen form is in `docs/src/dft.md`. The oracle's activity of the antisymmetric stretch with PBE differs by 10 % (`parity.md`, a broken test, cause not established). "raman: ks gradient of alpha" runs H2 (PBE), H2+ (PBE, TPSS), water (LDA, TPSS), the water cation (PBE0) and the fitted paths on H2 (PBE, PBE0), instead of water with LDA and PBE0 (2026-12-22): a hybrid, a meta-GGA and an open shell are covered at less cost. `run nmr` throws from `spectroscopy_from_input`, naming step 24.

Task 11: complete (2026-12-23; d86632cc8, f605d0783, 1385e7c2d). `tddft_from_input` returns energies and strengths as plain vectors, so that restricted and unrestricted runs have one type; its files are written when every result is there. `Response` uses `Geometry`, for the evaluator of an input file, which the layer test now lists. Both functions run Hartree–Fock and Kohn–Sham methods. With the precompile workload, the first call of `tddft_from_input` in a session takes 31 to 36 s with the Kohn–Sham methods and 7 s without them (Apple M6); the coordinator accepted the difference on 2026-12-23. `spectroscopy_from_input` refuses `tddft_triplets` and a `tddft_method` other than TDA.

## What step 10b needs from this step

Nothing it must wait for. The double-hybrid gradient needs the XC kernel, the response solver and `xc_potential_derivative!` from step 08, and the relaxed density from step 09. The roadmap lists step 10 as a dependency because `xc_kernel_contract!` was planned here; it moved to step 08. The coordinator amends PLAN.md's row for 10b and spec 10's "Needed by". If Task 10 is done first, `xc_gradient_field!` gives `tr(P² V_xc^x)` in one pass over the grid instead of `3N` matrices.

## Open questions

- **O9-10 (user).** The combined oracle run, stated once in the step 09 plan.
- **Papers** on the user's list and not there yet: Stratmann 1998 (S2), Martin 2003 (S3). No task waits for them.

## Evidence

**E1. The oracle at 8871d5f1.** `scf/tddft.rs`: spin-flip `:80-197` (right; exchange 0.5 for a pure functional); open shells `:199-277`: `Δε + (ia|jb)` within each spin, no αβ block, `_exx_fraction` unused, `f` set to 0.01 `:267`; closed shells `:278-450`: `A = Δε + 2J − c_x K + 2K_xc`, `B` the same without `Δε`, so `A − B` is `Δε` and `(A − B)(A + B)` is not symmetric, yet goes to a symmetric eigensolver; triplets `:468-532` without a kernel; full diagonalization always. `dft/kernel.rs`: `v2rho2` only, grid 50 × 110, `(ov)²` work per point. `runners/spectroscopy.rs:60`: Hartree–Fock is passed as a hybrid functional with ID 0, and `LibXC::new` panics when the lookup finds nothing (`libxc.rs:49-68`); whether ID 0 is found lies in a library this project does not open, so a run decides. `:244` (`run_mode spectroscopy`): Hartree–Fock takes the LDA kernel and no exchange; the stored table (first line 1.021946 Ha) is that. `polarizability.rs`: six SCFs at ±0.001 a.u. `raman.rs`: two polarizabilities per mode at ±0.01, modes below 50 cm⁻¹ get 0. `cphf_electric.rs`: uncoupled, not called by either. `nto.rs`: SVD, five pairs kept, overlap on a small grid, labels `:360-372`. `uv.rs`, `convolution.rs`: 1239.84 eV nm, Gaussian width 15 nm, 200 to 800 nm, 601 points.

**E2. Stored data.** `water_rhf_sto3g_spectroscopy` holds Raman activities 9.2775, 47.7997, 21.5509 Å⁴/amu, the polarizability tensor and the table above, only in its stdout. No TDDFT, polarizability or Raman cell exists.

**E3. Existing QE code.** `scf/stability.jl:533-680`: the Davidson iteration with diagonal preconditioner, unit and random seeds, restarts, one product per vector; `orbital_hessian_product!` is `s(A + B)` for real rotations. `Integrals.dipole`, `angular_momentum`. `WithField` for the finite-field tests. PureXC gives derivatives of any order. `Input` parses every TDDFT key. Searched 2026-12-22: no other Pure* package has an iterative eigensolver; KrylovKit 0.10.4 is pure Julia, but would replace code that exists.

**Sources.** S1, opened 2026-12-22: Crawford's Programming Project 12 (`github.com/CrawfordGroup/ProgrammingProjects`), `output_cis.txt` and `output_rpa1.txt` for STO-3G water: CIS triplets from 0.2872554996, singlets from 0.3564617587. S2, **not opened**: Stratmann, Scuseria, Frisch, J. Chem. Phys. 109, 8218 (1998), doi:10.1063/1.477483. S3, **not opened**: Martin, J. Chem. Phys. 118, 4775 (2003), doi:10.1063/1.1558471.
