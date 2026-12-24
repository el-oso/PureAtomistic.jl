# QuantumEngine step 04b (ROHF, ROKS and robust open-shell SCF) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Extend `QuantumEngine.SCF` with restricted open-shell Hartree–Fock (ROHF) and Kohn–Sham (ROKS, after step 05 Task 8), a superposition-of-atomic-densities guess with per-atom charge and spin (`SADGuess`), a stability analysis of converged RHF, UHF and ROHF solutions with an option to follow an instability, and the convergence aids that a measurement on Zn and Cu cluster models shows to be missing, so the MACE label runs on Zn/Cu metal–organic framework clusters (PLAN.md "Consumer requirements", priority 4) start from SCF runs that converge to the intended, stable state. ROHF matches an independent reference (the oracle has none); UHF and RHF runs on the target cases match the Rust oracle `quantum_engine` (commit 8871d5f1) where it reaches the same state, and QE is faster than the oracle on every whole-SCF row the oracle has.

**Architecture:**
- Everything lives in the existing module `SCF` (`src/scf/`); no new module and no new layer row. New files: `rohf.jl` (reference type, effective Fock, energy-weighted density), `sad.jl` (configuration table, atomic runs, molecular guess), `stability.jl` (Hessian–vector products, Davidson, follow).
- ROHF is a third reference, `RestrictedOpenReference <: AbstractReference` with `nspin = 2` (two densities, one orbital set). `SCFState{T, RestrictedOpenReference, 2, B}` reuses the UHF builder unchanged: `fock!` receives `(P_α, P_β)`, `(C, C)` and the two occupation vectors, so every J/K path, RI-K included, works as for UHF. Only the per-channel loop of `scf_step!` is replaced for this reference (one effective Fock, one DIIS, one Roothaan solve), by dispatch on the reference type; the RHF and UHF paths are not touched.
- `SADGuess` is a guess type beside `GWHGuess`, `CoreGuess` and `DensityGuess`, dispatched in `_guess!`; its atomic runs use `run_scf` on one-atom molecules with the molecule's basis on that atom.
- `stability` takes a converged `SCFResult` and a Fock builder (`fock_builder` with the result's method), forms Hessian–vector products from J/K of first-order densities (exact: the Fock build is linear in the density), and returns a `StabilityReport`.

**Tech Stack:** Julia 1.13; LinearAlgebra, StaticArrays, StrictMode, TypeContracts (all in `[deps]`). No new dependency of QuantumEngine. Tests: TestItems/TestItemRunner, StrictModeTest, TrimCheck, Aqua, ExplicitImports, OffsetArrays. Test-only reference outside the package's dependencies: the Fermi.jl environment `test/reference/fermi/` gains direct-minimization ROHF and ROKS scripts with PureTaylor (path dependency, the monorepo sibling) for the gradients and Optim for the minimizer (O1). ForwardDiff is added nowhere. Optim's closure, read from the depot's `Project.toml` files on 2026-12-18 (not yet resolved): Optim 8.0.1 and NLSolversBase 2.3.2 have no ForwardDiff dependency (only `[extras]`/`[weakdeps]`, and in DifferentiationInterface 0.7.22 only an extension); the closure has one `_jll`, `OpenLibm_jll` (through NaNMath, from Optim and LineSearches; a Julia standard-library JLL); older Optim releases (the depot's other copy) depend on ForwardDiff directly, so the environment's `[compat]` pins `Optim = "8"`. Task 0 Step 4 resolves the environment and confirms from its Manifest that ForwardDiff is absent and `OpenLibm_jll` is the only `_jll` beyond the allowed `libcint_jll`; any other `_jll` or binary package is reported to the user before the commit.

**Spec:** `04b-open-shell-scf.md` of the QuantumEngine rewrite specs (completed and amended on 2026-12-18 by this plan's author; Fable review pending), with `04-scf.md`, `PLAN.md` ("Roadmap order", "Gates between steps", "Progress measure", "Consumer requirements") and `99-open-questions.md` (Q-REFS). They live outside the repository; the coordinator hands them to each implementer and reviewer with this plan.

**Precondition.** Step 04 Tasks 1–12 on `main` (they are: step 04 stands at 19 of 22 tasks). Step 05 Task 8 (`KohnSham`, the KS SCF) is needed by the ROKS Tasks 6 and 7 and by the UKS rows of Task 8.

## User decisions (2026-12-18)

The user answered the plan's open questions on 2026-12-18.

| # | Question | Decision | Tasks |
|---|---|---|---|
| O1 | Independent ROHF reference (Q-REFS) | Direct minimization in the Fermi.jl test environment on libcint integrals; gradients by PureTaylor, not ForwardDiff; minimizer Optim, added to that environment only after its closure is checked for `_jll` and binary packages (any found is reported). ForwardDiff is added nowhere. | 0, 2, 7 |
| O2 | SAD as default | Opt-in only; `DefaultGuess` unchanged. Step 06's evaluator uses `SADGuess` for metal clusters. **Reversed for restricted runs by the user on 2026-12-24 (A1).** | 3, 10 |
| O3 | ROKS | Built here: the ROKS effective Fock with the XC potential (Russo, Martin, Hay, J. Chem. Phys. 101, 7729 (1994)), its SCF run, and tests (identities, the ROKS → RKS closed-shell limit, an independent reference by the same PureTaylor + Optim method with the XC energy). Starts after step 05 Task 8. ROKS stability goes to step 10 with UKS stability. | 6, 7 |
| O4 | UKS stability | Step 10. | 4a |
| O5 | Cluster-size runs | Cu2(HCOO)4 and Zn4O(HCOO)6 are acceptance runs outside the suite. | 8 |
| O6 | No small failing case | Then the target tests assert convergence to the intended state, no new aid is built, and the survey is the evidence. | 0, 5 |

## Amendment A1 (2026-12-24): atomic densities as the default of restricted runs

The user reversed O2 and D7 for restricted references on 2026-12-24: `DefaultGuess` starts a restricted run from `SADGuess()`, without the
start-up iterations of the mixing schedule. Where the superposition is not defined (an element above Kr, or a basis without the functions
that the ground-state configuration occupies) it stays the GWH guess, as it does for unrestricted and restricted open-shell runs.

Reason: from the GWH guess C32H66 (PBE, 6-31G) does not converge and tetraglycine takes 71 iterations. The divergence starts with the first
Roothaan step, on `½F + ½H`, and not with the guess: without the start-up iterations the same guess converges in 14 (`docs/src/scf.md`, "The default guess").

SCF iterations (6-31G, def2-SVP for the chloride; grid level 1; `energy_tol = 1e-8`; NC: not converged; `bench/survey/guess_survey.jl`):

| case | GWH, HF / PBE | default now, HF / PBE |
|---|---|---|
| H2 | 8 / 10 | 6 / 6 |
| water | 14 / 10 | 12 / 10 |
| benzene | 14 / 14 | 11 / 11 |
| tetraglycine | 24 / 71 | 20 / 22 |
| C32H66 | NC / NC | 13 / 15 |
| [ZnCl4]2− | 20 / 23 | 14 / 15 |

The converged energies agree. Over 400 random geometries of twelve small molecules (RHF) 3 runs fail against 6 from the GWH guess, and of
400 stretched ones 76 against 111. Leaving out the start-up iterations with the GWH guess fails in 16 and 116, so that smaller change was not taken.
For unrestricted runs the superposition ends in a higher state more often than in a lower one (42 against 22 of 384 H3 geometries), so they keep GWH.

D8 changes with it: the RI-K builder holds `nalpha` orbitals whatever the guess, and its one Fock build of the superposition takes the orbitals
in batches of that size. So a run needs no more memory than from the GWH guess, and none that was accepted is refused.
An atomic run refuses no threshold: where one lies below the floor of the atom, it takes a multiple of that floor, and the run of the molecule judges what the user gave. K+ in
6-31G with a commutator threshold of 1e-9 needs this: the floor of the neutral atom is 3.3e-9 and that of the ion 1.9e-10.

The nightly items before the change went to `main`: all of nightly shard 1, and of shard 2 the 252 items with a restricted SCF, or on the guess, the Fock
builder or the gradients. Left out were the items on code shape, signatures, StrictMode, trimming and allocations, those on integrals, basis sets, parsers, grids and model
potentials without an SCF, and the refusals of inputs. Six items failed: "rhf: floor" and "float32: below floor", because an atomic run refused the thresholds of the user, and
"rhf: guesses", "oniom: optimization", "polarizability: finite field" and "field response: second order", whose checks depended on the old start. These six ran again after the corrections and passed.

## Spec 04b changes (made with this plan on 2026-12-18; the coordinator records them in the step summary)

1. A table of what step 04 already has (DIIS, damping, density mixing, level shift, stabilizer, oscillation shift, smearing, GWH/core/density guesses, UHF ⟨S²⟩), read from `src/scf` on `main`; nothing in it is rebuilt.
2. The ROHF effective Fock written out (blocks c–o `F_β`, o–v `F_α`, c–v `½(F_α + F_β)`, derived from `dE = Σ_σ tr(F_σ dP_σ)`), Guest–Saunders canonicalization as the default with its citation, the canonicalization a stated option, DIIS on the off-diagonal blocks, the ROHF level shift, smearing refused.
3. The energy-weighted density `W = C · sym(Σ_σ n_σ Cᵀ F_σ C) · Cᵀ` for step 06 (valid for RHF, UHF, ROHF).
4. The SAD rule made concrete: spherically averaged restricted atomic runs from a cited configuration table, per-atom `charges` and `spins` (broken symmetry as a sign pattern), natural orbitals for the RI-K builders, input keys; `DefaultGuess` unchanged.
5. Convergence aids decided by measurement: a failure criterion (200 iterations, or a state other than the intended one), a ranked list of candidate fixes, and only measured-needed fixes built.
6. Stability analysis specified (Seeger–Pople, Hessian–vector products from J/K, Davidson, `follow`); UKS stability placed in step 10 (needs the XC kernel).
7. Acceptance tests completed: an independent ROHF in the Fermi.jl environment, identities, stability tests, target-class tests within the test budget, and acceptance runs outside the suite.
8. The oracle facts re-read at 8871d5f1 with file and line (ROHF only in the GUI; GWH guess; no SAD; no stability analysis).
9. The user decisions above: Scope 1b (ROKS, cited) and its acceptance tests; the reference method (PureTaylor + Optim); SAD opt-in; UKS and ROKS stability in step 10; the cluster runs outside the suite.

## Task order and parallelism

| Task | Needs | Can start | Runs in parallel with |
|---|---|---|---|
| 0 coordinator: record, survey, captures, ROHF reference, cells | — | now | 1, 3, 4a |
| 1 `RestrictedOpenReference`, effective Fock, W | — | now | 0, 3, 4a |
| 2 ROHF SCF run, result, checkpoint, input | 1; Task 0 Step 4 for the reference items only | after 1 | 3, 4a |
| 3 `SADGuess` | — | now | 0, 1, 2, 4a |
| 4a stability: RHF and UHF, follow | — | now | 0–3 |
| 4b stability: ROHF | 2, 4a | after 2 and 4a | 5 |
| 5 convergence aids and target-class tests | Task 0 Step 2 (survey); 2, 3, 4a | after those | 4b |
| 6 ROKS effective Fock and SCF run | 2; **step 05 Task 8** (KS SCF) | when 05.8 lands | 4b, 5, 7's Step 0 |
| 7 ROKS tests and independent reference | 6 | after 6 | 8 |
| 8 acceptance runs (queued jobs) | 5; step 05 Task 8 for the UKS rows | after 5 | 6, 7 |
| 9 speed-gate table (no re-run) | 2, 3, 5, 6, 8 | last | — |
| 10 step completion gate | 9 | last | — |

Tasks 1, 3 and 4a touch disjoint files (`rohf.jl`, `sad.jl`, `stability.jl`; the shared files `SCF.jl` exports, `test/strict/workload.jl`, `test/trim_tests.jl`, `mutations.toml`, `docs/src/scf.md` are merged by rebasing onto `main` before push). Task 2 and Task 3 both edit `state.jl` (`_guess!` and the reference dispatch in different functions) and `input.jl`: whichever lands later rebases and reruns the task gate of the files both touched, with the A/B of the `scf_rhf`/`scf_uhf` cells.

Local agents: Tasks 1, 3 and 4a are self-contained (one file set each, checks against FD, identities and existing kernels, no oracle run) and can go to a separate local agent with this plan, the task text, AGENTS.md and spec 04b. Task 7's Step 0 (the ROKS reference script) can go to the same kind of agent once Task 6 lands. Tasks 0, 2, 5, 6, 8, 9, 10 need oracle cells, captures or the survey and stay with the coordinator's dispatch.

Progress measure (PLAN.md): this plan has 12 tasks (0, 1, 2, 3, 4a, 4b, 5, 6, 7, 8, 9, 10). 04b counts with step 04 by the weighted-fraction rule: step 04's fraction becomes (tasks done in the step-04 plan + tasks done here) ÷ (22 + 12) = ÷ 34.

---

## Decisions (ruled; none blocks a task)

| # | Decision | Applied as | Tasks |
|---|---|---|---|
| D1 | The ROHF energy is the UHF expression of `P_α`, `P_β` from one `C` | `fock!` with two channels and `(C, C)`; no new Fock builder; `EnergyComponents` as UHF | 1, 2 |
| D2 | Effective Fock in the MO basis of the input orbitals | `R` by the block table of spec 04b; `F_R = S C R Cᵀ S`; `roothaan!` on `F_R` | 1, 2 |
| D3 | Canonicalization | Guest–Saunders (`A = B = ½` on cc, oo, vv) default; option `rohf_canonicalization::NTuple{3,T}` holds `(A_cc, A_oo, A_vv)` with `B = 1 − A`; a field of `SCFOptions`, validated finite | 1, 2 |
| D4 | ROHF DIIS error | the antisymmetrized off-diagonal blocks of `R`, in the orthonormal basis (`Xᵀ`-transformed is not needed: `R` is already orthonormal); its Frobenius norm is the commutator criterion; one `DIIS{T}` | 2 |
| D5 | ROHF level shift | in `R`: `+s` on the v–v diagonal, `+s/2` on the o–o diagonal; the configured, oscillation and stabilizer shifts add as in step 04 | 2 |
| D6 | ROHF and smearing | `smearing ≠ :none` with `RestrictedOpenReference` throws `ArgumentError` (`scf:`) in `SCFState` | 2 |
| D7 | `DefaultGuess` | unchanged (the oracle's starting points, spec 04); `SADGuess` is opt-in only (O2); step 06's evaluator passes it for metal clusters. **Amended on 2026-12-24 (A1)** | 3 |
| D8 | SAD natural orbitals and RI-K | the guess's channels as natural orbitals of `S^{1/2} P S^{1/2}` with fractional occupations; `SCFState` passes `max_occupied = max(nalpha, guess's occupied count)` to `fock_builder` before any pool opens. **Amended on 2026-12-24 (A1): `max_occupied` stays `nalpha`** | 3 |
| D9 | Hessian–vector products | exact by linearity: J/K of the symmetric first-order density with the result's builder; FD only in tests | 4a, 4b |
| D10 | Fixes for convergence | only those a Task 0 Step 2 failure needs, in spec 04b's order (a)–(d); a fix whose failure case is absent is not built | 5 |
| D11 | Unsupported combinations fail fast | `stability` on a Kohn–Sham result (UKS, RKS or ROKS) throws `NotImplemented("10 §KS stability", …)` (O3, O4); a double hybrid with `RestrictedOpenReference` throws `NotImplemented` naming step 09 (the open-shell PT2 term); smearing with ROKS throws as with ROHF | 4a, 6 |
| D12 | ROKS uses the ROHF machinery | the UKS Kohn–Sham matrices `F_α`, `F_β` of step 05's builder (called with `(P_α, P_β)` and `(C, C)`) go into `rohf_fock!`; no ROKS-specific operator (spec 04b Scope 1b) | 6 |

**Stops.** (1) A timed cell at or below 1 against the oracle, or a changed kernel slower than its base. (2) A new dependency of QuantumEngine. (3) An ROHF energy that differs from the independent reference by more than 1e-9 Ha without an explained cause (as `test/reference/fermi/GAP.md` explains the RHF one). (4) A StrictMode finding only an exemption would clear. (5) Clean room. (6) A reference that needs Python to build or run. (7) A target case that no tool of this step brings to the intended state: reported to the coordinator with the evidence, never accepted by loosening the definition of the intended state. A missing oracle cache entry is not a stop: the task names the key and the coordinator fills it.

## Global Constraints

The Global Constraints of the step-04 plan (`2026-12-02-qe-04-scf.md`, with standing rulings S1–S6) and of the step-06 plan (`2026-12-18-qe-06-gradients.md`: memory U3, tests U5, the user rulings of 2026-12-18) apply, with these restatements and additions. Where they differ, this section binds.

- StrictMode (:typestable, :noboxing) everywhere, :noalloc only on ! names, zero @strict_exempt; prototype code outside src/ lives in a module with the same @strict_policy and passes StrictModeTest test_signatures before any timing.
- Every new or changed src function is proved in the tests with StrictModeTest (test_signatures / test_compiled / @test_noalloc on its concrete signatures). User scope of 2026-12-18: the strict audit in tests covers entry points and hot paths.
- Timed or prototype kernels live in a module with @strict_policy and pass StrictModeTest test_signatures (:typestable, :noboxing) and the code-shape check before any timing.
- Each test file takes at most 5 minutes and 2 GB peak resident memory; the peak resident memory and wall time of every test file a task runs are measured and recorded in its commit body; a file over either is split or its cause fixed, never its checks weakened.
- No Python in any form: not as a dependency, a runtime, a reference program or a tool. No machine names or local paths in tracked files or commits.

- **Entry points and hot paths for the StrictModeTest proofs.** Entry points: `run_scf` and `SCFState` with `RestrictedOpenReference` (HF and, from Task 6, `KohnSham`) and with `SADGuess`, `stability`, `scf_from_input` with `method rohf` and `guess sad`. Hot paths: `rohf_fock!`, `energy_weighted_density!`, `scf_step!` on an ROHF state (`@test_noalloc`, water/STO-3G cation doublet and O2/STO-3G, `DirectJK`, `PackedJK`, `RIJK`, Float64 and Float32), `_sad_assemble!`, `orbital_hessian_product!`. Each in `test/strict/workload.jl` (judged by `test_compiled` in "StrictMode policy holds in QuantumEngine"), `test_signatures` for `(:typestable, :noboxing)`, and a `"<name>: allocation-free"` item (tag `:checks`) on each `!` kernel with preallocated workspaces.
- **StrictMode (package policy).** `@strict_policy (:typestable, :noboxing)` and `@strict_policy :noalloc only = r"!$"` stay the last two statements of `SCF`. Every name ending in `!` allocates nothing; a function that allocates has no `!`. A finding is fixed, never exempted, and a `!` is never dropped to escape `:noalloc`.
- **Cells and timing (rulings 3, 4 of step 06).** A cell is measured once, in the task that builds its code; Task 9 reuses those times and re-times only cells whose code changed after their measurement. A measurement longer than 2 seconds is taken once on both arms (QE after its warm-up call, the oracle's first call). Statistic: the median of per-call times, QE pooled over 7 rounds, the oracle from the per-kernel cache with commit provenance; raw samples kept; reported as speed-up = oracle / QE. Chairmarks for Julia arms, Criterion for the oracle harness. Timing runs use `--check-bounds=auto` (the session's `Base.JLOptions().check_bounds` printed); tests use `--check-bounds=yes`.
- **Memory (U3).** Every whole-SCF row records the peak resident memory of both arms beside its time. On a scaling row (benzene and larger; here the Cu2(HCOO)4 and Zn4O(HCOO)6 rows) a QE arm above the oracle's peak is a stop; on a smaller row it is reported only. The Julia runtime baseline is the one step 06 Task 0 Step 4 measures (or measured once in Task 0 here if that has not run), stated beside the table. Every task's evaluation form gives the bytes of its new buffers at benzene/6-31G* (`nao = 102`) and at the plan's 100-atom case (`nao = 1000`).
- **Speed by design.** Every computing task states its evaluation form before coding (the extra products per iteration over UHF, the cost of the atomic runs against one molecular Fock build, the J/K builds per Hessian–vector product) and the cells it must meet. A change to `scf_step!`, `_guess!` or `SCFState` carries an interleaved fresh-process A/B of base against head on the step-04 `scf_rhf` and `scf_uhf` cells (water/6-31G and O2/6-31G, 1 thread) with an A/A of the base for the noise band; a head below the band is a stop.
- **Tolerances.** Formulas or measured class pins (AGENTS.md classes (a)–(c)), never placeholders. FD items use the step-06 FD bound formula (Richardson estimate `t` plus the energy noise `δE/h`) with the SCFs at `energy_tol = 1e-12`, `commutator_tol = 1e-9`, `density_tol = 1e-10`. FD systems are the cheapest that prove the property, named per item: H atom, H2, water/STO-3G, OH and O2 in STO-3G or 6-31G; a transition-metal system appears in a test only in Task 5's target items.
- **Tiered checks.** *Inner loop:* the task's named `@testitem`s on a warm worker (`julia_run_testitems` or `QUANTUMENGINE_ONLY`). *Task gate before push:* the task's `scf.md`/`dft.md` sections with `@docs` entries and `parity.md` rows (Global Constraints, "Documentation") and a clean local docs build when public names or pages changed; the task's test files and those of every file it touched, under `--check-bounds=yes`; the StrictMode policy item and its failing control; TrimCheck items; the task's cells; the task's mutation entries (S6: the ROHF block assignment, the canonicalization, the SAD subshell spreading, the Hessian–vector product); docs built when a public name is added; one review. *After push:* CI on `main` runs the full suite (every workflow, watched to the end); a failure is fixed in the next commit before any other task lands.
- **Jobs and memory.** Runs over a minute go through `xcjob submit -m <GiB> -t <threads> -n <name>` (`--timing` for timing); Julia jobs at most 4 threads, 12 GB scope, 6 GB heap hint; on the Mac the queued jobs stay within 20 GB.
- **Generic code.** `AbstractArray` arguments honor arbitrary axes or declare `Base.require_one_based_indexing`; inputs are copied into workspace `Matrix{T}` buffers through `axes`, so `view`/`OffsetArray` inputs give `==` results. Float64 and Float32 (Float32 against Float64 by the step-04 Task 11 bound). No fast-math. No `@inbounds` without an end-to-end measured gain and a `--check-bounds=yes` test.
- **Documentation (user, 2026-12-18: "don't forget to update the docs").** Every task documents the public names and behavior it adds or changes in `QuantumEngine/docs/src/scf.md` (ROKS also in `docs/src/dft.md`), each public name with an `@docs` entry, in the same commit as the code; a task is not done with an undocumented public name. Each task that adds ROHF, ROKS, `SADGuess` or the stability analysis adds or updates its row in `docs/src/parity.md`: the item is beyond the oracle, with the oracle facts at 8871d5f1 by file and line (E1: ROHF only in `src/gui/app.rs:291`, `src/gui/panels/sidebar.rs:593`, `src/gui/file_io.rs:91`, rejected at `src/input/parser.rs:1165`; the guesses `src/scf/guess.rs:11`, `:23` and `src/scf/scf_cycle.rs:310`, with the mislabeled "SAD" text; no stability analysis under `src/scf`), and the independent reference that checks it (ROHF: Task 0 Step 4's direct minimization and Fermi.jl's UHF; ROKS: Task 7's reference; SAD: the atomic-density identities and the `GWHGuess` energies of Task 3; stability: the second central differences of the energy and the H2 instability of Tasks 4a and 4b). The task gate builds the docs locally whenever a public name or a docs page changed, and the build is clean (no missing `@docs` entry, no broken cross-reference, no warning promoted to an error by `docs/make.jl`).
- **Errors.** `ArgumentError` and `DimensionMismatch` start with `scf:`; messages via `@msg`.
- **Clean room.** The oracle's source at 8871d5f1 (`QUANTUM_ENGINE_ORACLE_SRC`) may be read, each port citing file and line. Libxc and rustxc source are never opened.
- **Repository hygiene.** Comments state present facts (no task labels); commit subject ≤ 50 characters where possible; body ends `Refs #6.`; author `PureBLAS <pureblas@users.noreply.github.com>`, trailer `Assisted-by: Claude <model> <noreply@anthropic.com>`. Each reviewed task is pushed to `main`.
- **Fixtures.** `Fixtures.water()`, `Fixtures.o2_triplet()`, `Fixtures.h2()`; new: `Fixtures.oh_radical()` (doublet; shared with step 06 Task 1, created by whichever lands first), `Fixtures.h_atom()`, and the target cases Task 0 Step 2 picks, each with its geometry source (a cited crystal structure or a cited computed geometry) in a comment.

## Review Focus

1. **ROHF block assignment.** The c–o, o–v and c–v blocks against the FD of the energy along each rotation type; a swapped `F_α`/`F_β` converges to a non-stationary point that only this check catches. Owner: Task 1.
2. **ROHF with RI-K.** The RI-K builder reads `C` and the occupations; `(C, C)` with α and β occupations must give the K of `P_α` and `P_β`. Checked `≈` the exact-K ROHF energy difference pattern of step 04's RHF/UHF RI items. Owner: Task 2.
3. **SAD with Cartesian d and f shells.** The s-type combination of a Cartesian d shell and the p-type combination of a Cartesian f shell belong to `l = 0` and `l = 1`; a classification by shell label alone puts wrong electron counts in the subshells. Owner: Task 3.
4. **Non-idempotent first density.** The first iteration from a SAD density: energy, DIIS error and the oracle's mixing schedule are defined for a density that is not a projector; the electron count of the guess differs from the molecule's when `charges` do not sum to its charge. Owner: Task 3.
5. **Stability on degenerate and near-degenerate solutions.** Davidson convergence with a near-zero eigenvalue (a rotation among degenerate open orbitals of O2); invariant rotations (within c, o, v) are excluded from the ROHF space. Owners: Tasks 4a, 4b.
6. **"Intended state".** The definition in spec 04b (lowest stable solution found over the guesses and spin patterns tried, with the expected d population) is applied as written; no case is declared passing on energy alone. Owner: Task 5.

---

## File structure

```
QuantumEngine/
  src/scf/rohf.jl          RestrictedOpenReference, rohf_fock!, energy_weighted_density!
  src/scf/sad.jl           ground-state configuration table, SADGuess, atomic runs, _sad_assemble!
  src/scf/stability.jl     StabilityReport, orbital_hessian_product!, stability
  src/scf/state.jl         the ROHF iteration (dispatch on the reference), _guess! for SADGuess
  src/scf/options.jl       rohf_canonicalization; the fixes Task 5 builds
  src/scf/results.jl       nspin of RestrictedOpenReference
  src/scf/population.jl    spin_contamination for ROHF
  src/scf/checkpoint.jl    ROHF round trip
  src/scf/input.jl         method rohf, guess sad|gwh|core, guess_charges, guess_spins
  src/input/{types,inp}.jl the Reference value RestrictedOpen and the guess keys
  test/scf_rohf_tests.jl, test/scf_sad_tests.jl, test/scf_stability_tests.jl, test/scf_metal_tests.jl
  test/reference/fermi/rohf.jl     independent ROHF (direct minimization, PureTaylor + Optim) and Fermi UHF
  bench/oracle_gate.jl             QE arms: scf_rohf, scf_uhf/scf_rhf on the target and acceptance cases
  test/scf_roks_tests.jl           ROKS items (Tasks 6, 7)
  test/reference/fermi/roks.jl     independent ROKS (direct minimization with the XC energy)
  bench/acceptance/open_shell.jl   Task 8's runs (queued jobs, recorded)
  docs/src/scf.md                  ROHF, SAD, stability sections; the record; gate tables
```

Modified besides: `src/scf/SCF.jl` (includes, exports, module docstring), `test/strict/workload.jl`, `test/trim_tests.jl`, `test/fixtures.jl`, `test/coverage/thresholds.toml`, `test/mutation/mutations.toml`, `test/oracle/references.toml` (via `capture.jl`), `docs/src/api.md`, `docs/src/parity.md`.

---

### Task 0: COORDINATOR STEP — record, survey, captures, ROHF reference, cells

**Files:** `docs/src/scf.md` (record, survey); `test/oracle/references.toml` and `captured/`; `test/reference/fermi/rohf.jl`, its `Project.toml`, `README.md`, `energies.toml`; `bench/oracle_gate.jl`; `bench/results/oracle_cache/`.

- [ ] **Step 1: Verify-then-port record** (an agent may do the reading; oracle source at 8871d5f1 only). In `docs/src/scf.md` "The oracle's open-shell paths", with file and line: the GUI ROHF and the parser's rejection; `scf_dispatch` by multiplicity; `core_hamiltonian_guess`, `gwh_guess`, `initial_density_guess`; the UHF stabilization paths spec 04 records (`uhf.rs`, `scf_cycle.rs:522-563`); the absence of SAD, stability and second-order steps. Check the citations of spec 04b against the papers (Guest–Saunders 1974 for the `A = B = ½` canonicalization; Seeger–Pople 1977; Roothaan 1960; Lehtola 2019) and the NIST ground-state configurations Task 3 tabulates; a mismatch is corrected in spec 04b and reported.
- [ ] **Step 2: Survey of the target class** (queued jobs, `xcjob submit -m 8 -t 4`; QE on `main` only, no new code). Candidates, def2-SVP (Cartesian, as QE and the oracle): Cu atom (doublet, intended 3d10 4s1), CuCl2 (linear, doublet, Cu(II)), [CuCl4]2− (doublet), Zn atom, ZnCl2, [Zn(H2O)4]2+, Zn(HCOO)2; geometries from cited sources. For each: UHF (open shell) or RHF from `DefaultGuess`, `GWHGuess`, `CoreGuess`, a `DensityGuess` with a broken-symmetry spin pattern where meaningful; default options, then `level_shift = 0.3`, then `damping = 0.5`; `max_iterations = 200`. Record per run: converged or not, iterations, energy, ⟨S²⟩, Mulliken d population of the metal, wall time and peak memory. Pick per metal the smallest case (by `nao`) that fails by spec 04b's criterion; if no candidate fails, the smallest Cu(II) open-shell case and the smallest Zn(II) case become the target tests and Task 5 builds no fix (D10; reported). The intended state of each case is decided after Task 4a lands (stability) and recorded in E2.
- [ ] **Step 3: Oracle captures** at 8871d5f1 (NOT POSSIBLE for every Zn and Cu case: the oracle stops at Ar, `src/system/periodic_table.rs:4-33`, recorded in `scf.md` and `parity.md`; no capture is made and the cases have no oracle arm), `scf_convergence` 1e-10: the target cases of Step 2 (UHF or RHF, the oracle's default guess) and the acceptance cases of Task 8 (Cu2(HCOO)4 triplet, Zn4O(HCOO)6) when one oracle call fits within 60 min; record energy, iterations and whether it converged, in `references.toml` and E2. A case the oracle does not converge, or converges to another state, is recorded as such (a parity row) and has no parity item.
- [ ] **Step 4: Independent ROHF reference** (`test/reference/fermi/rohf.jl`, outside QE's dependencies; PureTaylor (path) and Optim (`[compat]` `Optim = "8"`) added to that environment's `Project.toml`; resolve, then confirm from its Manifest that ForwardDiff is absent and that the only `_jll` packages are the allowed `libcint_jll` and `OpenLibm_jll` (Tech Stack); report any other `_jll` or binary package to the user before committing). On GaussianBasis/libcint integrals (S, H, the full ERI tensor), the ROHF determinant energy of `P_α`, `P_β` from `C = C₀ U(κ)` with `κ` antisymmetric over the c–o, c–v and o–v pairs and `U(κ) = exp(κ)` by a generic scaling-and-squaring Taylor series written in the script (it runs on PureTaylor numbers; LinearAlgebra's `exp` is used instead only if it is shown to accept them), minimized by Optim's LBFGS with the gradient by PureTaylor (one first-order directional derivative per rotation parameter), to a gradient norm 1e-10; the start from Fermi's UHF natural orbitals. Cases: O2 triplet and OH radical in 6-31G (no d shells, so Fermi's spherical-only shells equal QE's Cartesian ones; `rhf.jl` already checks the basis files), plus Fermi's UHF energies of the same cases. Write `energies.toml` and the README section (versions, settings, results).
- [ ] **Step 5: Gate keys and cache.** `oracle_gate.jl` gains the cases of Steps 2–3 on the existing `scf_uhf`/`scf_rhf` keys (QE arm with the guess and options Task 5 settles for each case; the oracle arm of each Zn and Cu case is not possible: oracle stops at Ar), and `scf_rohf` (QE only, no oracle arm: O2/6-31G and the Cu target case, compared against QE's own UHF per iteration). Fill the oracle cache with `xcjob submit --timing` on the Linux timing host (clock lock verified before and after), then the Mac; one oracle call per cell when a call exceeds 2 s. Commit `Extend the oracle gate to open-shell cases`.

### Task 1: ROHF reference, effective Fock and the energy-weighted density

**Files:** Create `src/scf/rohf.jl`, `test/scf_rohf_tests.jl` (kernel items); modify `src/scf/SCF.jl`, `src/scf/results.jl`, `src/scf/options.jl`, `test/strict/workload.jl`, `test/trim_tests.jl`, `test/fixtures.jl`, `docs/src/api.md`.

**Interfaces:**
- `RestrictedOpenReference <: AbstractReference`; `nspin(::RestrictedOpenReference) = 2`.
- `SCFOptions` gains `rohf_canonicalization::NTuple{3,T}` (default `(½, ½, ½)`, finite, validated).
- `rohf_fock!(FR, R, Fα, Fβ, C, nc, no, can, ws::EigenWorkspace{T}) -> FR`: `F̃_σ = Cᵀ F_σ C` by `mul!` into workspace buffers, the block table of spec 04b into `R` (orthonormal MO basis), `FR = S C R Cᵀ S` (passed as `SC = S C`, one buffer computed once per iteration). Allocates nothing.
- `rohf_gradient!(E, R, nc, no) -> E`: the antisymmetrized off-diagonal blocks of `R` (D4).
- `energy_weighted_density!(W, C, F::NTuple{N}, occ::NTuple{N}, ws) -> W`: `W = C · sym(Σ_σ diag(occ_σ) Cᵀ F_σ C) · Cᵀ` (spec 04b), for `N = 1, 2`.

- [ ] **Step 0: Evaluation form:** per iteration over UHF, `2` products `Cᵀ F_σ C` (`4n³`), the block fill (`n²`), `S C R Cᵀ S` (`4n³`, with `SC` reused); UHF does 2 Roothaan solves, ROHF 1. Buffers: 4 `n × n` matrices, 0.33 MB at `nao = 102`, 32 MB at `nao = 1000` (Float64).
- [ ] **Step 1: Failing tests:** `"rohf: blocks are the energy gradient"` (Review Focus 1): O2/STO-3G and OH/STO-3G at a non-converged `C`, each off-diagonal block of `R` against the central difference of the UHF-expression energy along the corresponding rotation `C exp(κ)`, FD bound formula, one rotation per block type per case; `"rohf: canonicalization"`: changing `can` changes only the diagonal blocks (`==` off-diagonal); `"rohf: closed shell"`: `no = 0` gives `R = F̃_α = F̃_β`; `"energy weighted density: rhf uhf"`: equals `Σ_i n_i ε_i C_i C_iᵀ` at converged water RHF and O2 UHF (class (b)); Float32 against Float64; generic `view`/`OffsetArray` inputs `==`; `"rohf_fock!: allocation-free"`, `"energy_weighted_density!: allocation-free"`; mutation entries for the block assignment.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS); module docstring updated.
- [ ] **Step 4: Task gate**; commit `Add the ROHF effective Fock operator`.

### Task 2: The ROHF SCF run, result, checkpoint and input

**Needs:** Task 1; Task 0 Step 4 for the `"rohf: independent reference"` item only.

**Files:** Modify `src/scf/state.jl`, `src/scf/population.jl`, `src/scf/checkpoint.jl`, `src/scf/input.jl`, `src/input/types.jl`, `src/input/inp.jl`, `test/scf_rohf_tests.jl`, `test/scf_checkpoint_tests.jl`, `test/scf_input_tests.jl`, `bench/oracle_gate.jl` (QE arm `scf_rohf`), `docs/src/scf.md`, `docs/src/parity.md`.

**Interfaces:** `SCFState(RestrictedOpenReference(), mol, bs, method; …)` (D6, D11 checks first); the ROHF iteration in `scf_step!` by dispatch on the reference (the per-channel loop of RHF/UHF unchanged): `fock!` on `(P_α, P_β)`, `(C, C)`; `rohf_fock!`; DIIS on `(F_R, E)`; mixing of `F_R` (`d > 0`: `(1 − d)F_R + d F_R,prev`; otherwise unmixed, as UHF); level shift D5; one `roothaan!`; `P_α`, `P_β` from the new `C`; density mixing by the step-04 rule. `_result` stores `C` for both channels and `ε` of `R`. `spin_contamination(::SCFResult{RestrictedOpenReference})` returns zero after checking the occupations. Checkpoint: the reference tag `rohf`. Input: `method rohf` (`Input.RestrictedOpen`), a `parity.md` row (the oracle rejects it).

- [ ] **Step 0: Evaluation form:** the iteration's cost against UHF's (one Fock build with two densities, as UHF; Task 1's products; one Roothaan solve instead of two); the `scf_rohf` cell is per iteration at most UHF's per iteration plus the A/A band.
- [ ] **Step 1: Failing tests:** `"rohf: independent reference"`: O2 triplet and OH radical/6-31G against Task 0 Step 4's energies, 1e-9 Ha (Stops 3); `"rohf: above uhf"`: `E_ROHF ≥ E_UHF` on both, against QE's UHF and Fermi's; `"rohf: closed shell equals rhf"`: water/6-31G energy and density, class (b); `"rohf: h atom"`: equals UHF and the lowest eigenvalue of the core Hamiltonian, class (b); `"rohf: canonicalization invariance"`: the non-default set `(A_cc, A_oo, A_vv) = (−½, ½, 3/2)` against the default, energy within the convergence bound; `"rohf: converged gradient"`: the final `‖E‖_F` below `commutator_tol`; `"rohf: every j/k path"`: `DirectJK`, `PackedJK`, `RIJ`, `RIJK`, `RIK` on OH/6-31G, RI against exact by step 04's RI bounds (Review Focus 2); `"rohf: level shift"`: `level_shift = 0.3` energy unchanged within the convergence bound; `"rohf: smearing refused"` `@test_throws` with its message; checkpoint round trip bitwise; `scf_from_input` with `method rohf`; Float32 against Float64; `"scf_step!: allocation-free"` on the ROHF state (paths and types as Global Constraints list).
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Measure** `scf_rohf` (O2/6-31G, 1 thread) per iteration against QE's `scf_uhf`, and the A/B of the step-04 `scf_rhf`/`scf_uhf` cells (`state.jl` changed): not slower than base.
- [ ] **Step 5: Task gate**; commit `Add restricted open-shell Hartree-Fock`.

### Task 3: The SAD guess

**Files:** Create `src/scf/sad.jl`, `test/scf_sad_tests.jl`; modify `src/scf/state.jl` (`_guess!`, `max_occupied`), `src/scf/input.jl`, `src/input/types.jl`, `src/input/inp.jl`, `src/scf/SCF.jl`, `test/strict/workload.jl`, `docs/src/scf.md`.

**Interfaces:**
- `ground_state_configuration(Z, charge) -> NTuple{4,Int}` (electrons in s, p, d, f), a table for Z = 1–36 and the ions the table names, NIST-cited (Task 0 Step 1 checks it); an atom or ion outside the table throws `ArgumentError` naming it.
- `SADGuess(; charges = nothing, spins = nothing)`; `_guess!(…, ::SADGuess, …)`: per distinct `(element, charge)` an atomic run (a restricted Hartree–Fock run of the atom through the SCFState machinery, not the public entry point (user 2026-12-18), with fractional occupations fixed by `l` as spec 04b states, the `l` of an MO by its largest Mulliken weight on the atom's `l`-classified AO combinations, Review Focus 3); cached in the guess call; `_sad_assemble!(P, Pα, Pβ, atoms_P, open_D, ranges, spins)` block-diagonal (allocation-free); natural orbitals per channel (D8).
- Input keys `guess sad|gwh|core`, `guess_charges q_1 … q_n`, `guess_spins m_1 … m_n` (lengths checked against the atom count, `inp:` messages).

- [ ] **Step 0: Evaluation form:** the atomic runs' cost (one per distinct element/charge, `nao_atom ≤ 36` for Cu/def2-SVP, `≤ 60` at def2-TZVP) against one molecular Fock build at benzene and at the 100-atom case; bytes held (the atomic densities, `Σ nao_A²`).
- [ ] **Step 1: Failing tests:** `"sad: atomic densities"`: H, C, O, Cl, Cu, Zn in def2-SVP: electron count `Z − q` (class (b)), dipole and quadrupole of the atomic density zero (class (b), spherical average), Ne and Zn: P is an RHF fixed point to the run's thresholds; the two SCF maps coincide at P (Fable ruling 2026-12-18); `"sad: cartesian d and f"` (Review Focus 3): Cu def2-SVP (`f` shell) subshell counts match the table; `"sad: spins"`: the guess's `tr((P_α − P_β) S)` equals `Σ m_A` and per-atom Mulliken spins equal `m_A`, class (b); out-of-range `m_A` throws; `"sad: water equals gwh"`: water/6-31G from `SADGuess` and `GWHGuess` agree within the convergence bound; `"sad: charged guess"` (Review Focus 4): `charges` that do not sum to the molecular charge still converge to the `GWHGuess` energy on H3O⁺/6-31G; `"sad: ri-k"`: RIJK water from SAD (D8) converges to the RIJK energy; input keys parsed and refused per `inp:` rules; Float32; `"_sad_assemble!: allocation-free"`.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Measure** the A/B of the `scf_rhf`/`scf_uhf` cells (`state.jl` changed): not slower than base; the SAD guess time on the Task 0 target cases as a share of their whole SCF (reported).
- [ ] **Step 5: Task gate**; commit `Add the superposition-of-atomic-densities guess`.

### Task 4a: Stability analysis for RHF and UHF, and following an instability

**Files:** Create `src/scf/stability.jl`, `test/scf_stability_tests.jl`; modify `src/scf/SCF.jl`, `test/strict/workload.jl`, `docs/src/scf.md`.

**Interfaces:**
- `StabilityReport{T}` (`eigenvalues::Vector{T}`, `vectors::Matrix{T}` in the rotation space, `kind::Symbol` of `:rhf_singlet`, `:rhf_triplet`, `:uhf`, `:rohf`, `stable::Bool`, `products::Int`).
- `orbital_hessian_product!(Hκ, ws, κ) -> Hκ`: the real orbital Hessian times `κ` (occupied × virtual per spin), from the first-order density `δP_σ = C_o κ_σ C_vᵀ + transpose` and J/K of `δP` with the result's builder (D9), plus the orbital-energy-difference term from `F̃`.
- `stability(res, mol, bs, method; kind, nroots = 1, tol, max_products, options) -> StabilityReport`: Davidson with the diagonal preconditioner; `stable` when the lowest eigenvalue `≥ −tol`.
- `run_scf(…; stability = :none | :check | :follow, max_follow = 3)`: `:check` logs the report; `:follow` rotates `C ← C exp(−λκ)` with `λ` from a line search on the energy and reruns from that `DensityGuess` (an RHF triplet instability is followed as UHF by a separate function, `run_scf_follow`, which logs the switch and always returns a UHF result; a restricted `run_scf` with `:follow` throws and names it; user 2026-12-18: a separate function), at most `max_follow` times; still unstable after that throws `SCFNotConverged` with the eigenvalue in the message.

- [ ] **Step 0: Evaluation form:** one Hessian–vector product = one J/K build on one (RHF) or two (UHF) densities plus `O(n² n_o)` products; the number of products to convergence measured on water and the Task 0 target cases, and their time against one SCF iteration (reported); bytes: the Davidson subspace `max_subspace × n_o n_v`.
- [ ] **Step 1: Failing tests:** `"stability: product is the second derivative"`: water/STO-3G RHF and O2/STO-3G UHF, `κᵀHκ` against the second central difference of the energy along `C exp(tκ)` for three random `κ`, FD bound formula; `"stability: h2 stretched"`: H2/6-31G at 4 bohr RHF has a negative triplet eigenvalue, `:follow` reaches the UHF energy of a broken-symmetry `DensityGuess` start (within the UHF convergence bound) with zero instability left; `"stability: stable cases"`: water RHF (singlet and triplet) and O2 UHF stable; `"stability: kohn-sham refused"` (D11) `@test_throws`; Float32 against Float64; `"orbital_hessian_product!: allocation-free"`; mutation entries for the product.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Task gate**; commit `Add the SCF stability analysis`.

### Task 4b: Stability analysis for ROHF

**Needs:** Tasks 2 and 4a.

**Files:** Modify `src/scf/stability.jl`, `test/scf_stability_tests.jl`.

**Interfaces:** `kind = :rohf`: the rotation space c–o, c–v, o–v (rotations within c, o, v excluded as invariant, Review Focus 5); the product from `δP_α`, `δP_β` of one `κ`, and the Fock-matrix term of the ROHF Hessian derived from `dE = Σ_σ tr(F_σ dP_σ)` (second order), stated in the docstring.

- [ ] **Step 1: Failing tests:** `"stability: rohf product"`: O2/STO-3G and OH/STO-3G, `κᵀHκ` against the second central difference of the ROHF energy along `C exp(tκ)`, FD bound formula; `"stability: rohf o2"`: O2/6-31G ROHF stable; the degenerate open pair of O2 gives no spurious negative eigenvalue (Review Focus 5); allocation item.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Task gate**; commit `Add the ROHF stability analysis`.

### Task 5: Convergence aids and the target-class tests

**Needs:** Task 0 Steps 2–3; Tasks 2, 3, 4a.

**Files:** Create `test/scf_metal_tests.jl`; modify `src/scf/options.jl`, `src/scf/state.jl`, `src/scf/stabilize.jl` (only for a fix D10 requires), `bench/oracle_gate.jl`, `docs/src/scf.md`, `docs/src/parity.md`, `test/fixtures.jl`.

- [ ] **Step 1: Intended states.** For each target case, rerun the survey's starts with `SADGuess` (and the spin patterns of spec 04b) and `stability = :check`; the intended state is the lowest stable solution with the expected d population (Review Focus 6). Record each case's runs, the intended state and which configurations reach it in E2 and `docs/src/scf.md`.
- [ ] **Step 2: Fixes (D10).** For each failure that SAD, spin patterns and `stability = :follow` do not cure, build the first fix of spec 04b's list (a)–(d) that cures it, one fix per commit, each with its option (validated, `scf:` message), docstring and a test that fails without it on that case; a failure no fix cures is Stops 7. When nothing fails, no option is added and the evidence is recorded.
- [ ] **Step 3: Failing tests (target class, `test/scf_metal_tests.jl`, within 5 min and 2 GB):** `"metal: cu"`: the Cu target case from the configuration that failed in step 04 now converges to its intended state (energy within the UHF convergence bound of the recorded one, ⟨S²⟩, d population, stability positive), and the step-04 failure is shown in the same item (the default-guess run fails by spec 04b's criterion, asserted, so the test proves the change); `"metal: zn"` likewise; `"metal: oracle"`: parity on each target case the oracle converged to the same state (UHF 1e-7 Ha, RHF 1e-9 Ha; Q-BOYSPARITY rule of spec 04 if needed) -- not possible: oracle stops at Ar (no item); each item's wall time and peak memory in the commit body.
- [ ] **Step 4: Measure** the target-case whole-SCF rows (QE with the configuration of Step 1 against the oracle's default run) (the oracle arm: not possible, oracle stops at Ar; QE rows only), 1 and 4 threads, with peak memory of both arms; every row above 1; a case the oracle does not converge is reported with that fact, not timed. A/B of `scf_rhf`/`scf_uhf` when `state.jl` or `stabilize.jl` changed.
- [ ] **Step 5: Task gate**; commit `Converge the Zn and Cu target cases`.

### Task 6: ROKS effective Fock and SCF run

**Needs:** Task 2; step 05 Task 8 (`KohnSham`, `KSBuilder`) on `main`.

**Files:** Modify `src/scf/state.jl` (the ROHF iteration accepts a `KSBuilder`), `src/scf/rohf.jl` (docstrings), `src/scf/input.jl` and `src/input/{types,inp}.jl` (a restricted open-shell reference for DFT methods), `src/dft/` only where `KohnSham` checks its reference; create `test/scf_roks_tests.jl`; modify `bench/oracle_gate.jl` (QE arm `scf_roks`), `test/strict/workload.jl`, `docs/src/scf.md`, `docs/src/dft.md`.

**Interfaces:** `SCFState(RestrictedOpenReference(), mol, bs, KohnSham(spec, jk); …)` builds step 05's builder for two channels; the ROHF iteration of Task 2 runs unchanged with `F_α`, `F_β` from that builder (D12); the energy components are the UKS ones (`xc` included). D11 throws. Input: the restricted open-shell reference selectable for DFT methods (the task states the key and its `parity.md` row: the oracle has no ROKS).

- [ ] **Step 0: Correspondence with the source.** Read Russo, Martin, Hay (1994) and state in `docs/src/scf.md` how its operators (closed-shell exchange replaced by `F^{xc,β}`, open-shell exchange by `F^{xc,α} − F^{xc,β}`) map onto the block table of spec 04b; a difference is reported to the coordinator before code.
- [ ] **Step 1: Failing tests:** `"roks: blocks are the energy gradient"`: O2/STO-3G and OH/STO-3G PBE, at grid level 1, each off-diagonal block of `R` against the central difference of the ROKS energy along its rotation type (FD bound formula); `"roks: closed shell equals rks"`: water/6-31G PBE and B3LYP, energy and density class (b); `"roks: h atom"`: equals UKS, class (b); `"roks: above uks"`: `E_ROKS ≥ E_UKS` for O2 and OH, PBE and B3LYP; `"roks: canonicalization invariance"`; `"roks: refused"`: smearing, double hybrid, stability (D11) `@test_throws` with their messages; `"scf_step!: allocation-free"` on a ROKS state (O2/STO-3G PBE, `DirectJK`, Float64 and Float32); Float32 against Float64.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Measure** `scf_roks` (O2/6-31G PBE, 1 thread) per iteration against QE's UKS per iteration: not slower beyond the A/A band; the A/B of the step-04 cells and step 05's `vxc_uks` cells when a file they run changed.
- [ ] **Step 5: Task gate**; commit `Add restricted open-shell Kohn-Sham`.

### Task 7: ROKS independent reference

**Needs:** Task 6.

**Files:** Create `test/reference/fermi/roks.jl`; modify that environment's `README.md` and `energies.toml`, `test/scf_roks_tests.jl`.

- [ ] **Step 0: Reference script** (Task 0 Step 4's method): the ROKS energy functional of `P_α`, `P_β` from `C₀ U(κ)` minimized by Optim's LBFGS with PureTaylor gradients; J and K from libcint (GaussianBasis); the XC energy on QE's `MolecularGrid` with QE's AO evaluation and PureXC (shared with QE, stated in the README: the reference checks the effective Fock and the SCF algorithm, not the XC evaluation, which step 05 checks against Libxc); grid level and functional as the test items. Cases: O2 triplet and OH radical/6-31G, PBE and B3LYP. The environment gains QuantumEngine and PureXC by path for the grid and XC only.
- [ ] **Step 1: Failing test:** `"roks: independent reference"`: the four cases against the reference energies, within the sum of the two runs' convergence bounds (class (b), stated); a gap above it is Stops 3.
- [ ] **Step 2:** Run, record versions and results in the README; task gate; commit `Add the independent ROKS reference`.

### Task 8: Acceptance runs (queued jobs, outside the test suite)

**Needs:** Task 5; step 05 Task 8 on `main` for the UKS rows (they land as a follow-up commit when it does).

**Files:** Create `bench/acceptance/open_shell.jl`; modify `docs/src/scf.md`, `bench/oracle_gate.jl`.

- [ ] **Step 1:** Cu2(HCOO)4 (paddlewheel cut from the HKUST-1 crystal structure, formate-capped, source cited) as triplet (UHF and ROHF) and broken-symmetry singlet (UHF, `guess_spins 1 -1`), Zn4O(HCOO)6 (cut from the MOF-5 structure, source cited) RHF, def2-SVP, `xcjob submit -m 12 -t 4`: converged, stable, intended state (d populations, ⟨S²⟩), iterations, wall time, peak memory; the triplet–singlet splitting recorded (no reference value is claimed).
- [ ] **Step 2:** The same with UKS PBE (stability skipped, O4) once step 05 Task 8 is on `main`, and the Cu2(HCOO)4 triplet with ROKS PBE once Task 6 lands.
- [ ] **Step 3: Measure** the scaling rows (Cu2(HCOO)4 UHF triplet, Zn4O(HCOO)6 RHF) against the oracle where Task 0 Step 3 captured them, one call per arm (over 2 s), 4 threads, peak memory of both arms; QE above the oracle's peak is a stop.
- [ ] **Step 4:** Commit `Record the open-shell acceptance runs`.

### Task 9: Speed-gate table

Every cell was measured in its task. This task writes the table and re-times only cells whose code changed after their measurement.

- [ ] **Step 1:** List each cell with the commit it was timed at; for each cell whose code (per `git diff` of the files it runs) changed since, COORDINATOR STEP: re-time on the Linux timing host and the Mac (`oracle_gate.jl measure --kernels <names>`, `xcjob submit --timing`, oracle arms from the cache).
- [ ] **Step 2:** Tables in `docs/src/scf.md` (speed-up, peak memory of both arms, the runtime baseline beside them), raw samples in `bench/results/oracle_gate_open_shell_<date>.json`; commit `Add the open-shell speed gate results`.

### Task 10: Step completion gate

- [x] **Step 1:** Every task complete; a clean docs build on the final `main` (the Documentation workflow; no local rerun of what CI builds), with every public name of this step in `scf.md` or `dft.md` under `@docs` and the `parity.md` rows for ROHF, ROKS, `SADGuess` and stability present with their oracle facts and references (Global Constraints, "Documentation"); CI on `main` green (the per-push suite of `test/enabled.toml`, every workflow including Documentation; ruling of the user, 2026-12-20: the per-push suite replaces the full suite and the 5-min-per-file rule for this gate); no scaling row above the oracle's memory. The full mutation runner runs once over this step's entries, but does not block the gate (ruling of the user, 2026-12-21: "keep running it, but it is not blocking for the step"); its result is recorded when it finishes. Met on 2026-12-21: CI and Documentation green on `3613e0d3` and `edc9a6a7` with every item of `test/enabled.toml`; `runic --check QuantumEngine/src QuantumEngine/test` clean at `5e2ce9e0`.
- [x] **Step 2:** Commit `Complete QuantumEngine step 04b`; one review against spec 04b, PLAN.md and this plan; fixes on `main`.
- [x] **Step 3: Report** to the coordinator: the ROHF and ROKS residuals against the independent references, the target cases and their intended states, the fixes built (or the evidence that none was needed), the gate table, the spec changes, the `parity.md` rows, and the handoffs: step 06 (`energy_weighted_density!` for ROHF; the evaluator's first call with `SADGuess` on metal clusters, per O2), step 10 (UKS and ROKS stability, O3, O4), step 09 (the open-shell PT2 term for double hybrids with ROKS).

---

## Self-review

1. **Spec coverage.** ROKS (spec scope 1b): effective Fock with the XC potential and its source (6), SCF run, identities and RKS limit (6), independent reference (7). ROHF (spec scope 1): effective Fock with citation and canonicalization (1), DIIS on the ROHF gradient, level shift, energy, ⟨S²⟩, checkpoint, input (2), W for step 06 (1). SAD with per-atom charge and spin, broken symmetry, RI-K natural orbitals (3). Convergence aids measured on the target class, fixes only where measured (0 Step 2, 5). Stability for RHF, UHF (4a), ROHF (4b), with follow (4a). Acceptance: independent ROHF reference and identities (0 Step 4, 1, 2), SAD properties (3), stability tests (4a, 4b), target class with oracle parity (5), cluster acceptance runs (8), memory and test budget (Global Constraints, 9, 10).
2. **Not settled here, each with its handling:** which small cases fail under step 04 (Task 0 Step 2, rule D10, O6); the correspondence of Russo–Martin–Hay's operators with the block table (Task 6 Step 0); the intended states (Task 5 Step 1); which fixes are built (Task 5 Step 2); whether the oracle converges on the target and acceptance cases (Task 0 Step 3); the attribution of the Guest–Saunders canonicalization (Task 0 Step 1).
3. **Names:** `RestrictedOpenReference` (HF and `KohnSham`), `rohf_fock!`, `rohf_gradient!`, `energy_weighted_density!`, `SCFOptions.rohf_canonicalization`, `SADGuess`, `ground_state_configuration`, `_sad_assemble!`, `StabilityReport`, `orbital_hessian_product!`, `stability`, `run_scf(…; stability, max_follow)`, input `method rohf`, `guess`, `guess_charges`, `guess_spins`.

## Appendix: Evidence

**E1. The oracle at 8871d5f1, read on 2026-12-18** (`QUANTUM_ENGINE_ORACLE_SRC` at 8871d5f15a937a6a950df38dfbbd979ca714d9a9). ROHF only in `src/gui/app.rs:291` (enum), `src/gui/panels/sidebar.rs:593` (menu), `src/gui/file_io.rs:91` (writes `rohf`); `src/input/parser.rs:1127` maps `rhf`, `hf`, `uhf` to `Method::RHF` and `:1165` rejects any other name ("Unknown method"). `scf_dispatch` (`src/scf/scf_cycle.rs`, after `:316`) sends multiplicity 1 to `scf_cycle` and others to `uhf::uhf_cycle`. `src/scf/guess.rs`: `core_hamiltonian_guess` (`:11`), `gwh_guess` (`:23`, factor 1.75); the file header says "SAD-like"; `initial_density_guess` (`scf_cycle.rs:310`) is GWH. No stability analysis, orbital Hessian or second-order SCF under `src/scf`; the only "stability" strings there are the UHF auto-stabilizer messages (`uhf.rs:260-286`).

**E2. Survey, captures and intended states** (Task 0 Steps 2–4, Task 5 Step 1). Survey and SAD starts: `QuantumEngine/docs/src/scf.md`, "Survey of the Zn and Cu target class". Captures: none, the oracle stops at Ar.

**E3. Step 04 on `main`, read on 2026-12-18.** `src/scf/state.jl`: `scf_step!` loops over channels with per-channel DIIS, `_mix!` (RHF schedule; UHF unmixed unless `damping > 0`), level shift from iteration 1 by `level_shift!` (`stabilize.jl`, `F += s(S − SPS)`), density mixing `½/½` while `sign_flips ≥ 2 || iter < 3` without DIIS; `_guess_kind(DefaultGuess)` is GWH (restricted) and core with `beta_break` (unrestricted). `stabilize.jl`: the oracle's stabilizer constants (damping step 0.15 ≤ 0.9, shift 0.1 ≤ 2.0 Ha, jump trigger `min(diis_reset_threshold, 0.01)`, oscillation shift 0.2 Ha). `fock.jl` `fock!` takes `C` and `occ` per channel (read only by the RI-K builders). `population.jl` `spin_contamination` is defined for `UnrestrictedReference` only.
