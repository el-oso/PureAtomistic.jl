# QuantumEngine step 06 (analytic nuclear gradients) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add the module `QuantumEngine.Gradients`: analytic nuclear gradients of converged Hartree–Fock and Kohn–Sham energies (restricted and unrestricted, every J/K path of step 04: `PackedJK`, `DirectJK`, `RIJ`, `RIJK`, `RIK`), with the nuclear-repulsion, one-electron, Pulay, two-electron and exchange–correlation terms, the XC term including the Becke weight derivative on the SCF's own grid. These gradients are the forces of the PureMLIP/MACE training labels (PLAN.md "Consumer requirements", priority 1). Every gradient matches central finite differences of the energy, and the oracle's captured gradient where the oracle has one; QE is faster than the Rust oracle `quantum_engine` (commit 8871d5f1) on every gradient cell it has, at 1 and 4 threads.

**Architecture:**
- One module, `src/gradients/Gradients.jl`, above `SCF` and `DFT` in the layer graph: `Gradients → (SCF, DFT, Integrals, Basis, System, Errors)` and PureTaylor. Each task registers the rows its code uses in `test/layers_tests.jl`.
- Kernels stay in the module that owns their data: the derivative integrals are step 03's (`overlap_gradient!`, `kinetic_gradient!`, `nuclear_attraction_gradient!`, `eri_gradient_contract!`, `ri_three_center_gradient!`, `ri_two_center_gradient!`); AO second derivatives, the Becke weight-derivative contraction and the XC gradient per batch live in `DFT` (they read `AOBatch` and `MolecularGrid` internals); `Gradients` holds the assembly, the energy-weighted density, the nuclear-repulsion term and the RI J/K gradient assembly.
- Accumulation is `natom × 3` (the layout of step 03's kernels, indexed through axes); the public `GradientResult.total` and each component are `3 × natom` (spec 06), written once at the end of `gradient!`.
- `GradientWorkspace(mol, bs, builder; nworkers)` (allocating) is built from the SCF's Fock builder (`HFBuilder`, `RIBuilder`, and from step 05 Task 8 `KSBuilder`), reusing its grid (spec design 5); `gradient!(res::GradientResult, gws, scf::SCFResult) -> res` is allocation-free; `gradient(mol, bs, scf, builder; nworkers) -> GradientResult` builds, runs and closes the workspace.

**Tech Stack:** Julia 1.13; LinearAlgebra, StaticArrays, StrictMode, TypeContracts, PureTaylor, PureXC (all already in `[deps]`). No new dependency. Tests: TestItems/TestItemRunner, StrictModeTest, TrimCheck, Aqua, ExplicitImports, OffsetArrays.

**Spec:** `06-gradients.md` of the QuantumEngine rewrite specs, with `00-overview.md`, `PLAN.md` (roadmap, "Derivatives by automatic differentiation", "Progress measure", "Consumer requirements"), `05-dft.md`, `09-post-hf.md` (MP2 gradient) and `99-open-questions.md` (Q-DETERMINISM, Q-DERIVINT, Q-AUXDEFAULT). They live outside the repository; the coordinator hands them to each implementer and reviewer with this plan. Spec 06 describes the oracle at 4a78a1d; where 8871d5f1 differs, Evidence E1 and the amendments below bind.

## User decisions (2026-12-18)

The user chose the recommended answer to each question below on 2026-12-18.

| # | Question | Decision | Tasks |
|---|---|---|---|
| Q1 | Spec 06's oracle test "the PBE/6-31G water optimization reproduces the final geometry to 1e-4 Å" needs step 07's optimizer. Move it to step 07? | Yes. Step 06 checks the oracle's first-step gradient norm (recaptured at 8871d5f1) and the oracle's full gradient vectors from the harness (Task 0); step 07's plan carries the optimization test. | 0, 9 |
| Q2 | MP2 and double-hybrid gradients (Z-vector relaxed density) are in spec 06's design list and spec 09's tests. Build them in step 09? | Yes, in step 09 (spec 09 owns `mp2_relaxed_density` and its FD test). Until then `gradient` on a double hybrid (`pt2(spec) ≠ (0, 0)`) throws `NotImplemented("09-post-hf §MP2 gradient", …)`; the oracle's double-hybrid gradient omits the PT2 term (E1), so there is no parity to keep. | 11 |
| Q3 | Spec 06 asks rotational invariance `Σ R_A × G_A = 0` to 1e-8. A Lebedev grid is not rotationally invariant, so a DFT energy changes under rigid rotation and its torque is not zero. Apply 1e-8 to Hartree–Fock only, and for DFT check the torque against the central difference of the energy under a rigid rotation? | Yes (Tasks 8, 9). | 8, 9 |
| Q4 | The dispersion gradient (consumer priority 2) stays in step 14 (Q-D3 still open)? | Yes. `GradientResult` has no `dispersion` component until step 14 adds it; a `dispersion = true` request throws naming step 14. | 1 |

## Spec 06 amendments (made by this plan; the coordinator records them in the step summary)

1. Oracle commit 8871d5f1. `gradients/total.rs` is unchanged from 4a78a1d; `dft_xc.rs`, `dft_xc_spin.rs`, `ri.rs` and `mp2.rs` changed (E1). The spec's optimization values (−76.300457324010, the |grad| sequence) are 4a78a1d's, computed on the defective Lebedev tables, and are recaptured in Task 0.
2. Derivative integrals are step 03's shift-relation kernels (Q-DERIVINT option (c), reason stated in `overlap_gradient!`'s docstring); translational invariance is already used there (spec design 1 holds). Every new derivative in this step is by PureTaylor AD unless a hand form is measured faster on a timed cell (Global Constraints, "AD").
3. Components: the `NamedTuple` holds the terms this step computes, `(nuclear, one_electron, pulay, two_electron, xc, xc_weight)`; steps 11 and 14 add `solvation` and `dispersion`. The field type is concrete (`GradientResult{T,C<:NamedTuple}`).
4. Determinism at 4 threads (the job cap), not 8, as step 05 amendment 5.
5. The auxiliary default is def2-universal-jkfit (Q-AUXDEFAULT), not the oracle's def2-SVP-JKFIT; a missing auxiliary basis throws (spec design 4).
6. A gradient of an SCF run under a decorator (`WithField`, `WithHubbard`) throws `NotImplemented` naming the term; the oracle silently drops both terms from its gradient (a `parity.md` row). The field gradient needs dipole-integral derivatives, which no step yet provides.
7. The oracle's RI-K gradient differentiates the closed-shell exchange energy without its factor ½ (`ri.rs:307`, measured in step 03, commit 2c001add): QE differentiates the energy its SCF minimizes; a `parity.md` row, and the RI-K parity items compare against the oracle's value with that factor applied.

**Precondition.** Steps 03–04 on `main`; step 05 Tasks 1–7 on `main` (registry, grids, AOs, densities, restricted and unrestricted XC). Tasks 9–11 wait for step 05 Tasks 8, 9 and 11 (below).

## Task order and parallelism

| Task | Needs | Can start | Runs in parallel with |
|---|---|---|---|
| 0 coordinator: record, captures, harness, cache | — | now | all |
| 1 module, `GradientResult`, nuclear repulsion, W | — | now | 0, 4, 5 |
| 2 one-electron and Pulay terms | 1 | after 1 | 3, 4, 5, 6, 7 |
| 3 two-electron terms, every J/K path | 1 | after 1 | 2, 4, 5, 6, 7 |
| 4 AO second derivatives on a batch (`DFT`) | — | now | 0–3, 5 |
| 5 Becke weight-derivative contraction (`DFT`) | — | now | 0–4 |
| 6 restricted XC gradient at fixed density | 4, 5 | after 4, 5 | 2, 3, 8 |
| 7 unrestricted XC gradient | 6 Step 3 | after 6.3 | 2, 3, 8 |
| 8 HF gradient: assembly, RHF/UHF, all paths | 1, 2, 3; Task 0 Step 3 for the parity items only | after 1–3 | 6, 7 |
| 9 KS gradient: RKS/UKS assembly | 6, 7, 8; **step 05 Task 8** (KS SCF) | when 05.8 lands | 10 |
| 10 meta-GGA XC gradient (τ) | 6, 7, 9; **step 05 Task 9** (meta-GGA) | when 05.9 lands | 11 |
| 11 double-hybrid guard | 9; **step 05 Task 11** (double hybrids) | when 05.11 lands | 10 |
| 12 speed-gate table (no re-run) | 2, 3, 6–11 | last | — |
| 13 step completion gate | 12 | last | — |

Start today: Task 0 (coordinator), Tasks 1, 4, 5 in parallel; Tasks 2 and 3 in parallel once Task 1 lands; Task 6 once 4 and 5 land, then 7; Task 8 once 1–3 land. Parallel tasks work in their own worktrees from `main` and touch disjoint `src` files; the shared files (`Gradients.jl` and `DFT.jl` exports, `test/strict/workload.jl`, `test/trim_tests.jl`, `test/layers_tests.jl`, `mutations.toml`, `docs/src/api.md`) are merged by rebasing onto `main` before push.

Local agents: Tasks 1, 2, 4 and 5 are self-contained (one file set each, hard checks against AD, FD or an existing kernel, no oracle run) and can go to a separate local agent with this plan, the task text, AGENTS.md and the spec 06 sections they implement. The others need oracle cells or cross-module design and stay with the coordinator's dispatch.

Progress measure (PLAN.md): this plan has 14 tasks (0–13).

---

## Decisions (ruled; none blocks a task)

| # | Decision | Applied as | Tasks |
|---|---|---|---|
| D1 | `n_occ` and W from the SCF result | `W^σ = Σ_i n_i^σ ε_i^σ C_i^σ C_i^σᵀ` from `scf.occupations`, `mo_energies`, `mo_coefficients`; the occupation sums must equal `scf.n_alpha`, `scf.n_beta` (restricted: `n_alpha + n_beta`) within `4 n eps(T)`, else `ArgumentError` (`gradients:`). Correct for fractional (smeared) occupations, whose energy is the Mermin free energy. Never Σ Z (spec design 2) | 1, 8 |
| D2 | Exact-exchange fraction | Read once from the builder (`exact_exchange(builder)`); the K gradient is scaled by it on every path; `a_x = 0` skips K | 3, 8, 9 |
| D3 | Exact K alone | `eri_gradient_contract!` gains the keyword `coulomb::Real = 1` (the factor of the J term), so `RIJ` (RI-J + exact K) takes K in one pass instead of the oracle's two (`(exx = x) − (exx = 0)`) | 3 |
| D4 | XC grid convention | The XC gradient reuses the SCF's `MolecularGrid`; each point moves with its host atom (`atom_of_point`); every basis and weight term is added to its atom and subtracted from the host, so `Σ_A G_A = 0` holds term by term | 5, 6, 7 |
| D5 | Becke weight term without the 4-D array | `becke_weight_gradient_contract!(G, mol, points, hosts, c, ws)` adds `Σ_p c_p ∂w_host(p)/∂X_D / w_host(p)` for `D ≠ host` and its negative to the host, one point at a time with `O(natom)` scratch; the `3 × n × n × npts` array of `becke_weight_gradient!` is not formed (at 100 atoms it would be 61 MB per batch) | 5 |
| D6 | Reductions | Per-worker `natom × 3` accumulators reduced in worker order, batches chunked as step 05 A5: results `==` across runs at a fixed worker count | 6, 7 |
| D7 | Unsupported terms fail fast | Double hybrid (Q2), decorators (amendment 6), ECPs (Q-ECP, step 14), dispersion (Q4): `NotImplemented` naming the step | 1, 8, 9, 11 |

**Stops.** (1) A timed cell at or below 1 against the oracle, or a changed kernel slower than its base. (2) A new dependency. (3) An analytic gradient outside its FD bound (formula below) or the spec's bound, after S3 has been applied. (4) A StrictMode finding only an exemption would clear. (5) Clean room. A missing oracle cache entry is not a stop: the task names the key and the coordinator fills it.

## Global Constraints

The Global Constraints of the step-04 plan (`2026-12-02-qe-04-scf.md`, with standing rulings S1–S6) and of the step-05 plan (`2026-12-12-qe-05-dft.md`) apply, with these restatements, replacements and additions. Where they differ, this section binds.

- **User rulings of 2026-12-18 (bind every task).**
  1. StrictModeTest proofs in tests cover the **entry points and hot paths** only, not every compiled specialization: `gradient`, `gradient!`, `GradientWorkspace`, and the per-batch / per-quartet / per-atom kernels each task names.
  2. **Each test file takes at most 5 minutes and 2 GB** (peak resident memory, measured and stated in the commit body); a file over either is split or its cause fixed, never its checks weakened.
  3. **A cell is measured once, in the task that builds its code.** Task 12 reuses those times and the oracle cache and re-times only cells whose code changed after their measurement. No whole-gate re-run.
  4. **A measurement longer than 2 seconds is taken once**, on both arms: on the QE side after the warm-up call, on the oracle side the first call.
  5. **The step gate is lean:** CI on `main` is the full-suite gate; locally only filtered tests run.
- **StrictMode (package policy).** `@strict_policy (:typestable, :noboxing)` and `@strict_policy :noalloc only = r"!$"` are the last two statements of `Gradients` (and stay so in `DFT`), after the comment line every QuantumEngine module carries. Zero `@strict_exempt`. Every name ending in `!` allocates nothing; a function that allocates has no `!`. A finding is fixed, never exempted, and a `!` is never dropped to escape `:noalloc`.
- **StrictModeTest proof** for every new or changed `src` entry point and hot path (ruling 1): its concrete signatures in `test/strict/workload.jl` (so `test_compiled` judges them in "StrictMode policy holds in QuantumEngine"), `test_signatures` for `(:typestable, :noboxing)`, and a `"<name>: allocation-free"` `@test_noalloc` item (tag `:checks`) on each `!` kernel with preallocated workspaces, Float64 and Float32. Spec 06's two `@test_noalloc` items (the per-quartet derivative kernel, the per-batch XC gradient kernel) are among them.
- **Prototypes before timing.** A kernel timed before it lands in `src` lives in a module under `QuantumEngine/test/scans/` that ends with the same two `@strict_policy` lines, and passes StrictModeTest `test_signatures` for `(:typestable, :noboxing)` (and `:noalloc` on its `!` names) and the code-shape check of `test/codeshape_tests.jl` before any timing run. The commit that times it names both results.
- **AD.** Derivatives are computed by PureTaylor automatic differentiation wherever possible (PLAN.md 2026-11-25). A hand-written analytic form is allowed only where it is measured faster on a timed cell, with the reason in its docstring (as `overlap_gradient!` states it) and the AD form kept as its test oracle. Finite differences appear only in tests.
- **Gradient tests.** Every gradient term and every total is tested against central finite differences of the energy it differentiates, and against the oracle's captured gradient where the oracle has one (Task 0). Tolerances are formulas or measured class pins (AGENTS.md classes (a)–(c)), never placeholders:
  - *FD bound (formula):* `g_FD(h) = (E(R + h e) − E(R − h e)) / 2h`, `h = 1e-4` bohr. The item computes `t = |g_FD(2h) − g_FD(h)| / 3` (the Richardson estimate of the truncation error) and the energy noise `δE` (the largest difference of the energy over two converged runs at that geometry, from the core and the GWH guess, at `energy_tol = 1e-10`), and asserts `|g − g_FD(h)| ≤ 2(t + δE/h)`. It also asserts the spec's bound for that case (RHF and UHF 1e-6; PBE at grid level 3, PBE0 and RI-J PBE 1e-5; H3O⁺ 1e-6). A formula bound above the spec's bound is a stop (the SCF or grid is not tight enough), not a looser test.
  - *Fixed-density checks:* the one-electron, two-electron and XC terms at a fixed density are checked against the derivative of the same energy at that fixed density — by PureTaylor through step 03's generic kernels (basis centers as `Taylor` numbers) for the integral terms, class (b) with `c` and `N` in the comment; by FD with the bound above (δE then the rounding of one energy evaluation, `nterms · eps · |E|`) for the grid terms.
  - *Oracle gradients:* class (c), measured once in the task that adds the item and frozen; the known oracle defects (amendments 6, 7; E1) are applied or listed, never absorbed into a tolerance.
  - *Invariance:* `Σ_A G_A = 0` within 1e-10 (spec), with the measured value in the comment; rotation per Q3.
- **Speed by design and the gate.** Every computing task states its evaluation form before coding (operation count per quartet, per atom or per batch; what runs in BLAS; what is shared with the energy path) and the cells it must beat, and measures them before it commits (ruling 3), every cell above 1, the table in the commit body. Every gradient kernel QE builds that the oracle also has is timed against it: `g_nuc`, `g_one`, `g_pulay`, `g_eri`, `g_eri_uhf`, `g_ri_j`, `g_ri_k`, `g_xc_rks`, `g_xc_uks`, and the whole-gradient rows `g_total` (Task 0 Step 4 lists them). Statistic: the median of per-call times, QE pooled over 7 rounds (one call per round when a call exceeds 2 s, ruling 4), the oracle from the per-kernel cache with commit provenance; raw samples kept; reported as speed-up = oracle / QE. Chairmarks for Julia arms, Criterion for the oracle harness. Timing runs use `--check-bounds=auto` (the session's `Base.JLOptions().check_bounds` printed); tests use `--check-bounds=yes`.
- **Never slower than base.** A change to a kernel a timed cell already runs (step 03's derivative kernels, `DFT` XC kernels, `SCF`) carries an interleaved fresh-process A/B of base against head on those cells, with an A/A of the base for the noise band; a head below the band is a stop.
- **Generic code.** `AbstractArray` arguments honor arbitrary axes (`eachindex`, `axes`) or declare `Base.require_one_based_indexing`; inputs are copied into workspace `Matrix{T}` buffers through `axes` (one arithmetic path), so `view`/`OffsetArray` inputs give `==` results. Float64 and Float32 throughout (Float32 is checked against the Float64 gradient, class (c); FD in Float32 is not meaningful). No fast-math. No `@inbounds` without an end-to-end measured gain and a `--check-bounds=yes` test.
- **Tiered checks.** *Inner loop:* the task's named `@testitem`s on a warm worker (`julia_run_testitems` or `QUANTUMENGINE_ONLY`). *Task gate before push:* the task's test files and the test files of every file it touched, under `--check-bounds=yes`; the StrictMode policy item and its failing control; TrimCheck items; the task's cells; the task's mutation entries (S6); docs built when a public name is added; one review. *After push:* CI on `main` runs the full suite (every workflow, watched to the end); a failure is fixed in the next commit before any other task lands.
- **Jobs and memory.** Runs over a minute go through `xcjob submit -m <GiB> -t <threads> -n <name>` (`--timing` for timing); Julia jobs at most 4 threads, 12 GB scope, 6 GB heap hint; on the Mac the queued jobs stay within 20 GB.
- **Errors.** `ArgumentError` and `DimensionMismatch` of `Gradients` start with `gradients:` (AGENTS.md's prefix line gains it in Task 1); messages via `@msg`.
- **Clean room.** The oracle's source at 8871d5f1 (`QUANTUM_ENGINE_ORACLE_SRC`) may be read for verify-then-port, each port citing file and line. Libxc and rustxc source are never opened.
- **Repository hygiene.** No Python in any form. No machine names or local paths in tracked files or commits. Comments state present facts (no task labels); commit subject ≤ 50 characters where possible; body ends `Refs #6.`; author `PureBLAS <pureblas@users.noreply.github.com>`, trailer `Assisted-by: Claude <model> <noreply@anthropic.com>`. Each reviewed task is pushed to `main`.
- **Fixtures.** `Fixtures.water()`, `Fixtures.o2_triplet()`, `Fixtures.benzene()`, `Fixtures.h2()`; new: `Fixtures.oh_radical()` (doublet), `Fixtures.h3o_plus()` (charge +1), each with its geometry source in a comment. FD cases use water/6-31G* (spec); oracle-parity cases use 6-31G (the captures').

## Review Focus

1. **Pulay term and the stored orbital energies.** A run converged with a level shift or damping, and a smeared run: W from the stored occupied ε and occupations must give the FD gradient. Owner: Task 8.
2. **RI paths and the energy they differentiate.** `ri_three_center_gradient!`'s docstring says an RI-K gradient is consistent only with an RI-J + RI-K energy; the `RIK` path (exact J + RI-K) is checked by FD of its own SCF energy. Where the metric pseudo-inverse discards eigenvalues (benzene, def2-universal-jkfit, condition number 6.2e14) the gradient of the fitted energy has a projector term; its size is measured and reported, not hidden. Owner: Task 3.
3. **Becke weight term at small weights.** `c_p / w_host` for points near the 1e-14 drop threshold, a point on a nucleus, close atoms. Owner: Task 5.
4. **XC at low density.** Points where PureXC returns zero contributions and an empty spin channel (H atom UKS): no NaN in the gradient. Owners: Tasks 6, 7.
5. **Translational invariance by construction.** Every term adds to an atom and subtracts from another (step 03's kernels, D4); `Σ_A G_A` is rounding only. Owner: Tasks 2, 3, 6, 8.
6. **Generic inputs.** `gradient!` with `view` and `OffsetArray` SCF matrices: `==` the `Array` result. Owner: Task 8.

---

## File structure

```
QuantumEngine/
  src/gradients/Gradients.jl      module file: includes, exports, @strict_function signatures, policy last
  src/gradients/result.jl         GradientResult
  src/gradients/nuclear.jl        nuclear_repulsion_gradient!
  src/gradients/weighted.jl       energy_weighted_density!
  src/gradients/one_electron.jl   one_electron_gradient!, pulay_gradient!
  src/gradients/two_electron.jl   two_electron_gradient! (exact, RI-J, RI-K), RIGradientWorkspace
  src/gradients/assemble.jl       GradientWorkspace, gradient!, gradient
  src/dft/aos.jl                  AOBatch derivatives = 2 (AO second derivatives)
  src/dft/becke.jl                becke_weight_gradient_contract!
  src/dft/xc_gradient.jl          XCGradientWorkspace, xc_gradient! (restricted, unrestricted, τ)
  src/integrals/derivatives.jl    eri_gradient_contract! keyword `coulomb` (D3)
  bench/oracle_gate.jl            QE arms g_nuc, g_xc_rks, g_xc_uks, g_total; g_one, g_pulay, g_ri_j, g_ri_k call src
  bench/oracle_harness/src/main.rs   oracle arms for the same (coordinator)
  test/gradients_{result,nuclear,one_electron,two_electron,hf,ks,mgga}_tests.jl
  test/dft_{aos_hessian,becke_contract,xc_gradient,uxc_gradient}_tests.jl
  test/threads/gradients_child.jl    the 4-thread determinism items
  test/scans/                     prototype kernels
  docs/src/gradients.md           conventions, the oracle record, parity notes, gate tables
```

Modified: `src/QuantumEngine.jl`, `src/dft/DFT.jl`, `test/layers_tests.jl`, `test/strict/check.jl` (sweep gains `Gradients`), `test/strict/workload.jl`, `test/trim_tests.jl`, `test/fixtures.jl`, `test/coverage/thresholds.toml`, `test/mutation/mutations.toml`, `test/oracle/references.toml` (via `capture.jl`), `docs/src/api.md`, `docs/src/parity.md`, `docs/make.jl`, `AGENTS.md` (module list and `gradients:` prefix; shared: one-line notice to the PureAtomistic session before push).

---

### Task 0: COORDINATOR STEP — verify-then-port record, captures, harness, cache

**Files:** `docs/src/gradients.md` (record); `test/oracle/references.toml` and `captured/`; `bench/oracle_harness/src/main.rs`; `bench/oracle_gate.jl`; `bench/results/oracle_cache/`.

- [ ] **Step 1: Verify-then-port record** (an agent may do the reading; oracle source at 8871d5f1 only). In `docs/src/gradients.md` "The oracle's gradients", with file and line for each, and for each whether QE ports it, deviates (with its `parity.md` row) or does not need it: the assembly and its fallbacks (`total.rs`); `n_occ = Σ Z / 2` (`total.rs:26`); W and the `½ PFP` fallback (`pulay.rs`); the 4-center derivative loop, Schwarz 1e-11 and the all-atoms loop (`two_electron.rs`); `grad_ri_j`, `grad_ri_k` and the missing ½ (`ri.rs:307`); UHF ignoring the RI options (`uhf.rs`); the XC gradient (`dft_xc.rs`, `dft_xc_spin.rs`): the 20-bohr shell cut (`:78`), the ρ < 1e-15 skip (`:125`), `½τ` (`:148`), `exchange_scale` and `1 − c_MP2` (`:151-154`), the Becke term and its `w > 1e-12` guard (`:173`), the grid rebuilt from `grid_level`; the missing PT2 term for double hybrids; D3 added only inside the optimizer (`optimization/optimizer.rs`); the field and Hubbard terms absent; `mp2.rs` and `tddft.rs` (not ported, spec design 7 and Q2); the 11-line changes of `dft_xc*.rs` from 4a78a1d.
- [ ] **Step 2: Optimization capture** (`capture.jl`, an extractor for the per-step `|grad|` lines and the final geometry): water PBE/6-31G `optimize` at grid level 1, 8871d5f1, `scf_convergence` 1e-10. Record in E2. Q1: its first-step `|grad|` is Task 9's oracle item; the geometry goes to step 07.
- [ ] **Step 3: Gradient vectors.** The harness gains `g_total` (the oracle's `compute_gradient_result` on its own converged SCF, printing every component of the gradient as JSON beside `samples_ns`) and `g_nuc`, `g_xc_rks`, `g_xc_uks` (`grad_nuclear_repulsion`, `grad_xc_rks`, `grad_xc_udft` at a fixed density read from the orbitals file both arms share, as the step-03 gradient groups do). Capture into `references.toml`: water/6-31G RHF, UHF OH radical, H3O⁺ RHF (the oracle's `n_occ` defect shows here), water PBE, PBE0, B3LYP, TPSS, RI-J PBE, O2 triplet UKS PBE and B3LYP, at `scf_convergence` 1e-10. Record each and the run-to-run spread (two runs of O2 PBE) in E2.
- [ ] **Step 4: Gate keys and cache.** `oracle_gate.jl` gains the keys and `--kernels g_nuc,g_xc_rks,g_xc_uks,g_total`. Cells: `g_nuc` water, benzene (1 thread); `g_xc_rks` water and benzene, PBE and B3LYP, levels 1 and 3; `g_xc_uks` O2, PBE and B3LYP, levels 1 and 3; `g_total` water RHF (direct), O2 UHF, water PBE, PBE0, B3LYP, RI-J PBE, O2 UKS PBE; the XC and total cells at 1 and 4 threads. A benzene `g_total` row is included only if one oracle call takes at most 60 s; otherwise the measured per-call time is recorded with the reason, as for the step-03 groups (the oracle's 4-center gradient takes about 635 s per call on benzene). Fill the cache with `xcjob submit --timing` on the Linux timing host (clock lock verified before and after), then the Mac; one oracle call per cell when a call exceeds 2 s (ruling 4). Commit `Extend the oracle gate to gradients`.

### Task 1: The `Gradients` module, result type, nuclear repulsion and W

**Files:** Create `src/gradients/Gradients.jl`, `result.jl`, `nuclear.jl`, `weighted.jl`, `test/gradients_result_tests.jl`, `test/gradients_nuclear_tests.jl`; modify `src/QuantumEngine.jl`, `test/layers_tests.jl`, `test/strict/check.jl`, `test/strict/workload.jl`, `test/trim_tests.jl`, `test/fixtures.jl`, `AGENTS.md`, `docs/src/api.md`, `docs/make.jl`, create `docs/src/gradients.md` if Task 0 has not.

**Interfaces:**
- `GradientResult{T,C<:NamedTuple}` with `total::Matrix{T}` (`3 × natom`) and `components::C` (amendment 3); `GradientResult{T}(natom)` zero-filled.
- `nuclear_repulsion_gradient!(G, mol) -> G` (`natom × 3`, added into): per atom pair (and atom–point-charge pair, the derivative on the atom only), the derivative of `Z_A Z_B / |R_A − R_B|` with respect to `R_A − R_B` by PureTaylor (`Taylor{3,1}` on the difference vector, one compiled type for every molecule size), added to A and subtracted from B.
- `energy_weighted_density!(W, C, ε, occ) -> W` (D1: `W = Σ_i n_i ε_i C_i C_iᵀ` by one `mul!` on the occupied columns scaled by `n_i ε_i`, into a workspace).

- [ ] **Step 1: Failing tests:** `"nuclear gradient: fd"` water, benzene and water with two point charges, against FD of `nuclear_repulsion` (FD bound formula); `"nuclear gradient: bigfloat"` against the same formula in BigFloat, class (b) `4 eps · natom` stated; `"nuclear gradient: invariance"` (1e-10); `"energy weighted density"` against a direct sum, and the throw for occupations inconsistent with `n_alpha`, `n_beta` (spec); Float32; generic-indexing items; allocation items; `"errors: gradients prefix"`.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS); module docstring; policy lines last; layers row; sweep gains `Gradients`; AGENTS.md module list and `gradients:` prefix.
- [ ] **Step 4: Measure** `g_nuc` (water, benzene) against the oracle; above 1.
- [ ] **Step 5: Task gate**; commit `Add the Gradients module and nuclear term`.

### Task 2: One-electron and Pulay terms

**Files:** Create `src/gradients/one_electron.jl`, `test/gradients_one_electron_tests.jl`; modify `bench/oracle_gate.jl` (the `g_one` and `g_pulay` arms call the `src` functions instead of the bench helpers).

**Interfaces:** `one_electron_gradient!(G, ws::OneElectronGradientWorkspace, P, mol) -> G` (`Σ P · ∂(T + V)/∂R_A` per atom, with the operator derivative of every nucleus and point charge); `pulay_gradient!(G, ws, W) -> G` (`−Σ W · ∂S/∂R_A`). The workspace holds the three derivative matrices per kind and the step-03 `OneElectronWorkspace`.

- [ ] **Step 0: Evaluation form:** per atom one call of each step-03 kernel, then the contraction as `dot` over the lower triangle (the kernels produce exactly symmetric matrices), no per-atom allocation; cost `O(natom · nao²)` memory traffic, stated against the kernels' own cost.
- [ ] **Step 1: Failing tests:** `"one-electron gradient: taylor"`: at a fixed P (water/6-31G* converged RHF), against PureTaylor of `tr(P (T + V))` with the basis centers and the nuclei as `Taylor` numbers (class (b), `c` and `N` stated); `"pulay gradient: taylor"` likewise for `tr(W S)`; point charges; invariance; Float32 against Float64; generic-indexing (`view`, `OffsetArray` P); allocation items.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Measure** `g_one`, `g_pulay` (water, benzene; 1 and 4 threads) on the `src` functions; every cell above 1 and not below the step-03 bench-helper times beyond the A/A band.
- [ ] **Step 5: Task gate**; commit `Add the one-electron and Pulay gradients`.

### Task 3: Two-electron terms on every J/K path

**Files:** Create `src/gradients/two_electron.jl`, `test/gradients_two_electron_tests.jl`; modify `src/integrals/derivatives.jl` (D3), `bench/oracle_gate.jl` (`g_ri_j`, `g_ri_k` call `src`).

**Interfaces:**
- `eri_gradient_contract!(…; exx, coulomb = 1)` (D3).
- `RIGradientWorkspace(ctx::RIContext, nocc_max)` (allocating; the context built with `deriv_order = 1` and the SCF's metric cutoffs); `ri_coulomb_gradient!(G, rws, P)` (`E_J = ½ γᵀ V⁺ γ`: `Γ = P_packed dᵀ`, `Γ2 = −½ d dᵀ`) and `ri_exchange_gradient!(G, rws, Cocc, n; exx)` (the exchange energy the RI-K SCF minimizes, with its ½ for closed shells; per spin for UHF), both by `mul!` over workspace buffers.
- `two_electron_gradient!(G, path_workspace, scf, a_x)`: `PackedJK`/`DirectJK` one exact pass with `exx = a_x`; `RIJ` RI-J + exact K (`coulomb = 0`); `RIJK` RI-J + RI-K; `RIK` exact J (`exx = 0`) + RI-K.

- [ ] **Step 0: Evaluation form:** the RI fits and Γ blocks by BLAS (`nao² · naux` and `nocc · nao · naux` products), packed once; the 3-center and 2-center kernels once each; memory `O(nao² naux)` in core, the direct case throwing `gradients:` above `memory_limit_bytes` (no silent fallback).
- [ ] **Step 1: Failing tests:** `"eri gradient: coulomb keyword"`: `coulomb = 1` `==` the old result, `coulomb = 0` equals `(exx = x) − (exx = 0)` within class (b); `"two-electron gradient: taylor"`: exact path at fixed P against PureTaylor of the fixed-density two-electron energy through `eri_shell_quartet!` with `Taylor` centers (water/6-31G*, class (b)); `"two-electron gradient: ri fd"`: RI-J, RI-K, RIJK and RIK at fixed P and C against FD of the fitted energies (FD bound formula), water with def2-universal-jkfit and def2-SVP-JKFIT; Review Focus 2 (the `RIK` claim; the benzene projector term measured and reported); UHF on OH; invariance; Float32 against Float64; allocation items for the `!` kernels.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Measure** `g_eri`, `g_eri_uhf`, `g_ri_j`, `g_ri_k` (step-03 cases; 1 and 4 threads) with an A/B against the step-03 base for `g_eri` (D3 changed it); every cell above 1, none below base.
- [ ] **Step 5: Task gate**; commit `Add two-electron gradients for every J/K path`.

### Task 4: AO second derivatives on a batch

**Files:** Modify `src/dft/aos.jl`, `src/dft/DFT.jl`; create `test/dft_aos_hessian_tests.jl`.

**Interfaces:** `AOBatch{T}(nao, max_batch; derivatives = 2)` adds `∇∇φ` (`nφ × npts × 6`, the components xx, xy, xz, yy, yz, zz last so each is a strided matrix for `mul!`); `evaluate_aos!(…; derivatives = 2)`; `derivatives = 0, 1` paths unchanged.

- [ ] **Step 0: Evaluation form and AD:** prototype in `test/scans/` two forms of the second derivatives: (a) PureTaylor order 2 in the three point-offset variables through the existing radial and angular code; (b) the radial derivatives `d/dr`, `d²/dr²` once per primitive and the angular polynomial derivatives by recurrence. (a) is the default (AD rule); (b) is taken only if it is faster on the per-batch time inside `g_xc_rks`, with the reason in the docstring and (a) kept as its test oracle. The choice and both times go in the commit body.
- [ ] **Step 1: Failing tests:** `"aos: hessians"` against BigFloat evaluation at random points for every l of 6-31G* and def2-SVP, within 16 eps relative; against central differences of `ao_gradient`; `derivatives = 1` results `==` before and after; allocation item; code-shape item.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Task gate** (A/B of `vxc_rks` cells: not slower, since `aos.jl` changed); commit `Add AO second derivatives on grid batches`.

### Task 5: Becke weight-derivative contraction

**Files:** Modify `src/dft/becke.jl`, `src/dft/DFT.jl`; create `test/dft_becke_contract_tests.jl`.

**Interfaces:** `becke_weight_gradient_contract!(G, mol, points, hosts, c, ws; smoothing = 3, size_adjust = true) -> G` (D5): per point, the host's Becke weight and its derivatives with respect to every nucleus in one pass of `O(natom²)` with `O(natom)` scratch (the pair derivatives of `becke_weight_gradient!` reused), `G[D, :] += c_p ∂w_host/∂X_D / w_host` for `D ≠ host`, the host the negative sum.

- [ ] **Step 0: Evaluation form:** operation count per point stated against `becke_weights!` (target at most 3× its cost); no allocation in the point loop.
- [ ] **Step 1: Failing tests:** `"becke contract: equals full array"`: against `becke_weight_gradient!` contracted by hand on water and benzene (class (b)); `"becke contract: fd"` at 50 points; Review Focus 3 cases; invariance; Float32; generic-indexing; allocation item.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Task gate**; commit `Add the Becke weight-derivative contraction`.

### Task 6: Restricted XC gradient at a fixed density

**Files:** Create `src/dft/xc_gradient.jl`, `test/dft_xc_gradient_tests.jl`, `test/threads/gradients_child.jl`; modify `src/dft/DFT.jl`, `bench/oracle_gate.jl` (QE arm `g_xc_rks`).

**Interfaces:** `XCGradientWorkspace{T}(spec::XCSpec, grid::MolecularGrid, bs, mol; nworkers = 1)` (per worker an `AOBatch` with `derivatives = 2`, the PureXC `Val(1)` outputs, a `natom × 3` accumulator; owns its pool, `close`); `xc_gradient!(G, gws, P) -> G`: per batch AOs (Task 4), `density!`, `PureXC.xc_evaluate!(…, Val(1), …)`; the basis term `−2 Σ_{μ∈A} Σ_p w_p [v_ρ ∂_kφ_μ X_μ + 2 v_σ Σ_j ∂_jρ (∂_k∂_jφ_μ X_μ + ∂_kφ_μ X^j_μ)]` with `X = P φ`, `X^j = P ∂_jφ` by `mul!`, summed per atom and subtracted from each point's host (D4); the weight term by Task 5 with `c_p = w_p e_p`; components `xc` and `xc_weight` returned separately. Guard: an `XCSpec` of family `:mgga` throws `dft:` until Task 10.

- [ ] **Step 0: Evaluation form:** three `mul!` per batch beyond the energy path's one (`P ∂_jφ`), one fused pass forming the per-AO weights, the per-atom sum over the batch's AO index list; cost per batch stated against `xc_energy_potential!`'s.
- [ ] **Step 1: Failing tests:** `"xc gradient: fd at fixed density"`: LDA, PBE, BLYP, B3LYP's semilocal part, water/6-31G* at levels 1 and 3, the converged RHF density held fixed while the geometry moves (the grid rebuilt at each displaced geometry), FD bound formula; `"xc gradient: weight term"`: dropping it fails the FD item by more than its bound (it is load-bearing), stated; invariance; `"xc gradient: determinism"` `==` across runs at 4 workers (child process); 1 against 4 workers within a measured bound; Float32 against Float64; generic `P`; `"xc_gradient!: allocation-free"` (spec's per-batch item).
- [ ] **Step 2–3:** Run (FAIL); implement (Step 3 first commits `XCGradientWorkspace` and the batch loop so Task 7 can start); run (PASS).
- [ ] **Step 4: Measure** `g_xc_rks` (Task 0 Step 4 cells); every cell above 1.
- [ ] **Step 5: Task gate**; commit `Add the restricted XC gradient`.

### Task 7: Unrestricted XC gradient

**Files:** Modify `src/dft/xc_gradient.jl`; create `test/dft_uxc_gradient_tests.jl`; modify `bench/oracle_gate.jl` (`g_xc_uks`).

**Interfaces:** `xc_gradient!(G, gws, Pα, Pβ)`: per spin `X^σ`, the polarized PureXC outputs (`vrho` 2 rows, `vsigma` 3 rows, the `σ_αβ` cross term), the same weight term.

- [ ] **Step 1: Failing tests:** `"uxc gradient: closed shell equals restricted"` (`Pα = Pβ = P/2`, class (b)); `"uxc gradient: fd"` O2 triplet and OH, PBE and B3LYP semilocal, fixed density, FD bound; `"uxc gradient: one electron"` H atom (Review Focus 4); determinism child; allocation item.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Measure** `g_xc_uks`; every cell above 1.
- [ ] **Step 5: Task gate**; commit `Add the unrestricted XC gradient`.

### Task 8: Hartree–Fock gradient assembly

**Needs:** Tasks 1–3; Task 0 Step 3 for the oracle items only (the FD items do not wait).

**Files:** Create `src/gradients/assemble.jl`, `test/gradients_hf_tests.jl`; modify `bench/oracle_gate.jl` (`g_total` HF rows), `docs/src/gradients.md`, `docs/src/parity.md`.

**Interfaces:** `GradientWorkspace(mol, bs, builder; nworkers = 1, memory_limit_bytes)` for `HFBuilder` and `RIBuilder` (the engine with `deriv_order = 1`, the RI gradient workspace, the one-electron workspace; checks before any pool opens, step-04 rule); `gradient!(res, gws, scf)`; `gradient(mol, bs, scf, builder; …)`; restricted and unrestricted (`W^α + W^β`, the two densities to `eri_gradient_contract!`); D7 throws.

- [ ] **Step 1: Failing tests:**
  - `"hf gradient: fd"`: water/6-31G* RHF on each of the five paths, OH radical UHF (direct and RIJK), H3O⁺ RHF (charged; spec), FD bound formula and the spec's 1e-6.
  - `"hf gradient: components"`: each component equals its Task 1–3 kernel on the same inputs (`==`).
  - `"hf gradient: oracle"`: water RHF, OH UHF, H3O⁺ against the Task 0 captures; H3O⁺ and RI-K items state the oracle defect they apply (amendment 7, `n_occ`); measured class (c).
  - `"hf gradient: smeared"` and `"hf gradient: level shift"` (Review Focus 1), FD bound.
  - `"hf gradient: invariance"`: translation 1e-10; rotation 1e-8 (Q3).
  - `"hf gradient: inconsistent occupations"` `@test_throws` (spec); decorator and ECP throws (D7).
  - `"hf gradient: generic"` (Review Focus 6); `"hf gradient: float32"` against Float64; `"hf gradient: determinism"` at 4 workers (child).
  - `"gradient!: allocation-free"` for the restricted and unrestricted HF workspaces.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Measure** the HF `g_total` rows (water RHF, O2 UHF; 1 and 4 threads); above 1.
- [ ] **Step 5: Task gate**; commit `Add Hartree-Fock nuclear gradients`.

### Task 9: Kohn–Sham gradient assembly

**Needs:** step 05 Task 8 (`KohnSham`, `KSBuilder`) on `main`; Tasks 6, 7, 8.

**Files:** Modify `src/gradients/assemble.jl`; create `test/gradients_ks_tests.jl`; modify `bench/oracle_gate.jl` (`g_total` DFT rows), `docs/src/parity.md`.

**Interfaces:** `GradientWorkspace(mol, bs, b::KSBuilder; …)` takes the builder's grid and `XCSpec` and adds an `XCGradientWorkspace`; the K term scaled by `exact_exchange(b)` (D2).

- [ ] **Step 1: Failing tests:** `"ks gradient: fd"`: water/6-31G* PBE at grid level 3, PBE0, B3LYP, RI-J PBE (spec, 1e-5 and the formula), O2 triplet UKS PBE and B3LYP; `"ks gradient: oracle"`: water PBE, PBE0, B3LYP, RI-J PBE, O2 UKS against Task 0's captures (class (c)), and the first-step `|grad|` of the 8871d5f1 optimization (Q1) against QE's gradient norm at that geometry, the spec's 1e-4; `"ks gradient: invariance"`: translation 1e-10; rotation per Q3 (torque against the FD of the energy under a rigid rotation of 1e-4 rad, FD bound formula); `"ks gradient: rhf limit"`: `KohnSham(:rhf)` gradient `==` the HF gradient; Float32; determinism child; `"gradient!: allocation-free"` for the KS workspaces.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Measure** the DFT `g_total` rows; above 1.
- [ ] **Step 5: Task gate**; commit `Add Kohn-Sham nuclear gradients`.

### Task 10: Meta-GGA XC gradient (τ)

**Needs:** step 05 Task 9 on `main`; Tasks 6, 7, 9.

**Files:** Modify `src/dft/xc_gradient.jl`; create `test/gradients_mgga_tests.jl`; modify `bench/oracle_gate.jl` (`g_xc_rks`, `g_total` TPSS cells).

**Interfaces:** the τ term `−Σ_{μ∈A} w_p v_τ Σ_j ∂_k∂_jφ_μ X^j_μ` (in PureXC's τ convention, which step 05 Task 9 states) in the restricted and unrestricted kernels; the `:mgga` guard removed.

- [ ] **Step 1: Failing tests:** TPSS fixed-density FD (restricted and O2 unrestricted); `"ks gradient: tpss fd"` water/6-31G* (bound formula; spec class of SCAN/LDA 5e-4 in the oracle is not a QE bound); `"ks gradient: tpss oracle"` against Task 0's capture; allocation items.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Measure** the TPSS cells; above 1; A/B of the GGA `g_xc_rks` cells: not slower.
- [ ] **Step 5: Task gate**; commit `Add the meta-GGA XC gradient`.

### Task 11: Double-hybrid guard

**Needs:** step 05 Task 11 (double hybrids in the registry) on `main`; Task 9.

- [ ] **Step 1:** `"ks gradient: double hybrid"`: `gradient` on `b2plyp`, `dsd_pbep86`, `mpw2plyp` throws `NotImplemented` naming the MP2 gradient of step 09 (Q2); a `parity.md` row for the oracle's gradient without its PT2 term.
- [ ] **Step 2:** Implement; task gate; commit `Refuse double-hybrid gradients until MP2`.

### Task 12: Speed-gate table

Every cell was measured in its task (ruling 3). This task writes the table and re-times only cells whose code changed after their measurement.

- [ ] **Step 1:** List each cell with the commit it was timed at; for each cell whose code (per `git diff` of the files its kernel runs) changed since, COORDINATOR STEP: re-time on the Linux timing host and the Mac (`oracle_gate.jl measure --kernels <names>`, `xcjob submit --timing`, oracle arms from the cache).
- [ ] **Step 2:** Tables in `docs/src/gradients.md`, raw samples in `bench/results/oracle_gate_gradients_<date>.json`; commit `Add the gradient speed gate results`.

### Task 13: Step completion gate

- [ ] **Step 1:** Every task complete; CI on `main` green (the full suite, every workflow including Documentation); every test file of this step within 5 min and 2 GB (ruling 2, from the CI log and the task commits); the full mutation runner once over this step's entries.
- [ ] **Step 2:** Commit `Complete QuantumEngine step 06`; one review against spec 06, PLAN.md and this plan; fixes on `main`.
- [ ] **Step 3: Report** to the coordinator: FD and oracle residuals with their bounds, the gate table, the spec amendments, the oracle defects listed in `parity.md`, the answers to Q1–Q4 as applied, shared files changed (AGENTS.md), and what steps 07 (optimization test), 09 (MP2 gradient), 11 and 14 (solvation, dispersion components) take over.

---

## Self-review

1. **Spec coverage.** Nuclear (1), one-electron and Pulay (2), two-electron direct, RI-J, RI-K with exchange fraction (3), XC with weight derivative (5, 6), UKS (7), meta-GGA (10), assembly with `n_occ` from the result and the charged-system fix (1, 8), missing aux basis an error (3, amendment 5), translational invariance (1–3, 6, 8, 9), determinism (6–9), StrictModeTest per-quartet and per-batch allocation items (3, 6). Acceptance tests: FD RHF, UHF, PBE, PBE0, RI-J PBE (8, 9); invariance (8, 9; rotation per Q3); H3O⁺ (8); `@test_throws` occupations (8). Moved: the optimization test (Q1, step 07), MP2 gradient (Q2, step 09), dispersion (Q4, step 14), solvation (step 11), TDDFT gradient (not ported, spec design 7).
2. **Not settled here, each with its handling:** whether `RIK`'s gradient matches its energy (Task 3, Review Focus 2); the size of the RI projector term where the metric is cut (Task 3, measured); AD against the hand form for AO second derivatives (Task 4, measured); whether the oracle's benzene total-gradient rows fit a timing window (Task 0 Step 4); the oracle parity residuals (Tasks 8–10, frozen there).
3. **Names:** `GradientResult`, `GradientWorkspace`, `gradient`, `gradient!`, `nuclear_repulsion_gradient!`, `energy_weighted_density!`, `one_electron_gradient!`, `pulay_gradient!`, `two_electron_gradient!`, `RIGradientWorkspace`, `ri_coulomb_gradient!`, `ri_exchange_gradient!`, `becke_weight_gradient_contract!`, `XCGradientWorkspace`, `xc_gradient!`; `eri_gradient_contract!` gains `coulomb`; `AOBatch` gains `derivatives = 2`.

## Appendix: Evidence

**E1. The oracle at 8871d5f1, read on 2026-12-18** (`QUANTUM_ENGINE_ORACLE_SRC` at 8871d5f15a937a6a950df38dfbbd979ca714d9a9). `gradients/total.rs` unchanged from 4a78a1d: `compute_gradient_result` sums nuclear, one-electron, Pulay, XC, two-electron, PCM and SMD-CDS; `n_occ = nelec / 2` from Σ Z (`:26`); RI-J and RI-K each fall back silently to the 4-center gradient when the auxiliary basis fails to build (`:44-66`); a result with a β density goes to `uhf::uhf_gradient` (`:75`), which uses the 4-center UHF gradient whatever the RI options. The total has no PT2 term, no dispersion, no field or Hubbard term. `pulay.rs`: `W = 2 Σ_{i<n_occ} ε_i c_i c_iᵀ`, else `½ PFP`; the term is subtracted. `two_electron.rs`: Schwarz threshold 1e-11 (`:29`), bounds rebuilt per call. `ri.rs`: `grad_ri_k`'s 3-center term `−2.0 · val_p` (`:307`), which differentiates the closed-shell exchange without its ½ (step 03, commit 2c001add). `dft_xc.rs`: grid rebuilt from `grid_level`; shells within 20 bohr of a point (`:78`); scalar Libxc calls per point; ρ < 1e-15 skipped (`:125`); `½τ` passed to Libxc (`:148`); `exchange_scale` and `1 − c_MP2` (`:151-154`); Becke weight term for `w_host > 1e-12` (`:173`), each atom's term added and the host's subtracted; basis term with AO Hessians, every contribution moved to the host; `rayon` fold and reduce (order not fixed). `dft_xc_spin.rs` the same per spin (`:161`, `:175`). `git diff 4a78a1d 8871d5f1 -- src/gradients`: `dft_xc.rs` and `dft_xc_spin.rs` 11 lines each, `ri.rs` (faer eigensolver for the metric), `mp2.rs` 2 lines. The CLI prints no gradient vector; `optimize` prints `|grad|` per step. Callers of `compute_gradient_result`: the optimizer, NEB, IRC, BOMD and the numerical Hessian.

**E2. Captures at 8871d5f1** (Task 0 Steps 2–3; to be filled when captured).

**E3. Existing QE derivative kernels and their gate cells** (step 03, on `main`): `overlap_gradient!`, `kinetic_gradient!`, `nuclear_attraction_gradient!` (shift relation, per atom, exactly symmetric), `eri_gradient_contract!` (unique quartets, three centers computed and the fourth by translational invariance, serial), `ri_three_center_gradient!`, `ri_two_center_gradient!` (serial on the context), the PureTaylor second-derivative one-electron kernels, and `DFT.becke_weight_gradient!` (full `3 × n × n × npts` array). Gate cells `g_one`, `g_pulay`, `g_eri`, `g_eri_uhf`, `g_ri_j`, `g_ri_k` are recorded in `QuantumEngine/docs/src/integrals.md` (all above 1; for example water `g_eri` 70.8× at 1 thread and 18.5× at 4 on the Linux host), with the contractions done by bench helpers that Tasks 2 and 3 move into `src`.
