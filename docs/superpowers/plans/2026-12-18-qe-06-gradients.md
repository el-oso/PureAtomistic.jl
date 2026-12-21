# QuantumEngine step 06 (analytic nuclear gradients) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add the module `QuantumEngine.Gradients`: analytic nuclear gradients of converged Hartree–Fock and Kohn–Sham energies (restricted and unrestricted, every J/K path of step 04: `PackedJK`, `DirectJK`, `RIJ`, `RIJK`, `RIK`), with the nuclear-repulsion, one-electron, Pulay, two-electron and exchange–correlation terms, the XC term including the Becke weight derivative on the SCF's own grid. These gradients are the forces of the PureMLIP/MACE training labels (PLAN.md "Consumer requirements", priority 1). Every gradient matches central finite differences of the energy, and the oracle's captured gradient where the oracle has one; QE is faster than the Rust oracle `quantum_engine` (commit 8871d5f1) on every gradient cell it has, at 1 and 4 threads.

**Architecture:**
- One module, `src/gradients/Gradients.jl`, above `SCF` and `DFT` in the layer graph: `Gradients → (SCF, DFT, Integrals, Basis, System, Errors)` and PureTaylor. Each task registers the rows its code uses in `test/layers_tests.jl`.
- Kernels stay in the module that owns their data: the derivative integrals are step 03's (`overlap_gradient!`, `kinetic_gradient!`, `nuclear_attraction_gradient!`, `eri_gradient_contract!`, `ri_three_center_gradient!`, `ri_two_center_gradient!`); AO second derivatives, the Becke weight-derivative contraction and the XC gradient per batch live in `DFT` (they read `AOBatch` and `MolecularGrid` internals); `Gradients` holds the assembly, the energy-weighted density, the nuclear-repulsion term and the RI J/K gradient assembly.
- Accumulation is `natom × 3` (the layout of step 03's kernels, indexed through axes); the public `GradientResult.total` and each component are `3 × natom` (spec 06), written once at the end of `gradient!`.
- `GradientWorkspace(mol, bs, builder; nworkers)` (allocating) is built from the SCF's Fock builder (`HFBuilder`, `RIBuilder`, and from step 05 Task 8 `KSBuilder`), reusing its grid (spec design 5); `gradient!(res::GradientResult, gws, scf::SCFResult) -> res` is allocation-free; `gradient(mol, bs, scf, builder; nworkers) -> GradientResult` builds, runs and closes the workspace.

**Tech Stack:** Julia 1.13; LinearAlgebra, StaticArrays, StrictMode, TypeContracts, PureTaylor, PureXC (all already in `[deps]`). No new dependency. Tests: TestItems/TestItemRunner, StrictModeTest, TrimCheck, Aqua, ExplicitImports, OffsetArrays.

**Spec:** `06-gradients.md` of the QuantumEngine rewrite specs, with `00-overview.md`, `PLAN.md` (roadmap, "Derivatives by automatic differentiation", "Progress measure", "Consumer requirements"), `05-dft.md`, `06b-dispersion-charges.md` (dispersion gradient), `07-geometry.md` (07a: the optimization test), `09-post-hf.md` (MP2 gradient), `10-tddft-spectroscopy.md` (10b: the double-hybrid gradient), `PLAN.md` "Roadmap order" and `99-open-questions.md` (Q-DETERMINISM, Q-DERIVINT, Q-AUXDEFAULT). They live outside the repository; the coordinator hands them to each implementer and reviewer with this plan. Spec 06 describes the oracle at 4a78a1d; where 8871d5f1 differs, Evidence E1 and the amendments below bind.

## User decisions (2026-12-18)

The user chose the recommended answer to each question below on 2026-12-18.

| # | Question | Decision | Tasks |
|---|---|---|---|
| Q1 | Spec 06's oracle test "the PBE/6-31G water optimization reproduces the final geometry to 1e-4 Å" needs step 07's optimizer. Move it to step 07? | Yes, to step 07a (roadmap of 2026-12-18). Step 06 recaptures the optimization at 8871d5f1 (Task 0 Step 2), checks the oracle's first-step gradient norm and the oracle's full gradient vectors from the harness (Task 0); step 07a's plan carries the optimization test. | 0, 9 |
| Q2 | MP2 and double-hybrid gradients (Z-vector relaxed density) are in spec 06's design list and spec 09's tests. Build them in step 09? | The plain MP2 gradient in step 09 (spec 09 owns `mp2_relaxed_density` and its FD test). The double-hybrid gradient in step 10b, after step 10, because its Z-vector needs 10's XC kernel `xc_kernel_contract!` (roadmap of 2026-12-18). Until then `gradient` on a double hybrid (`pt2(spec) ≠ (0, 0)`) throws `NotImplemented("10b §double-hybrid gradient", …)`; the oracle's double-hybrid gradient omits the PT2 term (E1), so there is no parity to keep. | 11 |
| Q3 | Spec 06 asks rotational invariance `Σ R_A × G_A = 0` to 1e-8. A Lebedev grid is not rotationally invariant, so a DFT energy changes under rigid rotation and its torque is not zero. Apply 1e-8 to Hartree–Fock only, and for DFT check the torque against the central difference of the energy under a rigid rotation? | Yes (Tasks 8, 9). | 8, 9 |
| Q4 | Where does the dispersion gradient (consumer priority 2) go? | Step 06b, right after 06, with the D3(BJ) data transcribed from the published tables (Q-D3 (a); roadmap of 2026-12-18). Step 06b adds the `dispersion` component to `GradientResult`, wires it into `gradient` with the functional in use, and tests it against FD. Until then a `dispersion = true` request throws `NotImplemented` naming step 06b. | 1 |

### User decisions after the plan review (2026-12-18)

| # | Decision | Tasks |
|---|---|---|
| U1 | The oracle's RI-K gradient is correct: at 8871d5f1 (b2d497d7 is an ancestor) `grad_ri_k` is the exact derivative of the full closed-shell `E_K = −Σ_ij r_ijᵀ V⁻¹ r_ij` (E1). QE differentiates the same energy; RI-K parity is compared directly, with no factor. | 0, 3, 8 |
| U2 | An evaluator `evaluator(mol) -> (E, G)`, used by steps 07a, 07b, 08 and 12, with an input-file path and force output for the MACE label runs, is built in this step. | 12 |
| U3 | Memory: each speed gate records the peak resident memory of both arms on its whole-run rows; more memory than the oracle is a stop on scaling rows (benzene and larger) and report-only on small rows; the Julia runtime baseline is measured once and stated; every evaluation form gives byte counts at benzene and at a 100-atom case; one `memory_limit_bytes` budget per workspace, and over budget selects a blocked path rather than throwing where the consumer needs it (Global Constraints, "Memory"). | all |
| U4 | Determinism is required at 4 threads (the job cap), not spec 06's 8; spec 06 is amended. | 6–9 |
| U5 | "We should not blow up test time and memory usage." Each new test file stays within 5 minutes and 2 GB, measured and recorded per file; each task's gate logs peak memory and wall time per file; StrictMode proofs in the tests cover the entry points and hot paths only; FD items use the cheapest system and point count that proves the property, named per item. The split of `strict_tests` and `layers_tests` per module comes first (Precondition). | all |
| U6 | Roadmap: the items step 06 does not build each have a step (table "Moved out of step 06"). | 1, 11, 14 |

### Moved out of step 06

| Item | Goes to | What this step leaves for it |
|---|---|---|
| Water PBE/6-31G optimization test (final geometry 1e-4 Å, final energy) | 07a | The 8871d5f1 recapture (Task 0 Step 2, E2) and the evaluator (Task 12) |
| MP2 gradient (Z-vector) | 09 | `gradient`'s components and the evaluator; spec 09 depends on 06 |
| Double-hybrid gradient | 10b (after 10) | The guard of Task 11 |
| Dispersion gradient | 06b | FD test, the `GradientResult.dispersion` component and the wiring into `gradient` are 06b's; Task 1's throw names 06b |
| Field and Hubbard gradient terms | 21 | The throw of amendment 6 names step 21 |
| ECP gradient | 20 | The ECP throw (D7) |
| TDDFT excited-state gradient | 21 | none |
| Solvation gradient | 11 | the `components` `NamedTuple` (amendment 3) |

## Spec 06 amendments (made by this plan; the coordinator records them in the step summary)

1. Oracle commit 8871d5f1. `gradients/total.rs` is unchanged from 4a78a1d; `dft_xc.rs`, `dft_xc_spin.rs`, `ri.rs` and `mp2.rs` changed (E1). The spec's optimization values (−76.300457324010, the |grad| sequence) are 4a78a1d's, computed on the defective Lebedev tables, and are recaptured in Task 0.
2. Derivative integrals are step 03's shift-relation kernels (Q-DERIVINT option (c), reason stated in `overlap_gradient!`'s docstring); translational invariance is already used there (spec design 1 holds). Every new derivative in this step is by PureTaylor AD unless a hand form is measured faster on a timed cell (Global Constraints, "AD").
3. Components: the `NamedTuple` holds the terms this step computes, `(nuclear, one_electron, pulay, two_electron, xc, xc_weight)`; steps 11 and 06b add `solvation` and `dispersion`. The field type is concrete (`GradientResult{T,C<:NamedTuple}`).
4. Determinism at 4 threads (the job cap), not 8, as step 05 amendment 5 (U4; spec 06 amended by the user).
5. The auxiliary default is def2-universal-jkfit (Q-AUXDEFAULT), not the oracle's def2-SVP-JKFIT; a missing auxiliary basis throws (spec design 4). Its metric has condition number 4.6e11, so the exchange metric (`V^{-1/2}`, `V^{-1}`) also drops the eigenvalues at or below `RI_RELATIVE_CUTOFF = 1e-11` times the largest (one eigenvalue on water and OH); the Coulomb pseudo-inverse keeps the oracle's absolute cutoff. With it the RIJK/RIK gradient agrees with Richardson finite differences to 3.6e-8 Ha/bohr (4.5e-7 without), at an energy change of +2.8e-8 Ha on water/6-31G. `QuantumEngine/docs/src/integrals.md` records the measurements; `relative_cutoff = 0` gives the oracle's cutoffs, which the oracle-parity items use.
6. A gradient of an SCF run under a decorator (`WithField`, `WithHubbard`) throws `NotImplemented` naming step 21, which builds both terms; the oracle silently drops both terms from its gradient (a `parity.md` row). The field gradient needs dipole-integral derivatives.
7. `xc_gradient!` keeps spec 06's keyword `include_weight_derivative = true`; `false` drops the Becke weight term (Task 6 uses it to show the term is load-bearing).

**Precondition.** Steps 03–04 on `main`; step 05 Tasks 1–7 on `main` (registry, grids, AOs, densities, restricted and unrestricted XC). Tasks 9–11 wait for step 05 Tasks 8, 9 and 11 (below).

**Preparatory item (U5).** `test/strict_tests.jl` (5.1 GB peak) and `test/layers_tests.jl` (3.1 GB) are split per module, so each file is within the 2 GB budget, before any step 06 task lands. Another agent is reducing these two files now; this plan reuses that work and does not duplicate it. Step 06 tasks register their StrictMode signatures and layer rows in the per-module files that work creates (the paths below name today's files; the task uses whichever file holds its module's rows when it starts).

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
| 12 evaluator, input-file path and force output | 8; 9 for the KS methods | after 8 | 9–11 |
| 13 speed-gate table (no re-run) | 2, 3, 6–12 | last | — |
| 14 step completion gate | 13 | last | — |

Start today (after the preparatory item): Task 0 (coordinator), Tasks 1, 4, 5 in parallel; Tasks 2 and 3 in parallel once Task 1 lands; Task 6 once 4 and 5 land, then 7; Task 8 once 1–3 land. Parallel tasks work in their own worktrees from `main` and touch disjoint `src` files; the shared files (`Gradients.jl` and `DFT.jl` exports, `test/strict/workload.jl`, `test/trim_tests.jl`, `test/layers_tests.jl`, `mutations.toml`, `docs/src/api.md`) are merged by rebasing onto `main` before push.

Tasks 4 and 5 edit `src/dft/aos.jl` and `src/dft/becke.jl` while step 05 Tasks 8 and 9 are open in the same module (`DFT`). Whichever branch merges later rebases onto `main` first, reruns the task gate of the files both touched (including the A/B of the `vxc_rks` cells), and only then pushes.

Local agents: Tasks 1, 2, 4 and 5 are self-contained (one file set each, hard checks against AD, FD or an existing kernel, no oracle run) and can go to a separate local agent with this plan, the task text, AGENTS.md and the spec 06 sections they implement. The others need oracle cells or cross-module design and stay with the coordinator's dispatch.

Progress measure (PLAN.md): this plan has 15 tasks (0–14).

---

## Decisions (ruled; none blocks a task)

| # | Decision | Applied as | Tasks |
|---|---|---|---|
| D1 | `n_occ` and W from the SCF result | `W^σ = Σ_i n_i^σ ε_i^σ C_i^σ C_i^σᵀ` from `scf.occupations`, `mo_energies`, `mo_coefficients`; the occupation sums must equal `scf.n_alpha`, `scf.n_beta` (restricted: `n_alpha + n_beta`) within `2 γ_(nmo+1) n`, `γ_k = k eps(T) / (1 − k eps(T))`, the rounding bound of the occupations of `SCF.occupations!`, which correct the Fermi-level bisection so that the smeared occupations sum to the electron count, else `ArgumentError` (`gradients:`). Correct for fractional (smeared) occupations, whose energy is the Mermin free energy. Never Σ Z (spec design 2) | 1, 8 |
| D2 | Exact-exchange fraction | Read once from the builder (`exact_exchange(builder)`); the K gradient is scaled by it on every path; `a_x = 0` skips K | 3, 8, 9 |
| D3 | Exact K alone | `eri_gradient_contract!` gains the keyword `coulomb::Real = 1` (the factor of the J term), so `RIJ` (RI-J + exact K) takes K in one pass instead of the oracle's two (`(exx = x) − (exx = 0)`) | 3 |
| D4 | XC grid convention | The XC gradient reuses the SCF's `MolecularGrid`; each point moves with its host atom (`atom_of_point`); every basis and weight term is added to its atom and subtracted from the host, so `Σ_A G_A = 0` holds term by term | 5, 6, 7 |
| D5 | Becke weight term without the 4-D array | `becke_weight_gradient_contract!(G, mol, points, hosts, c, ws)` adds `Σ_p c_p ∂w_host(p)/∂X_D / w_host(p)` for `D ≠ host` and its negative to the host, one point at a time with O(natom²) scratch (inverse-distance table; user 2026-12-18: 87 KB at 100 atoms, 8 MB at 1000); the `3 × n × n × npts` array of `becke_weight_gradient!` is not formed (at 100 atoms it would be 61 MB per batch) | 5 |
| D6 | Reductions | Per-worker `natom × 3` accumulators reduced in worker order, batches chunked as step 05 A5: results `==` across runs at a fixed worker count | 6, 7 |
| D7 | Unsupported terms fail fast | Double hybrid (Q2, step 10b), decorators (amendment 6, step 21), ECPs (step 20), dispersion (Q4, step 06b): `NotImplemented` naming the step | 1, 8, 9, 11 |

**Stops.** (1) A timed cell at or below 1 against the oracle, or a changed kernel slower than its base. (2) A new dependency. (3) An analytic gradient outside its FD bound (formula below) or the spec's bound, after S3 has been applied. (4) A StrictMode finding only an exemption would clear. (5) Clean room. A missing oracle cache entry is not a stop: the task names the key and the coordinator fills it.

## Global Constraints

The Global Constraints of the step-04 plan (`2026-12-02-qe-04-scf.md`, with standing rulings S1–S6) and of the step-05 plan (`2026-12-12-qe-05-dft.md`) apply, with these restatements, replacements and additions. Where they differ, this section binds.

- StrictMode (:typestable, :noboxing) everywhere, :noalloc only on ! names, zero @strict_exempt; prototype code outside src/ lives in a module with the same @strict_policy and passes StrictModeTest test_signatures before any timing.
- Every new or changed src function is proved in the tests with StrictModeTest (test_signatures / test_compiled / @test_noalloc on its concrete signatures). User scope of 2026-12-18: the strict audit in tests covers entry points and hot paths.
- Timed or prototype kernels live in a module with @strict_policy and pass StrictModeTest test_signatures (:typestable, :noboxing) and the code-shape check before any timing.

- **User rulings of 2026-12-18 (bind every task).**
  1. StrictModeTest proofs in tests cover the **entry points and hot paths** only, not every compiled specialization: `gradient`, `gradient!`, `GradientWorkspace`, and the per-batch / per-quartet / per-atom kernels each task names.
  2. **Each test file takes at most 5 minutes and 2 GB** (peak resident memory, measured per file and recorded in the commit body); each task's gate logs peak resident memory and wall time for every test file it runs; a file over either is split or its cause fixed, never its checks weakened.
  3. **A cell is measured once, in the task that builds its code.** Task 13 reuses those times and the oracle cache and re-times only cells whose code changed after their measurement. No whole-gate re-run.
  4. **A measurement longer than 2 seconds is taken once**, on both arms: on the QE side after the warm-up call, on the oracle side the first call.
  5. **The step gate is lean:** CI on `main` is the full-suite gate; locally only filtered tests run.
- **StrictMode (package policy).** `@strict_policy (:typestable, :noboxing)` and `@strict_policy :noalloc only = r"!$"` are the last two statements of `Gradients` (and stay so in `DFT`), after the comment line every QuantumEngine module carries. Zero `@strict_exempt`. Every name ending in `!` allocates nothing; a function that allocates has no `!`. A finding is fixed, never exempted, and a `!` is never dropped to escape `:noalloc`.
- **StrictModeTest proof** for every new or changed `src` entry point and hot path (ruling 1): its concrete signatures in `test/strict/workload.jl` (so `test_compiled` judges them in "StrictMode policy holds in QuantumEngine"), `test_signatures` for `(:typestable, :noboxing)`, and a `"<name>: allocation-free"` `@test_noalloc` item (tag `:checks`) on each `!` kernel with preallocated workspaces, Float64 and Float32. Spec 06's two `@test_noalloc` items (the per-quartet derivative kernel, the per-batch XC gradient kernel) are among them.
- **Prototypes before timing.** A kernel timed before it lands in `src` lives in a module under `QuantumEngine/test/scans/` that ends with the same two `@strict_policy` lines, and passes StrictModeTest `test_signatures` for `(:typestable, :noboxing)` (and `:noalloc` on its `!` names) and the code-shape check of `test/codeshape_tests.jl` before any timing run. The commit that times it names both results.
- **AD.** Derivatives are computed by PureTaylor automatic differentiation wherever possible (PLAN.md 2026-11-25). A hand-written analytic form is allowed only where it is measured faster on a timed cell, with the reason in its docstring (as `overlap_gradient!` states it) and the AD form kept as its test oracle. Finite differences appear only in tests.
- **Gradient tests.** Every gradient term and every total is tested against central finite differences of the energy it differentiates, and against the oracle's captured gradient where the oracle has one (Task 0). Tolerances are formulas or measured class pins (AGENTS.md classes (a)–(c)), never placeholders:
  - *FD bound (formula):* `g_FD(h) = (E(R + h e) − E(R − h e)) / 2h`, `h = 1e-4` bohr. The SCFs of an FD item converge tighter than spec 06's `1e-10`: `energy_tol = 1e-12` (or the SCF's Float64 floor if that is higher, stated in the item), `commutator_tol = 1e-9`, `density_tol = 1e-10`, so `δE ≲ 1e-12` Ha and `δE/h ≲ 1e-8` Ha/bohr, at most 1% of the tightest spec bound (1e-6). The item computes `t = |g_FD(2h) − g_FD(h)| / 3` (the Richardson estimate of the truncation error) and the energy noise `δE` (the largest difference of the energy over two converged runs at that geometry, from the core and the GWH guess, at those tolerances), and asserts `|g − g_FD(h)| ≤ 2(t + δE/h)`; the measured `δE/h` is stated in the comment, and a `δE/h` above 1e-7 is a stop. It also asserts the spec's bound for that case (RHF and UHF 1e-6; PBE at grid level 3, PBE0 and RI-J PBE 1e-5; H3O⁺ 1e-6). A formula bound above the spec's bound is a stop (the SCF or grid is not tight enough), not a looser test.
  - *FD systems and counts (U5):* each FD item names its system and its displaced coordinates. The default is water/6-31G* (the spec's system) with three coordinates, one per atom on distinct axes (O x, H1 y, H2 z): 12 SCF energies per item with the Richardson pair. The full 9 coordinates are taken once, in `"hf gradient: fd"` on the `DirectJK` path, so one item covers every atom and axis; translational invariance (exact by construction, checked to 1e-10) covers the rest. A larger system appears in an FD item only with the property it proves stated (H3O⁺, the charge; OH and O2, the open shell).
  - *Fixed-density checks:* the one-electron, two-electron and XC terms at a fixed density are checked against the derivative of the same energy at that fixed density — by PureTaylor through step 03's generic kernels (basis centers as `Taylor` numbers) for the integral terms, class (b) with `c` and `N` in the comment; by FD with the bound above (δE then the rounding of one energy evaluation, `nterms · eps · |E|`) for the grid terms.
  - *Oracle gradients:* class (c), measured once in the task that adds the item and frozen; the known oracle defects (amendment 6, the `n_occ` defect; E1) are applied or listed, never absorbed into a tolerance. The oracle's RI-K gradient is not a defect (U1) and is compared directly.
  - *Invariance:* `Σ_A G_A = 0` within 1e-10 (spec), with the measured value in the comment; rotation per Q3.
- **Speed by design and the gate.** Every computing task states its evaluation form before coding (operation count per quartet, per atom or per batch; what runs in BLAS; what is shared with the energy path) and the cells it must beat, and measures them before it commits (ruling 3), every cell above 1, the table in the commit body. Every gradient kernel QE builds that the oracle also has is timed against it: `g_nuc`, `g_one`, `g_pulay`, `g_eri`, `g_eri_uhf`, `g_ri_j`, `g_ri_k`, `g_xc_rks`, `g_xc_uks`, and the whole-gradient rows `g_total` (Task 0 Step 4 lists them). Statistic: the median of per-call times, QE pooled over 7 rounds (one call per round when a call exceeds 2 s, ruling 4), the oracle from the per-kernel cache with commit provenance; raw samples kept; reported as speed-up = oracle / QE. Chairmarks for Julia arms, Criterion for the oracle harness. Timing runs use `--check-bounds=auto` (the session's `Base.JLOptions().check_bounds` printed); tests use `--check-bounds=yes`.
- **Memory (U3).** Every whole-run row (`g_total`, and the SCF it runs on) records the peak resident memory of both arms beside its time. On a scaling row (benzene and larger) a QE arm above the oracle's peak is a stop; on a smaller row it is reported only. The Julia runtime's baseline (a fresh session that loads QuantumEngine and runs nothing, at the gate's thread settings) is measured once in Task 0 Step 4 and stated beside the table. Every task's evaluation form (Step 0) gives the bytes of its workspaces at benzene/6-31G* (`nao = 102`) and at a 100-atom case (the plan's reference: `nao = 1000`, the def2-universal-jkfit `naux` that case gives, stated when measured). A workspace takes one `memory_limit_bytes` budget for all its buffers; where a consumer needs the result (the evaluator of Task 12, the label runs), a path over budget selects its blocked form (Task 3: auxiliary blocks sized to the budget) instead of throwing; a throw remains only where no blocked form exists, and names the bytes needed and the budget. The AO arrays of the XC gradient take `max_batch × nao × 10 × nworkers × sizeof(T)` bytes (value, 3 first and 6 second derivatives): with the default `max_batch = 256` in Float64, 2.09 MB per worker at benzene/6-31G* (8.4 MB at 4 workers) and 20.5 MB per worker at `nao = 1000` (82 MB at 4 workers).
- **Never slower than base.** A change to a kernel a timed cell already runs (step 03's derivative kernels, `DFT` XC kernels, `SCF`) carries an interleaved fresh-process A/B of base against head on those cells, with an A/A of the base for the noise band; a head below the band is a stop.
- **Generic code.** `AbstractArray` arguments honor arbitrary axes (`eachindex`, `axes`) or declare `Base.require_one_based_indexing`; inputs are copied into workspace `Matrix{T}` buffers through `axes` (one arithmetic path), so `view`/`OffsetArray` inputs give `==` results. Float64 and Float32 throughout (Float32 is checked against the Float64 gradient, class (c); FD in Float32 is not meaningful). No fast-math. No `@inbounds` without an end-to-end measured gain and a `--check-bounds=yes` test.
- **Tiered checks.** *Inner loop:* the task's named `@testitem`s on a warm worker (`julia_run_testitems` or `QUANTUMENGINE_ONLY`). *Task gate before push:* the task's test files and the test files of every file it touched, under `--check-bounds=yes`; the StrictMode policy item and its failing control; TrimCheck items; the task's cells; the task's mutation entries (S6); docs built when a public name is added; one review. *After push:* CI on `main` runs the full suite (every workflow, watched to the end); a failure is fixed in the next commit before any other task lands.
- **Jobs and memory.** Runs over a minute go through `xcjob submit -m <GiB> -t <threads> -n <name>` (`--timing` for timing); Julia jobs at most 4 threads, 12 GB scope, 6 GB heap hint; on the Mac the queued jobs stay within 20 GB.
- **Errors.** `ArgumentError` and `DimensionMismatch` of `Gradients` start with `gradients:` (AGENTS.md's prefix line gains it in Task 1); messages via `@msg`.
- **Clean room.** The oracle's source at 8871d5f1 (`QUANTUM_ENGINE_ORACLE_SRC`) may be read for verify-then-port, each port citing file and line. Libxc and rustxc source are never opened.
- **Repository hygiene.** No Python in any form. No machine names or local paths in tracked files or commits. Comments state present facts (no task labels); commit subject ≤ 50 characters where possible; body ends `Refs #6.`; author `PureBLAS <pureblas@users.noreply.github.com>`, trailer `Assisted-by: Claude <model> <noreply@anthropic.com>`. Each reviewed task is pushed to `main`.
- **Fixtures.** `Fixtures.water()`, `Fixtures.o2_triplet()`, `Fixtures.benzene()`, `Fixtures.h2()`; new: `Fixtures.oh_radical()` (doublet), `Fixtures.h3o_plus()` (charge +1), each with its geometry source in a comment. FD cases use water/6-31G* (spec); oracle-parity cases use 6-31G (the captures'); H3O⁺ uses 6-31G in both (spec 06: "H3O⁺ RHF/6-31G").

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
  src/gradients/evaluator.jl      Evaluator, gradient_from_input
  src/dft/aos.jl                  AOBatch derivatives = 2 (AO second derivatives)
  src/dft/becke.jl                becke_weight_gradient_contract!
  src/dft/xc_gradient.jl          XCGradientWorkspace, xc_gradient! (restricted, unrestricted, τ)
  src/integrals/derivatives.jl    eri_gradient_contract! keyword `coulomb` (D3)
  bench/oracle_gate.jl            QE arms g_nuc, g_xc_rks, g_xc_uks, g_total; g_one, g_pulay, g_ri_j, g_ri_k call src
  bench/oracle_harness/src/main.rs   oracle arms for the same (coordinator)
  test/gradients_{result,nuclear,one_electron,two_electron,hf,ks,mgga,evaluator}_tests.jl
  test/dft_{aos_hessian,becke_contract,xc_gradient,uxc_gradient}_tests.jl
  test/threads/gradients_child.jl    the 4-thread determinism items
  test/scans/                     prototype kernels
  docs/src/gradients.md           conventions, the oracle record, parity notes, gate tables
```

Modified: `src/QuantumEngine.jl`, `src/dft/DFT.jl`, `test/layers_tests.jl`, `test/strict/check.jl` (sweep gains `Gradients`), `test/strict/workload.jl`, `test/trim_tests.jl`, `test/fixtures.jl`, `test/coverage/thresholds.toml`, `test/mutation/mutations.toml`, `test/oracle/references.toml` (via `capture.jl`), `docs/src/api.md`, `docs/src/parity.md`, `docs/make.jl`, `AGENTS.md` (module list and `gradients:` prefix; shared: one-line notice to the PureAtomistic session before push).

---

### Task 0: COORDINATOR STEP — verify-then-port record, captures, harness, cache

**Files:** `docs/src/gradients.md` (record); `test/oracle/references.toml` and `captured/`; `bench/oracle_harness/src/main.rs`; `bench/oracle_gate.jl`; `bench/results/oracle_cache/`.

- [x] **Step 1: Verify-then-port record** (an agent may do the reading; oracle source at 8871d5f1 only). In `docs/src/gradients.md` "The oracle's gradients", with file and line for each, and for each whether QE ports it, deviates (with its `parity.md` row) or does not need it: the assembly and its fallbacks (`total.rs`); `n_occ = Σ Z / 2` (`total.rs:26`); W and the `½ PFP` fallback (`pulay.rs`); the 4-center derivative loop, Schwarz 1e-11 and the all-atoms loop (`two_electron.rs`); `grad_ri_j`, and `grad_ri_k` as the exact derivative of the closed-shell `E_K = −Σ_ij r_ijᵀ V⁻¹ r_ij` (2-center weight +1.0, `ri.rs:257`; 3-center weight −2.0, `ri.rs:307`; added as `ex_frac · gk`, `total.rs:62`; U1, E1); UHF ignoring the RI options (`uhf.rs`); the XC gradient (`dft_xc.rs`, `dft_xc_spin.rs`): the 20-bohr shell cut (`:78`), the ρ < 1e-15 skip (`:125`), `½τ` (`:148`), `exchange_scale` and `1 − c_MP2` (`:151-154`), the Becke term and its `w > 1e-12` guard (`:173`), the grid rebuilt from `grid_level`; the missing PT2 term for double hybrids; D3 added only inside the optimizer (`optimization/optimizer.rs`); the field and Hubbard terms absent; `mp2.rs` and `tddft.rs` (not ported, spec design 7 and Q2); the 11-line changes of `dft_xc*.rs` from 4a78a1d.
- [x] **Step 2: Optimization capture** (`capture.jl`, an extractor for the per-step `|grad|` lines and the final geometry): water PBE/6-31G `optimize` at grid level 1, 8871d5f1, `scf_convergence` 1e-10. Record in E2. Q1: its first-step `|grad|` is Task 9's oracle item; the final geometry and energy go to step 07a's optimization test.
- [x] **Step 3: Gradient vectors.** The harness gains `g_total` (the oracle's `compute_gradient_result` on its own converged SCF, printing every component of the gradient as JSON beside `samples_ns`) and `g_nuc`, `g_xc_rks`, `g_xc_uks` (`grad_nuclear_repulsion`, `grad_xc_rks`, `grad_xc_udft` at a fixed density read from the orbitals file both arms share, as the step-03 gradient groups do). Capture into `references.toml`: water/6-31G RHF, water/6-31G RIJK RHF (RI-J + RI-K), UHF OH radical, H3O⁺ RHF/6-31G (Σ Z = 11 and 5 occupied orbitals, so the oracle's `n_occ` defect does not show; it shows for anions and dications), CN⁻ RHF/6-31G at 1.17 Å (the `n_occ` defect shows here: Σ Z = 13, 7 occupied, 6 used, and the dropped 3σ orbital spans both atoms; OH⁻ does not show it, its dropped orbital is O-only), water PBE, PBE0, B3LYP, TPSS, RI-J PBE, O2 triplet UKS PBE and B3LYP, at `scf_convergence` 1e-10. Record each and the run-to-run spread (two runs of O2 PBE) in E2.
- [x] **Step 4: Gate keys and cache.** `oracle_gate.jl` gains the keys and `--kernels g_nuc,g_xc_rks,g_xc_uks,g_total`. Cells: `g_nuc` water, benzene (1 thread); `g_xc_rks` water and benzene, PBE and B3LYP, levels 1 and 3; `g_xc_uks` O2, PBE and B3LYP, levels 1 and 3; `g_total` water RHF (direct), water RHF RIJK (RI-J + RI-K), O2 UHF, water PBE, PBE0, B3LYP, RI-J PBE, O2 UKS PBE; the XC and total cells at 1 and 4 threads; every `g_total` row records the peak resident memory of both arms (U3), and the Julia runtime baseline is measured once here. A benzene `g_total` row is included only if one oracle call takes at most 60 s; otherwise the measured per-call time is recorded with the reason, as for the step-03 groups (measured on the oracle, release build: 659 s per call at 1 thread and 206 s at 4 threads on benzene). Fill the cache with `xcjob submit --timing` on the Linux timing host (clock lock verified before and after), then the Mac (the Mac cache runs in the next quiet Mac window); one oracle call per cell when a call exceeds 2 s (ruling 4). Commit `Extend the oracle gate to gradients`.

Outcome (2026-12-21): landed as 75f3f032 (`Extend the oracle gate to gradients`). The Linux cache holds every cell's oracle times except water TPSS (`g_xc_rks`, `g_total`); the O2 `grid` entries that the `g_xc_uks` point-count guard reads are not cached, and the `g_total` entries hold no peak memory (Task 13). Superseded for the cells without a verdict by the Status line of Task 14.

### Task 1: The `Gradients` module, result type, nuclear repulsion and W

**Files:** Create `src/gradients/Gradients.jl`, `result.jl`, `nuclear.jl`, `weighted.jl`, `test/gradients_result_tests.jl`, `test/gradients_nuclear_tests.jl`; modify `src/QuantumEngine.jl`, `test/layers_tests.jl`, `test/strict/check.jl`, `test/strict/workload.jl`, `test/trim_tests.jl`, `test/fixtures.jl`, `AGENTS.md`, `docs/src/api.md`, `docs/make.jl`, create `docs/src/gradients.md` if Task 0 has not.

**Interfaces:**
- `GradientResult{T,C<:NamedTuple}` with `total::Matrix{T}` (`3 × natom`) and `components::C` (amendment 3); `GradientResult{T}(natom)` zero-filled.
- `nuclear_repulsion_gradient!(G, mol) -> G` (`natom × 3`, added into): per atom pair (and atom–point-charge pair, the derivative on the atom only), the derivative of `Z_A Z_B / |R_A − R_B|` with respect to `R_A − R_B` by PureTaylor (`Taylor{3,1}` on the difference vector, one compiled type for every molecule size), added to A and subtracted from B.
- `energy_weighted_density!(W, C, ε, occ) -> W` (D1: `W = Σ_i n_i ε_i C_i C_iᵀ` by one `mul!` on the occupied columns scaled by `n_i ε_i`, into a workspace).

- [x] **Step 1: Failing tests:** `"nuclear gradient: fd"` water, benzene and water with two point charges, against FD of `nuclear_repulsion` (FD bound formula); `"nuclear gradient: bigfloat"` against the same formula in BigFloat, class (b) `4 eps · natom` stated; `"nuclear gradient: invariance"` (1e-10); `"energy weighted density"` against a direct sum, and the throw for occupations inconsistent with `n_alpha`, `n_beta` (spec); Float32; generic-indexing items; allocation items; `"errors: gradients prefix"`.
- [x] **Step 2–3:** Run (FAIL), implement, run (PASS); module docstring; policy lines last; layers row; sweep gains `Gradients`; AGENTS.md module list and `gradients:` prefix.
- [x] **Step 4: Measure** `g_nuc` (water, benzene) against the oracle; above 1.
- [x] **Step 5: Task gate**; commit `Add the Gradients module and nuclear term`.

Outcome (2026-12-21): landed as 80258c67. `nuclear_repulsion_gradient!` takes the closed form `−q d/|d|³` (067c0c72): forward-mode AD over the three components of `d` took 1.6 times as long per pair and left water `g_nuc` below the oracle.

### Task 2: One-electron and Pulay terms

**Files:** Create `src/gradients/one_electron.jl`, `test/gradients_one_electron_tests.jl`; modify `bench/oracle_gate.jl` (the `g_one` and `g_pulay` arms call the `src` functions instead of the bench helpers).

**Interfaces:** `one_electron_gradient!(G, ws::OneElectronGradientWorkspace, P, mol) -> G` (`Σ P · ∂(T + V)/∂R_A` per atom, with the operator derivative of every nucleus and point charge); `pulay_gradient!(G, ws, W) -> G` (`−Σ W · ∂S/∂R_A`). The workspace holds the three derivative matrices per kind and the step-03 `OneElectronWorkspace`.

- [x] **Step 0: Evaluation form:** per atom one call of each step-03 kernel, then the contraction as `dot` over the lower triangle (the kernels produce exactly symmetric matrices), no per-atom allocation; cost `O(natom · nao²)` memory traffic, stated against the kernels' own cost.
- [x] **Step 1: Failing tests:** `"one-electron gradient: taylor"`: at a fixed P (water/6-31G* converged RHF), against PureTaylor of `tr(P (T + V))` with the basis centers and the nuclei as `Taylor` numbers (class (b), `c` and `N` stated); `"pulay gradient: taylor"` likewise for `tr(W S)`; point charges; invariance; Float32 against Float64; generic-indexing (`view`, `OffsetArray` P); allocation items.
- [x] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [x] **Step 4: Measure** `g_one`, `g_pulay` (water, benzene; 1 and 4 threads) on the `src` functions; every cell above 1 and not below the step-03 bench-helper times beyond the A/A band.
- [x] **Step 5: Task gate**; commit `Add the one-electron and Pulay gradients`.

Outcome (2026-12-21): landed as 1f052b65.

### Task 3: Two-electron terms on every J/K path

**Files:** Create `src/gradients/two_electron.jl`, `test/gradients_two_electron_tests.jl`; modify `src/integrals/derivatives.jl` (D3), `bench/oracle_gate.jl` (`g_ri_j`, `g_ri_k` call `src`).

**Interfaces:**
- `eri_gradient_contract!(…; exx, coulomb = 1)` (D3).
- `RIGradientWorkspace(ctx::RIContext, nocc_max)` (allocating; the context built with `deriv_order = 1` and the SCF's metric cutoffs); `ri_coulomb_gradient!(G, rws, P)` (`E_J = ½ γᵀ V⁺ γ`: `Γ = P_packed dᵀ`, `Γ2 = −½ d dᵀ`) and `ri_exchange_gradient!(G, rws, Cocc, n; exx)`, both by `mul!` over workspace buffers. The exchange energy it differentiates is, for a closed shell over the doubly occupied spatial orbitals, `E_K = −Σ_ij r_ijᵀ V⁺ r_ij` with `r_ij[A] = (ij|A)`, with no factor ½ (U1); the ½ belongs to the per-spin form `E_K = −½ Σ_σ Σ_{ij∈σ} r_ijᵀ V⁺ r_ij`, which gives the closed-shell form when both spins share the orbitals, and is the form used for UHF. Its derivative is `Γ[:, A] = −2 C D_A Cᵀ` (packed) for the 3-center kernel and `Γ2 = Σ_ij D_ij D_ijᵀ`, `D = V⁺ r`, for the 2-center kernel: the bench helper `ri_k_gradient!` in `bench/oracle_gate.jl`, which matches the oracle's `grad_ri_k`. The term is scaled by `exx`.
- `two_electron_gradient!(G, path_workspace, scf, a_x)`: `PackedJK`/`DirectJK` one exact pass with `exx = a_x`; `RIJ` RI-J + exact K (`coulomb = 0`); `RIJK` RI-J + RI-K; `RIK` exact J (`exx = 0`) + RI-K.

- [x] **Step 0a: The exchange convention.** Before any code, confirm the convention of `ri_exchange!` and of the SCF that calls it: `ri_exchange!` returns `K_μν = Σ_i Σ_A B̃_{μi,A} B̃_{νi,A}` from `Cocc` with no occupation factor (its docstring); read the factor the RI-K Fock build and the exchange energy component apply to it, restricted and unrestricted, and state in the commit body the SCF's exchange energy as a multiple of `Σ_ij r_ijᵀ V⁺ r_ij`. The item `"ri exchange: energy convention"` asserts that the SCF's own exchange energy component at a converged water/6-31G RIJK RHF equals `−Σ_ij r_ijᵀ V⁺ r_ij` computed directly (closed shell), and the per-spin form for OH UHF, class (b). A mismatch with U1's `E_K` is a stop.
- [x] **Step 0: Evaluation form:** the RI fits and Γ blocks by BLAS (`nao² · naux` and `nocc · nao · naux` products), packed once; the 3-center and 2-center kernels once each. Threading: the 3-center and 2-center contractions are split over auxiliary shell blocks across `nworkers`, each worker with its own `natom × 3` accumulator, reduced in worker order (D6), so the result is `==` across runs at a fixed worker count; the step-03 kernels `ri_three_center_gradient!` and `ri_two_center_gradient!` (serial today, E3) gain this threading with the A/B rule ("Never slower than base"). Size: the in-core form holds `B` (`nao(nao+1)/2 × naux`), `D` and `Γ` (`nao(nao+1)/2 × naux` each); the form states its bytes at benzene/6-31G* and at the 100-atom case (U3). Above the workspace's `memory_limit_bytes` the aux-blocked form runs instead: `Γ` and `D` are built and contracted one auxiliary block at a time, the block width the largest that fits the budget, with the metric solve on the full `V⁺` (`naux²`); the in-core and blocked forms give the same gradient to class (b). No silent fallback to another energy: both forms differentiate the same fitted energy. A budget below one auxiliary shell block throws `gradients:` naming the bytes needed.
- [x] **Step 1: Failing tests:** `"eri gradient: coulomb keyword"`: `coulomb = 1` `==` the old result, `coulomb = 0` equals `(exx = x) − (exx = 0)` within class (b); `"two-electron gradient: taylor"`: exact path at fixed P against PureTaylor of the fixed-density two-electron energy through `eri_shell_quartet!` with `Taylor` centers (water/6-31G*, class (b)); `"two-electron gradient: ri fd"`: RI-J, RI-K, RIJK and RIK at fixed P and C against FD (FD bound formula, three coordinates) of the fitted energies the SCF itself computes: the J term and the exchange energy component of the SCF's own energy evaluation at the fixed orbitals, not a re-derived formula; water/6-31G* with def2-universal-jkfit and def2-SVP-JKFIT; `"two-electron gradient: ri blocked"`: the aux-blocked form at a budget that forces at least three blocks `≈` the in-core form, class (b); Review Focus 2 (the `RIK` claim; the benzene projector term measured and reported, and a projector term above 1e-6 Ha/bohr in any component, the spec's tightest FD bound, is a stop); UHF on OH; invariance; Float32 against Float64; `"_eri_quartet_gradient!: allocation-free"`, the spec's per-quartet item, `@test_noalloc` on the per-quartet kernel `_eri_quartet_gradient!` at its concrete signatures with the `coulomb` argument, Float64 and Float32; allocation items for the other `!` kernels.
- [x] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [x] **Step 4: Measure** `g_eri`, `g_eri_uhf`, `g_ri_j`, `g_ri_k` (step-03 cases; 1 and 4 threads) with an A/B against the step-03 base for `g_eri` (D3 changed it); every cell above 1, none below base.
- [x] **Step 5: Task gate**; commit `Add two-electron gradients for every J/K path`.

Outcome (2026-12-21): landed as 08773f66.

### Task 4: AO second derivatives on a batch

**Files:** Modify `src/dft/aos.jl`, `src/dft/DFT.jl`; create `test/dft_aos_hessian_tests.jl`.

**Interfaces:** `AOBatch{T}(nao, max_batch; derivatives = 2)` adds `∇∇φ` (`nφ × npts × 6`, the components xx, xy, xz, yy, yz, zz last so each is a strided matrix for `mul!`); `evaluate_aos!(…; derivatives = 2)`; `derivatives = 0, 1` paths unchanged.

- [x] **Step 0: Evaluation form and AD:** prototype in `test/scans/` two forms of the second derivatives: (a) PureTaylor order 2 in the three point-offset variables through the existing radial and angular code; (b) the radial derivatives `d/dr`, `d²/dr²` once per primitive and the angular polynomial derivatives by recurrence. (a) is the default (AD rule); (b) is taken only if it is faster on the per-batch time inside `g_xc_rks`, with the reason in the docstring and (a) kept as its test oracle. The choice and both times go in the commit body.
- [x] **Step 1: Failing tests:** `"aos: hessians"` against BigFloat evaluation at random points for every l of 6-31G* and def2-SVP, within 16 eps relative; against central differences of `ao_gradient`; `derivatives = 1` results `==` before and after; allocation item; code-shape item.
- [x] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [x] **Step 4: Task gate** (A/B of `vxc_rks` cells: not slower, since `aos.jl` changed); commit `Add AO second derivatives on grid batches`.

Outcome (2026-12-21): landed as a49c3fbd.

### Task 5: Becke weight-derivative contraction

**Files:** Modify `src/dft/becke.jl`, `src/dft/DFT.jl`; create `test/dft_becke_contract_tests.jl`.

**Interfaces:** `becke_weight_gradient_contract!(G, mol, points, hosts, c, ws; smoothing = 3, size_adjust = true) -> G` (D5): per point, the host's Becke weight and its derivatives with respect to every nucleus in one pass of `O(natom²)` with O(natom²) scratch (inverse-distance table; user 2026-12-18: 87 KB at 100 atoms, 8 MB at 1000) (the pair derivatives of `becke_weight_gradient!` reused), `G[D, :] += c_p ∂w_host/∂X_D / w_host` for `D ≠ host`, the host the negative sum.

- [x] **Step 0: Evaluation form:** operation count per point stated against `becke_weights!` (target at most 3× its cost); no allocation in the point loop.
- [x] **Step 1: Failing tests:** `"becke contract: equals full array"`: against `becke_weight_gradient!` contracted by hand on water and benzene (class (b)); `"becke contract: fd"` at 50 points; Review Focus 3 cases; invariance; Float32; generic-indexing; allocation item.
- [x] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [x] **Step 4: Task gate**; commit `Add the Becke weight-derivative contraction`.

Outcome (2026-12-21): landed as 96b69f6d.

### Task 6: Restricted XC gradient at a fixed density

**Files:** Create `src/dft/xc_gradient.jl`, `test/dft_xc_gradient_tests.jl`, `test/threads/gradients_child.jl`; modify `src/dft/DFT.jl`, `bench/oracle_gate.jl` (QE arm `g_xc_rks`).

**Interfaces:** `XCGradientWorkspace{T}(spec::XCSpec, grid::MolecularGrid, bs, mol; nworkers = 1)` (per worker an `AOBatch` with `derivatives = 2`, the PureXC `Val(1)` outputs, a `natom × 3` accumulator; owns its pool, `close`); `xc_gradient!(G, gws, P; include_weight_derivative = true) -> G` (spec 06's keyword, amendment 7): per batch AOs (Task 4), `density!`, `PureXC.xc_evaluate!(…, Val(1), …)`; the basis term `−2 Σ_{μ∈A} Σ_p w_p [v_ρ ∂_kφ_μ X_μ + 2 v_σ Σ_j ∂_jρ (∂_k∂_jφ_μ X_μ + ∂_kφ_μ X^j_μ)]` with `X = P φ`, `X^j = P ∂_jφ` by `mul!`, summed per atom and subtracted from each point's host (D4); the weight term by Task 5 with `c_p = w_p e_p`, skipped when `include_weight_derivative = false`; components `xc` and `xc_weight` returned separately. Guard: an `XCSpec` of family `:mgga` throws `dft:` until Task 10.

- [x] **Step 0: Evaluation form:** three `mul!` per batch beyond the energy path's one (`P ∂_jφ`), one fused pass forming the per-AO weights, the per-atom sum over the batch's AO index list; cost per batch stated against `xc_energy_potential!`'s; bytes per worker (the AO arrays of Global Constraints, "Memory", plus `X`, `X^j` and the PureXC outputs) at benzene/6-31G* and at the 100-atom case.
- [x] **Step 1: Failing tests:** `"xc gradient: fd at fixed density"`: LDA, PBE, BLYP, B3LYP's semilocal part, water/6-31G* at levels 1 and 3, the converged RHF density held fixed while the geometry moves (the grid rebuilt at each displaced geometry), FD bound formula, three coordinates each; `"xc gradient: weight term"`: `include_weight_derivative = false` fails the FD item by more than its bound (it is load-bearing), stated; invariance; `"xc gradient: determinism"` `==` across runs at 4 workers (child process); 1 against 4 workers within a measured bound; Float32 against Float64; generic `P`; `"xc_gradient!: allocation-free"` (spec's per-batch item).
- [x] **Step 2–3:** Run (FAIL); implement (Step 3 first commits `XCGradientWorkspace` and the batch loop so Task 7 can start); run (PASS).
- [x] **Step 4: Measure** `g_xc_rks` (Task 0 Step 4 cells); every cell above 1.
- [x] **Step 5: Task gate**; commit `Add the restricted XC gradient`.

Outcome (2026-12-21): landed as b9407c34. Amendment (ruling 2026-12-21): `:noalloc` on the `!` kernels is proved by the policy sweep over the strict workload (`test/strict/workload.jl` compiles `gradient!` for HF on all five paths and KS PBE0, Float64 and Float32, restricted and unrestricted), not by separately named allocation items.

### Task 7: Unrestricted XC gradient

**Files:** Modify `src/dft/xc_gradient.jl`; create `test/dft_uxc_gradient_tests.jl`; modify `bench/oracle_gate.jl` (`g_xc_uks`).

**Interfaces:** `xc_gradient!(G, gws, Pα, Pβ)`: per spin `X^σ`, the polarized PureXC outputs (`vrho` 2 rows, `vsigma` 3 rows, the `σ_αβ` cross term), the same weight term.

- [x] **Step 1: Failing tests:** `"uxc gradient: closed shell equals restricted"` (`Pα = Pβ = P/2`, class (b)); `"uxc gradient: fd"` O2 triplet and OH, PBE and B3LYP semilocal, fixed density, FD bound, three coordinates for OH and the two O z coordinates for O2; `"uxc gradient: one electron"` H atom (Review Focus 4); determinism child; allocation item.
- [x] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [x] **Step 4: Measure** `g_xc_uks`; every cell above 1.
- [x] **Step 5: Task gate**; commit `Add the unrestricted XC gradient`.

Outcome (2026-12-21): landed as f426051e.

### Task 8: Hartree–Fock gradient assembly

**Needs:** Tasks 1–3; Task 0 Step 3 for the oracle items only (the FD items do not wait).

**Files:** Create `src/gradients/assemble.jl`, `test/gradients_hf_tests.jl`; modify `bench/oracle_gate.jl` (`g_total` HF rows), `docs/src/gradients.md`, `docs/src/parity.md`.

**Interfaces:** `GradientWorkspace(mol, bs, builder; nworkers = 1, memory_limit_bytes)` for `HFBuilder` and `RIBuilder` (the engine with `deriv_order = 1`, the RI gradient workspace, the one-electron workspace; checks before any pool opens, step-04 rule); `gradient!(res, gws, scf)`; `gradient(mol, bs, scf, builder; …)`; restricted and unrestricted (`W^α + W^β`, the two densities to `eri_gradient_contract!`); D7 throws.

- [x] **Step 1: Failing tests:**
  - `"hf gradient: fd"`: water/6-31G* RHF on each of the five paths, OH radical UHF (direct and RIJK), H3O⁺ RHF/6-31G (charged; spec), FD bound formula and the spec's 1e-6; the full 9 coordinates on the `DirectJK` path only, three coordinates elsewhere (Global Constraints, "FD systems and counts").
  - `"hf gradient: components"`: each component equals its Task 1–3 kernel on the same inputs (`==`).
  - `"hf gradient: oracle"`: water RHF, water RIJK RHF, OH UHF, H3O⁺/6-31G against the Task 0 captures (H3O⁺ has the correct occupied count); CN⁻/6-31G against QuantumEngine's finite-difference gradient, stating the oracle defect it shows (`n_occ`); the RIJK item compares the oracle's RI-K gradient directly, with no factor (U1); measured class (c).
  - `"hf gradient: smeared"` and `"hf gradient: level shift"` (Review Focus 1), FD bound.
  - `"hf gradient: invariance"`: translation 1e-10; rotation 1e-8 (Q3).
  - `"hf gradient: inconsistent occupations"` `@test_throws` (spec); decorator and ECP throws (D7).
  - `"hf gradient: generic"` (Review Focus 6); `"hf gradient: float32"` against Float64; `"hf gradient: determinism"` at 4 workers (child).
  - `"gradient!: allocation-free"` for the restricted and unrestricted HF workspaces.
- [x] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [x] **Step 4: Measure** the HF `g_total` rows (water RHF, O2 UHF; 1 and 4 threads); above 1.
- [x] **Step 5: Task gate**; commit `Add Hartree-Fock nuclear gradients`.

Outcome (2026-12-21): landed as 3610bb2c. Amendments (ruling 2026-12-21): FD items check G·d along one direction with every component nonzero (test-budget ruling 2026-12-19); level shift: equals the unshifted gradient (the shift leaves the converged density and occupied ε unchanged), with an assertion that the shift changed the SCF history; FD only for smearing. Deviations: the open-shell FD item runs O2 triplet UHF, not the OH radical: along a direction that moves every coordinate the slope of OH's displaced energies differs from its analytic gradient by 0.03 Ha/bohr (measured 2026-12-21), while that gradient agrees with the oracle's within 2e-6; the charged item runs H3O⁺ (`Fixtures.h3o_plus`). `"hf gradient: generic"` is not built: `SCFResult` holds concrete `Matrix` fields and `gradient!` takes no array argument, so no wrapped input reaches it; the generic items are on the kernels.

### Task 9: Kohn–Sham gradient assembly

**Needs:** step 05 Task 8 (`KohnSham`, `KSBuilder`) on `main`; Tasks 6, 7, 8.

**Files:** Modify `src/gradients/assemble.jl`; create `test/gradients_ks_tests.jl`; modify `bench/oracle_gate.jl` (`g_total` DFT rows), `docs/src/parity.md`.

**Interfaces:** `GradientWorkspace(mol, bs, b::KSBuilder; …)` takes the builder's grid and `XCSpec` and adds an `XCGradientWorkspace`; the K term scaled by `exact_exchange(b)` (D2).

- [x] **Step 1: Failing tests:** `"ks gradient: fd"`: water/6-31G* PBE at grid level 3, PBE0, B3LYP, RI-J PBE (spec, 1e-5 and the formula), O2 triplet UKS PBE and B3LYP, and UKS RI-J PBE on the OH radical (the unrestricted RI-J path), three coordinates each; `"ks gradient: oracle"`: water PBE, PBE0, B3LYP, RI-J PBE, O2 UKS against Task 0's captures (class (c)), and the first-step `|grad|` of the 8871d5f1 optimization (Q1) against QE's gradient norm at that geometry, the spec's 1e-4; `"ks gradient: invariance"`: translation 1e-10; rotation per Q3 (torque against the FD of the energy under a rigid rotation of 1e-4 rad, FD bound formula); `"ks gradient: rhf limit"`: `KohnSham(:rhf)` gradient `==` the HF gradient; Float32; determinism child; `"gradient!: allocation-free"` for the KS workspaces.
- [x] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [x] **Step 4: Measure** the DFT `g_total` rows; above 1.
- [x] **Step 5: Task gate**; commit `Add Kohn-Sham nuclear gradients`.

Outcome (2026-12-21): landed as 1a5fd4b1. Amendment (ruling 2026-12-21): FD items are directional, as Task 8; `"ks gradient: fd"` runs PBE at grid level 3, PBE0 and RI-J PBE (c7771bd2 added level 3, worst 2.95e-11); the water and O2 B3LYP totals are checked against the oracle (`"ks gradient: oracle"`, class (c)), their semilocal parts by the fixed-density FD of Tasks 6 and 7.

### Task 10: Meta-GGA XC gradient (τ)

**Needs:** step 05 Task 9 on `main`; Tasks 6, 7, 9.

**Files:** Modify `src/dft/xc_gradient.jl`; create `test/gradients_mgga_tests.jl`; modify `bench/oracle_gate.jl` (`g_xc_rks`, `g_total` TPSS cells).

**Interfaces:** the τ term `−Σ_{μ∈A} w_p v_τ Σ_j ∂_k∂_jφ_μ X^j_μ` (in PureXC's τ convention, which step 05 Task 9 states) in the restricted and unrestricted kernels; the `:mgga` guard removed.

- [x] **Step 1: Failing tests:** TPSS fixed-density FD (restricted and O2 unrestricted); `"ks gradient: tpss fd"` water/6-31G* (bound formula; spec class of SCAN/LDA 5e-4 in the oracle is not a QE bound); `"ks gradient: tpss oracle"` against Task 0's capture; allocation items.
- [x] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [x] **Step 4: Measure** the TPSS cells; above 1; A/B of the GGA `g_xc_rks` cells: not slower.
- [x] **Step 5: Task gate**; commit `Add the meta-GGA XC gradient`.

Outcome (2026-12-21): landed as 127d42b0.

### Task 11: Double-hybrid guard

**Needs:** step 05 Task 11 (double hybrids in the registry) on `main`; Task 9.

- [x] **Step 1:** `"ks gradient: double hybrid"`: `gradient` on `b2plyp`, `dsd_pbep86`, `mpw2plyp` throws `NotImplemented` naming the double-hybrid gradient of step 10b (Q2); a `parity.md` row for the oracle's gradient without its PT2 term.
- [x] **Step 2:** Implement; task gate; commit `Refuse double-hybrid gradients until MP2`.

Outcome (2026-12-21): landed as 2a4b5639. A dispersion request in an input file throws before the SCF (`"gradient from input: extxyz"`); the dispersion gradient and its evaluator refusal are step 06b's.

### Task 12: The evaluator, an input-file path and force output

**Needs:** Task 8; Task 9 for the Kohn–Sham methods (the HF part lands first).

**Files:** Create `src/gradients/evaluator.jl`, `test/gradients_evaluator_tests.jl`; modify `src/gradients/Gradients.jl`, `test/strict/workload.jl`, `docs/src/gradients.md`, `docs/src/api.md`.

**Interfaces (U2):**
- `Evaluator(method, basis_name; aux_basis, scf_options, nworkers, memory_limit_bytes)` (allocating) and its call `ev(mol) -> (E, G)`: builds the basis on `mol`, runs the SCF from the previous converged density when the atom list is unchanged (step 04's `DensityGuess`), then `gradient!`, reusing the gradient and SCF workspaces while the basis size is unchanged; `G` is `3 × natom` in Ha/bohr. This is the evaluator that steps 07a, 07b (with 08's `hessian_evaluator`), 08 and 12 call; the dispersion term joins it in step 06b. A run that does not converge throws (no gradient of an unconverged SCF). Within `memory_limit_bytes` the evaluator takes the blocked RI path when the in-core one does not fit (U3), and states which path ran.
- `gradient_from_input(path; output) -> GradientResult`: reads an input file through the input layer and `scf_from_input` (step 04), runs the SCF and the gradient, and writes the energy and the forces `F = −G` as an extended XYZ frame (`energy` in the comment line, a `forces` column in `Properties`, in the units PureAtomistic's `io/extxyz.jl` and PureMLIP's training expect (the task reads both and states them), converted with `Units`), so the MACE label runs need no other tool. The CLI subcommand is step 17's; this is the library path it will call.

- [x] **Step 0: Evaluation form:** the evaluator's per-call cost is one SCF plus one gradient; what it reuses between calls (workspaces, the previous density) and the bytes it holds at benzene/6-31G* and at the 100-atom case.
- [x] **Step 1: Failing tests:** `"evaluator: matches gradient"`: `ev(mol)` `==` `(scf.energy, gradient(...).total)` for water RHF and PBE; `"evaluator: warm start"`: a second call at a geometry moved by 1e-3 bohr converges in fewer iterations than a cold start and gives the same energy within `energy_tol`; `"evaluator: unconverged"` `@test_throws` with `max_iterations = 1`; `"gradient from input: extxyz"`: water PBE/6-31G from an input file, the written frame read back (a minimal reader in the test) with energy and forces equal to the evaluator's after unit conversion, class (b); one StrictModeTest signature set for `ev(mol)` and `gradient_from_input` (entry points; U5); the test file within 5 minutes and 2 GB.
- [x] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [x] **Step 4: Task gate**; commit `Add the gradient evaluator and label output`.

Outcome (2026-12-21): landed as 617cd75e; Kohn–Sham inputs in `gradient_from_input` landed as 06c21f54 (restricted and unrestricted LDA, GGA, hybrid and meta-GGA; MP2, double hybrids, a field, Hubbard U, ROHF and dispersion throw before the SCF).

### Task 13: Speed-gate table

Every cell was measured in its task (ruling 3). This task writes the table and re-times only cells whose code changed after their measurement.

- [x] **Step 1:** List each cell with the commit it was timed at; for each cell whose code (per `git diff` of the files its kernel runs) changed since, COORDINATOR STEP: re-time on the Linux timing host and the Mac (`oracle_gate.jl measure --kernels <names>`, `xcjob submit --timing`, oracle arms from the cache).
- [x] **Step 2:** Tables in `docs/src/gradients.md`, raw samples in `bench/results/oracle_gate_gradients_<date>.json`; commit `Add the gradient speed gate results`.

Outcome (2026-12-21): landed as be666370. Linux only (the Apple M6 is not a gate machine). Every cell with a verdict is faster than the oracle; the smallest speed-up is 1.37 (`g_nuc`, benzene). Re-timed: `g_nuc` after the closed-form pair gradient, the `g_total` rows after the Kohn–Sham input path, benzene B3LYP `g_xc_rks` after its Libxc override rows; the Kohn–Sham `g_total` rows are guarded by QuantumEngine's own FD-validated Σg² (the oracle's AO screening). No verdict: `g_xc_uks` O2 (8 cells, no cached O2 `grid` entry for the point-count guard) and water TPSS `g_xc_rks` and `g_total` (4 cells, no cached oracle time). The oracle cache holds no peak memory for the `g_total` entries, so the U3 memory columns have QuantumEngine's side only. Superseded for the cells without a verdict by the Status line of Task 14.

### Task 14: Step completion gate

- [x] **Step 1:** Every task complete; CI on `main` green (the full suite, every workflow including Documentation); every test file of this step within 5 min and 2 GB (ruling 2, from the per-file peak memory and wall time each task gate logged, and the CI log); the memory columns of the gate table complete, with no scaling row above the oracle (U3); the full mutation runner once over this step's entries.
- [x] **Step 2:** Commit `Complete QuantumEngine step 06`; one review against spec 06, PLAN.md and this plan; fixes on `main`.
- [x] **Step 3: Report** to the coordinator: FD and oracle residuals with their bounds, the gate table, the spec amendments, the oracle defects listed in `parity.md`, the answers to Q1–Q4 and U1–U6 as applied, shared files changed (AGENTS.md), and the table "Moved out of step 06" with what each receiving step (06b, 07a, 09, 10b, 11, 20, 21) takes over.

Status (2026-12-21): every Linux gate cell has a verdict above 1 and the memory columns are complete (`docs/src/gradients.md`). The 8 `g_xc_uks` O2 cells (13.01 to 13.76) are rederived from their stored samples after their oracle `check` joined `ORACLE_DEFECT_CHECKS` (67aeea21; `parity.md`, "Known oracle defects"): the oracle's spin gradient drops each AO with |φ| ≤ 1e-15 together with its derivatives; QuantumEngine's gradient with that screening gives the oracle's Σg² within 5.8e-8 relative (B3LYP) and 1.1e-5 (PBE), and QuantumEngine's own gradient agrees with the 4th-order central difference of its E_xc at the same densities within 1.4e-9 Ha/bohr. Water TPSS `g_total` (27.33 and 16.08) is guarded by an `oracle_overrides.toml` row holding QuantumEngine's converged Σg², whose gradient agrees with the 4th-order central difference of its energy within 1.9e-10 Ha/bohr; QuantumEngine's SCF converged with the oracle's screening (screened ρ and ∇ρ, unscreened τ) gives the oracle's energy within 2.6e-12 Ha and its Σg² within 1.2e-8 relative; the cells were re-timed at 67aeea21 with that converged SCF. Met: Tasks 0–13; `runic --check` on `src` and `test`; the mutation runner over the step's 38 entries killed all 38 (the two `nuclear-gradient-` entries re-run on the closed-form code); one review against spec 06, PLAN.md and this plan, with its findings fixed on `main` or ruled as the amendments of Tasks 6, 8, 9 and 11; per-file CI times of the step's files are at most 18 s and no per-file peak memory is in the CI log. CI and Documentation on `main` green at 10927756 (runs 50800846313 and 50800846352), with `oh_uhf_631g` back in "hf gradient: fd" after unrestricted runs start from the GWH guess. Step 06 is complete.

---

## Self-review

1. **Spec coverage.** Nuclear (1), one-electron and Pulay (2), two-electron direct, RI-J, RI-K with exchange fraction (3), XC with weight derivative (5, 6), UKS (7), meta-GGA (10), assembly with `n_occ` from the result and the charged-system fix (1, 8), missing aux basis an error (8, amendment 5), translational invariance (1–3, 6, 8, 9), determinism (6–9), StrictModeTest per-quartet and per-batch allocation items (3, 6). Acceptance tests: FD RHF, UHF, PBE, PBE0, RI-J PBE (8, 9); invariance (8, 9; rotation per Q3); H3O⁺ (8); `@test_throws` occupations (8). The evaluator with an input-file path and force output (12, U2). Moved (table "Moved out of step 06"): the optimization test (07a), MP2 gradient (09), double-hybrid gradient (10b), dispersion gradient with its FD test, `dispersion` component and wiring (06b), field and Hubbard terms and the TDDFT gradient (21), ECP gradient (20), solvation (11). No item of spec 06 is left without a step.
2. **Not settled here, each with its handling:** whether `RIK`'s gradient matches its energy (Task 3, Review Focus 2); the size of the RI projector term where the metric is cut (Task 3, measured); AD against the hand form for AO second derivatives (Task 4, measured); whether the oracle's benzene total-gradient rows fit a timing window (Task 0 Step 4); the oracle parity residuals (Tasks 8–10, frozen there).
3. **Names:** `GradientResult`, `GradientWorkspace`, `gradient`, `gradient!`, `nuclear_repulsion_gradient!`, `energy_weighted_density!`, `one_electron_gradient!`, `pulay_gradient!`, `two_electron_gradient!`, `RIGradientWorkspace`, `ri_coulomb_gradient!`, `ri_exchange_gradient!`, `becke_weight_gradient_contract!`, `XCGradientWorkspace`, `xc_gradient!` (keyword `include_weight_derivative`), `Evaluator`, `gradient_from_input`; `eri_gradient_contract!` gains `coulomb`; `AOBatch` gains `derivatives = 2`.

## Appendix: Evidence

**E1. The oracle at 8871d5f1, read on 2026-12-18** (`QUANTUM_ENGINE_ORACLE_SRC` at 8871d5f15a937a6a950df38dfbbd979ca714d9a9). `gradients/total.rs` unchanged from 4a78a1d: `compute_gradient_result` sums nuclear, one-electron, Pulay, XC, two-electron, PCM and SMD-CDS; `n_occ = nelec / 2` from Σ Z (`:26`); RI-J and RI-K each fall back silently to the 4-center gradient when the auxiliary basis fails to build (`:44-66`); a result with a β density goes to `uhf::uhf_gradient` (`:75`), which uses the 4-center UHF gradient whatever the RI options. The total has no PT2 term, no dispersion, no field or Hubbard term. `pulay.rs`: `W = 2 Σ_{i<n_occ} ε_i c_i c_iᵀ`, else `½ PFP`; the term is subtracted. `two_electron.rs`: Schwarz threshold 1e-11 (`:29`), bounds rebuilt per call. `ri.rs` (read again on 2026-12-18; b2d497d7 is an ancestor of 8871d5f1): `grad_ri_k` weights the 2-center term by +1.0 (`:257`, `G = d dᵀ`) and the 3-center term by −2.0 (`:307`, `P' = C d_Q Cᵀ`), the exact derivative of the full closed-shell `E_K = −Σ_ij r_ijᵀ V⁻¹ r_ij` over the doubly occupied spatial orbitals; `total.rs:62` adds `ex_frac · gk` with no further factor. The step-03 gate matched it as such (commit c537b45d, `bench/oracle_gate.jl` `ri_k_gradient!`). `dft_xc.rs`: grid rebuilt from `grid_level`; shells within 20 bohr of a point (`:78`); scalar Libxc calls per point; ρ < 1e-15 skipped (`:125`); `½τ` passed to Libxc (`:148`); `exchange_scale` and `1 − c_MP2` (`:151-154`); Becke weight term for `w_host > 1e-12` (`:173`), each atom's term added and the host's subtracted; basis term with AO Hessians, every contribution moved to the host; `rayon` fold and reduce (order not fixed). `dft_xc_spin.rs` the same per spin (`:161`, `:175`). `git diff 4a78a1d 8871d5f1 -- src/gradients`: `dft_xc.rs` and `dft_xc_spin.rs` 11 lines each, `ri.rs` (faer eigensolver for the metric), `mp2.rs` 2 lines. The CLI prints no gradient vector; `optimize` prints `|grad|` per step. Callers of `compute_gradient_result`: the optimizer, NEB, IRC, BOMD and the numerical Hessian.

**E2. Captures at 8871d5f1** (Task 0 Steps 2–3, `test/oracle/references.toml`, extracted by `capture.jl` and `capture_gradients.jl`; `scf_convergence` 1e-10, 4 threads).

- *Optimization* (water PBE/6-31G, grid level 1, `water_pbe_631g_opt_1e10`): converged in 4 steps; `|grad|` 4.746e-2, 1.330e-2, 2.246e-3, 3.258e-4; energies −76.2981041711 (step 1), −76.2994703549, −76.2997943166, −76.2998088775; final energy −76.299808877472 Ha; final geometry (Å) O (0, 0, 0.11749835), H (0, ±0.79227854, −0.46929918). The first-step `|grad|` is Task 9's oracle item (Q1); the final geometry and energy go to step 07a.
- *Gradients* (`[gradient.*]`; energy in Ha, largest gradient entry in Ha/bohr; every case's components sum to its gradient within the stored `component_residual`, at most 1.2e-14):

  | case | energy | largest entry |
  |---|---|---|
  | `water_rhf_631g` | −75.98397446572407 | 2.382e-2 |
  | `water_rijk_631g_universal` (RI-J + RI-K) | −75.98395898026388 | 2.383e-2 |
  | `oh_uhf_631g` | −75.36316990911175 | 2.798e-3 |
  | `h3o_plus_rhf_631g` | −76.26610101471314 | 4.799e-2 |
  | `water_pbe_631g` | −76.29810417111152 | 2.645e-2 |
  | `water_pbe0_631g` | −76.30103088178751 | 1.829e-2 |
  | `water_b3lyp_631g` | −76.38495157633568 | 2.113e-2 |
  | `water_tpss_631g` | −76.38811303378851 | 2.546e-2 |
  | `water_rij_pbe_631g_universal` | −76.29812821846241 | 2.644e-2 |
  | `o2_uks_pbe_631g` (triplet) | −150.12829824455838 | 8.751e-2 |
  | `o2_uks_b3lyp_631g` (triplet) | −150.26751611324403 | 6.517e-2 |
  | `cn_anion_rhf_631g` (the `n_occ` defect case) | −92.23940770704444 | 3.910e-2 |

- *Run-to-run spread:* two runs of `o2_uks_pbe_631g` differ by at most 1.76e-11 Ha/bohr in a gradient entry (rayon's fold order is not fixed), so the gradients are reproducible to about 1e-11 and the captures serve at any class (c) tolerance above that.
- *`n_occ` case:* the oracle's N-z gradient of CN⁻ is −0.0390969, the central finite difference of its own energies −0.0106684 Ha/bohr (`parity.md`, "Known oracle defects"). OH⁻ shows no difference and is not captured.
- *Timings* (`docs/src/gradients.md`, "Oracle timing measurements"): Julia runtime baseline 0.92 s and 332 MiB; benzene `g_total` 659.2 s (1 thread) and 206.0 s (4 threads) per call; the release build's 4-thread benzene `g_xc_rks` and DFT `g_total` cells do about four times the CPU work of the native build, and the gate takes the lower-median build.

**E3. Existing QE derivative kernels and their gate cells** (step 03, on `main`): `overlap_gradient!`, `kinetic_gradient!`, `nuclear_attraction_gradient!` (shift relation, per atom, exactly symmetric), `eri_gradient_contract!` (unique quartets, three centers computed and the fourth by translational invariance, serial), `ri_three_center_gradient!`, `ri_two_center_gradient!` (serial on the context), the PureTaylor second-derivative one-electron kernels, and `DFT.becke_weight_gradient!` (full `3 × n × n × npts` array). Gate cells `g_one`, `g_pulay`, `g_eri`, `g_eri_uhf`, `g_ri_j`, `g_ri_k` are recorded in `QuantumEngine/docs/src/integrals.md` (all above 1; for example water `g_eri` 70.8× at 1 thread and 18.5× at 4 on the Linux host), with the contractions done by bench helpers that Tasks 2 and 3 move into `src`.
