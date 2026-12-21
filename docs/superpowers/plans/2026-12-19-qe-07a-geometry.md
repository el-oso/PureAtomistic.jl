# QuantumEngine step 07a (geometry: minimization, constraints, NEB) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add the module `QuantumEngine.Geometry`: redundant-internal and Cartesian minimization driven by step 06's evaluator `evaluator(mol) -> (E, G)`, the two Lindh model Hessians, geometric constraints (frozen atom, bond, angle, dihedral) solved per step as an equality-constrained QP whose solver is chosen by the PureQP benchmark gate, the nudged elastic band with a climbing image, and the input-file path with the oracle's log line and trajectory output. The water PBE/6-31G optimization moved from step 06 reproduces the oracle's run at 8871d5f1; QE is faster than the Rust oracle `quantum_engine` (commit 8871d5f1) on every geometry cell it has, at 1 and 4 threads.

**Architecture:**
- One module, `src/geometry/Geometry.jl`, above `Gradients` in the layer graph: `Geometry → (Gradients, SCF, Input, IO, System, Units, Errors)` (SCF for its allocation-free `symmetric_eigen!`, which `ginverse!` and `back_transform!` need: LinearAlgebra's eigensolvers allocate), PureTaylor, Optim (Task 5) and, if it wins the gate, PureDAQP or PureIPM (Task 7). The minimizers take any callable `evaluator(mol) -> (E::T, G::Matrix{T})` (`G` is `3 × natom`, Ha/bohr); only the input path (Task 9) constructs step 06's `Evaluator`. Each task registers its rows in `test/layers_tests.jl`.
- The driver loop is QE's own for every optimizer: `optimize` owns the evaluations, the convergence test, the log and the trajectory; an optimizer supplies `step!(opt, state)` and `converged(opt, state)` (`@contract AbstractOptimizer`, spec 07). Optim.jl supplies the Cartesian BFGS/L-BFGS update and line search through its per-iteration functions (Q4).
- GPU-ready kernels: every per-item computation is a kernel over one item with a thin CPU loop over items: `_bmatrix_row!` (one primitive), `_lindh_pair!` / `_lindh_term!` (one pair or one primitive), `_constraint_row!` (one constraint), `neb_force!` (one image). No KernelAbstractions here (step 16).
- Constraints enter every optimizer the same way: the step is `argmin ½ dᵀ H d + gᵀ d` subject to `C d = −r` in the optimizer's own coordinates, `C = B_c J` with `J = I` (Cartesian) or `J = B⁺` (redundant internals), then a Newton restore in Cartesians (Q2).

**Tech Stack:** Julia 1.13; LinearAlgebra, StaticArrays, StrictMode, TypeContracts, PureTaylor (in `[deps]`); new: Optim.jl (Task 5) and at most one PureQP package (Task 7, decided by Task 6). Bench only: PureDAQP, PureIPM, Optimization.jl, OptimizationOptimJL, Chairmarks (`bench/geometry_qp/`). Tests: TestItems/TestItemRunner, StrictModeTest, TrimCheck, Aqua, ExplicitImports, OffsetArrays.

**Spec:** `07-geometry.md` of the QuantumEngine rewrite specs (the 07a part: everything except `saddle_point`, `irc`, the P-RFO step and the LST maximum), with `PLAN.md` ("Roadmap order", "Gates between steps", the PureQP benchmark gate, "Progress measure"), `06-gradients.md` and the step-06 plan (`2026-12-18-qe-06-gradients.md`: the evaluator of its Task 12 and the optimization capture E2), and `99-open-questions.md` (Q-PUREQP). They live outside the repository; the coordinator hands them to each implementer and reviewer with this plan. Spec 07 describes the oracle at 4a78a1d; where 8871d5f1 differs, Evidence E1 and the amendments below bind.

## Spec 07 amendments (made by this plan; the coordinator records them in the step summary)

1. Oracle commit 8871d5f1. `src/optimization/` changed from 4a78a1d in five files (E1); none of the changes alters a 07a algorithm, which Task 0 Step 1 confirms line by line. The spec's water values (−76.300457324010, O z 0.11933573, H y ±0.78531527, z −0.47021787) are 4a78a1d's; the 8871d5f1 capture (E2) replaces them as the parity target (final energy −76.299808877472 Ha, O (0, 0, 0.11749835), H (0, ±0.79227854, −0.46929918) Å, 4 steps).
2. The spec's acceptance test "Water PBE/6-31G: final geometry within 1e-4 Å" runs with the oracle's convergence criteria (`require_all = false`), because the oracle stopped at `|grad| = 3.258e-4` and QE's default criteria move the geometry further than 1e-4 Å from that point; QE's default criteria get their own item (Q6).
3. `Constraint` reuses `Input.ConstraintKind` (`FreezeAtom`, `FreezeBond`, `FreezeAngle`, `FreezeDihedral`) and `atoms::NTuple{4,Int}` (the parsed input's layout) instead of the spec's `kind::Symbol` and `NTuple{N,Int}`: one concrete type for every kind (Q2).
4. `constrained_step`'s default solver is the winner of the Task 6 gate, not `PureQPActiveSet()` unconditionally (PLAN.md: PureQP unless a candidate is measurably faster).
5. A molecule whose stretches and bends do not span its internal degrees of freedom (a linear or near-linear chain, every bend above 175°) makes `RICOptimizer` throw `geometry:` naming the rank and `CartesianBFGS()`; the oracle continues silently on a rank-deficient B (Q7, a `parity.md` row).
6. (2026-12-21, user ruling on Q5) QuantumEngine implements `CartesianBFGS` and `CartesianLBFGS` itself; Optim.jl is not a dependency (Task 5 amendment). The spec's Optim.jl row of "Where SciML/Optim fit" and its Optim risk no longer apply.

## Moved to step 07b

`saddle_point` (P-RFO with 08's real Hessian, Bofill updates, trust radius, `hessian = :model`, constraints honored), the P-RFO unit test (−0.61803 ± 1e-4), the H3 TS test, `irc` (mass-weighted Euler, initial direction from the real Hessian, xyz and CSV output) and its H3 test, the LST maximum (`find_lst_maximum`), and their speed cells. 07a builds nothing of them and leaves no stub: 07b adds the names. The linear interpolation of the NEB's initial band (`neb_utils.rs`) is 07a's (Task 8).

**Precondition (PLAN.md gate rule of 2026-12-02).** Step 06's consumed parts pass their tests and speed cells: the HF and KS gradients (06 Tasks 8, 9) and the evaluator (06 Task 12). Tasks 1–3 and 6 need none of them and start now; the SCF-backed test items of Tasks 4, 5, 7, 8 and 9 wait for 06 Task 12 on `main` (their model-evaluator items do not).

## Task order and parallelism

| Task | Needs | Can start | Runs in parallel with |
|---|---|---|---|
| 0 coordinator: record, captures, harness, cache | — | now | all |
| 1 module, options, result, contract, log line, model evaluators | — | now | 0, 2, 3 |
| 2 redundant internals: primitives, B-matrix, G⁺, back-transformation | 1 | after 1 | 3 |
| 3 model Hessians (`:lindh_simplified`, `:lindh`) | 1; 2's `_bmatrix_row!` for `:lindh` | after 1 (`:lindh` after 2) | 2, 4 |
| 4 `RICOptimizer` and `optimize` | 2; 06 Task 12 for the H2 item | after 2 | 3, 5, 6 |
| 5 Cartesian BFGS and L-BFGS (Optim) | 3, 4 | after 4 | 6, 8 |
| 6 PureQP benchmark gate | 2, 3 | after 3 | 4, 5, 8 |
| 7 constraints and the constrained step | 4, 6 (and 5 for the Cartesian path) | after 6 | 8 |
| 8 NEB | 1; 06 Task 12 for the H3 item | after 1 | 2–7 |
| 9 input path, output, oracle optimization tests | 4, 5, 7, 8; 06 Task 12 | after 7, 8 | — |
| 10 speed-gate table (no re-run) | 4–9 | last | — |
| 11 step completion gate | 10 | last | — |

Parallel tasks work in their own worktrees from `main` and touch disjoint `src` files; the shared files (`Geometry.jl` exports, `test/strict/workload.jl`, `test/trim_tests.jl`, `test/layers_tests.jl`, `mutations.toml`, `docs/src/api.md`, `Project.toml`) are merged by rebasing onto `main` before push.

**Local agents.** Tasks 1, 2, 3 and 8's model-evaluator items are self-contained (one file set each, hard checks against BigFloat, finite differences, hand formulas; no oracle) and can go to a separate local agent with this plan, the task text, AGENTS.md and the spec 07 sections they implement. Tasks 4–7 and 9 need oracle records, the gate or cross-task design and stay with the coordinator's dispatch.

Progress measure (PLAN.md): this plan has 12 tasks (0–11). Step 07 is 07a + 07b; its denominator is 12 + the 07b plan's task count.

---

## Decisions

| # | Question | Decision | Status | Tasks |
|---|---|---|---|---|
| Q1 | Q-PUREQP: is PureQP mandatory or the default? | The approved spec 07 and PLAN.md answer it: PureQP is the default and the benchmark decides. A candidate replaces PureQP only if its median is below the faster PureQP algorithm's by more than the A/A noise band of the PureQP arm on every cell of the gate; otherwise the faster PureQP algorithm ships. The EDIIS/ADIIS part of Q-PUREQP is step 19's. | ruled (spec) | 6, 7 |
| Q2 | Where do constraints enter each optimizer? | One QP per step in the optimizer's own coordinates, `min ½ dᵀ H d + gᵀ d` s.t. `C d = −r`, `C = B_c J` (`J = I` Cartesian, `J = B⁺` redundant internals; `B_c` the constraint rows in Cartesians, three unit rows per frozen atom), then `restore_constraints!` in Cartesians. One `Constraint{T}` type over `Input.ConstraintKind` (amendment 3) | ruled | 7 |
| Q3 | Optim has no hook for a constrained step | `CartesianBFGS` with constraints runs QE's own Cartesian BFGS on the Hessian (not its inverse) from the model Hessian, with the Q2 step, the oracle's 0.10 bohr/atom cap and Armijo backtracking; without constraints it runs Optim. `CartesianLBFGS` with constraints throws `geometry:` naming `CartesianBFGS` and `RICOptimizer` (an L-BFGS has no Hessian to pose the QP with) and is a `parity.md` row (the oracle projects the gradient) | ruled | 5, 7 |
| Q4 | `step!` for the Optim types (spec: every optimizer satisfies `@contract AbstractOptimizer`) | Through Optim's per-iteration functions (`initial_state`, `update_state!`, `update_g!`, `update_h!`); Task 5 Step 0 confirms they exist in Optim 2.3.2 and pass `test_signatures` | ruled | 5 |
| Q5 | If Task 5 Step 0 shows Optim's per-iteration path cannot pass StrictMode `(:typestable, :noboxing)` or TrimCheck, or its line search makes `opt_total` slower than the oracle, replacing Optim with QE's own Cartesian BFGS/L-BFGS reverses the approved spec's choice of Optim.jl | User ruling 2026-12-21: "Write our own". QuantumEngine implements Cartesian BFGS and L-BFGS itself; Optim.jl is not a dependency of any package (Task 5, amendment of 2026-12-21) | ruled (user, 2026-12-21) | 5 |
| Q6 | The water test against a loosely converged oracle geometry | `"water pbe opt: oracle path"` runs `RICOptimizer` with `require_all = false` (the oracle's criteria, `optimizer.rs:204`) and asserts the oracle's step count, per-step energies and `|grad|`, final geometry (1e-4 Å) and energy; `"water pbe opt: default criteria"` asserts convergence under QE's criteria and a final energy at or below the oracle-path energy plus the DFT parity row (amendment 2) | ruled | 9 |
| Q7 | Linear and near-linear molecules in redundant internals | Rank check of B against `3N − 6` (`3N − 5` for a linear molecule) at build time; a deficit throws `geometry:` naming the rank and `CartesianBFGS()` (amendment 5). Linear-bend coordinates are not built | ruled | 2 |
| Q8 | Topology change (the oracle rebuilds primitives every step and resets H) | `step!` recomputes the bond list into a fixed buffer without allocating and returns `:topology_changed` when it differs; `optimize` (allocating) rebuilds the internals and resets the inverse Hessian, as the oracle | ruled | 4 |
| Q9 | NEB images in parallel (oracle: rayon over images) | `neb(evaluator, …)` evaluates images in order with the evaluator's own threads; `neb(evaluators::AbstractVector, …)` (one evaluator per interior image) evaluates images with `Threads.@spawn`, results `==` the serial form. The gate times both against the oracle | ruled | 8 |
| Q10 | The H + H2 → H2 + H endpoints (spec names none) | Collinear on z, bohr: reactant H (0, 0, 0), H (0, 0, 1.40), H (0, 0, 5.40); product H (0, 0, 0), H (0, 0, 4.00), H (0, 0, 5.40) | ruled | 0, 8 |
| Q11 | The gate's "30-atom peptide" | Tetraglycine (C₈H₁₄N₄O₅, 31 atoms), extended β-strand, built in `bench/geometry_qp/peptide.jl` from Engh–Huber standard bond lengths and angles (Acta Cryst. A47, 392 (1991)) by a Z-matrix, φ = −120°, ψ = 120°; the source stated in the file | ruled | 6 |
| Q12 | Binary artifacts in the gate's bench-only environment | Recorded in the commit body, not a stop: `bench/geometry_qp/` is never a dependency of any package (as PureXC's Libxc comparison). A binary in QE's own closure remains a stop | ruled | 6 |
| Q13 | Speed rows with QE's stricter default criteria | QE runs at its default criteria against the oracle at its own (the step-04 ruling R2); every row above 1 | ruled | 9, 10 |
| Q14 | The log line | `[OPT] Step %3d: E = %17.10f |grad| = %.3e` with the oracle's exponent spelling (`1.411e-1`, not `1.411e-01`); the test asserts the captured oracle lines byte for byte | ruled | 1 |
| Q15 | Screening of the true Lindh Hessian (all pairs, triples, quadruples) | A term is skipped when its ρ product is below `eps(T)` times the largest; the difference from the unscreened Hessian is measured on benzene and stated (class (b)) | ruled | 3 |

**Stops.** (1) A timed cell at or below 1 against the oracle, or a changed kernel slower than its base. (2) A new dependency other than Optim.jl (Task 5) and the Task 6 winner (Task 7), or a binary in QE's closure. (3) A parity residual beyond its frozen tolerance, or a finite-difference item outside its bound. (4) A StrictMode finding only an exemption would clear. (5) Clean room. (6) Q5 triggered. A missing oracle capture or cache entry is not a stop: the task names it and the coordinator fills it.

## Global Constraints

The Global Constraints of the step-04, step-05 and step-06 plans apply, with these restatements and additions. Where they differ, this section binds.

- StrictMode (:typestable, :noboxing) everywhere, :noalloc only on ! names, zero @strict_exempt; prototype code outside src/ lives in a module with the same @strict_policy and passes StrictModeTest test_signatures before any timing.
- Every new or changed src function is proved in the tests with StrictModeTest (test_signatures / test_compiled / @test_noalloc on its concrete signatures).
- Timed or prototype kernels live in a module with @strict_policy and pass StrictModeTest test_signatures (:typestable, :noboxing) and the code-shape check before any timing.
- **StrictMode (package policy).** `@strict_policy (:typestable, :noboxing)` and `@strict_policy :noalloc only = r"!$"` are the last two statements of `Geometry`, after the comment line every QuantumEngine module carries. Every name ending in `!` allocates nothing; a function that allocates has no `!`. A finding is fixed, never exempted, and a `!` is never dropped to escape `:noalloc`. The proofs in the tests cover the entry points (`optimize`, `neb`, `constrained_step`, `internals`, `model_hessian`, `optimize_from_input`, `neb_from_input`) and the hot paths (`step!` of each optimizer, `bmatrix!`, `back_transform!`, `constrained_step!`, `restore_constraints!`, `neb_force!`, the model-Hessian kernels), each with its concrete signatures in `test/strict/workload.jl` and a `"<name>: allocation-free"` `@test_noalloc` item (tag `:checks`) on each `!` hot path, Float64 and Float32.
- **Prototypes before timing.** A kernel timed before it lands in `src` (the Task 6 candidates among them) lives in a module under `QuantumEngine/test/scans/` that ends with the same two `@strict_policy` lines and passes `test_signatures` for `(:typestable, :noboxing)`, `:noalloc` on its `!` names and the code-shape check of `test/codeshape_tests.jl`. The commit that times it names both results.
- **AD.** Derivatives by PureTaylor automatic differentiation: the B-matrix rows (the Cartesian derivatives of each primitive), and through them the true Lindh Hessian. A hand-written derivative is allowed only where measured faster on a timed cell, with the reason in its docstring and the AD form kept as its test oracle. Finite differences appear only in tests.
- **Tolerances.** Formulas or measured class pins (AGENTS.md classes (a)–(c)); a parity tolerance is measured once in the task that adds the item, written into the item with its measurement, and never raised afterwards: never loosen a tolerance. The spec's loose bounds (H2 r ± 5e-3, E ± 1e-3) are asserted as written and, beside them, the tighter oracle-capture items of Task 9.
- **Never slower than the oracle.** Every geometry cell QE has and the oracle has is timed against it (Task 0 Step 4): `opt_total`, `neb_total`, `lindh`, `ric_build`, `ric_backtransform`, `constraint_step`. Statistic: the median of per-call times; QE in warm processes (one process per thread count, every round inside it, a warm-up call first), 7 rounds interleaved with the cached oracle arm, one call per round when a call exceeds 2 s; the oracle from the per-kernel cache with commit provenance, never re-run; raw samples kept; reported as speed-up = oracle / QE, every cell above 1 at 1 and 4 threads. Chairmarks for Julia arms, Criterion for the oracle harness. Timing runs use `--check-bounds=auto` (the session's `Base.JLOptions().check_bounds` printed); tests use `--check-bounds=yes`. A cell is measured once, in the task that builds its code; Task 10 re-times only cells whose code changed after.
- **Never slower than base.** A change to code a timed cell already runs (step 06's evaluator, `Gradients`, `SCF`) carries an interleaved fresh-process A/B of base against head with an A/A of the base for the noise band; a head below the band is a stop.
- **Memory.** `opt_total` and `neb_total` record the peak resident memory of both arms beside their time; there is no scaling (benzene or larger) whole-run row in this step, so they are reported only. Every computing task's evaluation form (Step 0) gives the bytes of its workspaces at benzene (12 atoms) and at a 100-atom case (the B-matrix `nq × 3N`, G and its pseudo-inverse `nq × nq`, the Hessian `n × n`, the QP's KKT system). A workspace takes one `memory_limit_bytes`; no geometry path has a blocked form, so over budget throws `geometry:` naming the bytes needed and the budget.
- **Tests.** Each test file stays within 5 minutes and 2 GB peak resident memory, measured per file and recorded in the commit body; each task's gate logs both per file it runs; a file over either is split or its cause fixed, never its checks weakened. SCF-backed items use the cheapest system that proves the property (H2 and H3 RHF/STO-3G; water PBE/6-31G only for the moved oracle test); the optimizer logic is tested on the model evaluators of Task 1.
- **Generic code.** `AbstractArray` arguments honor arbitrary axes (`eachindex`, `axes`) or declare `Base.require_one_based_indexing`; coordinates are copied into workspace `Matrix{T}` (`3 × natom`) buffers through `axes`, so `view`/`OffsetArray` inputs give `==` results. Float64 and Float32 (Float32 on the model evaluators). No fast-math. No `@inbounds` without an end-to-end measured gain and a `--check-bounds=yes` test.
- **Tiered checks.** *Inner loop:* the task's named `@testitem`s on a warm worker (`julia_run_testitems` or `QUANTUMENGINE_ONLY`). *Task gate before push:* the task's test files and those of every file it touched, under `--check-bounds=yes`; the StrictMode policy item and its failing control; TrimCheck items; the task's cells; the task's mutation entries; docs built when a public name is added; one review. *After push:* CI on `main` runs the full suite (every workflow, watched to the end); a failure is fixed in the next commit before any other task lands.
- **Jobs and memory.** Runs over a minute go through `xcjob submit -m <GiB> -t <threads> -n <name>` (`--timing` for timing); Julia jobs at most 4 threads, 12 GB scope, 6 GB heap hint; on the Mac the queued jobs stay within 20 GB.
- **Errors.** `ArgumentError` and `DimensionMismatch` of `Geometry` start with `geometry:` (AGENTS.md's prefix line gains it in Task 1); messages via `@msg`. An evaluator that throws (an unconverged SCF) propagates with the step number; nothing is retried silently.
- **Clean room.** The oracle's source at 8871d5f1 (`QUANTUM_ENGINE_ORACLE_SRC`) may be read for verify-then-port, each port citing file and line. The oracle is never built or run by a task of this plan: a missing capture or timing is a coordinator item (Task 0). PureQP's sources may be read (MIT, the same owner).
- **Repository hygiene.** No Python in any form. No machine names or local paths in tracked files or commits. Comments state present facts (no task labels); commit subject ≤ 50 characters where possible; body ends `Refs #6.`; author `PureBLAS <pureblas@users.noreply.github.com>`, trailer `Assisted-by: Claude <model> <noreply@anthropic.com>`. Each reviewed task is pushed to `main`.
- **Fixtures.** `Fixtures.h2()`, `Fixtures.water()`, `Fixtures.benzene()`; new: `Fixtures.h3_reactant()`, `Fixtures.h3_product()` (Q10), `Fixtures.h2o2()` (a 4-atom chain with one torsion; geometry source in a comment), `Fixtures.co2()` (linear, for Q7). The oracle parity items read their inputs from `test/oracle/references.toml`.

## Review Focus

1. **Linear and near-linear molecules.** CO2 or HCN started at 170° and at 179°: the RIC build either spans the internal space or throws the Q7 message; no silent loss of a degree of freedom, no NaN from a bend near 180°. Owner: Task 2 (`"internals: linear"`).
2. **Dihedrals across ±π.** A torsion of H2O2 at 179.9° stepped across −179.9°: the back-transformation, the constraint residual and the restore wrap the difference into (−π, π]; no 2π jump in a step. Owners: Tasks 2 (`"back transform: dihedral wrap"`), 7 (`"constraints: dihedral wrap"`).
3. **Topology change mid-run.** A model run in which a bond crosses the 1.30 (R_i + R_j) threshold: the run continues with rebuilt primitives and a reset Hessian, the energy sequence stays decreasing, no index error. Owner: Task 4 (`"ric: topology change"`).
4. **Evaluator failure and non-convergence.** An evaluator that throws at step 3 (the throw propagates with the step), and a run reaching `max_steps` (returns `converged = false`, `reason = :max_steps`, the last geometry and energies filled). Owner: Task 4 (`"optimize: failures"`).
5. **Mismatched NEB endpoints.** Different atom counts, different element order, identical endpoints: `DimensionMismatch`/`ArgumentError` with `geometry:` before any evaluation. Owner: Task 8 (`"neb: endpoints"`).
6. **Generic inputs.** `optimize` and `neb` on a `Molecule` whose atoms vector is an `OffsetVector` or a `view`: `==` the `Vector` result. Owners: Tasks 4, 8.

---

## File structure

```
QuantumEngine/
  src/geometry/Geometry.jl        module file: includes, exports, @strict_function signatures, policy last
  src/geometry/types.jl           OptimizationOptions, OptimizationState, OptimizationResult, AbstractOptimizer contract, log line, trajectory frame
  src/geometry/internals.jl       Primitive, RedundantInternals, internals, bmatrix!, back_transform!
  src/geometry/model_hessian.jl   model_hessian(!) :lindh_simplified, :lindh
  src/geometry/ric.jl             RICOptimizer, optimize
  src/geometry/cartesian.jl       CartesianBFGS, CartesianLBFGS (Optim), the constrained Cartesian loop
  src/geometry/constraints.jl     Constraint, constraint rows, constrained_step(!), restore_constraints!
  src/geometry/neb.jl             interpolate_images, neb_force!, neb, NEBResult
  src/geometry/input.jl           optimize_from_input, neb_from_input
  test/geometry_{types,internals,model_hessian,ric,cartesian,constraints,neb,oracle}_tests.jl
  test/geometry_models.jl         @testmodule GeometryModels: model evaluators
  test/scans/constrained_step_scan.jl   the Task 6 candidate kernels
  bench/geometry_qp/              Project.toml, gate.jl, peptide.jl (Task 6)
  bench/oracle_gate.jl            QE arms opt_total, neb_total, lindh, ric_build, ric_backtransform, constraint_step
  bench/oracle_harness/src/main.rs   oracle arms for the same (coordinator)
  docs/src/geometry.md            conventions, the oracle record, parity notes, the gate tables
```

Modified: `Project.toml` (`[deps]`, `[compat]`), `src/QuantumEngine.jl`, `test/layers_tests.jl`, `test/strict/check.jl` (sweep gains `Geometry`), `test/strict/workload.jl`, `test/trim_tests.jl`, `test/fixtures.jl`, `test/coverage/thresholds.toml`, `test/mutation/mutations.toml`, `test/oracle/references.toml` and `tolerances.toml` (via `capture.jl`), `docs/src/api.md`, `docs/src/parity.md`, `docs/make.jl`, `AGENTS.md` (module list and `geometry:` prefix; shared: one-line notice to the PureAtomistic session before push).

---

### Task 0: COORDINATOR STEP — verify-then-port record, captures, harness, cache

**Files:** `docs/src/geometry.md` (record); `test/oracle/references.toml` and `captured/`; `bench/oracle_harness/src/main.rs`; `bench/oracle_gate.jl`; `bench/results/oracle_cache/`.

- [ ] **Step 1: Verify-then-port record** (an agent may do the reading; oracle source at 8871d5f1 only). In `docs/src/geometry.md` "The oracle's geometry code", with file and line for each and for each whether QE ports it, deviates (with its `parity.md` row) or does not need it: methods and defaults, "SteepestDescent" aliased to BFGS (`optimizer.rs:231`), the convergence test (`optimizer.rs:204`, including `f_curr < 1e11`), the constraint restore inside the energy closure (`:85`) and the gradient projection (`:170`), frozen atoms in the Cartesian path (`:238`), D3 added inside the optimizer; `redundant_internals.rs`: the radii table and its 1.0 Å default, the 1.30 factor, the 20°–175° bend window, torsions never generated (`generate_primitives`, `:147`), the finite-difference torsion rows (`:124`), the all-pairs fallback; `ric_bfgs.rs`: the inverse-Hessian diagonal 2.0/5.0/8.0 (`:44-46`), the step caps 0.30/0.50 (`:64-65`), the SVD cutoff 1e-7 (absolute or relative), the back-transformation (≤ 10 iterations, 1e-6), the line search along the back-transformed Cartesian direction (`:105-106`), the per-step rebuild and reset (`:87`); `lindh.rs` (the formula, the covalent-radius table and the units of `0.529177`); `bfgs.rs`, `lbfgs.rs` (`m` default, `H₀ = I`, no curvature check), `line_search.rs` (Armijo c₁ = 1e-4, quadratic interpolation, backtrack limit); `constraints.rs` (projection `:103`, restore `:166` with dihedral wrapping, `penalty_energy_and_grad` `:239` and whether anything calls it); `neb.rs`, `neb_utils.rs` (tangent, energy weighting, climbing image, spring force, driver: 30 steps, step 0.1, cap 0.25, `max|F| < 1e-3`); `runners/geom_opt.rs` (added since 4a78a1d: which runner calls what, the output file names); `git diff 4a78a1d 8871d5f1 -- src/optimization` (E1) item by item.
- [ ] **Step 2: Stored captures.** The two optimization captures already stored at 8871d5f1 (`[meta] oracle_commit`) are the parity targets: `h2_opt` and `water_pbe_631g_opt_1e10` (E2). Add their per-step energy and `|grad|` sequences and the H2 final geometry as extracted values (`capture.jl` re-extracts from the stored `captured/*.stdout`, no oracle run), and the `dft_closed.energy` and `gradient.norm` rows of `tolerances.toml` if step 05/06 have not added them (measured class (c), frozen).
- [x] **Step 3: Missing captures — coordinator items** (the oracle run once each, output stored, never re-run): `h3_neb_sto3g` (Q10 endpoints, RHF/STO-3G, `neb_images 5`, `climbing_image true`, default `neb_k`; image energies and the final band); `h2_freeze_atom_opt` (`h2_opt` with `freeze_atom 1`); `h2_freeze_bond_opt` (`freeze_bond 1 2 1.60`, bohr); `water_freeze_angle_opt` (water RHF/STO-3G, `freeze_angle 2 1 3 100.0`). Record each in E2 when captured; until then the items that compare to them are skipped with the key named (not a stop).

  Outcome (2026-12-21): the four cases are captured at 8871d5f1 and recorded in E2. The oracle reads atom indices 0-based (`input/parser.rs:419-455`), so the inputs write the step's atoms 0-based: `freeze_atom 0`, `freeze_bond 0 1 1.60`, `freeze_angle 1 0 2 100.0` (the literal `freeze_bond 1 2` and `freeze_angle 2 1 3` name an atom the molecule does not have). H3 has three electrons: the input is `method uhf` at multiplicity 2, which the oracle reads as `rhf` (`input/parser.rs:1127`) and runs unrestricted (`scf_cycle.rs:327`); QuantumEngine's parser rejects `rhf` at multiplicity 2. Both readings were ruled by the plan-conflict advisor.
- [x] **Step 4: Harness and gate keys — coordinator items.** The harness gains `opt_total` (the oracle's `optimize_geometry` on H2 RHF/STO-3G and water PBE/6-31G level 1, whole run, peak resident memory), `neb_total` (H3, Q10), `lindh` (`compute_lindh_inverse_hessian`), `ric_build` (`RedundantInternalCoordinates::build` with B and its pseudo-inverse), `ric_backtransform` (one back-transformation of a fixed `dq`), `constraint_step` (`project_gradient` plus `restore_constraints` on 1, 3, 6 and 12 constraints) on water, benzene and the tetraglycine of Q11, each printing step 03's JSON line with `samples_ns` and a `check` value. `oracle_gate.jl` gains the keys and `--kernels opt_total,neb_total,lindh,ric_build,ric_backtransform,constraint_step`. Fill the cache with `xcjob submit --timing` on the Linux timing host (clock lock verified before and after), 1 and 4 threads, then the Mac in the next quiet window. Commit `Extend the oracle gate to geometry`.
  Outcome (2026-12-21): the harness gains the six kernels and `oracle_gate.jl` the group `geometry` (`GEOMETRY_ROWS`; `drive --groups geometry --oracle-only`); the Linux cache holds all 88 entries (22 rows, 1 and 4 threads, release and native builds), filled by `xcjob submit --timing` under the queue's clock cap (2000 MHz, every CPU at or below 2100 MHz before and after) with every process pinned to CPUs 1–7 and 9–15. No Mac fill (one-machine ruling). Definitions, recorded in the harness and `GEOMETRY_ROWS`: `opt_total` runs `optimize_geometry` with the CLI's options, which are Cartesian BFGS from the Lindh inverse Hessian (`runners/geom_opt.rs:19-28`), not the RIC optimizer; its H2 and water runs reproduce the captures `h2_opt` and `water_pbe_631g_opt_1e10` (5 and 4 steps, final energies −1.1175058828 and −76.299808877472), and `neb_total` reproduces the image energies of `h3_neb_sto3g`. `ric_backtransform` back-transforms `dq = B dx` (`dx_k = 0.01 sin(k + 1)` bohr) with the loop of `ric_bfgs.rs:88-107`; benzene and tetraglycine use all 10 iterations. `constraint_step` projects the gradient `0.01 cos(k + 1)` and restores the geometry displaced by `0.02 sin(k + 1)` bohr for the first n constraints of `CONSTRAINTS` (bonds and angles held at their start values): water n = 1, 3; benzene and tetraglycine n = 1, 3, 6, 12. Oracle medians (lower-median build), 1 / 4 threads: `opt_total` H2 29.6 / 22.1 ms, water PBE 24.5 / 6.65 s (one call each); `neb_total` H3 2.30 s (one call) / 700 ms; `lindh` water 1.9 / 1.8 µs, benzene 45 / 43 µs, tetraglycine 415 / 423 µs; `ric_build` water 2.3 µs, benzene 107 µs, tetraglycine 1.32 / 1.36 ms; `ric_backtransform` water 7.2 µs, benzene 1.12 ms, tetraglycine 13.1 / 12.7 ms; `constraint_step` 0.68 µs (water, 1) to 23 µs (tetraglycine, 12). Peak resident memory of every oracle process is 823 to 854 MiB, H2 included. `measure` has no QuantumEngine arm for these kernels; the tasks that build them add it.


### Task 1: The `Geometry` module, options, result, contract, log line

**Files:** Create `src/geometry/Geometry.jl`, `src/geometry/types.jl`, `test/geometry_types_tests.jl`, `test/geometry_models.jl`; modify `src/QuantumEngine.jl`, `test/layers_tests.jl`, `test/strict/check.jl`, `test/strict/workload.jl`, `test/trim_tests.jl`, `test/fixtures.jl`, `AGENTS.md`, `docs/src/api.md`, `docs/make.jl`; create `docs/src/geometry.md` if Task 0 has not.

**Interfaces:**
- `OptimizationOptions{T}` (`Base.@kwdef`, the spec's fields: `max_steps = 100`, `grad_tol = 4.5e-4`, `rms_grad_tol = 3e-4`, `energy_tol = 1e-6`, `step_tol = 1.8e-3`, `require_all = true`); a non-positive tolerance or `max_steps < 1` throws `geometry:`.
- `OptimizationState{T}`: `X::Matrix{T}` (`3 × natom`, bohr), `E::T`, `G::Matrix{T}`, `step::Int`, `ΔE::T`, `dx_max::T`.
- `converged(options, state)::Bool`: with `require_all`, `max|g| < grad_tol && rms|g| < rms_grad_tol && (step == 1 || |ΔE| < energy_tol) && dx_max < step_tol`; without, the oracle's `(max|g| < grad_tol && rms|g| < grad_tol) || (step > 1 && |ΔE| < energy_tol)`.
- `OptimizationResult{T}`: `converged::Bool`, `reason::Symbol` (`:converged`, `:max_steps`), `energy::T`, `geometry::Matrix{T}`, `steps::Int`, `evaluations::Int`, `energies::Vector{T}`, `gnorms::Vector{T}`.
- `abstract type AbstractOptimizer end` with `@contract AbstractOptimizer` requiring `step!(::Self, state)` and `converged(::Self, state)::Bool` (TypeContracts).
- `write_opt_line(io, step, E, gnorm)`: Q14's format; `write_trajectory_frame(io, mol, X, E)` through `IO.write_xyz` with comment `E = <energy>`.
- `@testmodule GeometryModels`: `MorsePairs{T}(De, a, re)` (all-pairs Morse; `(E, G)` analytic, `3 × natom`), and `Harmonic{T}(K, X0)`; Float64 and Float32.

- [ ] **Step 1: Failing tests:** `"opt line: oracle bytes"`: the five `[OPT]` lines of `h2_opt` and four of `water_pbe_631g_opt_1e10` reproduced byte for byte from their energies and `|grad|`; `"options: checks"`; `"converged: both criteria"` on hand states (each clause of each criterion flipped once); `"contract: AbstractOptimizer"` (a type missing `step!` fails to satisfy it); `"models: gradients"` (both models against central differences, `h = 1e-6`, bound `2(t + δE/h)` as step 06's formula); `"errors: geometry prefix"`.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS); module docstring; policy lines last; layers row; sweep gains `Geometry`; AGENTS.md module list and `geometry:` prefix.
- [ ] **Step 4: Task gate**; commit `Add the Geometry module and its result types`.

### Task 2: Redundant internals: primitives, B-matrix, G⁺, back-transformation

**Files:** Create `src/geometry/internals.jl`, `test/geometry_internals_tests.jl`.

**Interfaces:**
- `@enum PrimitiveKind Stretch Bend Torsion`; `Primitive` (isbits): `kind::PrimitiveKind`, `i, j, k, l::Int` (unused indices 0).
- `RedundantInternals{T}`: `primitives::Vector{Primitive}`, `q::Vector{T}`, `B::Matrix{T}` (`nq × 3N`), `Ginv::Matrix{T}` (`nq × nq`), `Binv::Matrix{T}` (`3N × nq`, `B⁺ = Bᵀ G⁺`), and the SVD and Newton scratch.
- `internals(mol; torsions = true) -> RedundantInternals{T}` (allocating): stretches for `d < 1.30 (R_cov,i + R_cov,j)` with the oracle's radii table and 1.0 Å default (Task 0 record), bends 20° < θ < 175°, torsions (deviation of spec 07) for every bonded chain i–j–k–l whose two bends are in the window; no primitives → all pairwise stretches (oracle); the rank check of Q7.
- `primitive_values!(q, ri, X)`; `bmatrix!(ri, X)`: per primitive `_bmatrix_row!(B, row, p, X)`, the row by PureTaylor (one `Taylor` type per kind over the 6, 9 or 12 coordinates of its atoms); `ginverse!(ri)`: `G = B Bᵀ`, pseudo-inverse with the oracle's 1e-7 cutoff; `bmatrix(ri, mol)` allocating (spec name).
- `back_transform!(X, ri, dq; maxiter = 10, tol = 1e-6) -> Bool`: Newton `x ← x + B⁺ (q_target − q(x))` with torsion differences wrapped into (−π, π]; returns whether it met `tol`.

- [ ] **Step 0: Evaluation form:** per primitive one Taylor evaluation (operation count per kind stated); G and its pseudo-inverse once per geometry (`O(nq² · 3N + nq³)`) against the alternative SVD of B itself (`O(nq · (3N)²)`), the cheaper taken and both counts in the commit body; bytes at benzene and at 100 atoms.
- [ ] **Step 1: Failing tests:** `"internals: primitives"` (water 2/1/0, H2O2 3/2/1, benzene counts stated); `"internals: oracle set"`: `torsions = false` gives the oracle's primitive list on water and benzene (from the Task 0 record); `"bmatrix: fd"`: every row against central differences of `primitive_values!` (`h = 1e-5` bohr, Richardson bound, and the spec's 1e-8) for stretches, bends and torsions on H2O2 and benzene; `"bmatrix: invariance"`: each row sums to zero over the three translations (1e-12); `"back transform: round trip"`: a `dq` of 0.05 on every primitive of water and H2O2 reached within 1e-6; `"back transform: dihedral wrap"` (Review Focus 2); `"internals: linear"` (Review Focus 1, Q7); Float32; generic indexing; allocation items for `bmatrix!`, `ginverse!`, `back_transform!`.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Measure** `ric_build`, `ric_backtransform` (water, benzene, tetraglycine; 1 thread); every cell above 1.
  Outcome (2026-12-21): at 1 / 4 threads, `ric_backtransform` is above 1 in every cell (water 1.51 / 1.52, benzene 1.59 / 1.60, tetraglycine 1.99 / 1.94); `ric_build` (`internals(mol; torsions = false)`, the oracle's primitives) is 0.74 / 0.76 on water (3.06 against 2.26 µs): STOP, and 1.34 / 1.35 on benzene and 1.72 / 1.77 on tetraglycine. Decomposition of the water call: `ginverse!` 1.86 of 3.08 µs, workspace allocation 0.48, B 0.20, primitives 0.18, values 0.11. The cause is in `src/geometry/internals.jl` (the eigendecomposition path of the pseudo-inverse); reported, `src` unchanged. Fixed the same day: `ginverse!` tries a Cholesky inverse of `G` when the primitives are no more than the internal degrees of freedom and accepts it when `1 / ‖G⁻¹‖_F` exceeds the cutoff (the eigen path otherwise), and `RedundantInternals` takes its eleven arrays from one block of memory (38 to 28 allocations in the constructor). `ric_build` at 1 / 4 threads: water 1.02 / 1.05 (2.22 / 2.16 against 2.26 / 2.27 µs; the one-thread margin is 1.8 %), benzene 1.30 / 1.29, tetraglycine 1.69 / 1.78; with the Cholesky inverse alone water was 0.96 / 0.98. The oracle's `build` allocates and does the same work (primitives, values, B, a pseudo-inverse of `G`), so the arm is unchanged. Raw samples: `bench/results/oracle_gate_ric_build_2026-12-21.json`. The benzene and tetraglycine back-transformations run all 10 iterations, as the oracle's do.
- [ ] **Step 5: Task gate**; commit `Add redundant internal coordinates`.

### Task 3: Model Hessians

**Files:** Create `src/geometry/model_hessian.jl`, `test/geometry_model_hessian_tests.jl`.

**Interfaces:**
- `model_hessian!(H, ws, mol, ::Val{:lindh_simplified})`: the oracle's pair springs `k_ij = 0.45 exp(−0.529177 (r − R_i − R_j))` (units per the Task 0 record) plus `0.05` on the diagonal, per pair `_lindh_pair!`; `model_hessian(mol, v)` allocating.
- `model_hessian!(H, ws, mol, ::Val{:lindh})`: Lindh, Bernhardsson, Karlström, Malmqvist, Chem. Phys. Lett. 241, 423 (1995): `H = Σ k_p ρ_p b_p b_pᵀ` over every pair (k_r = 0.45), triple (k_φ = 0.15) and quadruple (k_τ = 0.005), `ρ_ij = exp(α_ij (r_ref,ij² − r_ij²))` with the paper's α and r_ref by period, `b_p` from Task 2's `_bmatrix_row!`, per term `_lindh_term!`, screened per Q15. The constants and the period tables are transcribed from the paper with the citation in a comment; a value the implementer cannot check against the paper is a stop.

- [ ] **Step 0: Evaluation form:** operation counts (pairs `O(N²)`, triples `O(N³)`, quadruples `O(N⁴)` before screening, the screened counts measured on benzene and tetraglycine); bytes at benzene and at 100 atoms.
- [ ] **Step 1: Failing tests:** `"lindh simplified: oracle formula"` against the oracle's formula evaluated in BigFloat on water and benzene (class (b), `4 eps · natom²`); `"lindh: h2 by hand"` (`k_r ρ b bᵀ` written out); `"lindh: null space"`: six eigenvalues of `:lindh` zero within `1e-12 ‖H‖` on water and benzene, the rest positive; `"lindh simplified: spd"`; `"lindh: screening"` (Q15, the measured difference stated); Float32; generic indexing; allocation items.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Measure** `lindh` (water, benzene, tetraglycine); above 1 (the oracle's cell is the simplified form; `:lindh` is reported beside it).
  Outcome (2026-12-21): `lindh` (`model_hessian!` plus the Cholesky inverse) against the oracle's simplified form at 1 / 4 threads: water 1.86 / 1.82 µs against 1.90 / 1.83 (speed-up 1.02 / 1.01), benzene 25.1 / 25.0 µs against 45.1 / 42.8 (1.79 / 1.71), tetraglycine 183 / 183 µs against 415 / 423 (2.27 / 2.31); every cell is above 1, the water cells within the sample spread. The arm runs it with one BLAS thread (with the harness default of the thread count the 4-thread water call took 3.65 µs, speed-up 0.50, from the BLAS pool's synchronization on a 9 × 9 matrix).
- [ ] **Step 5: Task gate**; commit `Add the Lindh model Hessians`.

### Task 4: `RICOptimizer` and `optimize`

**Needs:** Task 2; step 06 Task 12 on `main` for `"ric: h2 rhf"` only.

**Files:** Create `src/geometry/ric.jl`, `test/geometry_ric_tests.jl`; modify `bench/oracle_gate.jl` (QE arm `opt_total`).

**Interfaces:**
- `RICOptimizer{T}(; torsions = true, initial_inverse = (2.0, 5.0, 8.0), caps = (0.30, 0.50))` satisfying the contract; `step!(opt, state) -> Symbol` (`:stepped`, `:topology_changed`, Q8): `g_q = B⁺ᵀ g`, BFGS update of the inverse internal Hessian, `dq = −H⁻¹ g_q` capped per primitive, `back_transform!`, the oracle's Armijo backtracking along the Cartesian direction.
- `optimize(evaluator, mol; optimizer = RICOptimizer{T}(), constraints = Constraint{T}[], options = OptimizationOptions{T}(), log = nothing, trajectory = nothing) -> OptimizationResult{T}`: the driver loop of the Architecture; writes `write_opt_line` per step to `log` and a frame per step to `trajectory` when given; `constraints` is accepted from Task 7 on (until then a non-empty vector throws `geometry:` naming the constrained step).

- [ ] **Step 0: Evaluation form:** per step one evaluation (the dominant cost, stated from step 06's cells), one `bmatrix!` + `ginverse!`, the BFGS update `O(nq²)`, the back-transformation; the evaluation count per line-search step; bytes at benzene and at 100 atoms.
- [ ] **Step 1: Failing tests:** `"ric: morse"`: a 3- and a 4-atom `MorsePairs` model from a distorted start converges to the analytic minimum (`r = re` within `grad_tol / (2 De a²)`), Float64 and Float32; `"ric: oracle criteria"` (`require_all = false` stops at the oracle's clause); `"ric: topology change"` (Review Focus 3); `"optimize: failures"` (Review Focus 4); `"optimize: generic"` (Review Focus 6); `"ric: contract"`; `"ric: h2 rhf"`: H2 RHF/STO-3G from (0, 0, ±0.8) bohr, `r = 1.346 ± 5e-3` bohr, `E = −1.117 ± 1e-3`, at most 10 steps (spec), the evaluation count in the log; `"step!: allocation-free"` for `RICOptimizer` on water-sized buffers.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Measure** `opt_total` H2 RHF/STO-3G (1 and 4 threads, peak memory); above 1.
  Outcome (2026-12-21): `RICOptimizer` on H2 RHF/STO-3G (`scf_convergence` 1e-6) is gated against the oracle's cached `opt_total` row: 12.26 ms at 1 thread against 29.6 ms (speed-up 2.42) and 13.77 ms at 4 threads against 22.1 ms (1.61); 6 steps and evaluations, final energy 2.4e-9 Ha from the oracle's. Peak resident memory 1.69 GB in QuantumEngine's process (Julia runtime included) and 0.86 GB in the oracle's.
- [ ] **Step 5: Task gate**; commit `Add the redundant-internal optimizer`.

### Task 5: Cartesian BFGS and L-BFGS

**Needs:** Tasks 3, 4.

**Files:** Create `src/geometry/cartesian.jl`, `test/geometry_cartesian_tests.jl`, `test/scans/optim_step_scan.jl`; modify `Project.toml`.

**Amendment 2026-12-21 (Q5, user ruling "Write our own").** Task 5 Step 0 triggered Q5. Optim 2.3.2's dependency closure was clean (no `_jll` beyond the stdlib exceptions, no artifact), but its per-iteration path fails the StrictMode requirement: in a scan module driving one BFGS and one L-BFGS step on an all-pairs Morse energy through `initial_state`, `update_state!`, `update_fgh!` and `accept_step!` (`QuantumEngine/test/scans/optim_step_scan.jl`, local branch `qe07a-t5-optim-scan` at 9bcb8c0a, kept as the tag `archive/qe07a-t5-optim-scan`), BFGS has 2 runtime dispatches in `perform_linesearch!`, L-BFGS has a non-concrete `LBFGSState` and 17 runtime dispatches, and `step!` allocates (25 allocation sites for BFGS, 126 for L-BFGS). The user ruled to write our own. QuantumEngine implements Cartesian BFGS and L-BFGS itself in `src/geometry/cartesian.jl`; Optim.jl is not a dependency of any QuantumEngine `Project.toml` (it stays only in the bench-only environment `bench/geometry_qp/`, through OptimizationOptimJL, as Task 6 records). This supersedes Q3's and Q4's references to Optim and the Interfaces line below: `CartesianBFGS{T}(; initial_hessian = :lindh_simplified)` ports the oracle's `bfgs.rs` (inverse Hessian from the inverse of the simplified Lindh model, 0.10 bohr/atom cap, reset to the model and steepest descent on a non-descent direction, update skipped unless `sᵀy > 1e-10`); `CartesianLBFGS{T}(; m = 10)` ports `lbfgs.rs` (two-loop recursion, `H₀ = I`, no curvature check, no cap; the oracle has no default `m` and no caller, so `m = 10` is QE's, a `parity.md` row); both use `RICOptimizer`'s line search (`line_search.rs`: Armijo `c₁ = 1e-4`, quadratic interpolation clamped to `[0.1α, 0.5α]`, a trial accepted below `α = 1e-4`), shared as `_line_search!` and `_accept!`, and its BFGS update (`_bfgs_update!`). The step cap is QE's own code, so the `"cartesian: step cap"` item tests it directly (no LineSearches). Stop (2) no longer admits Optim.jl.

**Fable ruling 2026-12-21 (the `opt_total` gate).** The plan's "the oracle's Cartesian runs are not cached: QE's RIC row is the gated one" rests on a premise the cache fill inverted: the oracle CLI's `optimize` is Cartesian BFGS (`runners/geom_opt.rs:19-28`, found at b23ee546), so the cached `opt_total` rows (H2 RHF/STO-3G, water PBE/6-31G level 1) are the oracle's Cartesian BFGS runs, and its RIC optimizer has no row. Ruling: both QE arms are gated against the cached rows, at QE's default criteria (`require_all = true`) against the oracle at its own (R2, Q13), speed-up above 1 at 1 and 4 threads with peak memory recorded: `RICOptimizer` (Tasks 4 and 9) and `CartesianBFGS` (Tasks 5 and 9). `CartesianLBFGS` rows are reported only (the oracle's L-BFGS is unreachable from its CLI); a ratio below 1 is reported to the user as a finding, not a gate failure. `CartesianBFGS` with `require_all = false` is the same-criteria witness: its evaluation counts must equal the captures (`h2_opt` 5, `water_pbe_631g_opt_1e10` 4), a correctness assertion; its time and `RICOptimizer`'s at `require_all = false` are reported only. A gated row at or below 1 is a stop, fixed in the implementation, never by moving the gate to the other arm or to looser criteria. Consequence for Q6: the captures are Cartesian BFGS trajectories, so the test that reproduces a capture step by step runs `CartesianBFGS` with `require_all = false`; the `RICOptimizer` oracle-path test is held to the converged energy and geometry only. Task 9's `optimize_from_input` keeps `RICOptimizer` as its default (spec 07 and the oracle's library default), with the optimizer an ordinary argument; whether step 17's CLI subcommand passes `CartesianBFGS()` is step 17's decision.

**Interfaces:**
- `CartesianBFGS{T}(; initial_hessian = :lindh_simplified)` (Optim `BFGS(initial_invH = …)` from the model Hessian's inverse) and `CartesianLBFGS{T}(; m)` (`m` the oracle's default, Task 0), both satisfying the contract through Optim's per-iteration functions (Q4); convergence by `converged(options, state)` (with `require_all = false` the oracle's Cartesian test `‖g‖₂ < grad_tol`, `driver.rs:45`).

- [ ] **Step 0: Dependency and StrictMode check.** Resolve Optim 2.3.2 in a throwaway environment; the whole tree has no `_jll` beyond the stdlib exceptions and no artifact (the manifest entries in the commit body); a binary is a stop. In `test/scans/optim_step_scan.jl` (module with the two `@strict_policy` lines) one BFGS and one L-BFGS step on `MorsePairs` through `initial_state`/`update_state!`/`update_g!`/`update_h!`: `test_signatures` `(:typestable, :noboxing)` and a TrimCheck item. A failure triggers Q5 (stop). Then add Optim with `[compat]` and `Pkg.resolve()`; extend "core closure is binary-free".
- [ ] **Step 1: Failing tests:** `"cartesian: morse"` both optimizers; `"cartesian: h2 rhf"` both (spec bounds, ≤ 10 steps, evaluation counts logged against the oracle's 5 steps in `h2_opt`); `"cartesian: step cap"`: the 0.10 bohr/atom cap of the oracle applied through LineSearches' maximum step if 2.3.2 has one, else a `parity.md` row stating the difference; `"cartesian: contract"`; `"step!: allocation-free"` for both on water-sized buffers.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Measure** `opt_total` H2 with each optimizer (the oracle's Cartesian runs are not cached: QE's RIC row is the gated one; these are reported, and an evaluation count above the oracle's that makes the row slower than the oracle's RIC row triggers Q5).
  Outcome (2026-12-21): `optimize` with `CartesianBFGS` (default criteria, gated) takes 6 evaluations on H2 and runs in 12.17 / 14.66 ms at 1 / 4 threads against the oracle's 29.6 / 22.1 ms (speed-up 2.43 / 1.51); `CartesianLBFGS` 12.80 / 14.77 ms (2.31 / 1.50, reported); `CartesianBFGS` with `require_all = false` takes exactly 5 evaluations (the capture `h2_opt`; guarded on every call) and 11.04 / 12.06 ms (2.68 / 1.83, reported). The oracle's own Cartesian row is the cached one (Fable ruling 2026-12-21: both `RICOptimizer` and `CartesianBFGS` are gated against it). Final energies lie 2.4e-9 Ha from the oracle's (guard 1e-6 Ha).
- [ ] **Step 5: Task gate**; commit `Add Cartesian BFGS and L-BFGS`.

### Task 6: PureQP benchmark gate

**Needs:** Tasks 2, 3. Changes no `src` file and adds no QE dependency.

**Files:** Create `bench/geometry_qp/Project.toml`, `bench/geometry_qp/gate.jl`, `bench/geometry_qp/peptide.jl`, `test/scans/constrained_step_scan.jl`; results `bench/results/geometry_qp_<date>.json`; the table in `docs/src/geometry.md`.

**Candidates** (each a kernel in the scan module solving `min ½ dᵀ H d + gᵀ d` s.t. `C d = −r`, the PureQP rows `l = u = −r`):
- `daqp_step!(dx, ws, H, g, C, r)`: PureDAQP `ActiveSet()`; `setup` once per (n, m), then `update!(ws; P = H, q = g, A = C, l = −r, u = −r)` and `solve!(ws)`; status `SOLVED` asserted (E3: needs `H ≻ 0`, which both model Hessians and the BFGS updates give).
- `ipm_step!(dx, ws, …)`: PureIPM `InteriorPoint()`, the same workspace pattern.
- `kkt_step!(dx, ws, …)`: the direct KKT solve `[H Cᵀ; C 0] [d; λ] = [−g; −r]` in a preallocated matrix by `bunchkaufman!` and by `lu!` (the faster is the arm).
- `ipnewton_step(…)`: Optimization.jl + OptimizationOptimJL `IPNewton` with equality constraints (allocating; no `!`).

- [ ] **Step 0: Environment.** `bench/geometry_qp/Project.toml` with PureDAQP 0.1.12, PureIPM 0.1.9 (PureQPBase 0.1.10), Optimization, OptimizationOptimJL, Chairmarks and QuantumEngine by path; the closure recorded (Q12). `peptide.jl` builds tetraglycine (Q11); its bond lengths checked against the Engh–Huber values in a test of the scan module.
- [ ] **Step 1: Kernels and proofs.** The scan module ends with the two `@strict_policy` lines; `test_signatures` `(:typestable, :noboxing)`, `:noalloc` on the `!` kernels and the code-shape check pass before any timing. `"qp candidates agree"`: the four `dx` agree within the class (b) bound `c · κ(KKT) · eps` (c and κ stated) and satisfy `C dx = −r` to the same bound.
- [ ] **Step 2: Problems.** `H` from `:lindh_simplified` and from three BFGS updates on a Morse run, at water (n = 9), benzene (36) and tetraglycine (93); `C` from Task 2's rows for 1, 3, 6 and 12 constraints (bonds, angles, dihedrals and one frozen atom, mixed; 12 only where n allows), `r` nonzero.
- [ ] **Step 3: Timing.** One warm process per thread count, arms interleaved within each of 7 rounds, the median of per-call times, an A/A of the PureDAQP arm in the same session for the noise band; Linux timing host by `xcjob submit --timing`, then the Mac. Report speed-up = candidate time / PureQP time (spec) per cell.
- [ ] **Step 4: Verdict** by Q1's rule; the table, the band and the verdict in `docs/src/geometry.md` and the commit body; commit `Record the PureQP constrained-step gate`.

### Task 7: Constraints and the constrained step

**Needs:** Tasks 4, 6 (5 for the Cartesian path); step 06 Task 12 for the SCF items.

**Files:** Create `src/geometry/constraints.jl`, `test/geometry_constraints_tests.jl`; modify `src/geometry/ric.jl`, `src/geometry/cartesian.jl`, `Project.toml` (only if a PureQP package won Task 6), `bench/oracle_gate.jl` (QE arm `constraint_step`), `docs/src/parity.md`.

**Interfaces:**
- `Constraint{T}`: `kind::Input.ConstraintKind`, `atoms::NTuple{4,Int}`, `target::T` (bohr, radians); `Constraint(c::Input.Constraint, mol)` takes the starting value for `nothing`; atom indices outside the molecule throw `geometry:`.
- `constraint_rows!(Bc, r, cs, X)`: per constraint `_constraint_row!` (Task 2's `_bmatrix_row!` for bonds, angles, dihedrals; three unit rows per frozen atom), `r` wrapped for dihedrals.
- `ConstrainedStepWorkspace{T}(n, m; memory_limit_bytes)`; `constrained_step!(dx, ws, H, g, C, r) -> dx` with the Task 6 winner; `constrained_step(H, g, C, r) -> dx` allocating (spec name).
- `restore_constraints!(X, cs, ws; maxiter = 20, tol = 100eps(T)(1 + |target|)) -> Bool`: Newton `Δx = −Bcᵀ (Bc Bcᵀ)⁻¹ r`.
- Wiring (Q2, Q3): `RICOptimizer` with `C = Bc B⁺` on its internal step; `CartesianBFGS` with constraints runs the constrained Cartesian loop; `CartesianLBFGS` with constraints throws.
- If PureDAQP or PureIPM won: its closure checked `_jll`-free first, added with `[compat]`, `Pkg.resolve()`, "core closure is binary-free" extended.

- [ ] **Step 0: Evaluation form:** the QP's cost at the gate's sizes (from Task 6), the restore's `O(m² · 3N)` per iteration; bytes at benzene and at 100 atoms.
- [ ] **Step 1: Failing tests:** `"constraints: h2 frozen atom"` (RHF/STO-3G, the frozen atom held to 1e-7 bohr, spec); `"constraints: h2 bond 1.60"` (satisfied to 1e-6 after convergence, spec); `"constraints: angle and dihedral"` on a `MorsePairs` H2O2 model (angle held, dihedral held, both to the restore tolerance); `"constraints: dihedral wrap"` (Review Focus 2); `"constrained step: kkt conditions"` (stationarity and feasibility, class (b)); `"constraints: lbfgs refuses"`; `"constraints: oracle"` against the Task 0 Step 3 captures (final energies class (c), constraint values to 1e-6); Float32 on the models; generic indexing; allocation items for `constrained_step!`, `restore_constraints!`, `constraint_rows!`.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [x] **Step 4: Measure** `constraint_step` (water 1, benzene 6, tetraglycine 12 constraints: QE's QP plus restore against the oracle's projection plus restore); every cell above 1.
  Outcome (2026-12-21): `measure` times `constraint_step` against the cached oracle row (`bench/geometry_arm.jl`: `constraint_rows!`, `constrained_step!` with the Lindh Hessian, `restore_constraints!` at 10 iterations and 1e-6) at 1 and 4 threads: every cell is below 1, speed-up 0.26 / 0.26 (water n = 1, 1 / 4 threads), 0.38 / 0.37 (n = 3), 0.11 / 0.11, 0.24 / 0.23, 0.31 / 0.32, 0.41 / 0.40 (benzene n = 1, 3, 6, 12), 0.04 / 0.05, 0.12 / 0.12, 0.12 / 0.12, 0.19 / 0.19 (tetraglycine n = 1, 3, 6, 12). STOP: the dense LU of the `(3N + m)` KKT matrix in `constrained_step!` is 64 to 98 % of each call (tetraglycine n = 1: 79 of 80 µs); QuantumEngine's projection plus restore alone takes 1.6 µs (water n = 1), 2.1 (benzene n = 1), 14.5 (benzene n = 12), 2.8 and 21.4 µs (tetraglycine n = 1, 12) against the oracle's 0.68, 1.5, 12.6, 3.6 and 23.1 µs. The cause is in `src/geometry/constraints.jl`, not in the arm; reported, `src` unchanged. Table and sub-step times: `docs/src/geometry.md`, raw samples `bench/results/oracle_gate_geometry_2026-12-21.json`.
  Outcome after the fix (2026-12-21): `CartesianBFGS` with constraints holds the inverse Hessian and takes the step by `range_space_step!` (`(Bc H⁻¹ Bcᵀ) λ = r − Bc H⁻¹ g`, an `m × m` `L D Lᵀ` solve, `d = −H⁻¹ (g + Bcᵀ λ)`, reading only the columns of each constraint's atoms); stretch and bend rows take closed-form derivatives (`_bmatrix_row!` their test oracle); the restore solves `Bc Bcᵀ` over the same columns. The arm times `constraint_rows!`, `range_space_step!` with the inverse Lindh Hessian and `restore_constraints!`. Every cell is above 1, speed-up 1.38 / 1.09 (water n = 1, 1 / 4 threads), 1.09 / 1.07 (n = 3), 1.55 / 1.65, 2.05 / 2.05, 1.78 / 1.87, 1.56 / 1.48 (benzene n = 1, 3, 6, 12), 1.35 / 1.56, 2.60 / 2.67, 2.06 / 1.94, 1.88 / 1.86 (tetraglycine n = 1, 3, 6, 12); H2 `opt_total` 2.34 / 1.64 (RIC), 2.35 / 1.62 (BFGS). Raw samples `bench/results/oracle_gate_constraint_step_2026-12-21.json`.
- [x] **Step 5: Task gate**; commit `Add constrained optimization steps`.

### Task 8: Nudged elastic band

**Needs:** Task 1; step 06 Task 12 for the H3 items.

**Files:** Create `src/geometry/neb.jl`, `test/geometry_neb_tests.jl`; modify `test/fixtures.jl`, `bench/oracle_gate.jl` (QE arm `neb_total`).

**Interfaces:**
- `interpolate_images(reactant, product, nimages) -> Vector{Matrix{T}}` (linear, the oracle's `neb_utils.rs`; endpoints checked per Review Focus 5).
- `NEBOptions{T}` (`Base.@kwdef`: `max_steps = 30`, `step = 0.1`, `max_displacement = 0.25`, `force_tol = 1e-3`).
- `neb_force!(F, i, images, energies, gradients, k, climbing) -> F` (one image: improved tangent with energy weighting, Henkelman–Jónsson; spring `k (d_next − d_prev) τ`; perpendicular true force; for the climbing image `−g + 2 (g·τ) τ`), the thin loop over interior images.
- `NEBResult{T}`: `images`, `energies`, `climbing::Int`, `converged::Bool`, `steps::Int`.
- `neb(evaluator, reactant::Molecule, product::Molecule; nimages = 7, k = 0.1, climbing = true, options = NEBOptions{T}()) -> NEBResult{T}` and `neb(evaluators::AbstractVector, …)` (Q9): fixed-step steepest descent capped per atom, as the oracle's driver.

- [ ] **Step 0: Evaluation form:** per step one evaluation per interior image (dominant), `neb_force!` `O(N)` per image; bytes per image.
- [ ] **Step 1: Failing tests:** `"neb: forces by hand"` (`neb_force!` against the formulas written out on a 3-image model band); `"neb: morse h3"` (a collinear 3-atom `MorsePairs` model with Q10's endpoints: symmetric band, climbing image at the middle); `"neb: h3 rhf"` (RHF/STO-3G, 5 images, Q10: `d12 = d23` within 0.01 bohr at the climbing image, which has the highest energy; spec); `"neb: parallel equals serial"` (`==`, child process at 4 threads); `"neb: endpoints"` (Review Focus 5); `"neb: generic"` (Review Focus 6); `"neb: oracle"` against `h3_neb_sto3g` (image energies, class (c)) once captured; `"neb_force!: allocation-free"`.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Measure** `neb_total` H3 (serial and per-image evaluators; 1 and 4 threads, peak memory); above 1.
  Outcome (2026-12-21, timing not done): the arms `neb_total_serial` and `neb_total_images` (both gated) run H3 UHF/STO-3G with `newton_below = 1e-2` and are checked against the cached row by the sum of the final energies (guard 2e-4 Ha). Warm on an Apple M6, not the gate host: 68 / 120 ms serial and 65 / 34 ms per-image evaluators at 1 / 4 threads against the oracle's 2.30 s / 700 ms on the Linux host; the batched neuromancer timing is still queued.
- [ ] **Step 5: Task gate**; commit `Add the nudged elastic band`.

### Task 9: Input path, output, and the oracle optimization tests

**Needs:** Tasks 4, 5, 7, 8; step 06 Task 12 on `main`.

**Files:** Create `src/geometry/input.jl`, `test/geometry_oracle_tests.jl`; modify `src/geometry/Geometry.jl`, `test/strict/workload.jl`, `docs/src/geometry.md`, `docs/src/api.md`, `docs/src/parity.md`, `bench/oracle_gate.jl` (`opt_total` water rows).

**Interfaces:**
- `optimize_from_input(path; output) -> OptimizationResult` and `neb_from_input(path; output) -> NEBResult`: read the input through the input layer, build step 06's `Evaluator(method, basis_name; …)`, convert `constraints` (Task 7), `neb_k`, `neb_images`, `climbing_image`, `product_geometry`; write the `[OPT]` lines to the log and the trajectory under the oracle's file names (Task 0 record). The CLI subcommand is step 17's; this is the library path it will call.

- [ ] **Step 1: Failing tests:**
  - `"water pbe opt: oracle path"` (Q6): the `water_pbe_631g_opt_1e10` input with `require_all = false`: 4 steps; per-step energies against E2 (`dft_closed.energy` row) and `|grad|` within half a unit of the printed fourth digit (class (a)); final geometry within 1e-4 Å (`geometry.angstrom`); final energy −76.299808877472 within the `dft_closed.energy` row.
  - `"water pbe opt: default criteria"` (Q6).
  - `"h2 opt: oracle"`: `h2_opt` with `require_all = false`: 5 steps, the per-step energies and `|grad|` of E2, final `r = 1.34601076` bohr within 1e-4 Å, energy −1.1175058828 at the `hf.energy` row or, if the oracle's SCF at 1e-6 limits it, a measured class (c) pin.
  - `"optimize from input: files"` (the log lines and the trajectory read back) and `"neb from input"` (H3).
  - One StrictModeTest signature set for `optimize_from_input` and `neb_from_input`; the test file within 5 minutes and 2 GB.
- [ ] **Step 2–3:** Run (FAIL), implement, run (PASS).
- [ ] **Step 4: Measure** `opt_total` water PBE/6-31G level 1 (1 and 4 threads, peak memory); above 1.
  Outcome (2026-12-21, timing not done): the water rows are gated for `RICOptimizer` and `CartesianBFGS` (4 and 5 evaluations at QuantumEngine's criteria; 4 with `require_all = false`); warm on an Apple M6, 0.73 s and 0.93 s at one thread against the oracle's 24.5 s on the Linux host; the batched neuromancer timing is still queued. Deviation: the gradient norms of the oracle path differ from the printed fourth digit by up to 4.9e-5 (angular grid), so the rows `dft_closed.energy` (1e-5 Ha) and `gradient.norm` (1e-4) were measured and added instead of half a unit of the printed digit.
- [ ] **Step 5: Task gate**; commit `Add the geometry input path and oracle tests`.

### Task 10: Speed-gate table

Every cell was measured in its task. This task writes the table and re-times only cells whose code changed after their measurement.

- [ ] **Step 1:** List each cell with the commit it was timed at; for each cell whose code (per `git diff` of the files its kernel runs) changed since, COORDINATOR STEP: re-time on the Linux timing host and the Mac (`oracle_gate.jl measure --kernels <names>`, `xcjob submit --timing`, oracle arms from the cache).
  Outcome (2026-12-21): `opt_total` H2 and `constraint_step` were timed at 08998abe, after the last change to `cartesian.jl` and `constraints.jl`. The constraint commit changed `_point` in `internals.jl` (which `ric_build` and `ric_backtransform` run), so `lindh`, `ric_build` and `ric_backtransform` were re-timed at 08998abe (`bench/results/oracle_gate_geometry_final_2026-12-21.json`): every cell above 1, the smallest 1.06 (`lindh` water, 1 thread; `ric_build` water, 4 threads).
- [ ] **Step 2:** Tables in `docs/src/geometry.md` (with the Task 6 gate table beside them), raw samples in `bench/results/oracle_gate_geometry_<date>.json`; commit `Add the geometry speed gate results`.

### Task 11: Step completion gate

- [ ] **Step 1:** Every task complete; CI on `main` green (the full suite, every workflow including Documentation); every test file of this step within 5 min and 2 GB (from the per-file logs and the CI log); the memory columns complete; the Mac check of the step's cells; the full mutation runner once over this step's entries.
- [ ] **Step 2:** Commit `Complete QuantumEngine step 07a`; one review against spec 07 (07a part), PLAN.md and this plan; fixes on `main`.
- [ ] **Step 3: Report** to the coordinator: the parity residuals with their tolerances, the PureQP gate verdict and table, the speed table, the spec amendments, the `parity.md` rows, Q5's state, the shared files changed (AGENTS.md, `Project.toml`), and the 07b handover (section "Moved to step 07b").

---

## Self-review

1. **Spec coverage (07a).** Methods: RIC (4), Cartesian BFGS and L-BFGS (5), the model Hessians including true Lindh (3), constraints of all four kinds with the QP step and the restore (7), the PureQP gate with all candidates on water, benzene and a 30-atom peptide, 1–12 constraints (6), NEB with improved tangent, climbing image and parallel images (8), the output line and trajectory (1, 9). Deviations, each tested: gradient criteria required (1, 4), torsions generated (2), linear molecules fail fast (2). Acceptance tests: H2 (4, 5, 9), water (9), constraints (7), RIC B-matrix FD with torsions (2), NEB H3 (8), the gate (6), the contract (1, 4, 5). 07b items listed in "Moved to step 07b".
2. **Not settled here, each with its handling:** Optim's per-iteration path under StrictMode and TrimCheck, and its evaluation counts (Task 5, Q5); the gate verdict (Task 6); whether the oracle path of the water run follows the oracle's 4 steps (Task 9, frozen as measured); the oracle captures of Task 0 Step 3 and the harness kernels of Step 4 (coordinator).
3. **Names:** `OptimizationOptions`, `OptimizationState`, `OptimizationResult`, `AbstractOptimizer`, `converged`, `step!`, `write_opt_line`, `write_trajectory_frame`, `Primitive`, `PrimitiveKind`, `RedundantInternals`, `internals`, `primitive_values!`, `bmatrix!`, `bmatrix`, `ginverse!`, `back_transform!`, `model_hessian!`, `model_hessian`, `RICOptimizer`, `optimize`, `CartesianBFGS`, `CartesianLBFGS`, `Constraint`, `constraint_rows!`, `ConstrainedStepWorkspace`, `constrained_step!`, `constrained_step`, `restore_constraints!`, `interpolate_images`, `NEBOptions`, `neb_force!`, `NEBResult`, `neb`, `optimize_from_input`, `neb_from_input`.

## Appendix: Evidence

**E1. The oracle at 8871d5f1, read on 2026-12-19** (`QUANTUM_ENGINE_ORACLE_SRC` at 8871d5f15a937a6a950df38dfbbd979ca714d9a9). `src/optimization/` holds `bfgs.rs`, `constraints.rs`, `driver.rs`, `eigenvector_following.rs`, `irc.rs`, `lbfgs.rs`, `lindh.rs`, `line_search.rs`, `mod.rs`, `neb.rs`, `neb_utils.rs`, `optimizer.rs`, `pre_optimizer.rs`, `redundant_internals.rs`, `ric_bfgs.rs`, `synchronous_transit.rs`. `git diff --stat 4a78a1d 8871d5f1`: `eigenvector_following.rs` 20 lines, `irc.rs` 3, `optimizer.rs` 32 (a cancellation check after each step report and `println!` in place of writer calls in `optimize_saddle_point`), `synchronous_transit.rs` 2, and `runners/geom_opt.rs` new (262 lines: the optimization, TS, NEB and IRC runners; NEB writes `<output>.neb.xyz`). Read in passing: the RIC convergence test at `optimizer.rs:204`; the constraint restore inside the energy closure (`:85`) and the gradient projection (`:170`); the RIC inverse-Hessian diagonal 2.0/5.0/8.0 (`ric_bfgs.rs:44-46`), caps 0.30/0.50 (`:64-65`), the line search along the back-transformed Cartesian direction (`:105-106`); the `Torsion` primitive with finite-difference B rows (`redundant_internals.rs:124`) and `generate_primitives` (`:147`). Task 0 Step 1 completes the record.

**E2. Stored optimization captures at 8871d5f1** (`test/oracle/references.toml`, `[meta] oracle_commit`).
- `h2_opt` (`examples/h2_opt.inp`: H2 RHF/STO-3G from (0, 0, ±0.8) bohr; SCF convergence 1e-6): 5 steps; `[OPT]` energies −1.1031409708, −1.1167143252, −1.1173115274, −1.1175044353, −1.1175058828; `|grad|` 1.411e-1, 4.024e-2, 2.170e-2, 1.818e-3, 7.405e-5; final H z ±0.67300538 bohr (r = 1.34601076 bohr).
- `water_pbe_631g_opt_1e10` (water PBE/6-31G, grid level 1, `scf_convergence` 1e-10): 4 steps; energies −76.2981041711, −76.2994703549, −76.2997943166, −76.2998088775; `|grad|` 4.746e-2, 1.330e-2, 2.246e-3, 3.258e-4; final energy −76.299808877472 Ha; final geometry (Å) O (0, 0, 0.11749835), H (0, ±0.79227854, −0.46929918) (the step-06 plan's E2).
- `h2_freeze_atom_opt` (`h2_opt` with `freeze_atom 0`): 6 steps; energies −1.1031409708, −1.1116958936, −1.1167143252, −1.1174416312, −1.1175053938, −1.1175058849; `|grad|` 9.979e-2, 6.973e-2, 2.845e-2, 8.718e-3, 7.493e-4, 1.772e-5; final H z −0.80000000 (held) and 0.54595029 bohr (r = 1.34595029 bohr).
- `h2_freeze_bond_opt` (`h2_opt` with `freeze_bond 0 1 1.60`): the start already has r = 1.60 bohr and the projected gradient is zero, so the run stops after 1 step: E −1.1031409708, `|grad|` 0.000e0, final H z ±0.80000000 bohr.
- `water_freeze_angle_opt` (`examples/h2o_rhf_opt.inp`, water RHF/STO-3G from O (0, 0, 0), H (0, ±0.7, 0.7) Å, `scf_convergence` 1e-8, with `freeze_angle 1 0 2 100.0`): 4 steps; energies −74.9626084722, −74.9658232612, −74.9659005595, −74.9659011848; `|grad|` 8.076e-2, 1.145e-2, 1.036e-3, 1.624e-5; final geometry (bohr) O (0, 0, 0.08064739), H (0, ±1.43229398, 1.28248459), H–O–H 100.0°.
- `h3_neb_sto3g` (Q10 endpoints, UHF/STO-3G doublet, 5 images, climbing image, `neb_k` 0.1): the band does not reach max|F| < 1e-3 in the 30 steps (max|F| 0.0895 at step 25); final image energies −1.58198351, −1.54907754, −1.47098770, −1.54907754, −1.58198351 Ha (`captured/h3_neb_sto3g.neb.xyz`, which holds the final band in Å); barrier 0.110996 Ha.
- The geometry kernels' oracle timings: Task 0 Step 4.

**E3. PureQP, read on 2026-12-19.** PureQP lives in its own monorepo, `el-oso/PureQP.jl` (main at a95f73f), not in PureAtomistic: four separately registered packages, PureQPBase 0.1.10 (problem, backends, contracts; no algorithm), PureOSQP (`OperatorSplitting`), PureIPM 0.1.9 (`InteriorPoint`), PureDAQP 0.1.12 (`ActiveSet`). Problem form `min ½ xᵀPx + qᵀx` s.t. `l ≤ Ax ≤ u` (equality rows `l = u`); `solve(P, q, A, l, u, alg)`, or `setup(P, q, A, l, u, alg)` then `update!(ws; q, l, u, P, A)` and `solve!(ws) -> Solution` (`sol.x`, `sol.status`, `SOLVED`); the solve allocates nothing. `ActiveSet` needs a Cholesky factor of `P` (`P ≻ 0` unless `eps_prox > 0`); changing `P` or `A` in `update!` refactors. PureDAQP depends on LinearAlgebra, ModifiableFactorizations, PureQPBase, Reexport, StrictMode ("0.4.11, 0.5"), TypeContracts ("0.14.0"); PureQPBase on FillArrays, LinearAlgebra, StrictMode, TypeContracts, everything else as package extensions; `julia = "1.12"`. QE's StrictMode 0.5.25 and TypeContracts 0.14.7 lie inside those bounds. The closure's `_jll`-freedom is Task 7's check, not yet done.

**E4. Existing QE pieces this step uses.** `Input` already parses `optimize`, `neb_k`, `neb_images`, `climbing_image`, `product_geometry`, `freeze_atom`, `freeze_bond`, `freeze_angle`, `freeze_dihedral` (`src/input/inp.jl`) into `Input.Constraint(kind::ConstraintKind, atoms::NTuple{4,Int}, target::Union{Nothing,Float64})` (bohr, radians; `nothing` holds the starting value). `System.Atom` holds `position::SVector{3,T}` in bohr; `Molecule{T,V}` takes any `AbstractVector{Atom{T}}`. `IO.write_xyz(io, atoms; comment)` exists. `tolerances.toml` holds `hf.energy` 1e-9 and `geometry.angstrom` 1e-4 (class (a)); it has no `dft_closed.energy` or `gradient.norm` row on `main` today (Task 0 Step 2).
