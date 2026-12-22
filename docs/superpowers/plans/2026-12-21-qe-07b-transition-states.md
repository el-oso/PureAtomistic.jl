# QuantumEngine step 07b (geometry: transition states by P-RFO, and IRC) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add to `QuantumEngine.Geometry` the transition-state search `saddle_point` (partitioned rational-function optimization in Cartesians, started from step 08's exact Hessian or the simplified Lindh model, Bofill updates, the oracle's trust radius, constraints honored), the intrinsic reaction coordinate `irc` (mass-weighted steepest-descent Euler from the transition vector), the LST maximum, and the input path for `run_mode ts` and `run_mode irc`; H3 UHF/STO-3G gives a symmetric collinear saddle with one imaginary frequency and an IRC that descends on both sides.

**Architecture:**
- `saddle_point` and `irc` live in `Geometry` (spec 07) and take any callables `evaluator(mol) -> (E, G)` and `hessian_evaluator(mol) -> AbstractMatrix` (`3N × 3N`, Ha/bohr², coordinate `3(a − 1) + k`). `Geometry` sits below `Vibrations` in the layer graph (`Vibrations → Geometry`, `test/layers_tests.jl`), so it never calls `Vibrations.hessian`; the input path, which builds the exact Hessian evaluator `m -> Vibrations.hessian(ev, m).hessian`, lives in `Vibrations` (`src/vibrations/ts_input.jl`, D4).
- One helper serves both methods: `_reduced_eigen!(ws, H, X, m, cs)` reduces the (mass-weighted, `m` all ones for P-RFO, atomic masses for IRC) Hessian to the space orthogonal to the rigid motions and the constraint rows (D3) and diagonalizes it with `SCF.symmetric_eigen!` (allocation-free; already a `Geometry` dependency). The rigid motions come from 07a's in-place `Geometry._rigid_motions!(R, X)` (`src/geometry/ric.jl:217`); nothing moves out of `Vibrations`.
- The step kernels are per-item and allocation-free (`prfo_step!`, `bofill_update!`, `irc_step!`); the drivers allocate their result. No KernelAbstractions (step 16).

**Tech Stack:** Julia 1.13; LinearAlgebra, StaticArrays, StrictMode, TypeContracts, PureTaylor (all in `[deps]`). No new dependency. Tests: TestItems/TestItemRunner, StrictModeTest, TrimCheck, Aqua, ExplicitImports, OffsetArrays.

**Spec:** `07-geometry.md` of the QuantumEngine rewrite specs (the 07b part: `saddle_point`, `irc`, the P-RFO unit test, the H3 TS test, the IRC test; the oracle facts "TS" and "IRC"; the deviations "TS/IRC use a real Hessian; constraints apply to TS search too"; the risk "keep the model-Hessian option available as `hessian=:model`"), with `PLAN.md` ("Roadmap order": 07b depends on 07a and 08; "Gates between steps"; "Derivatives by automatic differentiation"; "Progress measure"), the 07a plan (`2026-12-19-qe-07a-geometry.md`, its "Moved to step 07b" and "Interfaces as built") and the step 08 plan (`2026-12-21-qe-08-hessian.md`, route B chosen on 2026-12-21). The specs live outside the repository; the coordinator hands them to each implementer and reviewer with this plan.

## Dependencies on step 08

Marked `[08 T11]` where they occur. State on `main` at 0d49b981: 08 Tasks 1–6 have landed (`HessianResult`, `masses`, the generic AD `hessian(evaluator, mol)`, `analyze`, thermochemistry, IR) with the amended `FDHessian` (`fd_hessian`, `fd_reference`, `rounding_scale`; D15 of the 08 plan), and the Task 3 verdict is route B. Outstanding:

| 07b needs | 08 task | Used by |
|---|---|---|
| `hessian(ev::Evaluator, mol)` with the UHF assembly (H3 doublet) | 08 T11 (UHF items) | 07b T2 `"saddle: h3 exact hessian"`, T3 `"irc: h3"`, T4 (all of it), T5 H3 arms |

Tasks 0–3 otherwise run on analytic test models, on `hessian = :model`, and on `fd_reference` and `analyze` from `main`, and start now.

## Decisions

| # | Question | Decision | Tasks |
|---|---|---|---|
| D1 | Hessian source of `saddle_point` and `irc` | `hessian = :exact` (default; `hessian_evaluator` called once at the start, spec deviation "TS/IRC use a real Hessian") or `:model` (`model_hessian(mol, Val(:lindh_simplified))`, the oracle's choice, spec risk). After the start, Bofill updates only; no periodic recomputation (not in the spec or the oracle) | 2, 3 |
| D2 | Mode following | `mode = 1` follows the lowest eigenvector of the reduced Hessian `H_z` (D3) at step 1; at later steps the followed mode is the eigenvector of largest overlap with the previous one (Baker 1986, as Q-Chem's manual describes it, S2). If the oracle always takes the lowest (Task 0 record), a `parity.md` row | 1, 2 |
| D3 | Rigid motions and constraints: reduce, never project | `C` = the columns of `_rigid_motions!(R, X)` (07a, `ric.jl:217`) scaled by `√m` (omitted when an atom is frozen) stacked with `Bcᵀ` (07a's `constraint_rows!`, mass-scaled likewise). `Z` = the eigenvectors of `C Cᵀ` (`SCF.symmetric_eigen!`) whose eigenvalue is ≤ `n · eps(T) · λ_max`; `H_z = Zᵀ H Z`, `g_z = Zᵀ g`, step `Z h_z`. The rank does the linear-molecule count (5 rigid motions for collinear H3) with no linear test, and a projected `P H P` with its spurious zero eigenvalues never exists | 1, 2, 3 |
| D4 | Where the input path lives | `ts_from_input` and `irc_from_input` in `Vibrations` (`src/vibrations/ts_input.jl`): they need `Vibrations.hessian`; `Geometry` stays free of `Vibrations`. The CLI subcommands are step 17's | 4 |
| D5 | Constraints in the TS search (spec deviation) | P-RFO in the reduced space of D3 (constraint rows in `C`), then 07a's `restore_constraints!`. `irc` takes no constraints (spec interface has none) | 2 |
| D6 | Convergence of `saddle_point` | `converged(options, state)` of 07a evaluated on `Z Zᵀ g` (07a's projected-gradient convention; `require_all = true` default, `false` the oracle's `‖g‖ < grad_tol`) **and** exactly one negative eigenvalue of `H_z`, negative meaning `b < −τ` with `τ` measured once in Task 2 from the residual near-zero eigenvalues of the H3 exact Hessian (and of a frozen-atom model), then frozen in the code with its measurement. The kick (Task 1) is taken only when `hessian = :exact`, `g_z` has converged, no `b_i < −τ`, and `|F_p| ≤ τ_F` with `τ_F` the optimizer's own per-component gradient threshold `options.grad_tol`. For `b_p ≥ −τ` a followed component `|F_p| ≤ τ_F` counts as zero (`h_p = 0`, the other modes still step); for `b_p < −τ` the normal formula applies however small `F_p` is. Reason: an SCF gradient carries asymmetry of the order of its convergence error, not of `eps`: C2v water (RHF, STO-3G and 6-31G) at most 13 eps, but D6h benzene RHF/STO-3G 1.7e-7 Ha/bohr in-plane at C–C 1.42 Å, C–H 1.10 Å (3.7e-9 to 5.0e-8 at 1.5/1.2 Å), the same at 1 and 4 workers, out-of-plane at eps; a degenerate pair in the starting guess is a plausible but unverified cause. A component that counts as converged carries no direction, and `b_p/F_p` would turn it into a full step of noise sign. A step with `h_p = 0` never counts as converged while `|F_p| > τ_F` (coordinator, 2026-12-22). `:wrong_index` (`converged = false`) when `g_z` has converged, the index is not 1 and no kick is taken: index ≥ 2, or index 0 under `hessian = :model`. The index check applies under every `hessian` and `require_all`; under `:model` it counts the Bofill model's negative eigenvalues, which is not the exact Hessian's index (Fable advisor, 2026-12-22) | 1, 2 |
| D7 | IRC masses and stop rule | Masses from `atom.mass` (the caller sets them on the molecule for oracle parity); the first Cartesian step is `±s M^{-1/2} v` (`v` the unit transition vector in mass-weighted coordinates); the oracle's stop rules, the gradient test applied from point 1: `‖g‖ < grad_tol = 5e-4`, ≤ `max_points = 30` per direction, energy rising by more than `0.1 / Units.HARTREE_TO_KCAL` Ha against the previous point, tested from point 3 (`irc.rs:270`: `step > 2`, and `points[step − 2]` is point `step − 1`; ruling of the Fable advisor, 2026-12-21: replication, no `parity.md` row). An `irc` start whose reduced mass-weighted Hessian has no eigenvalue below `−τ` (D6) throws `geometry:` | 3 |
| D8 | Path layout of `IRCResult` | One path from the backward end through the TS to the forward end; `s` (amu^½ bohr) negative on the backward branch; forward is the sign that makes the largest-magnitude component of the transition vector positive (08 D4's sign rule) | 3 |
| D9 | Speed arms | `ts_total` has two QE arms against the oracle's one cell, same start geometry (the symmetric `Fixtures.h3_ts_guess()` of the capture). `:exact` (default criteria) is gated: speed-up above 1 at 1 and 4 threads, valid only if (a) QE's exact Hessian at the oracle's captured final geometry has exactly one eigenvalue below `−τ`, and (b) QE's energy at the capture's final geometry is within 1e-6 Ha of the capture's, and QE's final energy is not above the capture's by more than 1e-6 Ha (the oracle stops at `‖g‖` = 4.85e-4; both differences recorded). `:model` with `require_all = false` is gated only if it reproduces the capture's step count and final energy within 1e-6 Ha (guarded on every call); otherwise its row reads "not comparable", with a `parity.md` row. If (a) fails, no `ts_total` row passes and the question goes to the user. A gated cell at or below 1 is a stop: decompose (Hessian, eigendecompositions, SCF and gradient counts against the oracle's step count); only the user can accept it. The `:exact` decomposition is recorded on passing runs too, and the measured energy difference at the saddle beside the 1e-6 Ha guard (which comes from 07a's minima). (ruling of the Fable advisor, 2026-12-21, at the user's request). The `:exact` time from the displaced start of `"saddle: h3 exact hessian"` is reported, not gated. `irc_total`: the capture `h3_irc_sto3g` is not a reaction path (`parity.md` row "the IRC transition vector"), so no QE arm reproduces it and `:model` reads "not comparable". QE's `:exact` total against the oracle's cell passes when above 1 at 1 and 4 threads; otherwise the IRC gate stays open and goes to the user with the per-evaluation table. The per-evaluation speed-up, (oracle total / oracle evaluations) / ((QE total − Hessian time) / QE evaluations), must be above 1 in every case; at or below 1 is a stop (follow-up ruling of the Fable advisor, 2026-12-21) | 5 |
| D10 | Result type of `saddle_point` (spec deviation: the spec returns `OptimizationResult`) | `SaddleResult{T}` = `OptimizationResult{T}`'s fields plus the final Cartesian Hessian model and its negative-eigenvalue count, which the IRC start and the index check need; a `parity.md`-free API note in `docs/src/geometry.md` | 2 |

**Stops.** (1) A timed cell at or below 1 against the oracle. (2) A new dependency. (3) A tolerance beyond its frozen value, or a model or AD result outside its `fd_reference` bound. (4) A StrictMode finding only an exemption would clear. (5) Clean room. (6) A finite difference in `src`. A missing oracle capture or cell is not a stop for Tasks 0–4: the item that compares to it skips with the key named; it is O1.

## Open questions (only the user can answer)

- **O1. No stored oracle cells for 07b.** `bench/results/oracle_cache/` (840 entries) has no `ts_total` or `irc_total` kernel, and `test/oracle/references.toml` has no TS or IRC capture (the nearest is `h3_neb_sto3g`). The speed gate cannot be met with stored cells only, and this plan does not run the oracle. Needed, if the user approves one oracle run: captures `h3_ts_sto3g` (`run_mode ts`, H3 UHF/STO-3G doublet from `Fixtures.h3_ts_guess()`) and `h3_irc_sto3g` (`run_mode irc` from its saddle); cells `ts_total` and `irc_total` (H3, 1 and 4 threads, peak memory). Without them, Task 5 reports QE-only times and step 07 cannot close its speed gate. **Supplied 2026-12-21 by the one oracle run the user approved:** the captures `h3_ts_sto3g` (from the symmetric climbing image: 19 steps, converged at `‖g‖` = 4.85e-4, E = −1.5471221048 Ha, symmetric collinear saddle with `d12 = d23` = 1.727 bohr) and `h3_irc_sto3g` (from that saddle: 3 points per direction, uphill on both sides, stopped by the energy-rise rule), and the cells `ts_total` and `irc_total` (1 and 4 threads, both builds) in `bench/results/oracle_cache/`.
- **O3. Is the `:exact` arm gated?** The oracle's TS run uses the model Hessian; spec 07's risk says the exact Hessian makes TS/IRC "far more expensive". Gating `:exact` against the oracle's model-Hessian total may be a predictable stop; gating only `:model` is like-for-like. Until ruled, Task 5 times both and gates `:model`. **Ruled 2026-12-21 (Fable advisor, at the user's request): both arms, per D9.**
- **O2. Paywalled sources** (wanted as PDFs in `~/Documents/claude/articles` on neuromancer): J. M. Bofill, "Updated Hessian matrix and the restricted step method for locating transition structures", J. Comput. Chem. 15, 1–11 (1994), doi:10.1002/jcc.540150102; J. Baker, "An algorithm for the location of transition states", J. Comput. Chem. 7, 385–395 (1986), doi:10.1002/jcc.540070402; K. Fukui, "The path of chemical reactions — the IRC approach", Acc. Chem. Res. 14, 363–368 (1981), doi:10.1021/ar00072a001. A. Banerjee, N. Adams, J. Simons, R. Shepard, J. Phys. Chem. 89, 52–57 (1985), doi:10.1021/j100247a015, is on the author's site as an image scan (`simons.hec.utah.edu/papers/paperso/108.pdf`) that could not be read here. Until a PDF is read, each formula below rests on the open secondary sources of S1–S4 and on the closed-form tests; Task 1 Step 0 opens whichever PDFs exist and records page and equation.

## Global Constraints

The Global Constraints of the step-07a and step-08 plans apply, with these restatements. Where they differ, this section binds.

- **Speed gate.** Every timed cell above 1× against the oracle on neuromancer, clock locked through `~/bin/pureblas-cpufreq`, 1 and 4 threads, median of per-call times (warm process per thread count, 7 interleaved rounds, raw samples kept), speed-up = oracle / QE. A cell at or below 1 is a stop: fix it, never accept it.
- **Oracle cells.** Only cells already stored are used. Needed for 07b: `ts_total`, `irc_total` and the captures `h3_ts_sto3g`, `h3_irc_sto3g` — none is stored (O1). Stored cells this step reads: `h3_neb_sto3g` (the TS start geometry, E2 of the 07a plan), `lindh` (unchanged code). Never plan or start an oracle run.
- **Tests.** Each test takes a few seconds; heavier items carry `tags = [:checks]` and stay off `test/enabled.toml`. Filtered tests on the Mac through `xcjob` with `--check-bounds=yes`. One full per-push suite on the Mac before the step gate. Step gate = per-push CI green + Documentation green + runic.
- **StrictMode.** `(:typestable, :noboxing)` everywhere, `:noalloc` only on `!` names, zero `@strict_exempt`. Every new or changed `src` function is proved in the tests with StrictModeTest (`test/strict/workload.jl` with its concrete signatures, Float64 and Float32; `test_signatures` items for constructors and non-`!` entry points; `@test_noalloc` behind `test_compiled` for each `!` function, `:checks`). Prototype code outside `src/` lives in a module ending with the same two `@strict_policy` lines and passes `test_signatures` and the code-shape check (`test/codeshape_tests.jl`) before any timing.
- **Derivatives.** By AD where possible; this step computes no new derivative in `src` (Hessians come from the caller, 07a's model or 08's AD; constraint rows from 07a). Finite differences only as a test oracle: `FDHessian.fd_reference` (on `main`).
- **Mutations.** Each new formula gets a `test/mutation/mutations.toml` entry with its `expect` items; they run, they do not block.
- **Code.** Generic indexing (`eachindex`, `axes`, or `Base.require_one_based_indexing` declared); positions copied into `3 × natom` workspaces through `axes`. No `@inbounds` without a measured end-to-end gain, no fast-math, no tolerance loosening (a tolerance is measured once, written into its item, never raised).
- **Errors.** `geometry:` prefix via `@msg`; an evaluator failure surfaces as 07a's `OptimizationStepError` with the step.
- **Memory.** Evaluation form per computing task: bytes at benzene (36 coordinates) and 100 atoms (300): the Hessian and its eigenvectors (`2 × 300² × 8` B = 1.44 MB at 100 atoms), the null-space basis, the Bofill scratch.
- **Clean room and hygiene.** The oracle's source at 8871d5f1 may be read for verify-then-port only (Task 0); never Libxc or rustxc source; no Python of any kind; no machine names or local paths in tracked files. Comments state present facts. Commits: author `el-oso <15278831+el-oso@users.noreply.github.com>`, subject ≤ 50 characters where possible, body ending `Refs #6.` then `Assisted-by: Claude <model> <noreply@anthropic.com>`; each reviewed task is pushed to `main`.

## Review Focus

1. **Starting at a minimum.** Gradient zero and every curvature positive: `saddle_point` must climb the followed mode, not report convergence at step 1 (D6). Owner: Task 2 (`"saddle: start at a minimum"`). Under `hessian = :model` the same start returns `:wrong_index` without a step (`"saddle: model start at a minimum"`).
2. **A second-order saddle start.** Two negative curvatures: P-RFO minimizes along every mode but the followed one and ends at an index-one saddle. Owner: Task 2 (`"saddle: from index two"`).
3. **Linear saddles.** Collinear H3: 5 rigid motions, not 6; no zero-curvature rotation is followed or counted as negative. Owners: Task 2 (`"saddle: linear model"`, `"saddle: h3 model hessian"`).
4. **IRC from a wrong start.** A minimum or a point whose reduced mass-weighted Hessian has no eigenvalue below `−τ`: `geometry:` error before any step (D7). Owner: Task 3 (`"irc: bad start"`).
5. **Failures and generic inputs.** An evaluator throwing at step 3 (`OptimizationStepError` with the step), `max_steps` reached (`converged = false`, `reason = :max_steps`, last geometry filled), and `OffsetVector`/`view` atoms giving `==` results. Owners: Tasks 2 (`"saddle: failures"`, `"saddle: generic"`), 3 (`"irc: generic"`).

---

## File structure

```
QuantumEngine/
  src/geometry/prfo.jl          PRFOWorkspace, prfo_step!, bofill_update!, _trust_update
  src/geometry/reduced.jl       ReducedWorkspace, _reduced_eigen! (rigid motions and constraint rows removed, D3)
  src/geometry/saddle.jl        SaddleResult, saddle_point, lst_maximum
  src/geometry/irc.jl           IRCWorkspace, irc_step!, IRCResult, irc, write_irc_xyz, write_irc_csv
  src/vibrations/ts_input.jl    ts_from_input, irc_from_input
  test/geometry_prfo_tests.jl, test/geometry_saddle_tests.jl, test/geometry_irc_tests.jl, test/vibrations_ts_input_tests.jl
```

Modified: `src/geometry/Geometry.jl` (includes, exports, `@strict_function` signatures), `src/vibrations/Vibrations.jl`, `test/geometry_models.jl` (the models below), `test/fixtures.jl` (`h3_ts_guess`), `test/strict/workload.jl`, `test/trim_tests.jl`, `test/enabled.toml`, `test/mutation/mutations.toml`, `test/coverage/thresholds.toml`, `bench/oracle_gate.jl` (QE arms), `docs/src/geometry.md`, `docs/src/parity.md`, `docs/src/api.md`.

## Task order and parallelism

| Task | Needs | Can start |
|---|---|---|
| 0 coordinator: oracle record, sources record | — | now |
| 1 P-RFO step, Bofill update, trust radius | 0 Step 1 (the 2D model, the trust rule, the Bofill weight) | after 0 Step 1 |
| 2 reduction, `saddle_point`, `lst_maximum` | 1; [08 T11] for the exact SCF item | after 1 |
| 3 `irc` | 2 | after 2 |
| 4 input path (`Vibrations`) | 2, 3; [08 T11] | after [08 T11] |
| 5 speed cells | 2–4; O1 for a verdict | last |
| 6 step completion gate (07 = 07a + 07b) | 5 | last |

Progress measure (PLAN.md): this plan has 7 tasks (0–6); step 07's denominator is 12 (07a) + 7 = 19.

---

### Task 0: COORDINATOR STEP — oracle record and sources record

**Files:** `docs/src/geometry.md` (sections "The oracle's geometry code" and "Sources").

- [x] **Step 1: Verify-then-port record** (oracle source at 8871d5f1 only, no run). Add rows, file and line each, with port / deviation (its `parity.md` row) / not needed: `optimization/eigenvector_following.rs` (`calculate_prfo_step`: shift formulas, mode choice and following, step scaling to the trust radius, treatment of near-zero eigenvalues, whether rigid motions are projected); the Bofill update (which mixing weight multiplies SR1); `optimization/optimizer.rs:408-492` (`optimize_saddle_point`: initial Hessian, trust radius 0.1, the ratio rule "halve if < 0.25 or > 2, double to ≤ 0.3", how the predicted energy change is formed, convergence `‖g‖ < grad_tol`); `optimization/irc.rs` (step 0.10, ≤ 30 points per direction, `grad_tol` 5e-4, the lowest mode of the mass-weighted Lindh model, which masses, the energy-rise rule, the xyz in Å `:344-353`, the CSV header `s_amu_half_bohr` and its columns); `optimization/synchronous_transit.rs` (`find_lst_maximum`: points, what it returns, `:52`); `runners/geom_opt.rs` (the TS and IRC runners: which input keys they read, whether TS calls `find_lst_maximum`, output file names); the oracle's own P-RFO test (the 2D model's Hessian and gradient and the asserted step −0.61803) and its H3 TS test (method, basis, start, assertions).
- [x] **Step 2: Sources record.** In `docs/src/geometry.md` "Sources": S1–S5 below with what was opened; O2's PDFs, if supplied, opened and each formula given page and equation. Commit `Record the oracle's TS and IRC code`.

Task 0: complete (2026-12-21; b7cbdae4): the oracle record, the sources record (O2 PDFs not supplied), the h3_ts_sto3g and h3_irc_sto3g captures, the ts_total and irc_total kernels and their cells from the one neuromancer run.

### Task 1: P-RFO step, Bofill update, trust radius

**Files:** Create `src/geometry/prfo.jl`, `test/geometry_prfo_tests.jl`.

**Interfaces (Produces):**
- `PRFOWorkspace{T}(n)`: eigenvectors, eigenvalues, gradient in the eigenbasis, Bofill scratch.
- `prfo_step!(h, ws, b, V, g, followed::Int, trust::T) -> (h, predicted::T)`: given eigenvalues `b`, eigenvectors `V` and gradient `g` (all in the reduced space of D3), `F = Vᵀ g`, `p = followed`; maximized mode `λ_p = 2F_p²/(√(b_p² + 4F_p²) − b_p)` (the cancellation-free form of `(b_p + √(b_p² + 4F_p²))/2`), `h_p = λ_p/F_p` (equal to `−F_p/(b_p − λ_p)`); `b_p ≥ −τ` and `|F_p| ≤ τ_F` (`τ_F` passed by the caller, the optimizer's `grad_tol`, D6): `h_p = +trust` along the sign-fixed followed vector when the caller passes `kick = true`, else `h_p = 0`; for `b_p < −τ` the normal formula however small `F_p`; minimized modes `λ_n` the lowest eigenvalue of the bordered matrix of S1 (A.12), the root of `λ = Σ_{i≠p} F_i²/(λ − b_i)` in `[min(b_min, 0) − ‖F‖, min(b_min, 0)]` by bisection-safeguarded Newton (no allocation), `h_i = −F_i/(b_i − λ_n)`; `h = Σ h_i V_i` scaled to `trust` if longer; `predicted = Fᵀh + ½ Σ b_i h_i²` in the eigenbasis.
- `bofill_update!(H, ws, s, y) -> H`: `ξ = y − H s`, `H += (ξᵀs) ξξᵀ/((ξᵀξ)(sᵀs)) + (1 − φ)[(ξsᵀ + sξᵀ)/(sᵀs) − (sᵀξ) ssᵀ/(sᵀs)²]` with `φ = (ξᵀs)²/((ξᵀξ)(sᵀs))` (S3; the SR1 term `φ ξξᵀ/(ξᵀs)` written without dividing by `ξᵀs`); `H` unchanged when `ξ = 0` or `s = 0`.
- `_trust_update(trust, ratio, steplen; tmax = 0.3) -> T`: the oracle's rule as Task 0 Step 1 records it (spec: halve if `ratio < 0.25` or `ratio > 2`, double up to `tmax` otherwise per the record).

- [x] **Step 0: Evaluation form and sources.** Operation counts (one `n × n` eigendecomposition per step dominates, `O(n³)`; `λ_n` root `O(n)` per iteration); bytes at 36 and 300 coordinates. Open any O2 PDF available; record S1–S3 page and equation in the commit body.
- [x] **Step 1: Failing tests** (all per-push, model-sized):
  - `"prfo: closed form"`: `b = (−1, 1)`, `F = (1, 1)`, `V = I`: `h = (0.618034, −0.618034)` to `8 eps` (`h₁ = 2/(1 + √5)`, `h₂ = −2/(1 + √5)`); the Newton limit: `F → 0` gives `h_i → −F_i/b_i` for the minimized modes (catches a sign error in the step).
  - `"prfo: oracle 2d model"`: the oracle test's Hessian and gradient (Task 0 Step 1), step component −0.61803 ± 1e-4 (spec).
  - `"prfo: shifts"`: `λ_p > 0`, `λ_n < min(b_i, 0)` on random seeded spectra; `λ_n` is within `16 eps` relative of the exact root, a forward error bound checked as the BigFloat residual `|r(λ_n)| ≤ 16 eps |λ_n| (1 + Σ F_i²/(λ_n − b_i)²)` of `r(λ) = λ − Σ F_i²/(λ − b_i)` together with `λ_n < min(0, min b_i)` (the branch); seeded cases with `λ_n` near a pole (`b_min < 0`, tiny `F_min`) compare the step with the BigFloat step within `16 eps |λ_n|/|λ_n − b_i|` relative per component plus the few eps of the division (if the step misses that bound, solve for the offset `λ_n − b_min` instead, never widen the bound); `λ_p` in the forms `(b_p + √(b_p² + 4F_p²))/2` for `b_p ≥ 0` and `2F_p²/(√(b_p² + 4F_p²) − b_p)` for `b_p < 0`, tested on both sides of `b_p = 0` and at `F_p = 0`; `b_p = −1e8`, `F_p = 1` gives `λ_p` to `4 eps` relative (no cancellation); `prfo_step!` takes the threshold `τ` of the kick as a keyword (ruling of the coordinator, 2026-12-21).
  - `"prfo: zero gradient"`: `g = 0` at a minimum gives `‖h‖ = trust` along the followed vector, no NaN; `g = 0` at an index-one point gives `h = 0`.
  - `"prfo: trust"`: a step longer than `trust` is scaled to `trust` to `4 eps`; `_trust_update` on each branch.
  - `"bofill: secant and symmetry"`: after the update `H s = y` to `32 eps ‖y‖`, `H` symmetric exactly; `φ = 1` (ξ ∥ s) equals SR1, `φ = 0` (ξ ⊥ s) equals PSB, each to `16 eps`; a negative eigenvalue can develop (an indefinite secant pair), BFGS's cannot.
  - Float32 copies of each; `"prfo_step!: allocation-free"`, `"bofill_update!: allocation-free"` (`:checks`).
- [x] **Step 2–3:** Run (FAIL), implement, run (PASS). StrictModeTest: `prfo_step!`, `bofill_update!`, `_trust_update`, `PRFOWorkspace` (Float64, Float32) in the workload; `test_signatures` item `"prfo: signatures"`. Mutations: the `λ_p` root sign, the `h₂` sign, `φ` and `1 − φ` swapped, the trust halving bound.
- [x] **Step 4: Task gate**; commit `Add the P-RFO step and the Bofill update`.

Task 1: complete (2026-12-22; cb11f71c). Step 0: one `n × n` eigendecomposition per step dominates (`O(n³)`), the `λ_n` root costs `O(n)` per iteration; `PRFOWorkspace` holds `n² + 4n + 2` entries of `T`, 11 536 bytes at 36 coordinates and 729 616 bytes at 300 in Float64; S1–S3 are recorded in `docs/src/geometry.md` "Sources" (no O2 PDF supplied, so no page and equation).

### Task 2: Reduction, `saddle_point`, `lst_maximum`

**Needs:** Task 1. The item `"saddle: h3 exact hessian"` needs [08 T11]; everything else needs nothing from 08 beyond `main`.

**Files:** Create `src/geometry/reduced.jl`, `src/geometry/saddle.jl`, `test/geometry_saddle_tests.jl`; modify `test/geometry_models.jl`, `test/fixtures.jl`.

**Interfaces:**
- Consumes: Task 1; 07a's `OptimizationOptions`, `OptimizationState`, `converged`, `OptimizationStepError`, `Constraint`, `constraint_rows!`, `ConstraintWorkspace`, `restore_constraints!`, `model_hessian`, `_rigid_motions!`; `SCF.symmetric_eigen!`.
- Produces:
  - `ReducedWorkspace{T}(natom, ncons)`; `_reduced_eigen!(ws, H, X, m, cs) -> (b, V, Z)` per D3 (`m` a vector of masses, all ones for P-RFO; rigid motions omitted when `cs` has a frozen atom).
  - `SaddleResult{T}` (D10): the fields of `OptimizationResult{T}` plus `hessian::Matrix{T}` (the final Bofill model, Cartesian) and `negative_eigenvalues::Int`.
  - `saddle_point(evaluator, hessian_evaluator, mol; mode = 1, trust = 0.1, max_trust = 0.3, hessian = :exact, constraints = Constraint{T}[], options = OptimizationOptions{T}(), log = nothing, trajectory = nothing, memory_limit_bytes) -> SaddleResult{T}`; `hessian_evaluator` is unused (may be `nothing`) when `hessian = :model`; any other symbol throws `geometry:`. Per step: evaluate, Bofill-update the Cartesian `H` (after step 1), reduce (D3, D5), `prfo_step!`, ratio `ΔE / predicted` → `_trust_update`, restore constraints; step rejection or retry only if Task 0 records one in the oracle, ported exactly, else none; log line `write_opt_line`; convergence D6.
  - `lst_maximum(evaluator, reactant, product; npoints = 10) -> (mol, E, index)`: evaluates 07a's `interpolate_images` band, returns the highest interior point (the oracle's `find_lst_maximum`, per the Task 0 record; `npoints` the oracle's value).
- Test models in `GeometryModels` (each with an analytic Hessian method `hessian(model, mol)`, checked against `fd_reference`): `QuarticSaddle{T}(K, u, c, X0)`: `E = ½ ζᵀKζ + c (uᵀζ)⁴`, `ζ = vec(X − X0)`, `K` with one negative eigenvalue `k_u` on `u` and zero rigid-motion block; saddle at `X0`, minima at `ζ = ±√(−k_u/(4c)) u`. `IndexTwo{T}`: the same with two negative eigenvalues. `Fixtures.h3_ts_guess()`: the climbing image of `captured/h3_neb_sto3g.neb.xyz` (Å, source in a comment).

- [x] **Step 0: Evaluation form:** per step one evaluation, the eigendecomposition of `C Cᵀ` (`O(n³)`) and of `H_z` (`O(n³)`); bytes at benzene and 100 atoms.
- [x] **Step 1: Failing tests:**
  - `"models: hessians"`: `QuarticSaddle`, `IndexTwo` analytic Hessians within `fd_reference` (δ stated with its operation count). Per-push.
  - `"saddle: quartic"`: from `X0 + 0.2 u + 0.05 w` (`w` a positive mode), converges to `X0` within `grad_tol / |k_u|`, one negative eigenvalue, both `hessian = :exact` (the model's Hessian) and `:model`; for the `:model` arm `u` is the lowest non-rigid eigenvector of the simplified Lindh model at `X0`, so the model's followed mode is the saddle's. Float64 and Float32. Per-push.
  - `"saddle: index threshold"`: `τ` (D6) measured on the H3 exact Hessian and a frozen-atom model, written into the code with its measurement (`:checks` part needs [08 T11]).
  - `"saddle: start at a minimum"` (Review Focus 1), `"saddle: from index two"` (Review Focus 2), `"saddle: linear model"` (Review Focus 3: a collinear 3-atom `QuarticSaddle`; 5 rigid motions). Per-push.
  - `"saddle: constraints"`: `QuarticSaddle` on 4 atoms with one bond held: the constraint to 1e-6 at convergence; a frozen atom held to 1e-7 bohr (07a's bounds). Per-push.
  - `"saddle: failures"`, `"saddle: generic"` (Review Focus 5). Per-push.
  - `"lst maximum: model"`: on `QuarticSaddle` with endpoints at its two minima, the returned index is the middle point. Per-push.
  - `"saddle: h3 model hessian"` (`:checks`): H3 UHF/STO-3G doublet from `Fixtures.h3_ts_guess()` displaced asymmetrically (`d12 − d23 = 0.1` bohr), `hessian = :model`. The simplified Lindh model has zero bend stiffness at a collinear geometry (its lowest non-rigid modes are the degenerate bends, 0.05) and stays positive definite, so the run is expected not to reach an index-one point: the item asserts the run ends without NaN and records `reason`, steps and `|d12 − d23|`; the outcome is a finding and a `parity.md` row (the oracle's TS search on its model Hessian), not a loosened item.
  - `"saddle: h3 exact hessian"` (`:checks`) [08 T11]: from the same displaced start with `hessian = :exact` and `m -> Vibrations.hessian(ev, m).hessian`: converged, `|d12 − d23| < 1e-3` bohr, collinear, energy above both NEB endpoint energies of `h3_neb_sto3g`; `Vibrations.analyze` of the final exact Hessian gives exactly one imaginary frequency and `3N − 5 = 4` modes.
  - `"saddle: oracle"`: against `h3_ts_sto3g` (O1); skips with the key named until it exists.
  - Allocation item for `_reduced_eigen!` (`:checks`).
- [x] **Step 2–3:** Run (FAIL), implement, run (PASS). StrictModeTest: `saddle_point` on `QuarticSaddle{Float64}` and `{Float32}` and on the input evaluator (Float64), `lst_maximum`, `SaddleResult` in the workload and `test_signatures` item `"saddle: signatures"`. Mutations: the followed-mode overlap choice, the index check of D6, the rank cutoff of D3, the `√m` scaling of the rigid motions.
- [x] **Step 4: Task gate**; commit `Add the transition-state search`.

**SCF cold-start record (separate defect, not fixed here).** Cause stated by the coordinator, not measured here: the SCF stabilizer raises the damping to 0.9 and never lowers it (step 12 Task 7 fixes it). H3 UHF/STO-3G, `SCFOptions`: `max_iterations = 50`, `energy_tol = 1e-6`, `commutator_tol = density_tol = 1e-5`, `diis = :cdiis` (subspace 6, start (3, 2)), `damping = level_shift = 0`, `auto_stabilize = true`, `newton_below = 1e-2`. A cold call is `SCFState(UnrestrictedReference(), …)` with the default guess (`GWHGuess`, `GWH_K = 1.75`) and `resume_scf`. The warm calls of the same runs took 3–13 iterations. Measured on the model-Hessian runs of the round-1 code, where the no-gradient mode was climbed (51 calls each, oracle start and `d12 − d23 = 0.1` bohr start): cold SCF failed (`not converged after 50 iterations`) at 2 and 23 of the 51 geometries. The failing geometries are the strongly bent ones, middle atom 2.5–4 bohr off the axis, for example columns (bohr) `[1.9005 −3.8009 1.9005; 0 0 0; −0.13 2.7 5.53]` (oracle-start call 20, ‖[F,P]‖ = 0.0111 at iteration 50) and `[0.2334 −0.4956 0.2622; −1.5086 3.2039 −1.6952; 0.0537 2.5743 5.522]` (displaced-start call 16, 0.0215), `[0.2829 −0.6053 0.3224; −1.8289 3.9134 −2.0845; −0.0235 2.5078 5.6657]` (call 27, 0.153). At iteration 50 the commutators of the 25 cases lie between 0.01 and 0.16 and the energies are still 0.01–0.12 Ha above the converged one, falling by 1e-3 to 1e-2 Ha per iteration: a slow decrease, not an oscillation (1–6 sign changes of `ΔE` in the last 39 iterations; the commutator at iterations 10, 20, …, 50 of the displaced-start call 26 is 0.091, 0.271, 0.299, 0.243, 0.095, so it rises before it falls). The same geometries reached by warm restarts converged in 3–8 iterations. With the ruling of 2026-12-22 (no step along a zero-gradient mode under `:model`) the same two runs make 10 and 30 calls, all of which converge cold in 3–13 iterations; one geometry of the old path (call 20) converges cold in 38 iterations.


Task 2: complete (2026-12-22; ebec92cd, 1f5a749a, f6390998, and the exact-Hessian items, a99d739e). D9 (a) and (b) hold: the exact Hessian at the capture's end point has the reduced eigenvalues −0.351237, 0.071785 (twice), 0.249032, and the `:exact` search converges in 9 steps from both starts, 4.79e-7 Ha below the capture. Step 0: bytes in `docs/src/geometry.md` (114 976 at benzene, 7.29 MB at 100 atoms). `τ_F` is the optimizer's `grad_tol` (D6). `hessian = :model` from the oracle start reaches the oracle saddle (ΔE −6.8e-8 Ha) in 9 steps against 19 and returns `:wrong_index` (index 0 of the Bofill model): not comparable (D9).

### Task 3: Intrinsic reaction coordinate

**Needs:** Task 2. `"irc: h3"` needs `"saddle: h3 exact hessian"`'s geometry, so [08 T11].

**Files:** Create `src/geometry/irc.jl`, `test/geometry_irc_tests.jl`.

**Interfaces (Produces):**
- `IRCWorkspace{T}(natom)`; `irc_step!(X, ws, G, sqrtm, s) -> X`: one mass-weighted steepest-descent Euler step of length `s` (amu^½ bohr): `q = M^{-1/2} vec(G)`, `X ← X − s M^{-1/2} q/‖q‖` (S4).
- `IRCResult{T}`: `s::Vector{T}`, `energies::Vector{T}`, `geometries::Vector{Matrix{T}}` (bohr), `ts_index::Int`, `reasons::NTuple{2,Symbol}` (per branch: `:gradient`, `:energy_rise`, `:max_points`) (D8).
- `irc(evaluator, hessian_evaluator, ts; step = 0.10, max_points = 30, direction = :both, hessian = :exact, grad_tol = 5e-4) -> IRCResult{T}`: the transition vector `v` from `_reduced_eigen!` of the Hessian with `m` the atomic masses (`:model`: the simplified Lindh model, the oracle's); first step `±s M^{-1/2} v`; then `irc_step!` until D7's stop. `direction ∈ (:both, :forward, :backward)` (the input's `IRCDirection` maps onto it); other values throw `geometry:`.
- `write_irc_xyz(io, r, mol)` (Å, one frame per point) and `write_irc_csv(io, r)` (the oracle's header and columns, Task 0).

- [x] **Step 0: Evaluation form:** one evaluation per point, one Hessian at the start; bytes per point stored.
- [x] **Step 1: Failing tests:**
  - `"irc: quartic"`: from the `QuarticSaddle` saddle with unit masses and `√(−k_u/(4c))` an integer multiple of `step` (the path stays on `u`), both branches end within `step` of the analytic minima `±√(−k_u/(4c)) u`, `s` increments of `step` to `8 eps`, energies decreasing from the TS on both sides up to the final point of each branch (the only point the stop rule of D7 lets rise). Float64 and Float32. Per-push.
  - `"irc: mass weighting"`: a model molecule with unequal `atom.mass`: each step's mass-weighted length equals `step` to `8 eps`, and the Cartesian direction is `M^{-1/2}`-scaled. Per-push.
  - `"irc: energy-rise stop"`: a model whose path turns uphill stops with `:energy_rise` at the first point `n ≥ 3` with `E_n − E_{n−1} > 0.1/HARTREE_TO_KCAL`; a second case where point 2 rises above point 1 by more than that does not stop. Mutations: previous point → two back, the guard `n ≥ 3` → `n ≥ 2` (ruling of the Fable advisor, 2026-12-21). Per-push.
  - `"irc: bad start"` (Review Focus 4), `"irc: generic"`, `"irc: files"` (xyz read back in Å; CSV header byte-equal to the oracle's per Task 0). Per-push.
  - `"irc: h3"` (`:checks`) [08 T11]: from the saddle of `"saddle: h3 exact hessian"`: ≥ 2 points each direction, energies decreasing monotonically (spec), both branches lengthen one H–H distance.
  - `"irc: oracle"`: against `h3_irc_sto3g` (O1); skips until it exists.
  - `"irc_step!: allocation-free"` (`:checks`).
- [x] **Step 2–3:** Run (FAIL), implement, run (PASS). StrictModeTest: `irc`, `irc_step!`, `IRCResult`, the writers in the workload; `test_signatures` item `"irc: signatures"`. Mutations: the mass weighting (`M^{-1/2}` → `M^{-1}`), the energy-rise comparison index, the first-step sign.
- [x] **Step 4: Task gate**; commit `Add the intrinsic reaction coordinate`.

Task 3: complete (2026-12-22; 4df291a5, and `"irc: h3"`, which runs at a step of 0.02: the energy zigzags at the default 0.1, at 0.05, and at 0.02 beyond the item's 40 points, `parity.md` row "the IRC step length"). Step 0: one evaluation per point, one Hessian at the start, `8(3N + 3)` bytes stored per point. Second branch re-evaluates the saddle (fresh evaluator through `branch_evaluator`) and stops if its energy differs; transition-vector sign tie at a relative 1e-4; `IRCResult` carries the transition-state eigenvalues.

### Task 4: Input path for `run_mode ts` and `run_mode irc`

**Needs:** Tasks 2, 3; [08 T11] (`Vibrations.hessian(ev::Evaluator, mol)` with UHF).

**Files:** Create `src/vibrations/ts_input.jl`, `test/vibrations_ts_input_tests.jl`; modify `src/vibrations/Vibrations.jl`, `docs/src/geometry.md`, `docs/src/parity.md`, `docs/src/api.md`.

**Interfaces (Produces):** `ts_from_input(path; output) -> SaddleResult` and `irc_from_input(path; output) -> IRCResult`: parse through `Input.parse_input` (already reads `TransitionState`, `IRC`, `irc_step_size`, `irc_max_points`, `irc_direction`, `product_geometry`); build step 06's `Evaluator`; the Hessian evaluator `m -> hessian(ev, m).hessian`; `lst_maximum` first when the oracle's TS runner does so (Task 0); write the `[OPT]` lines, the trajectory, and for IRC the oracle's xyz and CSV file names (Task 0). Other run modes throw `vibrations:`. In a solvent only `hessian = :model` runs; the exact Hessian in a solvent is step 11's Task 8.

- [x] **Step 1: Failing tests:** `"ts and irc from input: h3"` (`:checks`): the H3 inputs give the Task 2/3 results `==` the library calls; files read back. `"ts and irc from input: refusals"` (per push). The StrictMode scan of `Vibrations` judges both entry points.
- [x] **Step 2–3:** Run (FAIL), implement, run (PASS); `parity.md` rows for every deviation recorded in Task 0 (exact Hessian, constraints in TS, mode following, masses, rigid-motion projection).
- [x] **Step 4: Task gate**; commit `Add the TS and IRC input path`.

Task 4: complete (2026-12-22; 5c6df6bb). An input reaches the exact Hessian with Hartree–Fock only: `Vibrations.hessian` does not take the Kohn–Sham words an input builds, and refuses them (step 08).

### Task 5: Speed cells

**Needs:** Tasks 2–4. A verdict needs O1.

- [x] **Step 1:** QE arms in `bench/oracle_gate.jl`: `ts_total` (H3 UHF/STO-3G, `:model` and `:exact`, peak memory), `irc_total` (H3). Each arm proved by `test_signatures` before timing.
- [x] **Step 2:** If O1 has supplied the cells: time on neuromancer (`xcjob submit --timing`, clock locked through `~/bin/pureblas-cpufreq`, lock checked before and after), 1 and 4 threads, oracle arm from the cache; every gated cell (D9, O3) above 1, else stop and decompose (the Hessian, the eigendecompositions, the SCFs and their counts against the oracle's step count). If O1 is unanswered: QE-only medians reported in `docs/src/geometry.md` as "no oracle cell", and the gate stays open.
- [x] **Step 3:** Table and raw samples (`bench/results/oracle_gate_ts_<date>.json`); commit `Record the TS and IRC timings`.

Task 5: complete (2026-12-22). Speed-ups at 1 and 4 threads: `ts_total` `:exact` 37.5 and 13.7; `irc_total` `:exact` 3.68 and 1.54 over the whole path (45 evaluations against 7) and 26.1 and 10.9 per evaluation; no stop. Decomposing the path showed that an `Evaluator` parsed its basis file at every call; it reads the file once now, which also raised the H₂ and H₃ cells of 07a and step 12.

### Task 6: Step completion gate (07 = 07a + 07b)

- [x] **Step 1:** Every task complete; one full per-push suite on the Mac (`xcjob`, `--check-bounds=yes`); per-push CI green, Documentation green, runic clean; the mutation runner once over this step's entries.
- [x] **Step 2:** One review against spec 07 (07b part), PLAN.md and this plan; commit `Complete QuantumEngine step 07`.
- [x] **Step 3: Report:** the H3 results with their tolerances, the speed table or O1's state, the `parity.md` rows, the sources record.

Task 6: complete (2026-12-22). The per-push suite passes on the Mac with coverage (4432 pass, 2 broken by mark) and in CI (run 51057147117, "Coverage (QuantumEngine)" green), the manual builds in CI (run 51058013267), runic is clean, and the review against spec 07 found no blocking gap. Results:

- H3 UHF/STO-3G saddle, `hessian = :exact`: 9 steps from the symmetric and from the displaced start, collinear, `|d12 − d23|` below 1e-3 bohr, one imaginary frequency of 4 modes, 4.79e-7 Ha below the capture (bound 1e-6).
- IRC from it: the energy falls over the 40 points per side of the item at a step of 0.02. The spec's monotone decrease does not hold at the default step 0.1 (first rise at point 15) with the oracle's Euler rule; `parity.md` row "the IRC step length".
- Speed: every gated cell above 1 (Task 5).
- The items `"prfo: signatures"`, `"saddle: signatures"` and `"irc: signatures"` of Tasks 1–3 do not exist: the StrictMode scan of the module judges those functions, in Float64 and Float32, through the workload.
- After the step (2026-12-22): `irc` follows the local quadratic model by default (the user's decision), with the oracle's Euler rule as `rule = :euler`; small Hartree–Fock work takes one worker; the exact and the density-fitted two-electron gradients run on workers.
- Open outside the step: the Kohn–Sham Hessian for an input (step 08), and `load_checkpoint` in the jobs of an input file other than the energy and the gradient (optimization, band, transition state, reaction path, frequencies, dynamics), which throw for it.

---

## Sources (checked 2026-12-21)

- **S1. P-RFO equations** — Banerjee, Adams, Simons, Shepard 1985 (O2: scan, not read) and Baker 1986 (O2: paywalled). Read: Q-Chem manual §"Eigenvector-Following" (manual.q-chem.com/5.1/sect-ef.html), Eqs. (A.10)–(A.13): the two bordered eigenproblems (A.11) for the maximized mode and (A.12) for the minimized modes, `λ_p` the highest root of (A.11), positive, `λ_n` the lowest root of (A.12), negative, both tending to zero at convergence. The closed form `λ_p = (b₁ + √(b₁² + 4F₁²))/2` follows from the 2 × 2 (A.11) (`λ² − b₁λ − F₁² = 0`). The manual's (A.13) prints the minimized-mode sum as `− Σ −F_i/(b_i − λ_n) u_i`, whose Newton limit (`λ_n → 0`) is `+F_i/b_i`, an uphill step; the step used here is `−F_i/(b_i − λ_n)`, and `"prfo: closed form"` tests that limit.
- **S2. Mode following by maximum overlap** — Baker 1986 (O2); read in the Q-Chem manual, same section.
- **S3. Bofill update** — Bofill 1994 (O2: paywalled; bibliographic data confirmed). Read: the formula `H + φ ΔH_SR1 + (1 − φ) ΔH_PSB`, `φ = (ξᵀs)²/((ξᵀξ)(sᵀs))`, `ξ = y − Hs`, in pysisyphus's documentation source `optimizers/hessian_updates.py` (`bofill_update`, citing Bofill 1998, doi:10.1002/(SICI)1096-987X(199802)19:3<349::AID-JCC8>3.0.CO;2-T), and its inverse-Hessian counterpart in Levi et al., arXiv:2006.15922, the equations labeled `eq:Bofill1` and `eq:Bofill2` in its LaTeX source (weight `1 − φ` on the Powell term), which agree. Task 0 records which form the oracle uses.
- **S4. IRC** — Fukui 1981 (O2: paywalled; bibliographic data confirmed): the IRC is the steepest-descent path in mass-weighted Cartesians from the saddle. Constants: `s` in amu^½ bohr with `atom.mass` in amu (08 D6); 0.1 kcal/mol → Ha by `Units.HARTREE_TO_KCAL = 627.5094740631` (`src/units/Units.jl:21`). Step 0.10, 30 points, `grad_tol` 5e-4 and the energy-rise rule are the oracle's (spec 07 "IRC"; Task 0 records lines).
- **S5. Trust radius** — the oracle's constants (spec 07 "TS": 0.1, halve below 0.25 or above 2, double to ≤ 0.3); no outside source is cited for them; Task 0 records lines.
