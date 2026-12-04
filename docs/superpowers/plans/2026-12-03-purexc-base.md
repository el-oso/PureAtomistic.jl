# PureXC base for the GGA-hybrids and meta-GGA plans Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Land, once and on `purexc-blyp`, the work both new PureXC plans (`2026-12-03-purexc-gga-hybrids.md`, `2026-12-03-purexc-mgga-base.md`) depend on, in the order of coordinator ruling (2) of 2026-12-03: the room-1 specs merged with their amendments; a speed bench that runs on the Linux x86 speed host, gates Float32 cells, has a rustxc arm and one composite convention; PureXC with zero `@strict_exempt`; and the speed strategy of `2026-12-03-purexc-speed-strategy.md` in its ruled order (a), (c), (d), (e), (f), (g): bench per-pass split and vector-width check, one pass over the points, a per-point context with one cube root per channel, single forms on the default path, the two cells without a measured route, and fusion or lane-valued coefficients only if cells are still below target.

**Architecture:** No new functional. The bench (`PureXC/bench/libxc_speed.jl`) becomes portable (macOS and Linux), is driven on the speed host by a remote script, times a third arm (rustxc, called through Libxc's public C signatures), and gates every cell with the user's speed targets. The point loop (`PureXC/src/array.jl`) validates, flags raised points and evaluates in one pass (Task 5); functionals take a per-point context with one `fast_invcbrt` per channel (Task 6); every task gates its own cells against the speed targets before it commits.

**Tech Stack:** Julia 1.13 (the only version run on the AVX-512 speed host: Julia 1.12 miscompiles long straight-line Float32 code there); PureTaylor, StrictMode, TypeContracts; Chairmarks and Libxc.jl (Libxc 7.0.0) in `PureXC/bench/` only; rustxc as a coordinator-built shared library reached by `ccall` through Libxc's public C signatures, in `PureXC/bench/` only; bash and ssh for the remote script.

**Spec and rulings:** the design `docs/superpowers/specs/2026-11-20-xc-functionals-design.md`; the triage `docs/superpowers/plans/2026-12-03-purexc-plans-triage.md` (sections 1, 2.0, 3 and 4); the coordinator's rulings 1–5 of 2026-12-03 on that triage, the user mandates of 2026-12-03 (S5 replaced; speed by design; the speed targets) and the rulings recorded in the PureXC SDD ledger.

**Base:** `purexc-blyp` after its Tasks 7–9 (speed gate, gates, docs). Every task commits to `purexc-blyp`; both new plans branch from the head this plan leaves.

**Out of this plan:** any new functional; the meta-GGA point layer (meta-GGA plan Task 2a); the GGA plan's pt2 field; QuantumEngine.

## Decisions

| # | Question | Default (the coordinator confirms or overrides before the task) | Why |
|---|---|---|---|
| D-B1 | Composite reference arm | Ruled (coordinator ruling 1): a composite's Libxc and rustxc arm is its component calls with PureXC's Float64 weights, timed including the weighted sum; `pbe()` changes to it here | one convention for every composite |
| D-B2 | `b3lyp()`'s reference arm | Keeps the native `hyb_gga_xc_b3lyp` id in both arms (its outputs are the semilocal part, as PureXC's, and one native call is the harder reference). Alternative: component calls under D-B1. **For the coordinator**: ruling 1 says "everywhere" and names `pbe()`, the meta-GGA and double-hybrid composites, not `b3lyp()` | ruling 1's literal scope is unclear for a composite that has a native id |
| D-B3 | Withdrawn | The composite-layer task and its (1, 0) layer cell are replaced by Tasks 5 and 9; composite cells (`pbe()`, `b3lyp()`) are ordinary gated cells, and the fused kernel (Task 9) is decided on them by measurement | coordinator ruling (3) of 2026-12-03 on the speed strategy |
| D-B4 | Withdrawn | No reduced-variable facility or inline-limit change is built here (the prototype task is replaced); the context and one-pass interface of Tasks 5 and 6 are what the new plans start from | coordinator ruling (3) |
| D-R1 | Withdrawn (reduced-variable outputs) | Not part of this plan; the GGA plan's P86 and the meta-GGA plan keep their own maps unless the coordinator reopens it | coordinator ruling (3) |
| D-R2 | Withdrawn (PureTaylor `_INLINE_MAX`) | Not part of this plan; stays 21 | coordinator ruling (3) |

## Global Constraints

- **Two rooms.**
  - Implementers and reviewers are in room 2. Dispatch with `PureXC/specs/prompts/implementer.md` and `reviewer.md`. Room 1 owns the spec amendments of Task 1.
  - No one opens Libxc's C or Maple source, any file under the package directories of `Libxc` or `Libxc_jll`, any page showing Libxc source, or any rustxc source (boleklolek/rustxc or any `rustxc` checkout). Libxc is reached only through `Libxc.Functional`, `Libxc.evaluate`, `Libxc.evaluate!`. rustxc is reached only through the C entry points of Libxc's public interface on the library the coordinator built; the coordinator supplies those declarations (names, argument and return types) in the brief, so the implementer opens no Libxc or rustxc file to obtain them.
  - Libxc.jl appears only in `PureXC/test/libxc/` and `PureXC/bench/`; rustxc only in `PureXC/bench/`, by a library path from the environment, never as a dependency.
  - A question a spec leaves open goes to the coordinator and from there to room 1, never answered from Libxc or rustxc.
- **Dependencies.** No Python in any form. No `_jll` or `Artifacts.toml` in the core closure. PureXC `[deps]` stay PureTaylor, StrictMode, TypeContracts; PureTaylor gains none. The bench environment gains no package beyond what it has (Libxc.jl, Chairmarks and their closure); a new one is a stop.
- **StrictMode (user, 2026-11-28).** After Task 3, zero `@strict_exempt` in PureXC; the module ends with `@strict_policy (:typestable, :noboxing)` then `@strict_policy :noalloc only = r"!$"`. A finding is fixed, never exempted.
- **Accuracy.** No accuracy test of the base changes its oracle, bound or assertion (S2). A change to the point loop, the context or the composite layer keeps every output of every shipped functional and composite within its existing bound; where the change alters rounding (Task 9's one-series sum, if built), each `==` test of a composite is either still exact by construction or is shown to be a kind (b) comparison already; a `==` that the new rounding breaks is a finding to fix in the form, not to loosen.
- **Speed targets (user, 2026-12-03).** Every timed cell: speed-up ≥ 2.0 against Libxc and ≥ 1.05 against rustxc, both gates (a cell below either is a stop in its task); 2.0 against rustxc is the goal, reported per cell. "Meets the speed targets" below means exactly this, on the cell's minimum speed-up over the kept interleaved rounds, on both machines.
- **Speed measurement.** Interleaved rounds (the arm order alternates; a discarded round is re-run in its own order), one thread per child, on the Linux x86 speed host (clock lock verified before and after each window) and on the Mac (which drifts run over run: only interleaved rounds count). Bench windows on one machine are serialized through the coordinator. A Float32 cell is gated like a Float64 cell; its reference is the reference library's Float64 time on the same points.
- **Speed by design (user mandate, stated early and repeated 2026-12-03).** Speed is part of the algorithm, not a later task. Every task that adds or changes computing code: (1) states, before coding, the evaluation form it chooses for speed (operation count, shared subexpressions, branch-free hot paths, what the composite or caller layer adds per point) and the reference cells it must beat; (2) measures those cells (interleaved, against Libxc and rustxc) before it commits; (3) commits only when every one of its own cells, Float64 and Float32, meets the speed targets (>= 2.0 against Libxc, >= 1.05 against rustxc), with the table in the commit body. A cell below a target is a stop in that task. Every change to shared hot code (`composite.jl`, `driver.jl`, `array.jl`, `validate.jl`, `thresholds.jl`, PureTaylor) carries an interleaved A/B of all existing cells against the task's base; a cell slower than at the base is a stop.
- **Speed strategy rulings (coordinator, 2026-12-03; strategy `2026-12-03-purexc-speed-strategy.md`).** (1) One pass: validation and raised flags fold into the point loop; on an invalid input the call still throws (fail-fast) and the output arrays' contents are unspecified, stated in the docstrings of `xc_evaluate!` and every function that fills output arrays. (2) A single form on the default path only where every existing test bound holds unchanged; no bound is raised to make room. (3) Order: Tasks 4 to 9 are the strategy's (a), (c), (d), (e), (f), (g). (4) SME is not used for XC; NEON is the Apple path, AVX through normal vectorization on x86. New GGA and meta-GGA functionals are written against the context and one-pass interface from the start. Every task of 4 to 9 keeps derivatives by forward-mode AD through PureTaylor, generic number types (Float32, Float64, BigFloat, Taylor), every accuracy bound, zero StrictMode exemptions, no fast-math, and adds no `@inbounds` without a measured end-to-end need (the default is none; the test suite runs with `--check-bounds=yes`). Task 4 reports cells below a target and does not stop on them; Task 5's stop is a cell slower than its base; Tasks 6 to 9 gate their own cells at the targets.
- **Standing rulings S1–S6** (coordinator, 2026-12-02; S5 replaced by the user mandate of 2026-12-03), binding every task and fix round; apply instead of stopping and record each use in the report:
  - S1. A locator mismatch (file placement, a renamed constant or table, a symbol that moved) is not a stop. Follow the repository and note it in the report.
  - S2. Options that add an exemption, raise or loosen a bound, relabel a failing entry, or remove an assertion are rejected in advance. If another option fixes the cause inside the task's files without changing a signature the spec states, take it and report DONE_WITH_CONCERNS.
  - S3. Error from a formula's own evaluation (cancellation, overflow of an intermediate, underflowing seed): fix the formula, re-measure, set the bound from the new maximum and never above the old one (user decision 4, 2026-11-25).
  - S4. Exact zero by symmetry: fix the cause so the value is exactly zero and assert `==`. A bound that is vacuous: throw (fail-fast) with a tested message.
  - S5 (user mandate, 2026-12-03, with the speed targets). Faster than the Rust and C references (the oracle, Libxc, rustxc) on every timed cell, by the speed targets. A cell below a target is a stop in every task, never handed on; no change may land that makes a timed cell slower, and no accuracy fix may trade speed below a target: find a form that is both accurate and fast enough, or stop with the profile.
  - S6. Mutations inside a task: the entries whose target lines the task changed, plus its new entries. The full runner runs once, in Task 7.
  - Stops that remain: a public signature or documented behavior in the spec must change; a new dependency; two user rules conflict (accuracy against speed in the same cell); clean room; a cell below a speed target (S5).
- **Indexing.** Generic indexing; no new `@inbounds`.
- **Runs.** `--check-bounds=yes` for tests. Long jobs (Libxc suite, exhaustive tier, mutation runs, mutation and bench runs) run in a 12 GB memory scope with a 6 GB heap hint and at most 4 threads.
- **Comments and records.** Present-tense comments, no plan or task labels, no machine names, addresses or local paths in tracked files: the speed host's ssh target, its checkout directory, its expected clock and the rustxc library path come from environment variables (`PUREXC_SPEED_HOST`, `PUREXC_SPEED_DIR`, `PUREXC_SPEED_MHZ`, `PUREXC_RUSTXC_LIB`), whose values the coordinator keeps in the git-ignored SDD ledger; records name the hardware class only. `runic -i PureXC` before each commit. Subject ≤ 72 characters; trailers `Assisted-by: Claude <model> <noreply@anthropic.com>` and `Claude-Session: <url>`. After the whole-branch review, push to `main` and watch every CI job.

## Review Focus

1. **The bench measures what it says.** The remote run uses the same interleaving, calibration and discard rules as the local run; the clock check before and after a window discards the window when the clock moved; the rustxc arm passes the same points and fills the same orders as the Libxc arm; "not available" is reported only where the library's own initialization or capability query says so, never on an evaluation error (an error is a stop).
2. **Float32 cells gate** with the speed targets against the reference's Float64 time on the same points; the JSON gate text says so; the FAIL marker is printed for a Float32 cell below a target.
3. **One composite convention** (D-B1): the `pbe()` arm and every later composite arm is component calls with PureXC's Float64 weights plus the weighted sum, timed together; `b3lyp()` as D-B2 rules.
4. **One pass** (Task 5): for every shipped functional and composite, the folded loop throws exactly where `_check_inputs` does, with the same message; the folded flag agrees with `_check_inputs` on every input of the array suite; valid-input outputs are `==` to the base; the docstrings state that outputs are unspecified after a throw.
5. **One context** (Task 6): one `fast_invcbrt` per channel; powers by series products; the overflow case goes down the flagged path with its scan tests re-run; no existing bound changed (Task 7: no bound raised, and a candidate that needs one is dropped).
6. **Speed numbers are measurements** (Tasks 4 to 9): interleaved on both machines, every cell against Libxc and rustxc at 2.0 and 1.05 before its commit, an A/B of every existing cell, and every claim against the current form on the same points; Tasks 8 and 9 decided by profile and measurement, and Task 9 parts recorded "not needed" when no cell requires them.
7. **No machine names, addresses or local paths** in any tracked file or commit.

---

### Task 0: Preconditions and the record of what B3LYP Task 7 left

**Files:** none edited.

- [ ] **Step 1:** Confirm `purexc-blyp` Tasks 7–9 have landed: the six B3LYP Float64 cells and the VWN-RPA polarized order-0 Float64 cell (the user mandate's open stops) are above 1 against Libxc in BLYP Task 7's record (the mandate's condition when that task ran; Task 2 re-measures every cell against the speed targets); `git status` shows no modified tracked files. Otherwise stop and report.
- [ ] **Step 2:** Record, for Tasks 5 and 9, which composite-layer items the base already has. At ddcd174 `_term_sum` forms `_weighted` (scale) then `_sum` (add) as two passes, `_check_terms` validates every term in full (signs, finiteness, the σ_αβ bound with its two square roots per GGA term), and an LDA term in a GGA sum is expanded to a zero-filled GGA tuple (`_lda_in_gga`); 58268e2 added the inline hint to the generated sums only. Re-read `composite.jl` at the base and list each of the items (validate once, one-pass sum, LDA term without zero fill) as present or absent; Task 5 folds validation into the point loop and Task 9 decides the one-pass sum by measurement.
- [ ] **Step 3:** The coordinator rules D-B2 and records them in the ledger with the speed host's environment values.

### Task 1: Specs merged with the room-1 amendments

**Files:** `PureXC/specs/**` (cherry-picked and amended); no code.

- [ ] **Step 1:** Cherry-pick 3af482d of `purexc-trackb-specs` (24 new files, 6 lines of `gga_c_pbe.md`) and room 1's amendment commit(s) onto the base. `purexc-blyp` changed only `lda_c_pw_mod.md` under `specs/`; resolve any conflict in favor of the amended text and report it. Confirm `git diff --stat` touches only `PureXC/specs/`.
- [ ] **Step 2: The amendments of ruling (2) are present** (the coordinator checks each; a missing one is a stop, since this plan does not write spec facts):
  - a Float32 section in `lda_c_pz.md`, `mgga_x_tpss.md`, `mgga_c_tpss.md`, `mgga_x_scan.md`, `mgga_c_scan.md`, including the Float32 rule for SCAN's X_f = X_g = 200 cutoffs where q exceeds `fast_exp`'s Float32 domain, and the Float32 ranges of the τ floor, the cap 8nτ and the σ floor;
  - order-2 reference values in §9 of the four meta-GGA specs;
  - the P86 large-Φ form replacing the "no rearrangement is needed" Limits sentence of `gga_c_p86.md`, with a measured point inside the window and its BigFloat values;
  - the mPW91 large-p rule in `gga_x_mpw91.md` (a form, or the measured limit it intends);
  - the TPSS-c rule for points within rounding of the switch ε_σ = ε_c^PBE in `mgga_c_tpss.md`.
- [ ] **Step 3: The triage's further room-1 questions** (not in ruling (2)): record for each whether the amendment answers it: the TPSS-c 1 − z form or comparison scale at the one-electron point; the TPSS-x parameter domain (measured or narrowed); the P86 bullet that places v2rho2_ββ = 1.753978797021134e9 under σ = (1e-2, 0, 0) instead of (1e-4, 0, 0). An unanswered one stays with the owning task of the new plans, which routes it through the coordinator.
- [ ] **Step 4: Final review** (coordinator, before the commit): Fable's final review of every amended section and of `lda_c_pz.md` §1–3, 8, 9 (not reviewed before); the sentences marked "read in Libxc's source" (`mgga_x_tpss` §7, `mgga_c_tpss` §7, `mgga_x_scan` §7, `gga_c_p86` §2, `lda_c_pz` §8) are judged to state facts, not Libxc code structure; the hybrid specs' citations of the quantum_engine program are confirmed to have been read at the pinned be9ed6b (the program uses rustxc from 7e8013b on).
- [ ] **Step 5: Commit** `Add the room-1 specs for the remaining program functionals` with the amendment list in the body.

### Task 2: Bench precursor

**Files:** Modify `PureXC/bench/libxc_speed.jl`; create `PureXC/bench/rustxc.jl` (the rustxc arm: library handle, initialization, evaluation, capability probe) and `PureXC/bench/remote_speed.sh`; the per-machine records under `PureXC/bench/results/` (`libxc_speed_mac.json` and one for the Linux x86 host); `AGENTS.md` (the speed line); `PureXC/bench/Project.toml` only if a standard library is needed.

**Interfaces:**
- `libxc_speed.jl` runs on macOS and Linux: swap usage and CPU brand are read per OS (`sysctl` on macOS; `/proc/meminfo` SwapTotal − SwapFree and `/proc/cpuinfo` "model name" on Linux); any other OS throws.
- Three arms per round (PureXC, Libxc, rustxc), the arm order rotated from kept round to kept round so that each arm runs first equally often; calibration and discard rules unchanged.
- rustxc arm: the library at `ENV["PUREXC_RUSTXC_LIB"]` opened with `Libdl.dlopen`; a functional handle allocated and initialized through the public entry points the coordinator supplies (allocation, initialization with id and spin count, evaluation per family filling the orders 0 to k, end and free); a probe that reports, per Libxc id and order, "available" or "not available" from the initialization result and the public capability query only. If `PUREXC_RUSTXC_LIB` is unset the arm is reported "not configured" and the run is not a gate run.
- One composite convention (D-B1): `pbe()`'s Libxc and rustxc arms are `gga_x_pbe` and `gga_c_pbe` called with PureXC's Float64 weights and summed into one output set, timed together; a helper builds such an arm from an `XC`'s terms and weights, for the new plans' composites. `b3lyp()` per D-B2.
- Gate: every cell, Float64 and Float32: minimum speed-up ≥ 2.0 against Libxc and ≥ 1.05 against rustxc; the rustxc goal of 2.0 is reported per cell; a "not available" rustxc cell gates nothing. The JSON `gate` text states exactly this; `summarize` marks `gated = true` for every cell; the printed table marks FAIL per reference.
- `remote_speed.sh`: given a commit, copies that commit's tree to `$PUREXC_SPEED_DIR` on `$PUREXC_SPEED_HOST` (by `git archive` over ssh, so the host builds exactly the committed tree), checks that the host's Julia is 1.13, reads the CPU clock before the window, runs the bench there under a 12 GB memory scope with one thread per child, reads the clock after, and copies the JSON record back. A clock that differs from `$PUREXC_SPEED_MHZ` by more than 1 % (a constant of the script) before or after marks the record invalid. The script names no host, address or path itself.

- [ ] **Step 0: Evaluation form** (written): what the third arm and the rotation add to a round's wall time, and the expected number of cells (existing cells × three arms); the projected wall time of a full run on each machine.
- [ ] **Step 1: Tests** (bench self-checks, run with a small POINTS): the rustxc arm's outputs at three points of `lda_x`, `pbe_x` and `pbe_c` agree with Libxc's within 1e-6 relative (a black-box check of the arm's wiring, not a gate on rustxc); the probe reports a known-absent id as "not available"; the composite arm of `pbe()` equals the sum of the two Libxc calls with weights (1, 1) `==`; the remote script refuses to run with any of its environment variables unset, with a message naming it.
- [ ] **Step 2: Implement.**
- [ ] **Step 3: Run** the full bench on both machines (speed host through the remote script, then the Mac), every existing cell (LDA, PBE, BLYP families, `pbe()`, `b3lyp()`), Float64 and Float32, three arms, with the rustxc pinned commit and Libxc 7.0.0 in the records.
- [ ] **Step 4: Gate and report.** Every existing cell meets the speed targets on both machines. The recorded Mac margins at 532a2e4 (`pbe_x` order 2 Float64 1.05–1.09, `lda_x` 1.43 against Libxc) are below the 2.0 target, so this step is expected to find cells below a target; each such cell is a stop under S5, reported with the full table and each failing cell's profile to the coordinator, who decides with the user how those cells are brought to the targets before the new plans start. The bench changes themselves are committed either way (they are the measuring instrument), with the table in the body.
- [ ] **Step 5: Commit** `Run the speed bench on Linux with a rustxc arm and Float32 gates`.

### Task 3: Zero `@strict_exempt` in PureXC (zero-exempt Task 1)

Executed by its own plan, `docs/superpowers/plans/2026-11-28-qe-zero-exempt.md`, Task 1 ("PureXC — two-line policy, zero exemptions", on `purexc-blyp`), with that plan's Global Constraints, tests and commit. This plan does not restate or change it.

- [ ] **Step 1:** Dispatch zero-exempt Task 1 as written, after Task 2 commits (its preconditions name `purexc-blyp` with no modified tracked files).
- [ ] **Step 2:** Confirm on the result: `grep -rn "@strict_exempt" PureXC/src` prints nothing; the last statements of `PureXC.jl` are the two-line policy; the PureXC suite passes with `--check-bounds=yes`.
- [ ] **Step 3: Speed A/B:** an interleaved A/B of every existing cell against Task 2's head on both machines (the task touches `array.jl`); no cell slower. If a cell is slower, stop and report.

### Task 4: Speed strategy (a): per-pass split, vector-width check and rustxc arm on both hosts

Executes item (a) of `docs/superpowers/plans/2026-12-03-purexc-speed-strategy.md` (section 7, step 1). It changes no `src/` file. Without its x86 numbers the strategy's ranking is an Apple ranking.

**Files:** Modify `PureXC/bench/libxc_speed.jl`; create `PureXC/bench/passes.jl` (the per-pass and IR probes, called by the bench); the per-machine records under `PureXC/bench/results/`; `PureXC/bench/Project.toml` only if a standard library is needed.

**Interfaces:**
- Per-pass split: for every timed cell the bench also reports, in ns per point, the validation pass (`_inputs_ok`), the raise test (`_any_raised`, where the functional has one) and the point loop (`_evaluate_points!`), each timed alone on the cell's points, next to the full `xc_evaluate!` time and its share. After Task 5 the same output reports the folded loop only; the probe reads whichever passes exist and names the ones that do not.
- Vector-width check: for every cell, the optimized LLVM IR of the point loop is read and the widest vector type in the loop body is recorded per cell (for example `<2 x double>`, `<4 x float>`, `<8 x double>`), with the host's CPU feature level and `Base.JLOptions` target. A cell whose loop has no vector type is reported "scalar". The width is read from the IR, never assumed.
- rustxc arm: Task 2's arm, run on both machines for every cell, Float64 and Float32; the record states for each cell the speed-up against Libxc and against rustxc, interleaved, minimum over the kept rounds.

- [ ] **Step 0: Evaluation form** (written): the probes add no work to the timed arms (they run outside the interleaved rounds); projected wall time of a full run on each machine.
- [ ] **Step 1: Tests** (bench self-checks, small POINTS): the per-pass times add up to within 15 % of the full call on the Mac for three cells; the IR probe reports a vector type for `lda_x` Float64 and a scalar loop for a deliberately scalar test function; the probe fails loudly when an expected internal function is missing.
- [ ] **Step 2: Implement.**
- [ ] **Step 3: Run** the full bench on the speed host (remote script) and on the Mac, three arms, every existing cell, Float64 and Float32, orders 0 to 2.
- [ ] **Step 4: Record and report.** The table of speed-ups per cell on both machines, the per-pass split, the vector widths (the strategy's open question: whether Julia's default on the AVX-512 host yields `<8 x double>` or `<4 x double>`), and the cells below 2.0 against Libxc or below 1.05 against rustxc. This task reports cells below a target and does not stop on them: the tasks that follow are what brings them up, and each of them gates on its own cells. A record that contradicts the strategy's Mac numbers by more than 10 % on a cell goes to the coordinator before Task 5.
- [ ] **Step 5: Commit** `Report per-pass times and vector widths in the speed bench`.

### Task 5: Speed strategy (c): one pass over the points in `array.jl`

Ruling (1) of the coordinator (2026-12-03). Strategy section 5.1. The composite-layer redesign this task replaces (validate once, one-pass sum, LDA term without zero fill) is subsumed: the validation cost it targeted is the folded test below, and the sum is decided by measurement in Task 9.

**Files:** Modify `PureXC/src/array.jl`, and the per-functional domain predicates the loop restates (`PureXC/src/**` files that define `_inputs_ok` and `_any_raised` methods), `PureXC/src/composite.jl` only where its generated methods call the passes being folded; `PureXC/test/array_tests.jl`; `PureXC/test/mutation/mutations.toml`; the docstrings of `xc_evaluate!` and of every exported function that fills output arrays.

**Interfaces:**
- The point loop in `array.jl` computes, per point, the outputs, an ok flag and a raised flag from quantities the kernel already has (for example m = n^(-1/3), s² or y), reduces the flags with `&` and `|` across the loop, and throws after the loop. `_inputs_ok` and `_any_raised` as separate passes over the data are gone from the default path.
- Behavior (ruling 1): on an invalid input the call still throws (fail-fast), with the message the exact-path `_check_inputs` builds; the contents of the output arrays are then unspecified. The docstrings of `xc_evaluate!` and of every function that fills output arrays say so. Valid inputs: outputs unchanged.
- The exact-path `_check_inputs` stays as the slow path that builds the error message. A block that raised a flag is re-evaluated by the existing flagged path.
- No new `@inbounds`; the loop keeps its present justified ones only. No StrictMode exemption.

- [ ] **Step 0: Evaluation form** (written): per functional, the domain predicate restated on its intermediates and why it equals `_inputs_ok` on every input; the flags' reduction; passes over memory before and after; the Task 4 per-pass table as the baseline; the cells it must reach (strategy section 0.1 table).
- [ ] **Step 1: Failing tests.**
  - For every shipped functional and composite, every invalid-input case of the current suite (negative density, NaN, infinite, σ_αβ beyond its bound, parameter-dependent limits) still throws, with the same message, at orders 0 to 2, Float32 and Float64, restricted and polarized, and for inputs placed in the first, a middle and the last position of the arrays and in a ragged tail block.
  - The folded flag agrees with `_check_inputs` (ok exactly where it does not throw) on the array suite's inputs and on the exhaustive tier's.
  - Tests do not assert output contents after a throwing call; a test asserts the docstring states they are unspecified.
  - Valid-input outputs equal the base's outputs `==` (the arithmetic is unchanged) for every shipped cell.
  - Generic indexing: results match on `OffsetArray`- and `view`-wrapped inputs; `Base.require_one_based_indexing` declared where the loop assumes it.
  - `@test_noalloc` of `xc_evaluate!` for every shipped functional and composite, Float32 and Float64.
- [ ] **Step 2: Implement** and update the docstrings.
- [ ] **Step 3: Speed.** Interleaved A/B of every existing cell against Task 4's head, both machines, three arms; a cell slower than at the base is a stop. The cells of this task are the GGA and composite cells where the strategy puts validation at 8 to 44 % of the cell (`pbe_x`, `b88_x`, `lyp_c`, `b3lyp`, `pbe()` at every order, spin and number type); each is reported against Libxc and rustxc. A cell below its target after this task is reported with its Task 4 per-pass split and is carried by Tasks 6 to 9, which gate it; this task's stop is a cell slower than its base. Table in the commit body.
- [ ] **Step 4: Mutations (S6):** a flag dropped from the reduction; the throw moved before the last block; a predicate restated with a wrong bound; the raised flag ignored. **Run** the PureXC suite and the Libxc suite with `--check-bounds=yes` in the memory scope. **Commit** `Validate and flag raised points inside the point loop`.

### Task 6: Speed strategy (d): the per-point context

Strategy section 5.2. Converted one functional at a time, each with its own commit.

**Files:** Modify `PureXC/src/` (a new context file for the per-point context; `lda_x`, then `pbe_x`, then `b88_x`, then the remaining functionals' files: `lda_c_vwn`, `lda_c_vwn_rpa`, `lyp_c`, `pbe_c` and the composites that call them); their test files; `PureXC/test/mutation/mutations.toml`; `PureXC/specs/` is not edited (a spec question goes to the coordinator).

**Interfaces:**
- Per point and per spin channel the context holds m = `fast_invcbrt(n)` as a series (one cube root per channel), and from it, by series products only, n^(4/3) = n²·m², n^(-4/3) = m⁴ and n^(2/3) = n·m, plus r_s where a functional needs it. A functional's `_energy_density` takes the context and no longer calls `_pow43`, `_powm43`, `_pow23`, `_seitz_radius` or its own cube root.
- Overflow: `_pow43` is one power series because a coefficient of the product x·∛x can overflow where x^(4/3) fits. A point where a product form could overflow is sent down the existing flagged path (`_seeds_raised`), and the scan tests are re-run for the new boundary. The seed-raising rules (`_pbe_x_sigma_seed`, LYP) are kept.
- AD: the context is a tuple of `Taylor` numbers built by the same generic operations; any order, any number type (Float32, Float64, BigFloat, Taylor); derivatives through PureTaylor only.
- New functionals of the GGA-hybrid and meta-GGA plans are written against the context and the one-pass interface of Task 5 from the start; this task states the context's constructor and field names in its docstring for them.

- [ ] **Step 0: Evaluation form** (written), per functional: the series products used, the count of cube roots, power series and divides before and after, the overflow condition and its flag, and the cells it must reach, Float64 and Float32, restricted and polarized, orders 0 to 2, against Libxc at 2.0 and rustxc at 1.05. Reference rows: the strategy's prototype table (`pbe_x` 3.5 / 2.43 / 2.01 and `b88_x` 3.76 / 2.22 / 1.98 against Libxc on the Mac, `lda_x` 2.11 / 1.70 at k = 0, 1).
- [ ] **Step 1 (per functional): Failing tests.** The context's powers against BigFloat in the domain, including the overflow boundary; the functional's existing accuracy tests pass with no bound changed; the flagged points of the overflow case give the old outputs within the existing bound; generic types (Float32, Float64, BigFloat, Taylor orders 0 to 4); `@test_noalloc`.
- [ ] **Step 2 (per functional): Implement**, in the order `lda_x`, `pbe_x`, `b88_x`, then the rest.
- [ ] **Step 3 (per functional): Speed.** The functional's own cells, Float64 and Float32, both spins, orders 0 to 2, interleaved against Libxc and rustxc on both machines, before the commit, and an A/B of every existing cell against the previous head (the context is shared code). Commit only when the functional's cells meet the speed targets (>= 2.0 against Libxc, >= 1.05 against rustxc). A cell below a target is a stop with its profile; the strategy marks `lda_x` k >= 1 (Task 8), `b88_x` k = 2 and `pbe_x` k = 2 as expected margins, so a stop there goes to the coordinator for a ruling on whether Task 7 or Task 8 carries the cell before the functional's commit. Table in the commit body.
- [ ] **Step 4 (per functional): Mutations (S6):** the product forms' exponents, the overflow flag, the channel assignment. **Run** the PureXC suite and the Libxc suite with `--check-bounds=yes` in the memory scope. **Commit** `Share one cube root per channel in <functional>` (one commit per functional).

### Task 7: Speed strategy (e): single forms on the default path

Strategy section 5.3 under ruling (2): allowed only where every existing test bound holds unchanged; no bound is raised to make room (S2). Where the tighter form is needed to hold a bound, it stays.

**Files:** Modify the files of the functionals concerned (candidates: `pbe_x` with the x <= 1 form alone, `b88_x`'s second form of h, the VWN G forms); their tests; `PureXC/test/mutation/mutations.toml`.

**Interfaces:**
- Per functional and per number type, the common form is evaluated at every point and the other form only through the flagged path that `b88_x` (Float64, k = 1) and `lyp_c` already use, decided per functional as `_may_raise` is. Float32 keeps the present forms wherever its eps-counted bounds need them.
- The flagged path is per block, so it is used only for rare regimes (for example pbe_x x > 1e9, y > 2^640), never for a split such as b88's y <= 0.625 (51 % of the bench points); for those the select stays or one form accurate enough everywhere is found.

- [ ] **Step 0: Evaluation form** (written) per candidate: the form, the regime the other form covers and its measured population on the bench points and on the scan grids, the existing bound it must keep and its measured maximum error in the new form (BigFloat reference, per entry, every order the tests cover), and the cell gain expected.
- [ ] **Step 1: Decision by measurement.** For each candidate, the per-entry maximum error of the single form against every existing test bound. A candidate whose maximum exceeds any existing bound (Float64 or Float32) is dropped, recorded with the measured numbers, and not retried by raising a bound.
- [ ] **Step 2: Failing tests** for each adopted candidate: the flagged regime's outputs agree with the BigFloat reference within the existing bound; no existing test file's bound or assertion changes (the diff of the test files shows additions only).
- [ ] **Step 3: Implement** the adopted candidates, one commit each.
- [ ] **Step 4: Speed.** The functional's cells, Float64 and Float32, interleaved against Libxc and rustxc on both machines, and an A/B of every existing cell against the previous head. A cell slower than at the base is a stop; the functional's cells must meet the speed targets before the commit or be reported with the profile for Task 8 or Task 9. Table in the commit body.
- [ ] **Step 5: Mutations (S6)** for the changed lines; **run** the suites with `--check-bounds=yes` in the memory scope; **commit** `Evaluate <functional> in one form on the default path`.

### Task 8: Speed strategy (f): profile and fix VWN-RPA polarized and `lda_x` k >= 1

Strategy sections 5.6 and 5.7. These are the cells without a measured route.

**Files:** Modify the files of `lda_c_vwn_rpa` and `lda_x` and the elementary kernel file that defines `fast_invcbrt`; their tests; `PureXC/test/mutation/mutations.toml`.

**Interfaces:**
- VWN-RPA polarized: the cell is first profiled on both hosts, per parameter set (P and F), per logarithm-type term, per select, per channel raise, and for the series algebra in (n, ζ), with the measured shares of the 24.9 ns (Mac, Float64, k = 0). The candidates the strategy lists (sharing ln x across the sets with `log1p` of small arguments for the set-dependent logarithms; evaluating the F set only where ζ is not zero through the flagged path) are decided by that profile and by measurement, not assumed.
- `lda_x` k >= 1: the strategy's prototype reaches 1.70 at k = 1 with one cube root and one divide per power series, one per `derivatives` scale and the stores. The levers are the cube root (a fifth-order first step then one third-order step of `fast_invcbrt` against three third-order steps, about 14 operations against 18) and the divides; the replacement's maximum relative error is measured against BigFloat on the whole domain, Float64 and Float32, before use, and must keep every existing bound. No fast-math.

- [ ] **Step 0: Evaluation form** (written) from the profile, per cell: the chosen form, its operation count and the cell it must reach on each machine.
- [ ] **Step 1: Failing tests:** the replaced kernel's accuracy over its domain (including the domain edges) at or inside the present kernel's bound; the functional's existing tests pass with no bound changed; generic types; `@test_noalloc`.
- [ ] **Step 2: Implement.**
- [ ] **Step 3: Speed.** The cells of both functionals, Float64 and Float32, restricted and polarized, orders 0 to 2, interleaved against Libxc and rustxc on both machines, and an A/B of every existing cell against the previous head (`fast_invcbrt` is shared by every functional). Commit only when the cells meet the speed targets. If no form measured reaches a target on a cell, stop with the profile and the measured candidates; the cell is then the coordinator's and the user's, and Task 9 may still take it.
- [ ] **Step 4: Mutations (S6)**, **run** the suites with `--check-bounds=yes` in the memory scope, **commit** `Speed up VWN-RPA polarized and lda_x derivatives`.

### Task 9: Speed strategy (g): fused composite kernel and lane-valued coefficients, only if still needed

Strategy sections 5.4 and 5.5. Each part is decided by measurement and runs only if, after Tasks 5 to 8, a cell is still below a target.

**Files:** (fused composite) `PureXC/src/composite.jl`, `PureXC/test/hybrid_tests.jl` (or the composite test file the repository uses, S1), `PureXC/test/array_tests.jl`, `PureXC/test/mutation/mutations.toml`. (lane type) `PureTaylor/src/**` and its tests, the lane-type `fast_*` methods in PureXC, `PureXC/test/mutation/mutations.toml`.

- [ ] **Step 0: Decide each part from the table.** Re-time every cell on both machines (Float64 and Float32, three arms). Write down which cells are below a target and for each part whether it is needed: fused composite when a `b3lyp()`, `pbe()` or other composite cell is below a target (the strategy expects b3lyp polarized k = 0 and k = 1 to be the candidates); lane-valued coefficients when Task 4's IR check shows a cell that fails to vectorize or vectorizes narrow on the x86 host. A part with no cell that needs it is recorded "not needed" with the table, and not built.
- [ ] **Step 1 (fused composite, if needed): Evaluation form** (written): the context built once and the terms' energy densities summed as one series before `derivatives`, the outputs map and the stores; one unscale, one output map, one set of seeds; the shared evaluation type and seeds, with terms of different `_float32_max_order` or their own seed raise fusing only on the default path; the fused multiply-add decision measured on rounding and speed. The identity tests of composites change their bounds only where the new rounding of the one-series sum requires it, each restated bound set from the new measured maximum and never above the old (S3); a `==` the new rounding breaks is a finding to fix in the form.
- [ ] **Step 2 (fused composite, if needed): Failing tests:** every composite output at orders 0 to 4 equals the sum of its terms within the composite's existing bound; every composite error case throws the same message; `@test_noalloc` of `xc_derivatives(xc, Val(2), ...)` and `xc_evaluate!` for every shipped composite, Float32 and Float64.
- [ ] **Step 3 (lane type, if needed): Evaluation form** (written): `Taylor{N,K,M,T}` with T a fixed-width lane type, the operations it needs (`_fma`, every `fast_*` kernel, comparisons returning masks, `ifelse` on masks, no value-dependent `if` on the path), AD unchanged. Failing tests: the lane type through PureTaylor's operations against scalar results lane by lane at orders 0 to 4; generic indexing; `@test_noalloc`. No new dependency; no StrictMode exemption. The Julia version gate: Julia 1.13 only on the AVX-512 host, since 1.12 miscompiles long straight-line Float32 code there, and larger fused kernels raise that exposure.
- [ ] **Step 4: Implement** each needed part, one commit each.
- [ ] **Step 5: Speed.** Each part's cells and an interleaved A/B of every existing cell against the previous head on both machines, three arms. Commit only when the part's cells meet the speed targets and no cell is slower than at the base; otherwise stop with the profile. Table in the commit body.
- [ ] **Step 6: Mutations (S6)**, **run** the PureXC (and PureTaylor, for the lane type) suites with `--check-bounds=yes` in the memory scope, **commit** `Fuse the terms of a composite into one series` and/or `Add lane-valued Taylor coefficients`.

### Task 10: Gates and the speed record of the base

Always run. Both new plans branch from the head this task leaves.

**Files:** `PureXC/test/coverage/thresholds.toml` (re-measured rows of changed files), `.github/workflows/mutation.yml` (shard count), `PureXC/bench/results/` (the per-machine records), `PureXC/docs/src/accuracy.md` (speed table), `AGENTS.md` (speed line, if Task 2 did not already state the targets and the three arms).

- [ ] **Step 1: Mutations:** the full runner once over the entries of Tasks 5 to 9, in the memory scope; every entry killed by its `expect` item; recompute the PureXC shard count for the 360-minute limit.
- [ ] **Step 2: Run** the main suite, `PUREXC_EXHAUSTIVE=1`, the Libxc suite and coverage `check.jl`, all with `--check-bounds=yes`.
- [ ] **Step 3: Speed gate re-run:** every cell, three arms, Float64 and Float32, on the speed host (remote script, clock verified before and after) and on the Mac, one interleaved session per machine; the per-machine records name the hardware class, Libxc 7.0.0 and rustxc's pinned commit. Every cell meets the speed targets (cells Tasks 2 and 4 reported below a target must have been resolved by Tasks 5 to 9 or as the coordinator and user decided); the rustxc goal of 2.0 reported per cell. A cell below a target is a stop with its profile. This re-run repairs nothing.
- [ ] **Step 4: Commit** `Gate the PureXC base and record its speed`, table in the body.
