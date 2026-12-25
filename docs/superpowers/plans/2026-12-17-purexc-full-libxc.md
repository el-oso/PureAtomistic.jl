# PureXC Full Libxc Drop-in Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** All 678 Libxc 7.0.0 IDs as a drop-in: (a) a C library with Libxc's C ABI built with JuliaLibWrapping.jl, (b) the Libxc.jl Julia API. A separate count "N of 678" (an ID counts only when done including speed). Track B (methods X of 15) stays separate and is never combined with N.

**Architecture:** One generic kernel per shape plus a parameter table per family; a registry of the 678 IDs with a derived `status`; one Libxc sweep script; per-batch gates; timing per code shape. See `docs/superpowers/specs/2026-12-17-purexc-full-libxc-design.md` (cited as "the spec"; its sections 4 to 9 bind where this plan is silent).

**Tech stack:** Julia 1.13; PureXC `[deps]` PureTaylor, StrictMode, TypeContracts (unchanged; no `_jll` in the core closure); tests with TestItemRunner, StrictModeTest, TrimCheck, Aqua, ExplicitImports, OffsetArrays; Libxc.jl over Libxc 7.0.0 and rustxc only in `PureXC/test/libxc/` and `PureXC/bench/`, local only; JuliaLibWrapping.jl and juliac for the library; a C compiler (command-line tool) for the ABI tests.

**Inputs:** `docs/superpowers/notes/2026-12-17-libxc-families-and-time-audit.md` (family buckets, ID lists in its appendix A.6, time audit), `docs/superpowers/plans/2026-12-14-purexc-methods-12-15-roadmap.md` (section "After phase 2"), house plan `docs/superpowers/plans/2026-12-14-purexc-m06.md` (per-functional task shape, whose evaluation-form-before-code and speed-by-design rules carry over).

**Entry condition (user decision):** this plan starts only after PureXC methods 13 to 15 (the VV10 and vdW-DF nonlocal parts, phase 2, including its Task G merge and timing) are done and on `main`. No task below, including Task 0, begins before that. Until then the plan is a document only.

**Base:** `origin/main` (read with `git show origin/main:<path>`); this plan starts from a fresh branch off main.

**Shipping:** one push to `main` per batch (no long-lived branch, no PR), IDs marked `written` ("not done"). A batch is finished when Task B.5 (below) records every ID as `done` or lists the ID with its open reason. Pushes of committed batch work are made without asking; a history-rewriting force push needs permission.

**Out of this plan:** the Fortran modules; exact-exchange evaluation; the nonlocal VV10 and vdW-DF kernels and -D dispersion (Track B); tests above order 4; Libxc comparisons above order 2; GPU.

## Decisions

Rulings of the user (2026-12-17), binding: D1 scope and forms of the drop-in; D2 batches written without timing, landed `written`, timed per batch, nothing done before the speed rule passes; D3 write-time guard (proven-fast structure copied, smoke check, not a gate); D4 levers (per-family kernels; proofs, CI, review per batch; one sweep script; timing per code shape; all three hosts, three to four families in parallel); D5 pilot first (B97), measured, then fan-out; D6 separate N-of-678 count.

Choices of this plan. All were accepted or decided by the user on 2026-12-17 and are recorded as decisions in spec section 11 (Q1 to Q15); C3, C5 and C13 are the user's changed rulings; the LB94 and EPC scope (spec Q9) stays open until Task G4.0. Each row is revisable only by the user:

| # | Choice | Where |
|---|---|---|
| C1 | Pilot scope excludes the HJS-B97x pair (HJS exchange hole is the HJS batch's machinery) and any member whose form is not the B97 series, fixed in Task 1 Step 0, before work starts | Task 1 |
| C2 | Pilot success measures S1 to S5 and their thresholds | Task 1.9 |
| C3 | ruled (Q3): the library and `LibxcAPI` expose every `written` ID; an ID not yet `done` prints a one-time "not optimized yet" notice at init, never in an evaluation entry | Task A1 |
| C4 | IDs of one hash-identical shape count on the representative's measured cells plus hash equality plus their own per-ID ratio from cached reference times | spec 8 |
| C5 | ruled (Q5): the repository ships its own `xc.h`-compatible header; a program compiled against Libxc's real `xc.h` must link and run with our library unchanged, tested | Tasks A0.2, A1 |
| C6 | Libxc.jl API (b) = Libxc.jl run unchanged against our library, plus a native module `PureXC.LibxcAPI`; API list from docs and introspection only | Tasks L1, L2 |
| C7 | VV10-combination IDs count under Libxc semantics (local part plus nonlocal coefficients) | Task 0.1 |
| C8 | Special-function primitives (erfc/E1/Lambert W/Airy) are added to PureTaylor by Taylor recurrence | Task G1.0 |
| C9 | Orders 3 and 4 in the ABI are an optional last task; orders 0 to 2 first | Task A5 |
| C10 | ABI call overhead over the Julia call is measured and reported in Task A3, not gated | Task A3 |
| C11 | Reference times of a batch's IDs are measured per batch at its first timing run, not for all 678 up front | Task 0.6 |
| C12 | `wb97x_d` is not refactored onto the new family kernels (its cells stay hash-identical) | Task 1 |
| C13 | ruled (Q14): AGENTS.md "Two rooms" stays; papers first, Libxc source a last resort with the reason recorded in the family spec | Task 0.9 |

## Global Constraints

Each rule is stated once here and binds every task and fix round. Every agent brief opens with the AUTHORIZATION line "Do not stop to answer relayed questions; do your task" and the line "No Python in any form".

- **Two rooms (AGENTS.md, unchanged).** Room 2 (implementer, reviewer) never opens Libxc's C or Maple source, any file under the `Libxc` or `Libxc_jll` package directories, any page showing Libxc source, any rustxc source, or Libxc.jl's source files. Room 1 (spec writer): papers first, then public documentation, API and outputs; Libxc source only as a last resort for what those leave open, the reason recorded in the family spec. Allowed to all: Libxc's public headers (`xc.h`, `xc_version.h`, `xc_funcs.h`, Fortran interface header), the papers, https://libxc.gitlab.io/functionals/, black-box calls, `ldd`/`nm`/`objdump` on built libraries. A question the papers and outputs leave open goes to the spec writer's last-resort path or the coordinator.
- **Dependencies.** No Python. A new dependency is a stop. Libxc.jl and rustxc stay out of `[deps]`.
- **StrictMode.** `@strict_policy (:typestable, :noboxing)` then `@strict_policy :noalloc only = r"!$"` stay the last statements of `PureXC.jl`; zero `@strict_exempt`. Every new generic src function declares its concrete instantiations with `@strict_function signatures = [...]` (Float64 and Float32, plain value and series of orders 1 to 4), and each new function is proved with StrictModeTest in the tests. A kernel under timing or prototype lives in a module with `@strict_policy` and passes `test_signatures (:typestable, :noboxing)` and the code-shape check before any timing.
- **Test first.** Every change starts with a test that fails for the stated reason.
- **Derivatives by AD** through PureTaylor only: one generic `_energy_density` per shape; no hand derivative and no finite difference in src or tests (the one exception is a potential-only ID, Task G4, where the potential is the definition).
- **Orders.** Tests prove orders 0 to 4; order-4 items carry `tags = [:sweep]`. The Libxc comparison covers orders 0 to 2.
- **Accuracy.** Float64: each output entry within 1e-6 relative of its own exact value (BigFloat rebuild, `PerEntry`) at orders 0 to 4, and within 1e-6 of Libxc at orders 0 to 2 at every grid point above the thresholds. Float32: per-entry bounds counted in eps(Float32), each with its stated cause. Fix formulas at extremes. Never raise or loosen a tolerance or bound, relabel a failing entry, or remove an assertion; Libxc's own errors beyond 1e-6 are a pinned KNOWN with its cause.
- **Caller errors** throw `ArgumentError` prefixed `"xc: "` (negative or non-finite inputs, input beyond a domain limit, parameter outside its domain, a missing required input); mismatched axes throw `DimensionMismatch`. Fail fast: nothing falls back silently.
- **Speed rule.** Every cell of every ID: Float64 and Float32, restricted and polarized, orders 0 to 2, at least 1.75 against Libxc and at least 1.05 against rustxc (Libxc alone where rustxc lacks the ID), on both the Mac and Linux. Gate: per round the median of per-call times of each arm (Chairmarks), speed-up = reference over PureXC, median over the kept interleaved rounds; Mac with `PUREXC_SPEED_CAL_TOLERANCE=1.0,1.0`, Linux 3 % and 1 %. Report speed-up (baseline over new, above 1 is faster) and name the reference. A cell below target is a stop, fixed in the batch, never accepted. No `-ffast-math`, `@fastmath`, `-Ofast`. `@inbounds` only with a measured end-to-end gain. `--check-bounds=auto` for timing, `yes` for tests.
- **Speed by design.** Each shape's task writes its evaluation form before code: elementary calls per point, which are shared, series variables and coefficients at order 2 per spin case (at most `_INLINE_MAX` = 21), what is selected with `ifelse`. The reviewer checks the code against it. The shape copies the nearest proven-fast kernel's structure; the batch names that kernel in its Step 0.
- **Never slower.** Any existing cell slower than at the base, on either machine, is a stop. A commit that changes a shared function (`driver.jl`, `validate.jl`, `array.jl`, `composite.jl`, `thresholds.jl`, `contracts.jl`, `lda/pw92.jl`, `mgga/*` helpers, PureTaylor) proves it with masked native-code hashes (`bench/hashes.jl`) of the cells that call it; changed hashes mean those cells are re-timed.
- **Code shape.** Each new shape gets its section in `test/codeshape_budget.toml` on both vetted hosts via `test/scans/codeshape_write_budget.jl`; `calls = 0`; every dense point loop vectorizes at full width.
- **Test cost.** Each test file at most 5 minutes and 2 GB peak RSS (measured, reported); a batch adds at most 3 minutes to its CI shard; the package suite stays within 30 minutes and 2 GB. Heavy items tagged `:sweep` or `:checks`. Measure peak RSS of heavy tests and fix a spike at its cause; never weaken a test to save memory. New test files are assigned to a shard in `test/runtests.jl`.
- **Mutations for new math only** (`test/mutation/mutations.toml`): the kernel's operations (series evaluation, variable transforms, spin splits). Parameter-table rows are data; the sweep proves them.
- **Generic indexing.** `eachindex`/`axes`; array fixtures run `Array`, `view`, `OffsetArray` and `reshape` inputs and outputs for each new shape.
- **Comments** state what the code is now; no plan references, no history.
- **Commits.** Subject at most 72 characters, body explains the change; trailers `Assisted-by: Claude <model> <noreply@anthropic.com>` and `Claude-Session: <url>`. No host names or local paths in tracked files or commits; the author identity is the repository's configured one. One push per batch; after a push to main, watch every workflow including Documentation; build docs locally when public names are added.
- **Hosts and jobs.** Mac: tests and builds; at most 20 GB total by measured peak RSS and at most two heavy jobs, all through `xcjob` (no polling); kill idle sessions; order-7-and-above sweeps do not appear (tests stop at order 4). the Linux test host: tests and PureXC-only sweeps (no Libxc, no rustxc, no timing). the Linux timing host: Linux timing under the clock cap (one lock holder at a time, FIFO by batch; sample clock and temperature during runs, save results durably before stopping any run) and the Libxc sweeps. Code reaches Linux hosts only as git commits pushed over ssh. the second Linux test host is not used. Cap long Julia jobs (heap hint, at most 4 threads, memory scope).
- **StrictMode log.** Any finding that changes code, rules out a design, or costs time as a false finding gets a row in `docs/strictmode-log.md` in the acting commit.
- **Cost cap per batch.** A brief states a total cost budget (job hours, CI minutes), not only a per-item goal; stop at the first sign total cost grows.

## Batch template

Every family batch (Task 1 and Tasks B-x) follows these steps; a batch task lists only its specifics. Steps B.0 to B.3 are the write phase; B.4 to B.5 are the measurement phase. The phase log of Task 0.8 is updated at each step.

- [ ] **B.0 Scope and design.** From the audit's ID list and the papers: fix the member list (excluded IDs and reasons stated now, not at the end), the shapes, the proven-fast kernel each copies, the evaluation form per shape, and the machinery it needs (spec section 5; anything not available is a stop to re-sequence, not a stretch). Output: the family spec `PureXC/specs/<dir>/<family>.md` (equations with paper citations, the parameter table with each entry's source, threshold rules, misprints), the rows file `PureXC/specs/rows/<batch>.toml` (Libxc black-box outputs at the rule points; generated locally), and the decision list.
- [ ] **B.1 Kernels and table (test first).** Per shape: `src/<fam>/<shape>.jl` with one generic `_energy_density`, StrictMode declarations, in a module with `@strict_policy` if timed or prototyped; `src/params/<family>.jl` with one row per ID and `libxc_functional(::Val{:name}, ::Type{T})` methods; registry rows set to `written` at the push. Number-type check: a `Taylor` T throws `"xc: <shape> needs a number type that is not a Taylor, got ..."` where the shape needs plain parameters.
- [ ] **B.2 Local proofs.** Filtered items only (run on the Mac or the Linux test host; no full suite): the batch's test file. Items (names fixed by the batch, with this skeleton):
  - `"<family>: table has exactly the batch's IDs"` (registry rows of the batch equal the table's keys; parameters finite and in domain; hybrid fractions in [0, 1]);
  - `"<shape> per entry at orders 0 to 4"` (Float64 and Float32; BigFloat rebuild; one input per code path; the order-4 item tagged `:sweep`);
  - `"<family>: rows reproduce Libxc"` (every ID's rows within 1e-6 at orders 0 to 2, restricted and polarized, from `specs/rows/<batch>.toml`);
  - `"<shape>: caller errors"` (`@test_throws "xc: ..."` for each message);
  - `"<shape>: generic indexing"` (Array, view, OffsetArray, reshape: results equal and axes track);
  - `"<shape>: StrictMode signatures"` (`test_signatures (:typestable, :noboxing)` over the declared instantiations) and the code-shape item;
  - mutations: one per kernel operation, each killed by a named item.
  Then the smoke speed check (`bench/smoke_speed.jl`, a few seconds warm, against cached reference times; reports each shape's ratio; a shape below 1.5 against Libxc is reviewed before push; not recorded as a speed result).
- [ ] **B.3 Review and push.** One review of the batch (code against the spec and evaluation form; comments; the diff for shared-function changes and their hashes). One push to main; registry rows `written`; docs table regenerated with "written (not done)"; CI green on every workflow.
- [ ] **B.4 Sweep, hash, time, fix.** In this order, each one job per host (through `xcjob`): (i) the Libxc sweep `PUREXC_SWEEP_IDS=<batch>` on the Linux timing host, then on the Mac; fix disagreements at the formula; pin KNOWN counts and C_32 where the existing rules allow (never loosen); (ii) the code-shape and hash run per machine, grouping IDs into shapes; (iii) reference times for the batch's IDs at the first timing run (Libxc and rustxc, per machine); (iv) one `--timing` run per machine over one representative per shape, per-ID ratios computed from the reference cache. A cell below target: fix or redesign the shape, re-time only that shape; a changed hash re-runs its proofs. A kernel rewrite is recorded in the phase log as a speed-fix round.
- [ ] **B.5 Record.** `bench/progress.jl` recomputes `status`; the registry, `docs/src/progress.md`, speed records (`merge_speed.jl`, only the new cells), plots and the dashboard artifact "PureXC Speed Record" (edited in place) are updated in one push; the phase log is closed with per-phase wall hours, queue wait and rounds. The batch is finished when every ID is `done` or listed with its open reason.

## Task 0: Shared infrastructure

Lands before any batch. Files: `PureXC/registry/libxc_ids.toml`, `PureXC/bench/registry_from_header.jl`, `PureXC/src/family.jl`, `PureXC/src/params/`, `PureXC/test/libxc/sweep.jl`, `PureXC/bench/batch_gate.jl`, `PureXC/bench/progress.jl`, `PureXC/bench/smoke_speed.jl`, `PureXC/bench/batch_log.jl`, `PureXC/test/registry_tests.jl`, `AGENTS.md`, `PureXC/docs/src/{progress,process}.md`.

- [ ] **0.1 Registry from the public header.** A Julia script reads `xc_funcs.h` of the local Libxc 7.0.0 build (public header) and writes `libxc_ids.toml`: id, name, kind (X, C, XC, K), family (lda, hyb_lda, gga, hyb_gga, mgga, hyb_mgga), plus `batch`, `shape`, `status = "not_written"`. Assign `batch` from the audit's buckets (ID lists in its appendix A.6) using this plan's batch table. Confirm from the public `xc.h` and black-box calls that the VV10 IDs expose the local part plus `xc_nlc_coef` (decision C7); if not, those 10 IDs move to the nonlocal track and the denominator discussion goes to the user. Items: `"registry: 678 unique ids equal to the header"` (name, number, kind and family per row; counts X 256, C 163, XC 192, K 67; LDA 71, hybrid LDA 4, GGA 258, hybrid GGA 113, MGGA 181, hybrid MGGA 51), `"registry: every id has a batch of the plan"`, `"registry: status is one of not_written, written, done"`. The existing shipped functionals are mapped to their IDs and set `written`; the baseline N is computed by Task 0.5 from the speed records (the 16 December count is 33 functional names, not necessarily 33 IDs).
- [ ] **0.2 Family mechanism.** `src/family.jl`: `libxc_functional(::Val{name}, ::Type{T})` generation from a table row, the runtime-symbol entry point, `libxc_status(id_or_name)` reading the registry (a compile-time constant of the build, not a file read at call time), and a `family_ids(batch)` helper for tests. Items: `"libxc_functional: concrete return type per Val"` (`Base.return_types`), `"libxc_functional: unknown name throws xc: ..."`, `"libxc_functional: StrictMode signatures"`. No batch table yet; the mechanism is exercised by a two-row test table.
- [ ] **0.3 Sweep script.** `test/libxc/sweep.jl`, local only, reuses `grid.jl`, `xclib.jl` and the KNOWN and C_32 pin machinery of `test/libxc/runtests.jl`; table-driven over registry rows selected by `PUREXC_SWEEP_IDS` (comma list of names, batches or `all`); per ID: restricted and polarized, Float64 orders 0 to 2 within 1e-6 of Libxc at points above the thresholds, BigFloat only where the two disagree, Float32 where supported; writes `bench/results/sweep_<host>.json` (per ID and spin: points, failures, max relative error, KNOWN count). It never loosens a tolerance; a Libxc-side error beyond 1e-6 is a KNOWN row with its measured cause. Items: a mutation of the sweep itself (a deliberately wrong parameter must be reported failing) as `"sweep: reports a perturbed table row"` run on the Mac; the existing runtests stays for the 33 shipped functionals.
- [ ] **0.4 Batch gate.** `bench/batch_gate.jl <batch>`: checks table completeness, sweep record freshness (record's commit hash covers the ID's code files), hash groups, speed record coverage per shape and host, per-ID cell ratios from the reference cache; prints a table of IDs with the first failing criterion. No side effects.
- [ ] **0.5 Progress derivation and the "not done" marker.** `bench/progress.jl` implements spec section 8, writes `status` into the registry and `docs/src/progress.md` (per batch: IDs, written, done, open reasons; a line "N of 678"; Track B shown separately above). Item `"registry: committed done set equals progress.jl's output"` (runs the script on committed records, no Libxc needed). Every `written` ID is exposed; `libxc_status` tells Task A1 and the Julia constructor which IDs print the not-optimized notice. Baseline N recorded.
- [ ] **0.6 Reference-time cache by registry.** Extend `bench/update_reference_cache.jl` to take registry names; cells keyed by name; the seed of an ID's points is its registry row index (stable, rows only appended). Decision C11: a batch measures its IDs at its first timing run. Existing keys and seeds are unchanged (hash proof: the 33 shipped cells' populations equal before and after, an item).
- [ ] **0.7 Smoke speed check.** `bench/smoke_speed.jl <batch|names>`: one warm session, Chairmarks medians, restricted and polarized, Float64 and Float32, order 2, against the cached reference times of the same names (cache entries must exist; a missing reference prints "no reference" and the shape is timed at the batch's T step). Advisory output only; never written to a speed record.
- [ ] **0.8 Phase log.** `bench/batch_log.jl` appends rows to `bench/results/batches/<batch>.toml` (phase, host, start, end, queue wait, job ids, speed-fix round count, peak RSS of heavy items). Times in the user's local clock (UTC+1), stated as such. The `xcjob` job records supply start and end of jobs.
- [ ] **0.9 Docs and rules.** `AGENTS.md` "Two rooms" stays unchanged. Add to `PureXC/docs/src/process.md` and to `specs/prompts/spec_writer.md`: papers first, then public documentation, API and outputs; Libxc source only as a last resort for what those leave open, and each such use recorded in the family spec with the reason (and marked "checked against Libxc"). Add the family model, the registry, the progress derivation and the new bench scripts to the PureXC docs.
- [ ] **0.10 Gate.** Filtered Task 0 items on the Mac; CI on the push. Shard assignment of `registry_tests.jl`. No kernels, no timing in this task.

## Task 1: The B97 power-series family pilot

**Purpose:** run one family through the whole batched pipeline B.0 to B.5, measure the time of each phase, and decide how to fan out. Hold the batch template; the specifics follow.

**Members (to be fixed in Step 0; counts from the audit, estimated):** about 30 IDs: `GGA_X_HCTH_A`, `GGA_C_HCTH_A`, `GGA_XC_HCTH_93/120/147/407/407P/P76/P14`, `GGA_XC_B97_GGA1`, `GGA_XC_B97_D`, `GGA_XC_B97_3C`, `GGA_XC_EDF1`, `HYB_GGA_XC_B97`, `B97_1`, `B97_1P`, `B97_2`, `B97_3`, `B97_K`, `SB98_1A/1B/1C/2A/2B/2C`, `WB97`, `WB97X`, `WB97X_D3`, `HJS_B97X`, `GGA_X_HJS_B97X`. Expected exclusions (choice C1): the two HJS-B97x IDs (HJS exchange hole; moved to batch G1) and `GGA_XC_EDF1` if its paper form is not the B97 series. Already shipped and not touched (choice C12): `wb97x_d` (ID 471). Shapes expected: B97 series exchange (one coefficient tuple, variable `u = gamma s^2 / (1 + gamma s^2)`), B97 correlation (same-spin and opposite-spin series on the PW92 pieces; the HCTH and SB98 forms differ only by gamma and tuple lengths), and the range-separated attenuated series (wB97, wB97X, wB97X-D3: the existing `WB97XD` attenuation with different tables). Proven-fast structures to copy: `WB97XD`'s series evaluation and `lda/erf_attenuation.jl`, `PW92Correlation` and `pbe_c`'s same-spin and opposite-spin split.

- [ ] **1.0 Step 0 (B.0 specifics).** Read the original papers (B97, HCTH, B97-D, SB98, wB97 family); verify the form of each member (shape, coefficient count, gamma values, hybrid fractions) against the paper and the public functionals page; state exclusions with reasons; write the family spec and rows file; list the held-back variant IDs (below). Output decision list to the coordinator before code: the member list, shape count, the number of distinct tuple-length combinations (each is one code shape), and the evaluation forms. If a shape is not a B97 series, it is excluded now.
- [ ] **1.1 Kernels (B.1).** Tests first. Shapes at least: `B97Exchange{T,N}`, `B97Correlation{T,N,M}`, `B97RangeSeparated{T,N}` (names fixed in Step 0). Table `src/params/b97.jl`. `exact_exchange` entries from the table (global fraction for the global hybrids; ω and short and long-range fractions for wB97 and wB97X). Composite IDs (kind XC) are `XC` sums of the pieces with weights from the table.
- [ ] **1.2 Held-back variant probe.** Three IDs of an already-timed shape (recommended: `HYB_GGA_XC_B97_1`, `SB98_1C`, `GGA_XC_HCTH_147`, confirmed in Step 0 as parameter-only with the same tuple lengths as another member) are not written in 1.1. After the family's kernels pass the speed rule (1.7), they are added as a table-only change; their phase log measures the marginal cost of a variant ID: write, proofs, push, sweep, timing, record.
- [ ] **1.3 Local proofs (B.2)** with the item names of the template, `b97_tests.jl`; filtered run on the Mac, then the same file on the Linux test host (confirms the PureXC-only items on the third host).
- [ ] **1.4 Review and push (B.3).**
- [ ] **1.5 Sweep (B.4 i).** One sweep job per host for the whole pilot; record the number of IDs failing at first sight and the formula fixes (a fix is a formula or table correction, never a tolerance).
- [ ] **1.6 Hash and time (B.4 ii to iv).** One run per machine; record the number of shapes below target at first timing and each speed-fix round.
- [ ] **1.7 Speed fixes.** Per failing shape: diagnose by decomposing (measure before naming a cause), fix, re-time that shape only, re-run its proofs if the hash changed. Rounds are counted.
- [ ] **1.8 Record (B.5).** Includes the variant probe of 1.2 and its marginal cost.
- [ ] **1.9 Measurement and decision (DP1).** Write `docs/superpowers/notes/2026-12-xx-pilot-b97-measurement.md` (date at writing): per phase table of wall hours, job hours, queue wait, rounds, for each host; shapes, IDs, speed-fix rounds; peak RSS and CI time added. Evaluate against the measures below and report to the coordinator, who re-plans.

**Pilot success measures** (choice C2; the numbers derive from the audit's projection of 3 shapes at about 15 h plus about 27 variants at about 1 h, about 72 h wall):

| # | Measure | Success | Miss means |
|---|---|---|---|
| S1 | IDs done (spec section 8) out of the pilot's scoped IDs | all scoped IDs done; any ID not done has an open reason that is a formula or machinery finding, not a speed excuse | an ID that cannot reach the rule is a design finding for its shape, reported at DP1 |
| S2 | Wall from B.0 start to the last scoped ID done, in the user's local clock, excluding the variant probe | at most 72 h | 72 to 108 h: fan out but with the measured per-phase costs in the schedule; above 108 h: stop, no fan-out |
| S3 | Shapes meeting the speed rule at first timing, without any kernel rewrite | at least 80 % and at most 2 speed-fix rounds per shape | below 80 %, or a shape needing a structural rewrite: the write-time guard is not enough; the coordinator re-plans how the guard works and brings any change to the user (the speed rule and its gate are the user's) |
| S4 | Marginal cost of one parameter-only variant ID (probe, 1.2) | at most 1 h wall and at most 0.5 h of job time per ID | above 2 h per ID: the batch economics of the audit do not hold; the largest phase of the probe is fixed before fan-out |
| S5 | Test and CI cost of the batch | each file at most 5 min and 2 GB; at most 3 min added to its CI shard | proof upkeep per batch is trimmed (item merging, fewer per-ID items) before fan-out |

**What changes if the pilot misses** (applied at DP1 by the coordinator, not by the batch):

- S2 above 108 h or S4 above 2 h: read the phase table; the dominant phase gets its fix before any further batch. Likely candidates and their remedy: queue wait dominant, so fewer and larger jobs and more of the work on the Linux test host and Mac; speed-fix rounds dominant, so the shape template tightens (the mandatory smoke check becomes a recorded warm check with a stated minimum, proposed to the user); proof upkeep dominant, so per-batch items shrink; review dominant, so one review per batch stays and per-shape reviews stop.
- S3 miss: shapes are written closer to the reference kernel; a template kernel (a documented skeleton for series families) is added to Task 0 before batch A1.
- S1 miss from machinery: the failing families move to the gap group and the ranking is rebuilt.
- Any miss: the batch order and the parallelism (3 to 4 families) are recomputed from the pilot's per-phase times; the batch estimates in the table below are replaced by measured ones.

## Decision point DP1 (after Task 1.9)

The coordinator sets: how many families run in parallel (3 to 4, fewer if queue wait dominates), the order of the remaining batches, whether the write-time guard stays advisory, and when the ABI tasks start. Task A0 may start only after DP1.

## Batches after the pilot

Order: pure pointwise families by IDs per new shape (the audit's ranking), families that need components from earlier batches after those, singleton tails, then machinery-gap families last. Counts are the audit's estimates (IDs per bucket; shapes in brackets). The parallel groups are a starting point for DP1; a family runs only after any family it names as a dependency has landed `written`.

| Batch | Content (audit bucket and count) | Shapes | Depends on | Specifics |
|---|---|---:|---|---|
| A1 | KTBM-learned meta-GGA exchange (26) | 1 | tau layer | one learned form, 26 coefficient sets; verify the form in the paper; copy `scan_x`'s tau-layer structure |
| A2 | GGA kinetic: TFvW-gamma (14 of 18; ABSP1 to 4 go to G5), PBE-like F(s) (9), TW (4), OL (2), LGAP (2), FR (2) | about 8 | none | kinetic functionals are positive-definite energy densities; check thresholds rules in Step 0 |
| A3 | Minnesota: M05/M06-type (14), M08/M11-type (10), MN12/MN15/CF22D (10) | about 7 | `m06_kernels.jl` | M11-type range separation uses erf attenuation; reuses `M06Exchange` structure |
| A4 | SCAN variants (17), TPSS variants (15), MS/MVS exchange (17) | about 11 | `scan_x`, `scan_c`, `tpss_*` | no new input; switch-function changes; shared helpers changed only with hash proofs |
| A5 | PBE-form exchange kappa/mu variants (27), PBE-correlation variants (19) | about 19, 14 pure | `pbe_x`, `pbe_c` | parameter variants first, then each distinct F(s) |
| A6 | LDA-C UEG variants (10), B86/B88/PW86/PW91-form (17), P86 variants (3), LDA-C Chachiyo/Karasiev (4) | about 6 | `pw92`, `vwn`, `pz81`, `b88_x`, `p86_c` | |
| A7 | CAM/LC-B88-LYP range-separated hybrids (21), oB97-D-style (3), Tozer-Handy (8), GGA XC other combos (12) | about 8 | A6; GGA attenuation (A7.0) | A7.0 measures whether the LDA `erf_attenuation` extends to GGA exchange (erf, exp, atan) without a new function |
| A8 | Meta correlation BC95/B94/KCIS and their hybrids (24), tau-B97/HCTH meta (8), TM family (6), TASK/MTASK (2) | about 13 | A4 pieces | |
| A9 | VV10 combinations, local parts and coefficients (10); wB97X-V local part is a B97 shape | 2 to 3 | A4, Task 1 | counts under C7; the nonlocal kernel is Track B |
| A10 | Global hybrids from existing pieces (47) | 9 new components | A5, A6, A7 | new components first (PW91 x/c, OPTX, XPBE, APBE, PBEint), then table rows with weights and fractions |
| T1 to T6 | Singleton tails: LDA single (28), LDA kinetic (4), LDA-XC finite-T (3), GGA exchange single (16), GGA correlation single (6, plus acGGA, TCA, SG4, GAP, GAM, Chachiyo pairs), GGA kinetic single (14), mGGA misc (32), GDME (4), other meta kinetic without Laplacian | one per ID | the closed-form template | each ID its own formula; one test file per tail, per-ID items only for the formula, one sweep and one timing run per tail; cheaper than 15 h per ID by sharing the proof harness |
| G1 | Special functions: HJS/wPBEh/HSE/LC-wPBE (24, includes the HJS-B97x pair), ITYH/SFAT (5), erf-GWS PBE short-range (8), AM05 (2), Airy-gas (2), 1D and 2D LDA with exponential integral (up to 10) | about 12 | PureTaylor primitives | G1.0 below |
| G2 | Laplacian input: Becke-Roussel explicit variants, SCAN-L (5), meta-kinetic with Laplacian (12), CSK, PC07, L04/L06, GEA | about 10 | G2.1 layer | spec 5.3; one design review first |
| G3 | Implicit solve: Becke-Roussel with the root (about 10) | 1 to 2 | G2 | spec 5.4; first measure the Taylor-lifted Newton step cost on the Mac before any kernel |
| G4 | Non-pointwise: LB94 family (4), EPC17/18 (4) | about 4 | scope ruling | G4.0 reads the papers and the public documentation; ask the user on the potential-only and two-density questions with a recommendation |
| G5 | Particle-number kinetic ABSP1 to 4 (4) | 1 | A2 | extra scalar parameter through the ext-parameters path |

Batch ordering inside the table is not final: DP1 and the following decision points reorder it from measured costs.

### Task G1.0 Special-function primitives (before G1 kernels)

- [ ] For each of erf and erfc (if not present for Taylor numbers), E1, Lambert W, Airy Ai and Bi (as needed by the members): a Taylor recurrence in PureTaylor from the function's defining ODE, written generically; `fast_*` variants only if measured necessary. Items in PureTaylor's tests: values against BigFloat (quadrature or series), derivatives against closed forms in BigFloat at orders 0 to 4, domain errors with `"..."` messages, StrictMode signatures; mutation check for the recurrence. Shared change proof: masked hashes of every recorded PureXC cell and the A/B of PureTaylor's documented timings show no change. A primitive is added only when a G1 member needs it.

### Task G2.1 Laplacian channel (before G2 kernels)

- [ ] Design review (one Fable-level review, then answers recorded here). Add the input and output arrays per spec 5.3 through `driver.jl`, `array.jl`, `composite.jl`, spin handling, derivative layout from the public `xc.h`; a functional that does not need the Laplacian keeps its method and its hashes. Proof: hashes of all recorded cells unchanged; items for the new arrays at orders 0 to 2 against BigFloat; generic indexing; caller error for a missing Laplacian.

## C ABI tasks (after DP1)

Order: A0 (tracer) can run beside the first fan-out batches because it touches different files and hosts; A1 onward need done IDs. Hosts: Mac builds and tests; the Linux timing host builds the Linux library; both run the C tests.

- [ ] **A0 Tracer: the library for a few done IDs.** Files: `PureXC/abi/` (JLW project, `@ccallable` entries), `PureXC/abi/test/` (C test programs, compiled with the system C compiler; no Python).
  - A0.1 Feasibility: build `libxc.dylib` / `libxc.so` with JLW and juliac (`--trim=safe`) exporting `xc_func_alloc`, `xc_func_init`, `xc_func_end`, `xc_func_free`, `xc_lda_exc_vxc_fxc` and `xc_gga_exc_vxc_fxc` for `lda_x` (1), `pbe_x` (101), `pbe_c` (130) in Float64 restricted and polarized. Record build time, library size, load time.
  - A0.2 Layout and header: write the repository's own `xc.h`-compatible header (names, signatures, structure layouts, constants taken from the public API facts, no text copied from Libxc's header); read `xc_func_type`, `xc_func_info_type` and the output layouts from the local Libxc build's public header; test that field offsets match with a C program that prints `offsetof` for ours and for Libxc's (the real header of the local build, never committed). Compatibility test: a small C program compiled against the real local `xc.h` (including direct reads of `p->info` fields) is linked against our library unchanged and run; its output equals the same program linked against Libxc.
  - A0.3 Scale spike: build with 30 IDs (the pilot's) and record library size, build time and `nm` symbol count against the single-family build; if size or build time is superlinear in IDs (shapes compile once, so growth should follow shapes), the dispatch becomes one table per family linked statically; decision in the record.
  - A0.4 Foreign threads: a C test creating several pthreads that call `xc_func_init` once on the main thread then evaluation concurrently; no deadlock, results equal to the single-thread run; `@allocated == 0` through a compiled barrier for each evaluation entry; the library's first-call warm-up on the main thread is part of `xc_func_init`.
  - A0.5 Gate: items run filtered on the Mac and on the Linux timing host (via ssh, git push); bit-for-bit equality of the library's output with the Julia `xc_evaluate!` output on the same points.
- [ ] **A1 Info, flags, hybrids, ID dispatch.** `xc_func_get_info`, name and number lookups, `xc_available_functional_numbers`, `xc_func_info_get_*`, flags, references, `xc_hyb_exx_coef`, `xc_hyb_cam_coef`, `xc_nlc_coef`, threshold and external-parameter setters; exposure rule C3: every `written` ID is exposed; `xc_func_init` of an ID whose `libxc_status` is not `done` prints one line to stderr (libc `fputs` through `ccall` of a message preallocated at compile time per ID; no `LazyString`, trim-safe) naming the ID and saying it has not been optimized yet, once per ID per process (a per-ID static byte with an atomic test-and-set, so concurrent first inits print once), never from an evaluation entry; `xc_func_init` of a `not_written` ID returns Libxc's unknown-functional code and prints one line naming it. Items add: the notice appears exactly once for two inits and for concurrent inits from several pthreads, and not at all from evaluation entries (stderr captured; `@allocated == 0` on the entries unchanged). Items (C program): every exposed ID's info fields equal Libxc's (compared against the local Libxc build run in a separate process, never loaded together); the unknown-ID path; ext-parameter round trip.
- [ ] **A2 Evaluation entries.** `xc_lda`, `xc_gga`, `xc_mgga` families, `_exc`, `_vxc`, `_exc_vxc`, `_fxc`, `_exc_vxc_fxc`, restricted and polarized, Libxc output layouts (mapping from PureXC's `xc_outputs` layout tested for every output name); pointer-wrapping isbits array type; points `np` of any length including zero. Items: per exposed ID the C test compares against the local Libxc build's outputs at the sweep grid at orders 0 to 2 within 1e-6 (same rule as the sweep, not looser), with the same KNOWN pins; a polarized case with `|sigma_ab|` at its bound; the thresholds applied as in the Julia path.
- [ ] **A3 Speed of the library.** A C benchmark program (Criterion-style repetition in C, median of per-call times, interleaved arms, minimum over rounds) times our library against the local Libxc build at the speed grid, per exposed shape representative, on both machines; reports speed-up and the ratio to the Julia `xc_evaluate!` time (choice C10: reported, not gated). If the ABI path is slower than the Julia path by more than the measurement noise, find the cause by decomposing before changing anything.
- [ ] **A4 Symbol and size parity.** `nm -D` of the local Libxc library against ours: every public function that Libxc 7.0.0 builds for supported families is exported with the same name, or listed as unsupported with its reason; `ldd`/`otool -L` show no unexpected runtime dependency beyond libc and libm; the soname and install-name follow Libxc's convention as read from the real library with `otool`/`readelf`.
- [ ] **A5 (optional, after DP) Orders 3 and 4.** `xc_*_kxc` and `xc_*_lxc` through the AD path; no Libxc comparison (the oracle lacks them); BigFloat checks only. Recorded as a size and build-time cost before it is enabled.
- [ ] **A6 Release build.** CI job on both platforms that builds the library from main and runs the C tests of A0 to A4 that need no Libxc (info, layouts, the real-`xc.h` compile-and-link test, once-only notice, thread safety, allocation); the Libxc-comparing C tests run locally on the hosts. No Libxc or rustxc on GitHub.

## Libxc.jl tasks

- [ ] **L1 Libxc.jl against our library.** In a child process with Libxc.jl's library pointed at our build (local test), run Libxc.jl's own documented operations: `Functional` construction by name and id, `evaluate` and `evaluate!` for restricted and polarized inputs at the orders it exposes, identifiers, family and kind queries. Comparison with Libxc.jl over the real Libxc at the sweep tolerance. Libxc.jl's source is not read; any failure is an ABI bug reported to A1 or A2.
- [ ] **L2 `PureXC.LibxcAPI`.** Names and semantics from Libxc.jl's documentation and runtime introspection (`names`, docstrings); implemented on the registry and `xc_evaluate!`, no shared library; exposes every `written` ID; the constructor of a not-`done` ID logs the same not-optimized notice with `@info` (`maxlog = 1` per ID), and `xc_evaluate!` never logs. Items: for every exposed ID the results equal the native API's; the same exposed set as the library (test compares the lists); caller errors; StrictMode signatures; generic indexing. Documented in `docs/src/`.

## Decision points

| DP | When | The coordinator decides |
|---|---|---|
| DP1 | after Task 1.9 | success or miss of S1 to S5; parallelism; order of batches; whether the guard changes (any change to the speed rule is the user's); start of A0 |
| DP2 | after the first two fan-out batches (for example A1 and A2) | the per-shape and per-variant costs of the fan-out against the pilot's; replace table estimates by measured; the tail template |
| DP3 | before G1, G2, G3 | each opens with its design review; a gap family whose measured cost is far above the table is escalated to the user with a recommendation |
| DP4 | after A0.5 and A0.3 | library size and build time at scale; the dispatch shape (one library table or one per family) |
| DP5 | after A3 | whether the library's overhead needs work before release; whether the ABI speed becomes a gate (user) |

## Progress

Two numbers, never combined: Track B "methods X of 15" (unchanged) and "N of 678". After every batch record (B.5) both appear in `docs/src/progress.md` and the dashboard artifact. The coordinator reports N and the open reasons at every status check, and keeps at least one batch in write phase while others are in measurement phase (queue-aware parallelism, per DP1).

## Open speed points of the generated functionals

Measured on the Mac, not the record; each entry has its measured cause or says that there is none.

- `r2scan_x`, polarized, order 2: 6 % slower than with the seeds scaled by the inputs themselves (alternating rounds against a control). The cause is the commit "Scale the seeds of generated functionals by powers of two"; why this functional loses where other meta-GGAs gain or stay is not measured. The cell is at 4.1 times the speed of Libxc and far above that of rustxc, and order 1 gains 10 to 14 %.
- `ksdt_xc`, restricted, orders 0 and 1: below 1.05 times the speed of rustxc (about 0.8 to 0.9 and 0.5 to 0.6). All arms take the same time with the temperature set to 0, 0.01, 1 and 100, which speaks against the temperature as the cause, but it is not checked that the setting reached all three. The cause is not found.
- `pbe_erf_gws_x`, polarized, orders 0 and 1: 1.54 and 1.58 times the speed of Libxc.

## Self-review checklist for the coordinator at each batch

- [ ] Every explicit requirement of the batch's spec is implemented as worded, not re-interpreted; a deviation is a stop and a question.
- [ ] No IDs counted as done by hand; `progress.jl` output committed.
- [ ] No tolerance changed; any KNOWN row has its measured cause.
- [ ] The batch's total cost against its stated budget.
