# PureXC as a DftFunctionals.jl functional (DFTK interoperability) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Roadmap step B15 (`quantum-engine-julia/specs/PLAN.md`, Track B): PureXC implements DftFunctionals.jl's functional interface, so that DFTK.jl and other JuliaMolSim codes can use PureXC's functionals. `dft_functional(f)` wraps any PureXC functional as a `DftFunctionals.Functional`; `energy_density`, `potential_terms` and `kernel_terms` work restricted and polarized, in `Float64` and `Float32`, and on `ForwardDiff.Dual` arrays of any nesting depth. DftFunctionals stays out of PureXC's dependency closure (a package extension; the closure is measured by a test). The work is checked with DFTK on one LDA and one GGA self-consistent run and on a spin-polarized fixed-density energy, potential and kernel. Every entry the wrapper returns at plain inputs is `==` PureXC's own; every timed cell, `Float64` and `Float32`, meets the speed targets (speed-up ≥ 2.0 against Libxc, ≥ 1.05 against rustxc), measured in the task that adds it.

**Architecture:** One extension module, `PureXCDftFunctionalsExt`, loaded when DftFunctionals, ForwardDiff and GPUArraysCore are loaded (the last two are dependencies of the first). PureXC itself gains one function, `dft_functional`, whose only method without the extension throws. The extension defines `PureXCFunctional{Family,Kind,F} <: DftFunctionals.Functional{Family,Kind}` holding the PureXC functional, and the interface methods on it. A plain call is one `xc_evaluate!` into arrays made by `xc_outputs`; orders 0 and 1 return those arrays under the interface's names without a copy, and order 2 expands PureXC's symmetric storage into the interface's full squares in one pass. A dual call evaluates PureXC one order higher at the values and contracts with the partials (spec (E8)); no dual number enters PureXC. No file of PureXC's hot path (`array.jl`, `driver.jl`, `composite.jl`, `validate.jl`, `thresholds.jl`, the functionals, PureTaylor) changes.

**Tech Stack:** Julia 1.13; PureTaylor, StrictMode, TypeContracts (PureXC `[deps]`, unchanged); DftFunctionals 0.3.3, ForwardDiff 1 and GPUArraysCore as `[weakdeps]`; tests with TestItemRunner, StrictModeTest, Aqua, ExplicitImports, OffsetArrays in `PureXC/test/`; DFTK 0.8.2 and PseudoPotentialData in a new environment `PureXC/test/dftk/` only (DFTK depends on Libxc.jl); Chairmarks, Libxc.jl and rustxc (a coordinator-built shared library) in `PureXC/bench/` only.

**Spec:** `docs/superpowers/specs/2026-12-05-purexc-dftfunctionals.md` (room 1; "the spec" below). Design: `docs/superpowers/specs/2026-11-20-xc-functionals-design.md`, section "Extend DftFunctionals.jl or build a separate package". The functionals' own specs under `PureXC/specs/` bind for every equation and threshold.

**Base:** `origin/main` with the base plan `docs/superpowers/plans/2026-12-03-purexc-base.md` landed (PureXC with zero `@strict_exempt` and the two-line StrictMode policy; the bench with the rustxc arm, gated `Float32` cells and the remote script; every existing cell meeting the speed targets on both machines). Each reviewed task is rebased onto `origin/main`, pushed to `main`, and every CI job is watched.

**Dependencies on the other plans.**
- **Base plan (required before Task 1).** The wrapper's cells divide the same reference times as the existing cells and add work to PureXC's side, so a wrapper cell can meet a target only if the cell under it does. Task 0 checks this; an existing cell below a target is a stop there, not something this plan repairs.
- **GGA-hybrids plan (`2026-12-03-purexc-gga-hybrids.md`; not required).** Tasks 1–5 run with or without it. If it has landed, `lda_c_pz`, `p86_c`, `mpw91_x` and the double hybrids are wrapped by the same code: Task 1's identifier-completeness item fails until each has its row, and Task 1's hybrid rule reads `pt2_fractions` as well as `exx_fraction`. If it lands later, its last task adds the rows (the item fails there until it does).
- **Meta-GGA plan (`2026-12-03-purexc-mgga-base.md`; required for Task 6 only).** Task 6 (families `:mgga` and `:mggal`) starts when that plan's point and array layers and at least one meta-GGA have landed on `main`. Until then a wrapped functional is LDA or GGA, and Tasks 7–8 run without Task 6; Task 6 then repeats their gates for its own additions.
- **M06 plan (`2026-12-05-purexc-m06.md`; not required).** Its six constructors are meta-GGAs and are wrapped by Task 6. If it has landed, the identifier-completeness item needs the M06 rows of spec section 8, and `m062x_x` and `m062x()` (exact-exchange fraction 0.54) fall under the hybrid refusal (D2), whose test item gains them. If it lands after this plan, its last task adds the rows and the refusal items.
- **Range-separated plan (`2026-12-05-purexc-range-separated.md`; not required).** It adds `exact_exchange` and makes `exx_fraction` throw for a range-separated functional, so the refusal of D2 must read `exact_exchange` where it exists (D15). If it has landed: the rows `lda_x_erf`, `wb97x_d`, `wb97m_v`; `dft_functional(wb97x_d())` refused with a message naming ω and both fractions; `semilocal_only = true` accepted. `wb97m_v` is a meta-GGA and waits for Task 6. If it lands later, its last task adds the rows and items.
- **VV10 plan (`2026-12-05-purexc-vv10.md`; not required).** If it has landed, a functional with nonzero `nlc_parameters` (`wb97m_v`, an `XC` with an `nlc` pair) is refused by D15 unless `semilocal_only = true`; `vv10()` itself is not an `AbstractFunctional` and is not wrapped. If it lands later, its last task adds the item.

**Order:** Task 0; Task 1; Task 2; Task 3; Task 4; Task 5 (needs 2–4); Task 6 when the meta-GGA plan allows; Task 7 (gates); Task 8 (documentation). Tasks 2–4 share the extension's files and `bench/libxc_speed.jl` and run one after another.

**Out of this plan:** exact exchange or PT2 inside DFTK; device arrays through the wrapper (refused with a tested message, D3); functional parameters as `ComponentArray`s (D8); duals through PureXC's point layer (spec Q10); any change to DftFunctionals.jl or DFTK.jl; registering PureXC.

## Decisions (proposed by room 1; the coordinator rules each before the task it blocks)

| # | Question (spec) | Proposed ruling | Blocks |
|---|---|---|---|
| D1 | Negative densities (Q1) | Keyword `negative_density`: `:throw` (default) keeps PureXC's error; `:zero` replaces each negative density component by +0, value only, before PureXC's rule. Negative σ_ss and non-finite inputs throw under both | Task 2 |
| D2 | Hybrids (Q2) | `dft_functional` throws for any functional, an `XC` or a single term such as `m062x_x`, with a nonzero exact-exchange (or PT2) fraction unless `semilocal_only = true` | Task 1 |
| D3 | Device arrays (Q3) | The `AbstractGPUArray` methods throw `ArgumentError("xc: …")` | Task 2 |
| D4 | Result type (Q4) | PureXC's rule: the wider of the functional's number type and the inputs; `Float32` evaluation needs a `Float32` functional | Task 2 |
| D5 | Shape of `e` (Q5) | A vector of length n_p with the point axis of ρ | Task 2 |
| D6 | Identifier of an `XC` without a Libxc name (Q6) | `Symbol(family, "_xc_custom")` | Task 1 |
| D7 | Meta-GGA kernel names (Q7) | `Vρτ`, `Vστ`, `Vττ`, `Vρl`, `Vσl`, `Vlτ`, `Vll` | Task 6 |
| D8 | Parameters (Q8) | Empty; `change_parameters` returns the functional for empty parameters and throws otherwise | Task 1 |
| D9 | The DFTK environment (Q9) | `PureXC/test/dftk/` is the third environment allowed to contain Libxc (through DFTK only); `AGENTS.md` amended in Task 8 | Task 5 |
| D10 | Design-document sentence on duals (Q10) | Amended in Task 8 to state spec section 3.2; the point layer is not changed | Task 8 |
| D11 | Spin-polarized fixed-density cases C and D (Q11) | Kept | Task 5 |
| D12 | Pin tolerance (Q12) | Set in Task 5 from the spread measured on both machines, rule (c) | Task 5 |
| D13 | Which functionals are timed | Every functional the bench lists, both spin cases, through each interface function; none is sampled | Tasks 2–4 |
| D14 | rustxc cells | A functional or order rustxc does not provide is reported "not available" and gates nothing; every cell it provides gates | Tasks 2–4, 6, 7 |
| D15 | Range-separated exact exchange and VV10 (Q13) | Refused as D2, unless `semilocal_only = true`: nonzero short- or long-range fraction of `exact_exchange(f)` (read instead of `exx_fraction` where `exact_exchange` exists), nonzero `nlc_parameters(f)`; each message names the values. Dispersion is not detectable and is documented | Task 1 (or the landing task of the plan that adds the part) |

A ruling that differs from the proposal changes the named task's tests and code, not its structure. A task whose row is not ruled does not start.

## Open items (none answered from Libxc or rustxc)

1. Spec Q1–Q13, as the table above carries them, and Q14 (item 6).
2. `xc_evaluate!` on `BigFloat` arrays was not checked by room 1 (spec 9.2). Task 2 has an item for it; a failure there is reported, and the wrapper then refuses element types the array layer cannot evaluate with a tested message (S4), without touching `array.jl`.
3. The differences between a DFTK run with PureXC and with Libxc were not measured by room 1 (the wrapper did not exist). Task 5 measures them before it fixes any tolerance.
4. [PGJ] and [WB] were not read (no open copy). Nothing in the code cites their equation numbers; (E3)–(E5) are derived in the spec.
5. How Libxc treats a negative density is not known and is not looked up in its source. Task 5 may measure it as a black box through DFTK's Libxc functional and report it; no rule of PureXC is taken from it without a coordinator ruling.
6. The M06, range-separated and VV10 plans list DftFunctionals as out of their scope and carry no task that adds the identifier rows or the refusal items of this plan. If one of them lands after this plan, the identifier-completeness item of Task 1 fails on its new exported constructors in that plan's CI, but the refusal items of D2 and D15 are not added by anything. Spec Q14 asks the coordinator to add that obligation to those plans' last tasks or to rule otherwise; until then Task 7 Step 1b re-checks against whatever has landed.

## Global Constraints

- **Two rooms.**
  - Implementers and reviewers are in room 2. Dispatch with `PureXC/specs/prompts/implementer.md` and `reviewer.md`.
  - No one opens Libxc's C or Maple source, any file under the package directories of `Libxc` or `Libxc_jll`, any page showing Libxc source, or any rustxc source. Libxc is reached only through `Libxc.Functional`, `Libxc.evaluate` and `Libxc.evaluate!` (in `PureXC/test/libxc/` and `PureXC/bench/`) and through DFTK's public functions (in `PureXC/test/dftk/`); rustxc only through Libxc's public C signatures on the coordinator-built library, in `PureXC/bench/`.
  - DftFunctionals.jl and DFTK.jl are MIT-licensed Julia packages and may be read. DftFunctionals' own functional files (`src/functionals/`) are used as a black-box reference only; no equation or constant is taken from them.
  - A question the spec leaves open goes to the coordinator and from there to room 1. It is never answered from Libxc or rustxc.
- **Dependencies.** No Python in any form. No `_jll` or `Artifacts.toml` in the core closure. PureXC `[deps]` stay PureTaylor, StrictMode and TypeContracts. `[weakdeps]` gain DftFunctionals, ForwardDiff and GPUArraysCore, each with a `[compat]` bound; nothing else. Any other new dependency of the package is a stop. The test, bench and `test/dftk/` environments may hold binaries.
- **StrictMode.** `@strict_policy (:typestable, :noboxing)` then `@strict_policy :noalloc only = r"!$"` are the last statements of `PureXC.jl` and of the extension module. Zero `@strict_exempt` entries in either. A failing function is fixed, never exempted; a `!` is never removed from a name to escape `:noalloc`. StrictMode.jl is never edited.
- **No fast-math.** No `@fastmath`, no fast-math flag in any arm of any measurement.
- **Derivatives.** By automatic differentiation with PureTaylor: every derivative the wrapper returns is an output of `xc_evaluate!`. ForwardDiff's types carry partials in and out; `ForwardDiff.gradient`, `hessian`, `jacobian` and `derivative` are not called in the extension. No finite difference outside tests.
- **Caller errors** throw `ArgumentError` prefixed `"xc: "` (PureXC's own, and the wrapper's: a refused hybrid, a device array, non-empty parameters, an unknown keyword value). A spin axis of the wrong length or offset and mismatched axes throw `DimensionMismatch`. Each message is tested with `@test_throws "message"`.
- **Thresholds.** Each wrapped functional applies its spec's "PureXC rule" through `xc_evaluate!`; the wrapper adds no threshold. DftFunctionals' internal threshold functions are not called.
- **Accuracy (user rulings of 2026-11-25).**
  - At plain inputs every entry the wrapper returns is `==` the entry of `xc_derivatives` at that point; the 1e-6 per-entry rule in `Float64` and the eps-counted `Float32` bounds are those PureXC's own suites prove.
  - A dual partial is a sum of m products (spec (E8)): bound kind (b), `c·eps(T)·m` relative to Σ|∂F/∂x_i·δx_i|, with c and m written next to the comparison.
  - Against Libxc (through DFTK): 1e-6 relative per entry above the thresholds, known differences counted by the existing mechanism, never excused.
  - Never raise a bound. Every comparison states its oracle and bound kind ((a), (b), (c) of `AGENTS.md`); `==` only where exact by construction.
- **Speed targets (user, 2026-12-03).** Every timed cell: speed-up ≥ 2.0 against Libxc and ≥ 1.05 against rustxc, both gates; 2.0 against rustxc is the goal, reported per cell. A cell at or below 1 against either reference, or below a target, is a stop that the task fixes before it commits; it is never deferred or accepted. "Meets the speed targets" means this, on the cell's minimum speed-up over the kept interleaved rounds, on both machines (the Linux x86 speed host and the Mac).
- **Speed measurement.** Interleaved arms in separate child processes, rotating order, medians of Chairmarks samples, one thread per child, speed-up = reference time / PureXC time, through `bench/libxc_speed.jl` and, on the speed host, `bench/remote_speed.sh`, as the base plan leaves them. The speed host's clock is locked and verified before and after each timing window. Host, directory, lock file and the rustxc library path and commit come from the environment and appear in no tracked file; code reaches the host only as git commits. A `Float32` cell above the functional's `_float32_max_order` is a `Float64` evaluation plus conversions; each task states this per functional. Bench windows on one machine are serialized through the coordinator.
- **Speed by design (user mandate, repeated 2026-12-03).** Every task that adds computing code (Tasks 2, 3, 4, 6): (1) states, before coding, its evaluation form (passes over the points, allocations per call, what is copied) and the cells it must beat; (2) profiles a throwaway version outside the repository against those cells on both machines before the test machinery (Step 0b); (3) measures its cells interleaved before the commit and commits only when every cell meets the targets, with the table (median [min, max] speed-up per reference and machine) in the commit body. The final speed task re-runs the whole gate; it does not repair cells.
  - **A/B of existing cells:** this plan changes no shared hot code. If a task finds it must (for example a new method in `array.jl`), that change carries an interleaved A/B of all existing cells against the base; a cell slower than at the base, or below a target, is a stop.
- **Standing rulings S1–S6 (coordinator, 2026-12-02; S5 replaced by the user mandate of 2026-12-03), binding on every task and fix round; apply them instead of stopping and record each use in the report:**
  - S1. A locator mismatch (file placement, a renamed constant, a symbol that moved, a DFTK or DftFunctionals name that differs at the pinned version) is not a stop. Follow the repository and the pinned package and note it in the report.
  - S2. Options that add an exemption, raise or loosen a bound, relabel a failing entry, or remove an assertion are rejected in advance. If another option fixes the cause inside the task's files without changing a signature the spec states, take it and report DONE_WITH_CONCERNS.
  - S3. Error from a formula's own evaluation: fix the formula, re-measure, set the bound from the new maximum and never above the old one.
  - S4. Exact zero by symmetry: fix the cause so the value is exactly zero and assert `==`. A bound that is vacuous: throw (fail-fast) with a tested message.
  - S5. Faster than the C and Rust references on every timed cell, by the speed targets. A cell below a target is a stop in every task, never handed on.
  - S6. Mutations inside a task: its new entries. The full runner runs once, in the gates task.
  - Stops that remain: a public signature or documented behavior in the spec must change; a new dependency beyond the three weak ones; two user rules conflict; clean room; a cell below a speed target; an unruled decision row.
- **Float32 stays Float32** as PureXC's array layer decides (`_float32_max_order`); the wrapper converts nothing.
- **Mutations for new math only:** the index maps of (E5), the contraction (E8) and its multiset positions (E9), the argument order of the meta-GGA inputs, the negative-density comparison, the hybrid refusal. Renaming and array creation are covered by value items, not mutations.
- **Indexing.** Generic: outputs are created with `similar` over `axes(ρ, 2)`; loops run over `axes`; no `1:size`, no hand-written linear-index arithmetic (the maps of (E5) are tuples of indices). No `@inbounds`.
- **Runs.** `--check-bounds=yes`. At most 4 threads. A full PureXC or PureTaylor suite on the shared Mac runs under the machine's suite lock (`flock` on the lock file the coordinator names), one at a time; a targeted test file needs no lock. Long jobs (the DFTK environment, the Libxc suite, the mutation runner) run in a 12 GB memory scope with a 6 GB heap hint. Every heavy run reports its peak resident memory (`/usr/bin/time -l`); no test is weakened to save memory. Long commands run in the foreground.
- **Comments and records.** Present tense, no history, no plan or task labels, no machine names or local paths. American spelling. `runic -i PureXC` before every commit. Commit by path. Subject ≤ 72 characters; the body ends with `Refs #7.`, then the trailers `Assisted-by: Claude <model> <noreply@anthropic.com>` and `Claude-Session: <url>`. A number a comment cites as measured comes from a committed script, named in the comment.

## Conventions fixed by this plan

- **New public names.** PureXC exports `dft_functional`. The extension exports nothing; `PureXCFunctional` is reached through `dft_functional` and `Base.get_extension`.
- **Name clashes.** `family`, `kind` and `energy_density` are exported by both packages. The extension always writes `PureXC.family`, `DftFunctionals.family` and so on; the documentation tells users to do the same.
- **Wrapper.** `PureXCFunctional{Family,Kind,F}` with fields `functional::F`, `identifier::Symbol`, `zero_negative::Bool`. `Family` and `Kind` come from dispatch on `F` so that `dft_functional(f)` is inferred concretely.
- **Arrays.** Restricted inputs are `1 × n` matrices; the wrapper passes PureXC the vector `view` of row 1 (for an `Array`, the `vec`, which shares memory and keeps the dense path). Polarized inputs are passed as they are. `e` is `dropdims` of PureXC's `1 × n` output.
- **Bench form.** `bench/libxc_speed.jl` gains a PureXC-side form selected by `PUREXC_SPEED_FORM=dftfunctionals`: the same functionals, spin cases, number types, points and reference arms; the PureXC arm calls the interface function of the cell's order on matrices, results allocated by the call. A fourth order label, `dual1`, is `potential_terms` on `Dual{Nothing,Float64,1}` matrices against the references' order 0–2 call.

## Review Focus

1. **The αβ component and the factor conventions (spec (E1), (E4)).** `Vσ[2, :]` is PureXC's `vsigma` αβ entry unchanged, and `Vσσ[2, 2]` its `v2sigma2` αβ·αβ entry unchanged: at the polarized `pbe_c` point of Task 2, `Vσ = (0.0070763332643818322, 0.014152666528763664, 0.0070763332643818322)` and `Vσσ[2, 2] = −0.014015631483730294`, against `BigFloat` central differences of the wrapper's own `energy_density` (a reference that shares no layout code).
2. **The kernel maps (E5).** `Vρσ[s, t]` is row `3(s − 1) + t`, not the column-major reshape: at the `pbe_x` point `Vρσ[1, 1] = 0.064973762395860127`, `Vρσ[2, 3] = 0.10180428758260977`, and `Vρσ[1, 3] == Vρσ[2, 1] == 0`. `Vρρ` and `Vσσ` are symmetric with `==`.
3. **Orders 0 and 1 copy nothing.** The arrays returned are the arrays `xc_evaluate!` filled; one allocation per output field and none per point, proved with StrictModeTest on the fill functions and counted on the call.
4. **Duals never enter PureXC, and the contraction is (E8).** At the `pbe_c` point with δx = (1, −0.5, 0.25, 0.125, −0.75) the partial of `e` is −0.032251672332595432 and of `Vρ` (0.10754519726938838, −0.1286272575806478). Depth 2 uses order k + 2. A cut-off point gives partials `== 0`.
5. **Meta-GGA argument order (Task 6).** The interface's (ρ, σ, τ, Δρ) reaches PureXC as (ρ, σ, Laplacian, τ); a test functional whose τ and Laplacian derivatives differ pins it.
6. **The closure.** `Pkg.develop` of PureXC alone resolves to no `_jll` and no `Artifacts.toml` after `[weakdeps]` is added, and the extension loads only DftFunctionals, ForwardDiff and GPUArraysCore.
7. **Each task's evaluation form** matches its code, and its commit body shows every one of its cells meeting the speed targets on both machines.
8. **Fail-fast surface.** Negative density (D1), hybrid (D2), device array (D3), non-empty parameters (D8), wrong spin axis: each throws its tested message before any output is written.

Each line has its pinning test in the owning task (2, 2, 2, 3, 6, 1 and 7, every task, 1–2).

## Files shared between tasks

| Task | Files |
|---|---|
| 1 | `Project.toml`, `src/PureXC.jl`, `ext/PureXCDftFunctionalsExt/PureXCDftFunctionalsExt.jl`, `ext/PureXCDftFunctionalsExt/wrapper.jl`, `test/Project.toml`, `test/dftfunctionals_tests.jl`, `test/quality_tests.jl` |
| 2 | `ext/PureXCDftFunctionalsExt/evaluate.jl`, `test/dftfunctionals_tests.jl`, `bench/Project.toml`, `bench/libxc_speed.jl`, `test/mutation/mutations.toml` |
| 3 | `ext/PureXCDftFunctionalsExt/duals.jl`, `test/dftfunctionals_dual_tests.jl`, `bench/libxc_speed.jl`, `test/mutation/mutations.toml` |
| 4 | `ext/PureXCDftFunctionalsExt/evaluate.jl`, `test/dftfunctionals_tests.jl`, `bench/libxc_speed.jl` |
| 5 | `test/dftk/Project.toml`, `test/dftk/runtests.jl`, `test/dftk/silicon.jl`, `.github/workflows/CI.yml` |
| 6 | the three extension files, both test files, `test/dftk/runtests.jl`, `bench/libxc_speed.jl`, `test/mutation/mutations.toml` |
| 7 | `test/strict/workload.jl`, `test/strict_tests.jl`, `test/quality_tests.jl`, `test/coverage/thresholds.toml`, `test/mutation/mutations.toml`, `bench/results/`, `docs/src/accuracy.md` |
| 8 | `docs/src/dftfunctionals.md`, `docs/src/{index,api}.md`, `docs/make.jl`, `AGENTS.md`, `README.md`, the design document (D10) |

(Paths under `PureXC/` unless rooted.)

---

### Task 0: Preconditions and rulings

**Files:** none edited.

- [ ] **Step 1:** Confirm on `origin/main`: the two-line StrictMode policy with no `@strict_exempt` in `PureXC/src`; the bench with the rustxc arm, gated `Float32` cells and the remote script; the latest speed records with every existing cell meeting the speed targets on both machines. Otherwise stop and report which is missing.
- [ ] **Step 2:** Re-measure the closures of spec section 3.1 with the script the spec describes (fresh environments, `JULIA_PKG_PRECOMPILE_AUTO=0`): PureXC alone 16 packages and no `_jll`; DftFunctionals 0.3.3 with `OpenSpecFun_jll`. A different count is reported (S1); a `_jll` in PureXC's own closure is a stop.
- [ ] **Step 3:** The coordinator rules D1–D15 and Q14 and records them in the ledger. Record which of the GGA-hybrids, meta-GGA, M06, range-separated and VV10 plans have landed.

### Task 1: The extension, the wrapper type and its traits

**Files:** Create `ext/PureXCDftFunctionalsExt/PureXCDftFunctionalsExt.jl` (module, imports, includes, the two policy lines last), `ext/PureXCDftFunctionalsExt/wrapper.jl`, `test/dftfunctionals_tests.jl`. Modify `Project.toml` (`[weakdeps]` DftFunctionals, ForwardDiff, GPUArraysCore; `[extensions]` `PureXCDftFunctionalsExt = ["DftFunctionals", "ForwardDiff", "GPUArraysCore"]`; `[compat]` `DftFunctionals = "0.3.3"`, `ForwardDiff = "1"`, `GPUArraysCore = "0.1, 0.2"`), `src/PureXC.jl` (`dft_functional`, export), `test/Project.toml` (DftFunctionals, GPUArraysCore; ForwardDiff is there), `test/quality_tests.jl`.

**Interfaces:**
- Consumes: `PureXC.family`, `PureXC.kind`, `exx_fraction` (and `pt2_fractions`, `exact_exchange`, `nlc_parameters` where present, D15), the named constructors.
- Produces:
  - `dft_functional(f; negative_density = :throw, semilocal_only = false)` in PureXC, documented there. Without the extension its method throws `ArgumentError("xc: dft_functional needs DftFunctionals.jl; load it with `using DftFunctionals`")`. The extension adds the method for `f::AbstractFunctional`.
  - `PureXCFunctional{Family,Kind,F}`; `DftFunctionals.identifier`; `parameters` left to DftFunctionals' default; `DftFunctionals.change_parameters(w::PureXCFunctional, p; keep_identifier = false)`; `Base.show` left to DftFunctionals (prints the identifier).
  - `_identifier(f)`: the table of spec section 8, one method per functional type, comparing `f === constructor(T)` for each named constructor of that type; `_custom` otherwise; D6 for an `XC`.

- [ ] **Step 1: Failing tests** (`test/dftfunctionals_tests.jl`, items tagged as the repository tags value items).
  - Traits: `DftFunctionals.family(dft_functional(lda_x())) == :lda`, `kind == :x`; `lda_c_pw` `(:lda, :c)`; `pbe_x` `(:gga, :x)`; `pbe_c` `(:gga, :c)`; `pbe()` `(:gga, :xc)`; `XC(((1, lda_x()), (1, lda_c_pw())))` `(:lda, :xc)`. `needs_σ` false, true; `needs_τ`, `needs_Δρ` false; `has_energy` true.
  - Identifiers: `:lda_x`, `:lda_c_vwn`, `:lda_c_vwn_rpa`, `:lda_c_pw`, `:lda_c_pw_mod`, `:gga_x_pbe`, `:gga_x_b88`, `:gga_c_pbe`, `:gga_c_lyp` for the nine named constructors in `Float64` and in `Float32`; `:gga_x_pbe_custom` for a `PBEExchange` built with κ = 1.245 (a parameter of the test, not a named variant); `:gga_xc_custom` for `pbe()`; `:lda_xc_custom` for the LDA sum; `sprint(show, dft_functional(pbe_x())) == "gga_x_pbe"`.
  - Completeness: every exported name of PureXC that is a function with a method `(::Type)` returning an `AbstractFunctional` and is not an `XC` builder has an identifier that does not end in `_custom`. The item lists the names it found, so a functional added later without a row fails it.
  - Inference: `@inferred dft_functional(pbe_x())`, `@inferred dft_functional(pbe())`, and the wrapper is `isbits` for an isbits functional.
  - Hybrid (D2): `dft_functional(b3lyp())` throws an `ArgumentError` whose message starts with `"xc: "` and contains `exact-exchange fraction 0.2` and `semilocal_only` (three `@test_throws` on the three substrings); `dft_functional(b3lyp(); semilocal_only = true)` has identifier `:hyb_gga_xc_b3lyp`, family `:gga`, kind `:xc`. A test-only GGA term with a nonzero `exx_fraction` (not an `XC`) is refused the same way.
  - Range-separated and nonlocal parts (D15), each only if the plan that adds the part has landed (otherwise that plan's last task adds the item): `dft_functional(wb97x_d())` throws `"xc: "` with `0.2` (ω), `0.222036` and `1.0` in the message (ω = 0.2 bohr⁻¹, short-range fraction c_x = 0.222036 and full long-range exact exchange: Chai and Head-Gordon, Phys. Chem. Chem. Phys. 10, 6615 (2008), doi:10.1039/B810189B, Table I; recorded in `specs/hyb/hyb_gga_xc_wb97x_d.md`) and never calls `exx_fraction` (which throws for it); a test-only `XC` holding a VV10 pair throws with b and C in the message; both are accepted with `semilocal_only = true`.
  - Parameters (D8): `isempty(DftFunctionals.parameters(w))`; `DftFunctionals.change_parameters(w, DftFunctionals.parameters(w)) === w`, also with `keep_identifier = true`; a non-empty `ComponentArray` or `NamedTuple` throws `"xc: "` with the functional's identifier in the message.
  - Keyword: `negative_density = :clamp` throws `ArgumentError` naming `:throw` and `:zero`.
  - Without the extension (a child process that loads PureXC only): `dft_functional(lda_x())` throws the message above.
  - Closure (`test/quality_tests.jl`): the existing item "core closure is binary-free" still passes; a new item parses `Project.toml` and asserts `[deps]` is exactly PureTaylor, StrictMode, TypeContracts, that `[weakdeps]` is exactly DftFunctionals, ForwardDiff, GPUArraysCore, each with a `[compat]` entry, and that a child process which loads PureXC alone has no module named DftFunctionals, ForwardDiff or GPUArraysCore in `Base.loaded_modules`. The item "Libxc is not a dependency" is unchanged and passes.
- [ ] **Step 2: Implement.** No evaluation method yet: `energy_density`, `potential_terms` and `kernel_terms` on the wrapper are not defined in this task, and an item asserts that calling one throws rather than falling into DftFunctionals' generic ForwardDiff path (a `MethodError` from `DftFunctionals.energy` is the expected failure; the item is replaced in Task 2).
- [ ] **Step 3: Gates of the task.** `Aqua.test_all(PureXC)` (weak-dependency compat, ambiguities with the extension loaded: the item loads DftFunctionals first), ExplicitImports on the extension module, StrictModeTest proof that `dft_functional` and the trait methods are type-stable and box nothing.
- [ ] **Step 4: Speed.** No timed cell: the task adds no code on the evaluation path.
- [ ] **Step 5: Mutations (S6):** the hybrid comparison (`!= 0` against `== 0`), the `===` of `_identifier` (default against custom). **Commit** `Add the DftFunctionals extension and its wrapper type`.

### Task 2: Evaluation on plain arrays (LDA and GGA)

**Files:** Create `ext/PureXCDftFunctionalsExt/evaluate.jl`. Modify `test/dftfunctionals_tests.jl`, `bench/Project.toml` (DftFunctionals, ForwardDiff), `bench/libxc_speed.jl` (the form of "Conventions"), `test/mutation/mutations.toml`.

**Interfaces:**
- Consumes: `xc_outputs`, `xc_evaluate!`, the output names of `docs/src/outputs.md`.
- Produces, for `w::PureXCFunctional{:lda}` with `ρ::AbstractMatrix{<:Real}` and `w::PureXCFunctional{:gga}` with `ρ, σ::AbstractMatrix{<:Real}`:
  - `DftFunctionals.energy_density` → `e`;
  - `DftFunctionals.potential_terms` → `(; e, Vρ)` or `(; e, Vρ, Vσ)`;
  - `DftFunctionals.kernel_terms` → `(; e, Vρ, Vρρ)` or `(; e, Vρ, Vσ, Vρρ, Vρσ, Vσσ)`;
  - the same three on `AbstractGPUArray` inputs: the refusal of D3;
  - `_inputs(w, ρ, σ...)`: the spin-axis check and the restricted row view; `_expand_kernel!(Vρρ, Vρσ, Vσσ, out)`: the maps of (E5) as index tuples; `_zero_negative!` / the copy D1 needs.
  - DftFunctionals' methods that drop unused trailing arguments (`σ`, `τ`, `Δρ`, `nothing`) reach these without a method of ours.

- [ ] **Step 0: Evaluation form** (written before any code). Orders 0–1: one `xc_outputs` (one allocation per field), one `xc_evaluate!` (PureXC's single pass, validation included), a `NamedTuple` of the same arrays; no second pass over the points. Order 2: the same into PureXC's layout, then one pass that writes 1 + 1 + 1 (restricted) or 4 + 6 + 9 (polarized GGA) numbers per point into the three squares; the first-order arrays are returned uncopied. `negative_density = :zero`: one extra pass that copies ρ only when a negative value is present (found by the same scan), so the default path and non-negative inputs pay one comparison per component. Cells to beat: for every functional of the bench, restricted and polarized, `Float64` and `Float32`, orders 0, 1, 2, the Libxc and rustxc times of the existing cells.
- [ ] **Step 0b: Profile.** A throwaway wrapper (outside the repository) around `xc_outputs` + `xc_evaluate!` + the order-2 expansion, timed interleaved against the Libxc and rustxc arms for `lda_x` (the cheapest functional, where the fixed work weighs most) and `pbe_c`, both spins, orders 0–2, both number types, both machines. Not meeting the speed targets with margin: measure the allocation and the expansion pass apart to say which costs, and change the form (for example, the order-2 expansion fused into the fill, or fewer intermediate arrays) until every cell meets the targets; the task does not go on to Step 1 before it does. A form that would need a signature the spec states to change is a stop with the profile.
- [ ] **Step 1: Failing tests.** References are 256-bit `BigFloat` central differences (step 1e-25) of `PureXC.energy_density`, computed by room 1; bound (a) 1e-6 relative per entry unless stated.
  - Polarized `pbe_c`, one point ρ = (0.3, 0.2), σ = (0.2, 0.1, 0.3) as `2 × 1` and `3 × 1` matrices: `e = −0.02630264570636532`; `Vρ = (−0.077127075445178245, −0.093288972857356531)`; `Vσ = (0.0070763332643818322, 0.014152666528763664, 0.0070763332643818322)`; `Vρρ = [0.068505287472182722 −0.073974273030948029; −0.073974273030948029 0.11231901611837664]`; `Vρσ` row 1 `(−0.0082110931269266194, −0.016422186253853239, −0.0082110931269266194)`, row 2 `(−0.0060260940379541789, −0.012052188075908358, −0.0060260940379541789)`; `Vσσ` rows `(−0.0035039078709325736, −0.0070078157418651471, −0.0035039078709325736)`, `(−0.0070078157418651471, −0.014015631483730294, −0.0070078157418651471)`, `(−0.0035039078709325736, −0.0070078157418651471, −0.0035039078709325736)`.
  - Polarized `pbe_x`, same point: `e = −0.30683490302791844`; `Vρ = (−0.81664755861073357, −0.68263051500861871)`; `Vσ = (−0.016015175074562096, 0, −0.023814258432309578)` with the αβ entry `== 0`; `Vρρ` diagonal `(−1.0228950871601219, −1.5449346753448034)`, off-diagonal `== 0`; `Vρσ[1, 1] = 0.064973762395860127`, `Vρσ[2, 3] = 0.10180428758260977`, the other four `== 0`; `Vσσ[1, 1] = 0.0034901963387339217`, `Vσσ[3, 3] = 0.014239358824863524`, the other seven `== 0`.
  - Polarized LDA at ρ = (0.3, 0.2): `lda_x` `e = −0.2957123270014026`, `Vρ = (−0.83056611841541483, −0.72556633571956197)`, `Vρρ` diagonal `(−0.92285124268379426, −1.2092772261992699)`, off-diagonal `== 0`; `lda_c_pw` `e = −0.032344807881554034`, `Vρ = (−0.06551952307175736, −0.083180505185589851)`, `Vρρ = [0.04408576445097364 −0.10375696273662799; −0.10375696273662799 0.10845169749262273]`.
  - Restricted at n = 0.5 (σ = 0.9 for the GGAs), `1 × 1` matrices: `lda_x` `(e, Vρ, Vρρ) = (−0.29309724067378951, −0.78159264179677201, −0.52106176119784797)`; `lda_c_pw` `(−0.032784369690000023, −0.073558108258621302, −0.01677645875576475)`; `pbe_x` `e = −0.30232526769856061`, `Vρ = −0.75891186681664158`, `Vσ = −0.0098518431346222377`, `Vρρ = −0.61229204295247697`, `Vρσ = 0.022156416335010268`, `Vσσ = 8.5732611610743752e-4`; `pbe_c` `e = −0.025345396041641766`, `Vρ = −0.085871658432286113`, `Vσ = 0.0064847231214886772`, `Vρρ = 0.0024376318143409887`, `Vρσ = −0.0046870136514410394`, `Vσσ = −0.0029722427567078222`. `pbe()` restricted: `e = −0.3276706637402024` (the sum of the two rows), and `potential_terms(dft_functional(pbe()), …)` equals the key-by-key sum of the two wrapped terms within 4 eps relative, (b) one addition.
  - Exactness: on 64 points drawn from the oracle grid (restricted and polarized, each of the nine functionals and `pbe()`), every entry of every interface array `==` the corresponding entry of `xc_derivatives(f, Val(k), …)` through the maps of (E5), for k = 0, 1, 2, in `Float64` and in `Float32` (with `Float32` functionals).
  - Shapes and types: `e` is an `AbstractVector` of length n_p; `Vρ` `(s_ρ, n_p)`; `Vσ` `(s_σ, n_p)`; `Vρρ` `(s_ρ, s_ρ, n_p)`; `Vρσ` `(s_ρ, s_σ, n_p)`; `Vσσ` `(s_σ, s_σ, n_p)`; element type by D4 (`Float32` functional and arrays give `Float32`; `Float64` functional with `Float32` arrays gives `Float64`). `Vρρ` and `Vσσ` symmetric with `==`.
  - DFTK's call forms: `potential_terms(w_lda, ρ, nothing, nothing, nothing)`, `potential_terms(w_gga, ρ, σ, nothing, nothing)` and `energy_density` likewise return the same arrays as the short forms.
  - Generic indexing: `OffsetArray` inputs with the point axis offset give outputs whose point axis is `axes(ρ, 2)` and whose values `==` the `Array` results; `view` inputs (a column range of a larger matrix) likewise; an `OffsetArray` whose spin axis is offset throws `DimensionMismatch` with both axes in the message; ρ of 3 rows, or σ of 2 rows, or σ of 3 rows with ρ of 1 row, throws `DimensionMismatch`.
  - Thresholds: a restricted `lda_x` point at n = 1e-16 gives `e`, `Vρ`, `Vρρ` all `== 0`; polarized `pbe_x` at (0.1, 0) with σ = (0.1, 0, 0) gives the β entries of `Vρ` and `Vσ` `== 0` and every entry `==` `xc_derivatives` at that point (room 1 read `e = −0.0491831859971435` and `Vρ_α = −0.5235605722166167` from PureXC there; the two numbers are a record, not an independent oracle).
  - Negative density (D1): default, `potential_terms(dft_functional(lda_x()), fill(-1e-12, 1, 1))` throws `"xc: ρ = -1.0e-12 is negative"`; with `negative_density = :zero` every output of that point `== 0`; polarized `pbe_x` at ρ = (0.1, −1e-12), σ = (0.1, 0, 0) with `:zero` is bit-identical to the point (0.1, 0) of the thresholds item, and the caller's ρ array is unchanged; a negative `σ_αα` and a NaN density throw under both settings.
  - Device arrays (D3): a test-only `struct` subtyping `GPUArraysCore.AbstractGPUArray` (two dimensions, backed by an `Array`) makes each of the three functions throw `"xc: device arrays are not supported through DftFunctionals"` for the LDA and the GGA wrapper; `Aqua`'s ambiguity check with the extension loaded finds none.
  - `BigFloat` arrays (open item 2): `potential_terms(dft_functional(pbe_c()), big.(ρ), big.(σ))` at the polarized point equals the `BigFloat` references above to 1e-60 relative, or the item is replaced by the tested refusal and the failure reported.
  - Allocation: the fill functions (`_expand_kernel!` and the negative-density copy) pass `@test_noalloc`; a `potential_terms` call on 10⁴ polarized points allocates the three output arrays and nothing that grows with the number of points beyond them (allocated bytes ≤ output bytes + a constant measured and written in the comment).
- [ ] **Step 2: Implement** from Step 0. The restricted row view of an `Array` is its `vec`.
- [ ] **Step 3: Measure** the allocation constant of the last item and the per-point cost of the order-2 expansion (a committed script `test/scans/dftfunctionals_overhead.jl`, named in the comments that cite its numbers).
- [ ] **Step 4: Speed.** Cells: every functional of the bench × {restricted, polarized} × {`Float64`, `Float32`} × {`energy_density`, `potential_terms`, `kernel_terms`}, against Libxc and rustxc, interleaved, both machines (clock lock verified before and after on the speed host). Every cell meets the speed targets; table in the commit body. A cell below a target: stop with the per-pass split of Step 3.
- [ ] **Step 5: Mutations (S6):** each index of the maps of (E5) (r, the row of `Vρσ`, q: one entry per mutation, each killed by the `pbe_c` or `pbe_x` item, whose entries differ pairwise except where the functional's own symmetry makes them equal; an index whose mutation the `pbe_c` point cannot see is paired with the `pbe_x` or `lyp_c` exactness item that does); the negative-density comparison (`< 0` against `<= 0`, killed by the bit-identity item at exactly 0). **Commit** `Evaluate wrapped LDA and GGA functionals` with the speed table.

### Task 3: Dual inputs

**Files:** Create `ext/PureXCDftFunctionalsExt/duals.jl`, `test/dftfunctionals_dual_tests.jl`. Modify `bench/libxc_speed.jl` (order label `dual1`), `test/mutation/mutations.toml`.

**Interfaces:**
- Consumes: Task 2's functions, `ForwardDiff.Dual`, `ForwardDiff.value`, `ForwardDiff.partials`.
- Produces: the three interface functions for inputs of which at least one has a `Dual` element type, any tag, any number of partials N, any nesting depth d: values and partials are split once per level; PureXC is called once, at order k + d, on the innermost values; each level contracts by (E8) and (E9) and rebuilds duals with the caller's tag. `_child(field, entry, variable)`: the position in the next-order field of the multiset with one more label (E9), as a pure function of integers. A plain array next to dual arrays has zero partials.

- [ ] **Step 0: Evaluation form.** d = 1: one pass that splits ρ and σ into value arrays and N partial arrays (or reads partials in the contraction loop directly from the dual arrays, to be decided by Step 0b), one `xc_evaluate!` at order k + 1, one pass that contracts and writes the dual outputs. Per point and partial the contraction is m multiply-adds per output entry (m = 1 or 2 for LDA, 2 or 5 for GGA). The interface-layout arrays of the dual result are written directly (no intermediate `kernel_terms` squares). d > 1 recurses; it is not a timed cell. Cells to beat: `dual1` for every functional of the bench, both spins, `Float64`, against the references' order 0–2 call.
- [ ] **Step 0b: Profile** the two forms of Step 0 (split first; read in the loop) outside the repository for `lda_x` and `pbe_c`, both spins, both machines, against the Libxc and rustxc order-2 cells. Take the faster; if neither meets the targets with margin, find a form that does (the contraction fused into the evaluation pass, partials read in blocks of N) before Step 1. A form that would need a signature the spec states to change is a stop with the profile.
- [ ] **Step 1: Failing tests.** References by room 1: `BigFloat` central differences along the direction δx; bound (a) 1e-6 relative unless stated.
  - Polarized `pbe_c` at ρ = (0.3, 0.2), σ = (0.2, 0.1, 0.3), one partial with δx = (δρ_α, δρ_β, δσ_αα, δσ_αβ, δσ_ββ) = (1, −0.5, 0.25, 0.125, −0.75): `potential_terms` values `==` Task 2's; partial of `e` = −0.032251672332595432; of `Vρ` = (0.10754519726938838, −0.1286272575806478); of `Vσ` = (−0.0043220691402163867, −0.0086441382804327734, −0.0043220691402163867). `energy_density` on the same duals: the same `e` partial.
  - Polarized `pbe_x`, same point and δx: partial of `e` = −0.46147540105083251; of `Vρ` = (−1.006651646561157, 0.69611412198544442); of `Vσ` = (0.065846311480543596, 0, −0.061581662909952525), the αβ partial `== 0`.
  - Against PureXC's own next order, (b) `4·eps·m` relative to Σ|term| with m the number of inputs: on 64 grid points, for each functional and N = 3 random partials, every partial of every output of `potential_terms` equals the contraction of `xc_derivatives(f, Val(2), …)` computed in the test in `BigFloat` from PureXC's `Float64` outputs.
  - `kernel_terms` on duals (order 3): restricted `pbe_x` at (0.5, 0.9) with δn = 1, δσ = 0: the partial of `Vρρ` equals `xc_derivatives(pbe_x(), Val(3), 0.5, 0.9).v3rho3` (1.1670470315062005) and of `Vρσ` equals `v3rho2sigma` (−0.07305367518810368), (b) 4 eps.
  - Depth 2 (DFTK's energy path): restricted `pbe_x`, ρ = Dual(Dual(0.5, 1), Dual(1, 0)), σ = Dual(Dual(0.9, 0), Dual(0, 0)): `energy_density` gives value −0.3023252676985606, both first partials −0.7589118668166417 and the second partial −0.6122920429524769 (PureXC's `e`, `vrho`, `v2rho2`), (b) 4 eps; `potential_terms` at depth 2 gives the second partial of `Vρ` equal to `v3rho3`.
  - Mixed: ρ dual and σ plain gives the same result as σ dual with zero partials, `==`; two different tags in one call throw ForwardDiff's own tag error or a tested `"xc: "` message (the implementer states which and tests it).
  - Thresholds: a cut-off point (restricted `lda_x`, n = 1e-16, δn = 1) gives value and partial `== 0` in every output; with `negative_density = :zero`, ρ = Dual(−1e-12, 1) gives the outputs of ρ = Dual(0.0, 1) bit for bit.
  - Tag and N: the result's element type is the input's dual type (same tag, same N) over PureXC's result type; N = 1, 2 and 3 agree partial by partial.
  - `_child` (E9): for orders 1–3 and both families, enumerated against a brute-force list of multisets built in the test.
  - Inference and allocation: `@inferred` on each function at d = 1 and d = 2; the contraction loops pass `@test_noalloc`.
- [ ] **Step 2: Implement** from Step 0.
- [ ] **Step 3: Measure** the contraction's per-point cost (appended to `test/scans/dftfunctionals_overhead.jl`).
- [ ] **Step 4: Speed.** Cells: `dual1` × every functional of the bench × {restricted, polarized}, `Float64`, against Libxc's and rustxc's order 0–2 call, interleaved, both machines; every cell meets the speed targets; table in the commit body.
- [ ] **Step 5: Mutations (S6):** a wrong `_child` position (one per family), a dropped term of the contraction (the σ_αβ term, killed by the `pbe_c` partials), a swapped pair of partial indices for N > 1, the depth-2 order (k + 1 against k + 2). **Commit** `Evaluate wrapped functionals on dual numbers` with the speed table.

### Task 4: Sums and several functionals in one call

**Files:** Modify `ext/PureXCDftFunctionalsExt/evaluate.jl`, `test/dftfunctionals_tests.jl`, `bench/libxc_speed.jl`.

**Interfaces:**
- Consumes: Tasks 2–3.
- Produces: nothing new in the interface. This task proves and times the two ways a caller combines terms: one wrapped `XC` (PureXC adds), and a list of wrapped functionals added by the caller (DFTK's `mergesum`: key-wise broadcast addition, a missing key contributing nothing).

- [ ] **Step 0: Evaluation form.** A wrapped `XC` costs one evaluation of the sum (PureXC's composite layer) and one set of output arrays; a list of n terms costs n evaluations, n sets of arrays and n − 1 additions over the points. The documentation recommends the first. Cells to beat: the bench's composite cells (`pbe`, `b3lyp` with `semilocal_only = true`, and every other composite the bench lists) through each interface function and `dual1`, against the bench's composite reference arms.
- [ ] **Step 1: Failing tests.**
  - `potential_terms(dft_functional(pbe()), ρ, σ)` at the two points of Task 2 equals the key-wise sum of the `pbe_x` and `pbe_c` results within 4 eps relative per entry (b); restricted `e = −0.3276706637402024`, `Vρ = −0.8447835252489279`, `Vσ = −0.003367120013133559` (the sums of Task 2's rows, (a) 1e-6).
  - A mixed-family list: the key-wise sum of an LDA result `(; e, Vρ)` and a GGA result `(; e, Vρ, Vσ)` with a `mergesum` written in the test as DFTK's is (union of keys, broadcast `+`) has `Vσ` equal to the GGA's and `e`, `Vρ` equal to the sums; shapes unchanged.
  - A wrapped LDA+GGA `XC` (`XC(((1, lda_x()), (1, pbe_c())))`) has family `:gga` and evaluates with σ.
- [ ] **Step 2: Implement** only what a test requires (the expectation is: nothing).
- [ ] **Step 3: Speed.** The composite cells of Step 0, both spins, both number types, orders 0–2 and `dual1`, both machines; every cell meets the speed targets; table in the commit body. **Commit** `Check and time wrapped sums`.

### Task 5: The DFTK check

**Files:** Create `test/dftk/Project.toml` (DFTK `= 0.8.2`, DftFunctionals, ForwardDiff, PseudoPotentialData, PureXC and PureTaylor by `[sources]` path, Test; `julia = "1.13"`), `test/dftk/silicon.jl` (the system of spec section 10 and the four cases), `test/dftk/runtests.jl`. Modify `.github/workflows/CI.yml` (a job "PureXC with DFTK (Julia 1.13)", `--check-bounds=yes`, one FFT and one BLAS thread).

**Interfaces:**
- Consumes: `dft_functional`; DFTK's `model_DFT`, `PlaneWaveBasis`, `self_consistent_field`, `guess_density`, `energy_hamiltonian`, `DFTK.total_local_potential`, `DFTK.apply_kernel`, `LDA()`, `PBE()`, `PseudoFamily`; DftFunctionals' `DftFunctional`.
- Produces: the comparison of spec section 10 as test sets; a printed table of measured differences; the peak resident memory of the run.

- [ ] **Step 1: Failing tests** (reference values of spec section 10, measured by room 1 with DFTK's own functionals).
  - Pins of the reference runs: case A total −8.501385062086, `Xc` −3.110955292999; case B total −8.439299435512, `Xc` −3.105633020273; case C `Xc` −3.067543129948, potential at (1, 1, 1) (−0.5593634571537438, −0.5247329725646432), Σ|V| 20984.6532446151, δV at (1, 1, 1) (−8.962877903390144e-5, 1.77923303437749e-4), Σ|δV| 5.045156797412; case D `Xc` −3.055911408073, potential (−0.5808386420460243, −0.5449708634029166), Σ|V| 20537.5349348474, δV (−9.29425198244623e-5, 1.8592331067646755e-4), Σ|δV| 5.624034611050. Tolerance of the pins by D12: measured on both machines first (Step 3), rule (c).
  - PureXC against the reference, same process: cases A and B with `functionals = [dft_functional(lda_x()), dft_functional(lda_c_pw())]` and `[dft_functional(pbe_x()), dft_functional(pbe_c())]`: total and `Xc` energies; cases C and D: `Xc` energy, the whole local-potential array and the whole δV array (maximum absolute difference). Tolerances by rule (c) from Step 3, the energy tolerances never above the ceiling 1e-6·|E_xc| ≈ 3.1e-6 hartree. A measured difference above a ceiling is a stop, to be explained before any tolerance is written.
  - Interface level, on the ρ and σ matrices DFTK builds in cases C and D (`DFTK.LibxcDensities` or the matrices recomputed in the test, S1): the wrapper's `potential_terms` against DFTK's Libxc functional (`DFTK.DispatchFunctional(:gga_x_pbe)` and the other three), every entry of `e`, `Vρ`, `Vσ` within 1e-6 relative at points above the functional's thresholds (a), differences counted as the Libxc suite counts them; and `==` against `xc_derivatives` point by point.
  - DftFunctionals' own functionals at the restricted matrices of cases A and B (`DftFunctional(:lda_x)`, `:lda_c_pw`, `:gga_x_pbe`, `:gga_c_pbe`): `potential_terms` and `kernel_terms` entry by entry, tolerance by rule (c) from Step 3, with the largest difference per functional printed.
  - The dual path inside DFTK is the kernel of cases C and D (DFTK applies the kernel by calling `potential_terms` on duals); an item asserts through a counting wrapper type defined in the test that the wrapper's dual method ran.
  - One wrapped `XC` against the list: case B with `[dft_functional(pbe())]` gives the total energy of the two-functional run within the SCF tolerance, (c).
  - Mixed list (spec Q5): `[dft_functional(pbe_x()), :gga_c_pbe]` in case B's basis, one `energy_hamiltonian` call. The item records what happens (an error, or an energy that differs from case B's reference) with `@test_broken` or `@test_throws` according to the measurement of Step 3, and the documentation of Task 8 states it. It does not change the wrapper.
- [ ] **Step 2: Implement** the script; nothing in the extension is expected to change. A change it does need goes back to Task 2 or 3's files with that task's tests extended.
- [ ] **Step 3: Measure**, on the Mac and, when the coordinator provides one, on a second machine (tests only there, no timing): every difference of Step 1 and the spread of the pins between the machines and between 1 and 4 threads; write each measured maximum in the comment beside its tolerance. Report the peak resident memory (`/usr/bin/time -l`; room 1 measured 3.27 GB for three SCF runs with compilation) and the wall time. If negative densities occur in any case, report the count; none occurred in room 1's runs.
- [ ] **Step 4: Speed.** No new cell: the interface cells are Tasks 2–4's. Reported, not gated: the wall time of `potential_terms` for case D's 27000 points through the wrapper and through DFTK's Libxc functional, medians of Chairmarks samples in one process (a single-process number cannot gate; the gated comparison is the interleaved bench).
- [ ] **Step 5: Commit** `Check the wrapped functionals with DFTK` with the table of differences, the memory and the times.

### Task 6: Meta-GGA families (after the meta-GGA plan)

**Files:** Modify the three extension files, both test files, `test/dftk/runtests.jl`, `bench/libxc_speed.jl`, `test/mutation/mutations.toml`.

**Interfaces:**
- Consumes: `AbstractMGGA`, `uses_laplacian`, the meta-GGA output names and array layout of the meta-GGA plan ("Conventions fixed by this plan" there).
- Produces: families `:mgga` (`ρ, σ, τ`) and `:mggal` (`ρ, σ, τ, Δρ`, passed to PureXC as ρ, σ, Laplacian, τ); `potential_terms` adds `Vτ` (and `Vl`); `kernel_terms` adds the squares of D7; the dual path over all input kinds; identifiers `mgga_x_tpss`, `mgga_c_tpss`, `mgga_x_scan`, `mgga_c_scan`.

- [ ] **Step 0: Evaluation form**, as Task 2's with τ (and the Laplacian): orders 0–1 uncopied; order 2 one expansion pass. Cells: every meta-GGA of the bench through the three functions and `dual1`.
- [ ] **Step 0b: Profile** for the cheapest meta-GGA of the bench, both spins, both machines.
- [ ] **Step 1: Failing tests.** The values are computed by the implementer's test from `BigFloat` central differences of `PureXC.energy_density` at ρ = (0.3, 0.2), σ = (0.2, 0.1, 0.3), τ = (0.25, 0.2) for `tpss_x`, `tpss_c`, `scan_x`, `scan_c` (room 1 could not compute them: the functionals are not on `main`); the item states the step and the 1e-6 bound, and the reviewer re-derives two entries independently. Exactness `==` against `xc_derivatives` as in Task 2. Argument order (Review Focus 5): the meta-GGA plan's test-only functional with a Laplacian (`ToyLapl`, coefficients a ≠ b) through the wrapper gives `Vl` equal to its Laplacian derivative and `Vτ` to its τ derivative; swapping the two inputs changes the result. DFTK's call forms with `nothing` for an unused Δρ. The τ cap and floor points of the meta-GGA specs through the wrapper equal PureXC's outputs with `==`. Interface level against DFTK's Libxc functional for `:mgga_x_scan` and `:mgga_c_scan` on case D's ρ and σ with τ = τ_W + τ_unif per channel, 1e-6 above the thresholds, the specs' known-difference populations counted.
- [ ] **Step 2: Implement.** **Step 3: Measure** the overhead script's meta-GGA rows.
- [ ] **Step 4: Speed.** The cells of Step 0, both spins, both number types, both machines; every cell meets the speed targets; table in the commit body.
- [ ] **Step 5: Mutations (S6):** the τ/Laplacian argument order, one index of each new kernel map, one `_child` position over the τ labels. **Commit** `Wrap meta-GGA functionals for DftFunctionals` with the speed table.

### Task 7: Gates

**Files:** `test/strict/workload.jl` and `test/strict_tests.jl` (the extension's functions in the StrictMode proof), `test/quality_tests.jl` (ExplicitImports and Aqua on the extension module), `test/coverage/thresholds.toml` (rows for the three extension files), `test/mutation/mutations.toml` (the `[tests]` rows of the extension files), `bench/results/` (the per-machine records of the `dftfunctionals` form), `docs/src/accuracy.md` (speed table).

- [ ] **Step 1:** StrictModeTest proves `(:typestable, :noboxing)` for every function of the extension and `:noalloc` for every `!` name, with zero `@strict_exempt`; the item fails if the extension module does not end with the two policy lines.
- [ ] **Step 1b:** On the `main` this task is rebased onto, the identifier-completeness item passes and every exported functional with a nonzero `exx_fraction`, `pt2_fractions`, `exact_exchange` fraction or `nlc_parameters` has a refusal item (D2, D15), whichever of the GGA-hybrids, M06, range-separated and VV10 plans have landed by then.
- [ ] **Step 2:** Coverage of the three extension files at the repository's threshold; the full mutation runner once (every entry of Tasks 1–4 and 6 killed by the item its `expect` names).
- [ ] **Step 3:** The full PureXC suite under `--check-bounds=yes` with the coordinator's suite lock, peak resident memory reported; the Libxc suite and the DFTK check.
- [ ] **Step 4: Speed gate.** The whole `dftfunctionals` form (every cell of Tasks 2–4 and 6) and the whole existing form, one run each per machine, interleaved, clock verified; every cell meets the speed targets; records written to `bench/results/`. A cell at or below 1, or below a target, is fixed in this task in the file that owns the cell's code, with that task's tests extended and the whole gate re-run, before the commit; it is never deferred or accepted.
- [ ] **Step 5: Commit** `Gate the DftFunctionals extension` with both tables.

### Task 8: Documentation and repository rules

**Files:** Create `docs/src/dftfunctionals.md`. Modify `docs/src/index.md`, `docs/src/api.md` (`dft_functional`), `docs/make.jl` (page list), `AGENTS.md`, `README.md`, `docs/superpowers/specs/2026-11-20-xc-functionals-design.md` (D10).

- [ ] **Step 1:** `docs/src/dftfunctionals.md`: how to load (`using PureXC, DftFunctionals`), the three clashing names and how to qualify them, a DFTK example (`model_DFT(…; functionals = [dft_functional(pbe())])`), the array shapes and the meaning of the αβ entries (spec (E1), (E5)), what happens with duals, the keywords `negative_density` and `semilocal_only` with their defaults and reasons, device arrays, the mixed-list behavior measured in Task 5, the result-type rule (D4), and the speed table's row from `accuracy.md`. Every number comes from a committed test or record, named.
- [ ] **Step 2:** `AGENTS.md`: the extension and its three weak dependencies; `PureXC/test/dftk/` as the third environment that may contain Libxc, reached only through DFTK's public functions (D9); the rule that the extension calls no `ForwardDiff` differentiation function; the test items that enforce each.
- [ ] **Step 3:** The design document's sentence on duals is replaced by the measured fact and the route this plan takes (D10); the amendment is reported to the user.
- [ ] **Step 4:** The roadmap's Track B table marks B15 done with the commit; the roadmap lives outside this repository, so the coordinator makes that edit.
- [ ] **Step 5: Commit** `Document the DftFunctionals extension`. Push; watch every CI job.
