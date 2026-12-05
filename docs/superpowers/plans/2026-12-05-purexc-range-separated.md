# PureXC range-separated exchange and the ωB97 family (exact-exchange data, `lda_x_erf`, ωB97X-D, ωB97M-V) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Roadmap steps B10 and B11 (`quantum-engine-julia/specs/PLAN.md`, Track B), serving the program methods `b97x-d` and `wb97m-v`. B10: range-separated exact exchange as data (ω and the short- and long-range fractions, read by the integral code), and the short-range LSDA exchange `lda_x_erf` (Libxc 546) with its attenuation function F. B11: `wb97x_d` (`hyb_gga_xc_wb97x_d`, 471) and `wb97m_v` (`hyb_mgga_xc_wb97m_v`, 531). Restricted and polarized, Float64 and Float32, derivatives of any order; each entry within 1e-6 of its own exact value in Float64, an eps-counted bound in Float32; every timed cell, Float64 and Float32, meets the speed targets (speed-up ≥ 2.0 against Libxc, ≥ 1.05 against rustxc), measured in the task that adds it.

**Architecture:** The exact-exchange data is one isbits value `ExactExchange{T}(omega, short_range, long_range)` returned by `exact_exchange(f)` for every functional and composite; nothing in an evaluation path reads it. The attenuation function F is one kernel of one variable per spin channel (y_σ = (k_Fσ/ω)²), shared by the three functionals; its closed-form branch uses the scaled complementary error function `fast_erfcx`, a new PureTaylor kernel, with the exponential F already contains. The B97 pieces (the u variable in two branches, the cancellation-free same-spin/opposite-spin split of PW92) live in one file shared by `wb97x_d` and `wb97m_v` and take the PW92 constant set as a parameter. Each functional is an immutable parameter struct with one generic energy-density function evaluated on `PureTaylor.Taylor` numbers by the existing driver; no hand-written derivative. `wb97x_d` is an `AbstractGGA`, `wb97m_v` an `AbstractMGGA`; neither is an `XC` sum.

**Tech Stack:** Julia 1.13 (the only version run on the AVX-512 speed host); PureTaylor (`[sources]` path), StrictMode, TypeContracts; tests with TestItemRunner, StrictModeTest, TrimCheck, Aqua, ExplicitImports, OffsetArrays, ForwardDiff (oracle); Libxc.jl over Libxc 7.0.0 in `PureXC/test/libxc/` and `PureXC/bench/` only; rustxc as a coordinator-built black box reached through Libxc's public C signatures, in `PureXC/bench/` only; Chairmarks in the bench.

**Spec:** `docs/superpowers/specs/2026-12-05-purexc-range-separated.md` (the exact-exchange data interface, the sources, the order-2 reference rows, open questions Q1–Q16) and the room-1 functional specs `PureXC/specs/lda/lda_x_erf.md`, `PureXC/specs/hyb/hyb_gga_xc_wb97x_d.md`, `PureXC/specs/hyb/hyb_mgga_xc_wb97m_v.md`, with `lda/lda_x.md`, `lda/lda_c_pw.md`, `lda/lda_c_pw_mod.md`, `notes/zk-normalization.md` they build on, and `disp/wb97x_d_dispersion.md`, `nlc/vv10.md` for the terms PureXC does not compute. Where this plan names an amended section (Task 0), the amended text binds; this plan states no spec fact the amendment adds. Design: `docs/superpowers/specs/2026-11-20-xc-functionals-design.md`.

**Base:** `main`. Work lands on `main` task by task (rebase, push, watch every CI job).

**Dependencies on the other plans (explicit):**

| This plan's task | Needs | From |
|---|---|---|
| all | the bench with the rustxc arm, the remote script and Float32 gating; zero `@strict_exempt`; the one-pass point loop and the per-point context with one `fast_invcbrt` per channel | base plan `2026-12-03-purexc-base.md` (Tasks 2, 3, 5 and 6; its Tasks 7–10 change no interface this plan uses) |
| 2 | `XC`'s `pt2` field, `_with_number_type`, `_widened`, `_has_taylor` as that plan leaves `composite.jl` | GGA-hybrids plan `2026-12-03-purexc-gga-hybrids.md` Task 1. If it has not landed, Task 2 lands first and that plan's Task 1 rebases; the two touch different lines (`exx` reporting against the `pt2` field) |
| 7 | the routed-populations `ROUTED` type and the full-grid row format | GGA-hybrids plan Task 6 (or the meta-GGA plan's Task 9 port, whichever is on `main`) |
| 6 | `AbstractMGGA`, τ inputs in the point and array layers, `Thresholds` with `tau`, `_tau_seed`, the meta-GGA output layout, `mgga_rules.jl` (σ floor, τ floor, cap σ ≤ 8nτ), the meta-GGA Libxc grid, layout and bench inputs | meta-GGA plan `2026-12-03-purexc-mgga-base.md` Tasks 2a, 2b, 2c, 3 and the rules file of its Task 4 |
| 6 | how a six-variable polarized series (28 coefficients at order 2) stays inlined, and the feasible order of the polarized meta-GGA output layer | meta-GGA plan Task 2a (D6) and Task 5 (`tpss_c` has the same six variables) |
| 6 | `nlc_parameters` and `VV10Correlation` (the accessor of VV10's b and C, and the term built from a functional) | VV10 plan `2026-12-05-purexc-vv10.md` (its Tasks 1 and 6). That plan defines both on an `XC` with an `nlc` pair and calls `wb97m_v` a composite, which this plan's `WB97MV` is not: D9 and spec Q16. If it has not landed, Task 6 stores `(b, C)` in the struct and adds no accessor; whichever plan lands second wires `wb97m_v` to `nlc_parameters` by D9 |
| 4 | one shared same-spin/opposite-spin split and one u variable | M06 plan `2026-12-05-purexc-m06.md` (its correlation task creates `src/mgga/stoll.jl` with `_ueg_same`, `_ueg_opposite`, `_b97_g`). Duplicating them is not allowed: D15 and spec Q15 |
| 1–5, 7 (`lda_x_erf`, `wb97x_d` rows), 8–10 | nothing from the meta-GGA plan | — |

Tasks 1 to 5 can start as soon as the base plan is on `main`; Task 6 waits for the meta-GGA plan's B6 tasks. Task 4 waits for the D15 ruling; apart from D15 no task depends on roadmap step B9 (M06), and the files it shares with that plan are in "Files shared between tasks".

**Out of this plan:** exact-exchange and erf-attenuated two-electron integrals (QuantumEngine reads the data); the "-D" atom-pair dispersion (`disp/wb97x_d_dispersion.md`; Q5); the VV10 double integral and its constant term (B12; Q6); ωB97 and ωB97X (Libxc 463, 464: same form, thresholds not in any spec; Q1); ωB97X-V, ωB97X-D3; CAM-B3LYP and the other erf-attenuated GGA exchanges; DftFunctionals (B15).

## Decisions (defaults of this plan; the coordinator confirms or overrides each before the task it blocks)

| # | Question | Default | Blocks |
|---|---|---|---|
| D1 | The exact-exchange data type | `ExactExchange{T}(omega, short_range, long_range)`, an isbits struct, kernel [long_range·erf(ωr) + short_range·erfc(ωr)]/r (spec §3.2); `exact_exchange(f)` exported; `is_range_separated(f)` = `short_range != long_range` | Task 2 |
| D2 | `exx_fraction` of a range-separated functional (Q2) | Throws `ArgumentError("xc: exx_fraction: the functional is range-separated; use exact_exchange")`; unchanged for every other functional | Task 2 |
| D3 | A composite holding range-separated terms (Q3) | Linear in the fractions; one common ω among the range-separated terms, else `ArgumentError("xc: exact_exchange: range-separated terms with different ω")` (spec §3.3) | Task 2 |
| D4 | Stored exchange parameter (Q4) | Both functionals store the short-range exact fraction c_x and derive the leading exchange coefficient as 1 − c_x (exact in Float64 and Float32 for 0.222036 and 0.15; the other direction gives 0.15000000000000002). Needs room 1's amendment of `hyb_gga_xc_wb97x_d.md` §5; without it Task 5 follows the spec as written and Task 6 stops on the question | Tasks 5, 6 |
| D5 | Where the error function lives (Q13) | `fast_erfcx` in PureTaylor (`fast.jl`): scalar Float64 and Float32 kernels, a `Taylor` method, and a generic `Real` method for BigFloat. No erf or erfc is exported; QuantumEngine's `Integrals.Special` is not touched | Task 1 |
| D6 | The closed-form branch of F (Q9) | The erfcx form of spec §4, measured in Task 3 against the rule's bound (F, F′, F″ within 1.3e-15, 9.7e-16, 1.2e-15). If it does not hold it, the branch uses `lda_x_erf.md`'s form as printed with erf(x) = 1 − exp(−x²)·erfcx(x) formed last, and Task 3 reports both measurements | Task 3 |
| D7 | The F rule (switch a_σ = 0.3, 28 series terms) | As `lda_x_erf.md` states. Both branches evaluated and selected with `ifelse` unless Task 3's profile shows a per-point branch is faster on both machines and vectorization is not lost. A different switch or term count is a spec change (room 1) | Task 3 |
| D8 | `lda_x_erf` public | Exported, with its own Libxc row (546) and speed cells: it is the only direct comparison of F with Libxc | Task 3 |
| D9 | VV10 data of `wb97m_v` (Q16) | Fields `nlc_b`, `nlc_C` in the struct (6, 0.01); `wb97m_v` stays one `AbstractMGGA`, and the VV10 plan's `nlc_parameters` and `VV10Correlation` gain methods for `WB97MV` (`nlc_parameters(wb97m_v()) == (6.0, 0.01)`, `VV10Correlation(wb97m_v()).density == 1e-13`), added by whichever plan lands second. The alternative, `wb97m_v()` as an `XC` holding `WB97MV` with `nlc = (6, 0.01)`, changes the result type of a public constructor and is the coordinator's to choose | Task 6 |
| D10 | Parameter number types | `ShortRangeLDAExchange{T,V}` takes a `Taylor` ω; `WB97XD{T,V}` and `WB97MV{T,V}` take `Taylor` ω, c_x and expansion coefficients (the γ values and PW92 constants in T). One generic kernel serves plain and `Taylor`-parameter evaluation | Tasks 3, 5, 6 |
| D11 | rustxc cells | A functional or order rustxc does not provide is reported "not available" and gates nothing; every cell it provides gates | Tasks 3, 5, 6, 9 |
| D12 | Float32 rules (Q7) | Those of the amended Float32 sections (Task 0). Until they exist, Float32 items of Tasks 3, 5, 6 are held and the tasks do not commit | Tasks 3, 5, 6 |
| D13 | Order-2 reference rows (Q8) | The rows of spec §9 are test targets of kind (a) 1e-6 once room 1 has checked them against BigFloat (Task 0); the weak-channel ωB97M-V row is a target only if room 1 lists it | Tasks 3, 5, 6 |
| D14 | Which functional serves `b97x-d` (Q1) | ωB97X-D (471) | Task 5 |
| D15 | The Stoll split and the u variable shared with the M06 plan (Q15) | One implementation in one file. Whichever plan lands first creates it; the other consumes it and adds only its own tests (Review Focus 4 and 5 stay in Task 4). If the M06 helpers are on `main` first, Task 4 measures them against Review Focus 4–5 and, where they fail, fixes them in place by S3 (with the M06 cells in its A/B) instead of adding a second form; if the two cut rules cannot share one signature, that is a stop for room 1 | Task 4 |

## Open items from the specs (none resolved from Libxc source or rustxc)

1. Primary papers not read: Gill, Adamson and Pople (1996) and Toulouse, Savin and Flad (2004) for F; Becke (1997); Stoll, Pavlidou and Preuss (1978); Grimme (2006). Code comments cite spec labels (E1)…, not paper equation numbers the specs do not settle.
2. The PW92 variant of each functional (`lda_c_pw` for 471, `lda_c_pw_mod` for 531) rests on Libxc outputs only (Q14).
3. `hyb_mgga_xc_wb97m_v.md` rule P5 (ε_ζ inside PW92) is not checked; `hyb_gga_xc_wb97x_d.md` rule 5 differs from Libxc for u₋ just below ε_ζ. Points with u₋ within a factor 2 of ε_ζ are compared with BigFloat (Q11).
4. The accurate forms (u, w, the Stoll form, F) were measured by room 1 at orders 0 to 2 (F's truncation to order 4). Orders 3 to 10 are measured here; a form that fails there is fixed (S3), and a fix that changes a spec rule goes to room 1 (Q10).
5. Entry zeros named by the specs: ∂²u/∂n_σ² at q = 11/5, ∂²u/∂n_σ∂σ_σσ at q = 1, ∂²e/∂σ_αα∂σ_ββ of ωB97M-V at w_αβ = 0. Their Float64 zones are measured as `pbe_x`'s are, never excused by a bound.
6. The low-density band and the weak-channel bands where Libxc's own error exceeds 1e-6 were mapped by room 1 only at the points its specs list.
7. The clean-room record of the two hybrid specs (Q12) is the coordinator's to rule (Task 0); no task reads anything but the specs' text.
8. Cody's paper was not read; the erfc coefficients Task 1 takes from `QuantumEngine/src/integrals/special.jl` are trusted only as far as Task 1's measurement against the BigFloat method shows (spec Q13).
9. Cross-plan overlaps: the Stoll split and u variable with the M06 plan (D15, Q15); the VV10 accessor and the shape of `wb97m_v` with the VV10 plan (D9, Q16).

## Global Constraints

- **Two rooms.**
  - Implementers and reviewers are in room 2. Dispatch with `PureXC/specs/prompts/implementer.md` and `reviewer.md`.
  - No one opens Libxc's C or Maple source, any file under the package directories of `Libxc` or `Libxc_jll`, any page showing Libxc source, or any rustxc source (any `rustxc` checkout). Libxc is reached only through `Libxc.Functional`, `Libxc.evaluate` and `Libxc.evaluate!`; rustxc only through Libxc's public C signatures on the coordinator-built library. Libxc's public header `xc_funcs.h` (identifiers and names) may be read.
  - Libxc.jl appears only in `PureXC/test/libxc/` and `PureXC/bench/`; rustxc only in `PureXC/bench/`, by a library path from the environment, never as a dependency.
  - A question a spec leaves open goes to the coordinator and from there to room 1. It is never answered from Libxc or rustxc. No equation or parameter comes from Libxc source or rustxc: papers and the specs only.
- **Dependencies.** No Python in any form. No `_jll` or `Artifacts.toml` in the core closure (the bench and Libxc test environments keep what the base plan gave them). PureXC `[deps]` stay PureTaylor, StrictMode and TypeContracts; PureTaylor gains none. Any new dependency is a stop.
- **Derivatives** by automatic differentiation through PureTaylor only; no hand-written derivative of a functional and no finite difference in the package. No fast-math flag and no `@fastmath` anywhere, in PureXC, PureTaylor or a reference arm.
- **StrictMode.** `@strict_policy (:typestable, :noboxing)` then `@strict_policy :noalloc only = r"!$"` stay the last statements of `PureXC.jl` and of PureTaylor's module. Zero `@strict_exempt` entries. A failing function is fixed, never exempted; a `!` is never removed from a name to escape `:noalloc`. StrictMode.jl is never edited from this plan.
- **Caller errors** throw `ArgumentError` prefixed `"xc: "`: ρ, σ or τ negative (no clamp; −0.0 is accepted as 0), NaN or ±Inf; |σαβ| > √σαα·√σββ·(1 + 8·eps(S)) (also here, where no energy uses σαβ); an input beyond a functional's domain limit; a parameter outside the spec's domain (ω ≤ 0 for the three functionals). Mismatched axes throw `DimensionMismatch`. τ < τ_W is not an error.
- **Thresholds.** Each functional follows its spec's "PureXC rule" exactly, in the stated order.
  - `lda_x_erf`: n_thr = 1e-15; polarized channels raised and not cut; restricted not raised.
  - `wb97x_d`: n_thr = 1e-14, σ_thr = 2.1544346900318888e-19 (floor σ_thr² = 4.6415888336128007e-38; restricted σ/4 after the floor), ε_ζ = 2.220446049250313e-16; rules 1–5.
  - `wb97m_v`: n_thr = 1e-13, σ_thr = 4.641588833612789e-18 (floor 2.1544346900318932e-35), τ_thr = 1e-20, ε_ζ = 2.220446049250313e-16; rules R1–R4 and P1–P5 (the two spin cases differ).
  - A raised or lowered value moves the value only (`_raise`); the series part is kept, so the derivatives are partials at the modified inputs. In Float32 each functional follows the amended Float32 section of its spec (D12).
  - zk = e/n with the caller's n, except where a spec's rule forms zk with the raised total (`wb97x_d` rule 2, `wb97m_v` P4, `lda_x_erf` rule 2); those rules bind.
- **Accuracy (user rulings of 2026-11-25 and the BLYP ledger).**
  - Float64: every output entry within 1e-6 relative of its own exact value, the functional rebuilt in 256-bit BigFloat (`PerEntry`), at orders 0–10; against Libxc to 1e-6 at orders 0–2 at every grid point above the thresholds.
  - Float32: per-entry bounds counted in eps(Float32), each with its stated cause (rounding count × the entry's measured condition); a bound without a stated cause is not fixed. `_float32_max_order` is the largest K at which every entry is within its bound and every bound is below 1 relative; above it the functional evaluates in Float64 and rounds each output once.
  - Fix formulas at extremes; do not lower a domain limit to avoid them. A limit below the oracle grid is fixed by a form (S3); it is a stop only if the fix needs a spec change.
  - Libxc's own errors are not copied. Where Libxc's error against BigFloat exceeds 1e-6, the entry is compared with BigFloat per entry and counted, by the existing mechanism of `test/libxc/runtests.jl`; the populations of spec §9 are expected there. An entry goes to BigFloat also when its exact |value| is below 1e-7 of its field's largest |entry| at that point.
  - A non-finite output is allowed only where the exact value exceeds floatmax(T), with the correct sign; never NaN.
  - Never raise a bound. Every new `C_B` or `C_32` maximum above the existing family range gets its worst entry's BigFloat condition number Σᵢ|xᵢ·∂out/∂xᵢ|/|out| stated next to it. If conditioning does not explain it: find the evaluation error, fix the formula (S3), re-measure.
  - Every comparison states its oracle and bound kind ((a), (b), (c) of AGENTS.md); `==` only where exact by construction.
- **Speed targets (user, 2026-12-03).** Every timed cell: speed-up >= 2.0 against Libxc and >= 1.05 against rustxc, both gates (a cell below either is a stop in its task); 2.0 against rustxc is the goal, reported per cell. A cell at or below 1 against either reference is never deferred or accepted: it is fixed in the task that measures it. "Meets the speed targets" below means exactly this, on the cell's minimum speed-up over the kept interleaved rounds, on both machines.
- **Speed measurement.** Each new functional, both spin cases, orders 0, 1 and 2, Float64 and Float32, on the Linux x86 speed host and on the Mac, measured with `xc_evaluate!` (validation included) by `bench/libxc_speed.jl` as the base plan leaves it: each arm in its own child process with one thread, interleaved rounds with the arm order rotating, medians of per-call times (Chairmarks), speed-up = reference time / PureXC time. The reference arm of each functional is its native Libxc id (546, 471, 531) and the same id through rustxc (D11). The speed host is reached through `bench/remote_speed.sh` (host, directory, rustxc library and commit, lock file from the environment), with its clock lock verified before and after each window. Code reaches the host only as git commits. A Float32 cell above `_float32_max_order` is a Float64 evaluation plus conversions; each task states this per functional. Bench windows on one machine are serialized through the coordinator.
- **Speed by design (user mandate, stated early and repeated 2026-12-03).** Speed is part of the algorithm, not a later task. Every task that adds or changes computing code: (1) states, before coding, the evaluation form it chooses for speed (operation count, shared subexpressions, branch-free hot paths) and the reference cells it must beat; (2) measures those cells (interleaved, against Libxc and rustxc) before it commits; (3) commits only when every one of its cells meets the speed targets, with the table in the commit body. The final speed task re-runs the whole gate; it does not repair cells. Concretely:
  - **Evaluation form (Step 0 of every functional task, written before any code; the reviewer checks the code against it):** elementary calls per point (cbrt, sqrt, log1p, exp, expm1, erfcx) and which are shared; shared subexpressions; series variables and coefficients at order 2 in each spin case (at or below PureTaylor's `_INLINE_MAX` = 21, or how the task keeps it inlined); what is selected with `ifelse`.
  - **Plain-kernel profile (Step 0b):** a throwaway kernel of the formula in plain Float64 at orders 0–2 (outside the repository), timed interleaved against the task's Libxc and rustxc cells on both machines, before the accuracy machinery. Not meeting the speed targets with margin: stop there with the profile.
  - **Bench cells (Step "Speed"):** the task's cells measured interleaved on both machines before the commit; table (median [min, max] speed-up per reference and machine, rustxc goal met or not per cell) in the commit body. No JSON record is written by a functional task.
  - **A/B of existing cells:** every change to shared hot code (`composite.jl`, `driver.jl`, `array.jl`, `validate.jl`, `thresholds.jl`, `contracts.jl`, `pw92.jl`, PureTaylor's `fast.jl`) carries an interleaved A/B of all existing cells against the task's base; a cell slower than at the base, or below a target, is a stop.
- **Standing rulings S1–S6 (coordinator, 2026-12-02; S5 replaced by the user mandate of 2026-12-03), binding on every task and fix round; apply them instead of stopping and record each use in the report:**
  - S1. A locator mismatch (file placement, a renamed constant or table, a symbol that moved) is not a stop. Follow the repository and note it in the report.
  - S2. Options that add an exemption, raise or loosen a bound, relabel a failing entry, or remove an assertion are rejected in advance. If another option fixes the cause inside the task's files without changing a signature the spec states, take it and report DONE_WITH_CONCERNS.
  - S3. Error from a formula's own evaluation (cancellation, overflow of an intermediate, underflowing seed): fix the formula, re-measure, set the bound from the new maximum and never above the old one (user decision 4, 2026-11-25).
  - S4. Exact zero by symmetry: fix the cause so the value is exactly zero and assert `==`. A bound that is vacuous: throw (fail-fast) with a tested message.
  - S5 (user mandate, 2026-12-03, with the speed targets). Faster than the Rust and C references (Libxc, rustxc) on every timed cell, by the speed targets. A cell below a target is a stop in every task, never handed on; no change may land that makes a timed cell slower, and no accuracy fix may trade speed below a target: find a form that is both accurate and fast enough, or stop with the profile.
  - S6. Mutations inside a task: the entries whose target lines the task changed, plus its new entries. The full runner runs once, in the gates task.
  - Stops that remain: a public signature or documented behavior in the spec must change; a new dependency; two user rules conflict (accuracy against speed in the same cell); clean room; a cell below a speed target (S5); an order that cannot be compiled and run within the memory cap (report the measured limit, never lower the order); a denied command or tool call (report BLOCKED, never route around it).
- **Float32 stays Float32** up to each type's measured `_float32_max_order` (stated in a comment with its failing entry at the next order); above it, Float64 with each output rounded once.
- **Mutations for new math only:** constants, threshold comparisons, the rule order, the accurate forms, the branch switches. Re-wiring and layout code is covered by value items, not mutations. Each task puts the items its entries `expect` in small test files (one per functional's rule items), so a mutant is killed by a small item set inside the memory cap.
- **Allocation-free.** `@test_noalloc` of `xc_derivatives(f, Val(2), …)` and of `xc_evaluate!` for every new functional, T ∈ (Float32, Float64).
- **Indexing.** Generic; no new `@inbounds` (one would need the bounds check shown as an end-to-end bottleneck, the `eachindex` form measured first, and a test under `--check-bounds=yes`).
- **Runs.** Tests run with `--check-bounds=yes`. A full PureXC or PureTaylor suite on the Mac runs only under the suite lock the coordinator names (one full suite at a time); targeted test files need no lock. At most 4 threads; long jobs (Libxc suite, exhaustive tier, order-10 polarized items, mutation runner) in a 12 GB memory scope with a 6 GB heap hint. Every heavy run reports its peak resident memory (`/usr/bin/time -l` on the Mac); a test is never weakened to save memory. Long commands run in the foreground.
- **Comments and records.** Present tense, no history, plan or task labels, no machine names, addresses or local paths in tracked files (the speed host, its directory and the rustxc library path come from the environment). American spelling. `runic -i` on the changed Julia files before every commit; commits by path. Subject ≤ 72 characters; the body ends with `Refs #7.` and the trailers `Assisted-by: Claude <model> <noreply@anthropic.com>` and `Claude-Session: <url>`. A number a comment cites as measured comes from a committed script under `PureXC/test/scans/`, named in the comment. After each push to `main`, watch every CI job.

## Conventions fixed by this plan

- **New public names.** Exported: `ExactExchange`, `exact_exchange`, `is_range_separated`, `lda_x_erf`, `wb97x_d`, `wb97m_v`. `public`: `ShortRangeLDAExchange`, `WB97XD`, `WB97MV`. PureTaylor exports `fast_erfcx`. `family` is `:lda`, `:gga`, `:mgga`; `kind` is `:exchange` for `lda_x_erf` and `:exchange_correlation` for the two hybrids.
- **Inputs and outputs** as the families' (GGA: ρ, σ; meta-GGA without Laplacian: ρ, σ, τ with the factor ½ in τ). Output names and orders as AGENTS.md and the meta-GGA plan's Conventions.
- **Constants** that are rationals or derived ((3/2)(3/(4π))^{1/3}, (6π²)^{2/3}, (3/10)(6π²)^{2/3}, the d_j of F) are computed in 256-bit BigFloat and rounded once to Float64 and Float32 constants, as `_FZ20_EXACT_FLOAT64` is. The d_j are stored as a 28-tuple per type. Threshold values are not derived constants: σ_thr and its floor are the literals of the Thresholds constraint (the Float64 results of `n_thr^(4/3)` and of its square, which differ from the correctly rounded n_thr^{4/3}), written as literals.
- **Exact exchange.** No output of any functional includes exact exchange, dispersion or VV10; every docstring of the three constructors says so and names `exact_exchange`.

## Review Focus

1. **F at the switch and at both ends.** At a_σ = 0.3·(1 ± 1e-9), 0.3 and the neighboring doubles, both branches agree with BigFloat within the rule's bound at orders 0–4, and the selected branch is the one the rule names (closed form for a_σ < 0.3 strictly). At a_σ = 1000 (n_σ = 1.7e-14 at ω = 0.2) F equals BigFloat within (b), not the closed form's value. `fast_exp` and `fast_erfcx` never receive an argument outside their domains in either number type: where x² = 1/(4a²) exceeds `fast_exp`'s limit the exponential term and every derivative of it are `== 0`, asserted on the kernel.
2. **`fast_erfcx`.** Float64 and Float32 within the stated ulp bound on its whole domain (Float32 exhaustively); the `Taylor` coefficients follow erfcx′ = 2x·erfcx − 2/√π and equal BigFloat within (b) at orders 0–10; the BigFloat method is independent of the scalar kernels.
3. **Exact-exchange data.** `exact_exchange(wb97x_d())` is `(0.2, 0.222036, 1.0)` and `exact_exchange(wb97m_v())` is `(0.3, 0.15, 1.0)` with `==`, in Float64 and (with the Float32 literals) in Float32; the leading exchange coefficient each kernel uses is `== 0.777964` and `== 0.85` (D4); `exx_fraction` of both throws its message; no evaluation path reads the data (the A/B of existing composite cells shows no change).
4. **The Stoll split near an empty channel.** With n_α = 1 and n_β/n_α ∈ {1e-3, 1e-9, 1e-12}, the opposite-spin energy and its first and second derivatives agree with the subtraction as printed in 1024-bit BigFloat within (c) from the measured 1.1e-14, not with the eps·n_α/n_β of the printed form; a cut channel drops its T₂ term and both cut gives e_c^PW(n_α,r, n_β,r).
5. **u at large and small q.** At s² = 1e14, γ = 0.2, ∂u/∂σ and ∂²u/∂σ² are within (c) of BigFloat (measured 8.9e-15, 3.4e-13), not 2e-3; at q = 2e-14 u itself is within (b); both branches agree at q = 1.
6. **Thresholds of the three functionals**, each rule with the spec's Libxc values: the cut at n_σ ≤ n_thr including equality, the restricted cut at n ≤ 2n_thr with its discontinuity, the restricted σ floor of a quarter of the polarized one, zk with the raised total, ωB97M-V's restricted floor on the total τ against the polarized per-channel floor, and the cap σ ≤ 8nτ.
7. **Exact zeros (S4).** Every σ_αβ entry of both hybrids and every α–β cross entry of `lda_x_erf` is `== 0` at orders 1–4.
8. **Each task's evaluation form** matches its code, and its commit body shows every one of its cells meeting the speed targets on both machines; every change to shared hot code carries the A/B of the existing cells.

Each line has its pinning test in the owning task: 1 in Task 3, 2 in Task 1, 3 in Tasks 2, 5, 6, 4–5 in Task 4, 6–7 in Tasks 3, 5, 6, 8 in every task's review.

## Files shared between tasks

| Task | Shared files it modifies |
|---|---|
| 1 | `PureTaylor/src/fast.jl`, `PureTaylor/src/PureTaylor.jl`, `PureTaylor/test/fast_tests.jl`, `PureTaylor/test/fast_taylor_tests.jl`, `PureTaylor/test/mutation/mutations.toml`, `PureTaylor/test/strict/workload.jl`, `PureTaylor/test/coverage/thresholds.toml` |
| 2 | `src/composite.jl` (shared with the GGA-hybrids plan's Task 1 and the meta-GGA plan's Task 2c), `src/PureXC.jl`, `test/hybrid_tests.jl` |
| 3–6 | `src/PureXC.jl`, `test/per_entry_tests.jl`, `test/scans/point_bounds.jl`, `test/scans/point_float32_order.jl`, `test/mutation/mutations.toml`, `bench/libxc_speed.jl`, `test/libxc/runtests.jl` (sample rows); Task 3 also `test/scans/lda_density_max.jl`; Task 5 `test/scans/gga_domain.jl`; Task 6 `test/scans/mgga_domain.jl`; Tasks 4–6 `src/lda/pw92.jl` (helpers only, behavior unchanged). Append only; shared with the GGA-hybrids, meta-GGA and M06 plans |
| 7 | `test/libxc/runtests.jl`, `test/libxc/grid.jl` (band predicates), `.github/workflows/CI.yml` |
| 8 | `test/strict/workload.jl`, `test/trim_tests.jl`, `juliac/entry.jl`, `test/juliac_tests.jl`, `test/contract_tests.jl`, `test/array_tests.jl`, `test/coverage/thresholds.toml`, `test/mutation/mutations.toml`, `.github/workflows/mutation.yml` |
| 9 | `bench/results/`, `docs/src/accuracy.md` |
| 10 | `docs/src/*.md`, `AGENTS.md`, `README.md` |

(Paths under `PureXC/` unless rooted.)

---

### Task 0: Preconditions, rulings and the room-1 amendments

**Files:** this plan and the spec only.

- [ ] **Step 1:** Confirm on `main`: the base plan's bench (remote script, Float32 cells gated, rustxc arm with "not available"), the two-line StrictMode policy with `grep -rn "@strict_exempt" PureXC/src PureTaylor/src` printing nothing, the one-pass point loop and the per-point context. Otherwise stop and report.
- [ ] **Step 2:** The coordinator rules D1–D15 and answers Q1–Q6 and Q12–Q16 of the spec in the ledger. Q12 is ruled before Task 4: any spec fact whose only support is the opened Libxc source tree is re-established from Libxc outputs or a paper before the task that uses it.
- [ ] **Step 3 (room 1):** amendments, merged before the task that needs each: a Float32 section in `lda_x_erf.md`, `hyb_gga_xc_wb97x_d.md` and `hyb_mgga_xc_wb97m_v.md` (floors, the restricted `wb97x_d` per-channel floor σ_thr²/4 = 1.16e-38 that is subnormal in Float32, intermediates that leave the range, the F rule in Float32) (Q7); order-2 reference rows in the three §9 sections, the values of spec §9 checked against BigFloat (Q8); `hyb_gga_xc_wb97x_d.md` §5 on the stored exchange parameter (Q4, D4). Tasks 3, 5 and 6 each confirm their amendment is present before Step 1.
- [ ] **Step 4:** Probe which of the ids 546, 471, 531 and which orders rustxc provides, with the bench's own probe (D11); record it in the ledger.

### Task 1: `fast_erfcx` in PureTaylor

**Files:** shared files of Task 1. Create `PureXC/test/scans/erfcx_bound.jl` (the measured ulp bounds).

**Interfaces:**
- Produces: `fast_erfcx(x)` = exp(x²)·erfc(x). Scalar `Float64` and `Float32` kernels on the documented domain x ≥ 1/2 (unchecked, as the other `fast_` kernels), from W. J. Cody's rational approximations (Math. Comp. 23, 631 (1969); the coefficients are those already in `QuantumEngine/src/integrals/special.jl`, whose second and third intervals are erfc(x)·exp(x²) as rational functions of x and of 1/x²), with no exponential call. `fast_erfcx(a::Taylor)`: value from the scalar kernel, higher coefficients from erfcx′(x) = 2x·erfcx(x) − 2/√π by the series recurrence. `fast_erfcx(x::Real)` for other types (BigFloat): the continued fraction of erfc for x ≥ 2 and exp(x²)·(1 − erf) with erf's Maclaurin series at raised working precision below it, to the precision of the argument.

- [ ] **Step 0: Evaluation form** (written): one rational function per interval, the interval selected with `ifelse` on x (both evaluated) or by one branch, whichever the profile supports; no `exp`; the `Taylor` recurrence costs one series product per order.
- [ ] **Step 1: Failing tests** in `fast_tests.jl` and `fast_taylor_tests.jl`.
  - **Values (a), from the spec §4 (12000-bit BigFloat, erf by its Maclaurin series; erfcx(1000) by the asymptotic series), bound 4 eps relative (b: one rational evaluation, measured in Step 3):** erfcx(0.5) = 0.6156903441929259, erfcx(1) = 0.427583576155807, erfcx(5/3) = 0.2962874773692113, erfcx(2) = 0.25539567631050575, erfcx(3) = 0.17900115118138996, erfcx(4) = 0.13699945762506138, erfcx(6) = 0.09277656780053835, erfcx(10) = 0.05614099274382259, erfcx(26) = 0.021683584850562907, erfcx(30) = 0.01879588886141675, erfcx(1000) = 0.0005641893014533876.
  - **Sweep:** Float64 on 1e6 log-spaced x over [0.5, 1e8] and the interval ends ± one double against the BigFloat method, within the ulp bound Step 3 measures; Float32 exhaustively over its domain.
  - **Large x:** at x = 1e8 and floatmax-safe x = 1e150 the value equals 1/(x√π) within (b) and is finite; no overflow of x² inside the kernel.
  - **BigFloat method** against an independent form: exp(x²)·(1 − erf) with the Maclaurin series at 4× precision, x ∈ {0.5, 5/3, 2, 4, 8}, within 2⁻²⁴⁰ relative; at x = 2 the two regimes of the method agree.
  - **Taylor:** coefficients at orders 0–10 of `fast_erfcx` on a one-variable and a three-variable `Taylor{Float64}` against the same call on `Taylor{BigFloat}`, kind (b) with the recurrence's operation count; first derivative `==` 2x·v − 2/√π formed from the returned value in the same operations.
  - `@test_noalloc`; type stability; the StrictMode workload and TrimCheck loop of PureTaylor include it.
- [ ] **Step 2: Implement.** The docstring states the domain and that the result is unspecified outside it.
- [ ] **Step 3: Measure** the largest ulp error per interval with `erfcx_bound.jl` and state it in the comment beside each coefficient table; the Step 1 bounds are set from it (kind (c), at most 10 times the maximum, never above 4 eps for Float64 unless the measurement says the rational form cannot reach it, which is a stop).
- [ ] **Step 4: Speed.** Time per call of the scalar kernels against `fast_exp` (reported, no gate: there is no reference cell yet); an interleaved A/B of every existing PureXC cell against the base (`fast.jl` changed), no cell slower.
- [ ] **Step 5: Mutations** (S6): one coefficient of each table, each interval end, the 2/√π of the recurrence, the factor 2x. **Run** PureTaylor's suite under the suite lock. **Commit** `Add the scaled complementary error function to PureTaylor`.

### Task 2: Exact-exchange data (B10)

**Files:** Create `src/exact_exchange.jl` (included before the functionals), `test/exact_exchange_tests.jl`. Modify shared files of Task 2.

**Interfaces:**
- Produces: `ExactExchange{T}(omega, short_range, long_range)` (D1; inner constructor with unconstrained arguments, converted by the fields; ω ≥ 0 and finite fractions checked, a range-separated value with ω = 0 refused); `exact_exchange(f::AbstractFunctional{T})` = `ExactExchange{T}(0, 0, 0)` by default; `exact_exchange(xc::XC)` by D3 (own `exx` on both ranges plus Σ wᵢ·terms, added in that order); `is_range_separated`; `exx_fraction` by D2. `exact_exchange` of an `XC` with `Taylor` weights or `exx` returns the same `Taylor` type, as `exx_fraction` does. Tasks 5 and 6 add the methods of their types.

- [ ] **Step 0: Evaluation form** (written): data only; no evaluation path reads it. Cells: an A/B of the existing composite cells (`pbe()`, `b3lyp()`), which must not move.
- [ ] **Step 1: Failing tests.**
  - `exact_exchange(pbe_x()) == ExactExchange{Float64}(0.0, 0.0, 0.0)`; `exact_exchange(b3lyp()) == ExactExchange{Float64}(0.0, 0.2, 0.2)`; `is_range_separated(b3lyp()) == false`; `exx_fraction(b3lyp()) == 0.2` (unchanged).
  - With a test-only range-separated functional `ToyRS(ω, sr, lr)`: `exact_exchange(XC(((0.5, ToyRS(0.2, 0.25, 1.0)),); exx = 0.1)) == ExactExchange{Float64}(0.2, 0.1 + 0.5·0.25, 0.1 + 0.5·1.0)` (exact: own + Σ in that order); two `ToyRS` terms with ω = 0.2 and 0.3 throw the D3 message; two with the same ω add; a `ToyRS` beside `b88_x` keeps ω = 0.2.
  - `exx_fraction(ToyRS(…))` and `exx_fraction` of an `XC` holding it throw the D2 message.
  - `ExactExchange{Float64}(1, 0, 1)` converts its arguments; `ExactExchange{Float32}` of a Float32 functional; ω = −0.1, NaN fractions and `(0.0, 0.2, 1.0)` throw `"xc: "` messages naming the field.
  - CAM form: for `ToyRS(0.2, 0.222036, 1.0)`, `long_range == 1.0` and `short_range - long_range == -0.777964` (`==`; the subtraction is exact for these decimals in Float64, checked in the spec).
  - A `Taylor` `exx` gives a `Taylor` fraction on both ranges; result types; `@test_noalloc`.
- [ ] **Step 2: Implement.** Docstrings give the kernel formula, the CAM mapping and the statement that no output includes exact exchange.
- [ ] **Step 3: Speed.** Interleaved A/B of the `pbe()` and `b3lyp()` cells against the base on both machines; no cell slower, every cell meeting the targets; table in the commit body.
- [ ] **Step 4: Mutations** (S6): the addition order, own `exx` on each range, the ω-conflict test, the D2 predicate (`!=` against `<`). **Commit** `Report range-separated exact exchange as data`.

### Task 3: Short-range LSDA exchange (`lda_x_erf`, Libxc 546)

**Files:** Create `src/lda/sr_attenuation.jl` (F), `src/lda/lda_x_erf.jl`, `test/lda_x_erf_tests.jl`, `test/lda_x_erf_rules_tests.jl`, `test/scans/sr_attenuation.jl`. Modify shared files of Tasks 3–6.

**Interfaces:**
- Consumes: `fast_erfcx`, `fast_exp`, the per-point context's cube root, `_lda_x_cx`.
- Produces: `_sr_attenuation(y)` = F as a function of y = (k_Fσ/ω)² = 1/(4a_σ²): the closed form (D6) for y > 25/9 (a_σ < 0.3), the 28-term series by Horner's rule for y ≤ 25/9, the exponential term dropped (value and derivatives `== 0`) where y exceeds `fast_exp`'s domain in the number type; generic over Float32, Float64, BigFloat and `Taylor`. `ShortRangeLDAExchange{T,V}(ω, thresholds)`, `lda_x_erf(T = Float64; ω = 0.3)`; the channel energy `_sr_lda_x(n_σ, ω, ctx)` = −C_x n_σ^{4/3} F, consumed by Tasks 5 and 6.

- [ ] **Step 0: Evaluation form** (written). Starting form: per channel one cube root (the context's); y = (6π²)^{2/3} n_σ^{2/3}/ω² with 1/ω² precomputed in the struct's type; F is a function of the one variable y, so its series is formed once in y and composed; both branches evaluated and selected with `ifelse` (D7): one `fast_exp`, one `fast_erfcx`, one 28-term Horner; the argument of each branch is replaced by a value inside its kernel's domain before the call where the other branch is selected, so that no kernel is called outside its domain and no Inf or NaN reaches a selected coefficient. Restricted: one series variable (3 coefficients at order 2); polarized: two, channel-separate. Cells: `lda_x_erf` both spins, orders 0–2, Float64 and Float32, Libxc 546 and rustxc.
- [ ] **Step 0b: Plain-kernel profile** of F with both branches in plain Float64 at orders 0–2 against the Libxc 546 and rustxc cells on both machines. Not meeting the speed targets with margin: stop with the profile.
- [ ] **Step 1: Failing tests** (`lda_x_erf.md`, as amended).
  - **F values (spec §4, BigFloat), (b):** F at a = 0.01, 0.1, 0.25, 0.3, 0.5, 1, 10 equals 0.9535344573091863, 0.6062789730918632, 0.2768827509742236, 0.21728613318286807, 0.09654935171923305, 0.026772142179266236, 0.00027767364830143926, each called through y = 1/(4a²).
  - **Series coefficients:** d₁…d₆ `==` the Float64 of 1/9, −1/60, 1/420, −1/3240, 1/27720, −1/262080; d₂₈ against its BigFloat rational.
  - **Rule accuracy:** F and its first four y-derivatives on 1401 values of a log-spaced over [1e-3, 1e4] against 1024-bit BigFloat, within the bounds Step 3 measures (the spec's 1.3e-15, 9.7e-16, 1.2e-15 for orders 0–2 are the ceiling for those orders); Review Focus 1.
  - **Reference rows (spec §9), (a) 1e-6:** restricted n = 1e-6, 0.01, 1, 100 at orders 0–2; polarized (0.3, 0.1) with v2rho2_αβ `== 0`.
  - **Rules:** restricted n = 0.99e-15 zeros; n = 1.0e-15 zk = −8.726646246051515e-15; polarized (5e-16, 4.9e-16) zeros; (5e-16, 5e-16) zk = −1.745329247574963e-14 and vrho = −3.490658492203681e-14 per channel; (1e-3, 0), (1e-3, 1e-15) bit-identical with vrho_β = −3.490527160936184e-14 against BigFloat (the spec states Libxc is 3.8e-5 off there), not zero.
  - **Limits:** ω = 1e-8 at n = 1 equals `lda_x` within (b) stated from F = 1 − (8√π/3)a; n_σ → 0: e/n_σ² within (b) of −C_x(6π²)^{2/3}/(9ω²).
  - **Parameter gradient:** ∂e/∂ω with ω a `Taylor` variable against the BigFloat functional with a `Taylor{BigFloat}` ω, (b); ω = 0 and ω = −0.3 throw.
  - **Float32:** each rule of the amended Float32 section as an item; `fast_exp` and `fast_erfcx` stay inside their Float32 domains.
  - **The usual items:** BigFloat at orders 0–10 over the LDA sweep (`point_bound`), PerEntry sweep, result types, `exact_exchange(lda_x_erf()) == ExactExchange{Float64}(0.0, 0.0, 0.0)`, `@test_noalloc`.
  - **Libxc sample row:** `lda_x_erf` against `:lda_x_erf` at orders 0–2 on a 1/8 sample of the LDA grid's above population, (A) 1e-6; entries of a channel with n_σ/n below 1e-9 routed to BigFloat per entry.
- [ ] **Step 2: Implement** (E1)–(E3) with the rule and rules 1–3.
- [ ] **Step 3: Measure** with `sr_attenuation.jl`: the error of each branch at orders 0–4 (D6: the erfcx form against the rule's bound), the truncation of the 28-term series at the switch, the y beyond which the exponential term is dropped in each type; `_float32_max_order` (`point_float32_order.jl`); the LDA density limit (`lda_density_max.jl`).
- [ ] **Step 4: Speed.** `lda_x_erf` cells, both spins, orders 0–2, Float64 and Float32, against Libxc and rustxc, interleaved, both machines; every cell meets the speed targets; table in the commit body.
- [ ] **Step 5: Mutations** (S6): d₁, d₂, d₂₈, the term count, the switch value and its side, each constant of the closed form (8/3, √π, 3, 4, 2), the exponential cut, n_thr and the strict `<`, the restricted "not raised" rule. **Run** the suite. **Commit** `Add short-range LSDA exchange` with the speed table.

### Task 4: B97 parts shared by ωB97X-D and ωB97M-V

**Files:** Create `src/gga/b97_parts.jl`, `test/b97_parts_tests.jl`, `test/scans/b97_forms.jl`; if the M06 plan's `src/mgga/stoll.jl` is on `main` first, Task 4 extends that file and its `test/stoll_tests.jl` instead of creating `b97_parts.jl` (D15). Modify `src/lda/pw92.jl` only to expose the fitting function G per constant set in its log1p form if the base does not already (behavior unchanged; its suite passes bit for bit; lines moved re-run their mutation entries, S6).

**Interfaces:**
- Consumes: PW92's G for sets 0, 1, 2 with either constant table (`lda_c_pw` or `lda_c_pw_mod`), `_zeta_parts`, `fast_log1p`, `fast_expm1`, `fast_sqrt`.
- Produces: `_b97_u(q)` (q/(1 + q) for q ≤ 1, 1 − 1/(1 + q) for q > 1, selected with `ifelse`); `_stoll_same(pw, n_σ, ctx)` = e_c^PW(n_σ, 0) = n_σ·G₁(r_s(n_σ)); `_stoll_opposite(pw, n_α, n_β, cut_α, cut_β, εζ, ctx)` = the four-term form T₁ + T₂ + T₃ + T₄ of the specs with the stronger channel first, T₂ dropped for a cut weaker channel and e_c^PW(n_α, n_β) when both are cut; the equal-channel case is the same code. By D15 these are the helpers the M06 plan also uses, or that plan's helpers extended to these signatures if they land first; never a second implementation.

- [ ] **Step 0: Evaluation form** (written): the log1p, expm1 and sqrt calls of the four-term form and which the same-spin terms share (G₁(r_α), G₁(r_β), the cube roots); the ordering by the stronger channel done with `ifelse` on the inputs, not a branch; what restricted input saves (r_α = r_β, T₂ = T-terms shared). No cell of its own: the cells are Task 5's.
- [ ] **Step 0b: Plain-kernel profile** of the opposite-spin term in plain Float64 at orders 0–2, the four-term form against the subtraction as printed, on both machines; its time stated as a share of the Libxc 471 and rustxc 471 restricted and polarized cell times. A form whose share leaves no margin for Task 5's speed targets is a stop with the profile here, not in Task 5.
- [ ] **Step 1: Failing tests.**
  - **u:** Review Focus 5; both branches against BigFloat over γ ∈ {0.004, 0.2, 0.006}, n_σ ∈ {1e-10, 1e-3, 1, 1e3}, s² from 1e-12 to 1e14 in quarter decades, orders 0–2 within (c) from the spec's measured 3.7e-15, 8.9e-15, 3.4e-13, excluding |q − 1| < 0.1 for the mixed entry and |q − 11/5| < 0.1 for the n² entry (their zeros), which are measured apart (open item 5); orders 3–10 within the bound Step 2 measures.
  - **Stoll split:** Review Focus 4; value and first and second derivatives in (n_α, n_β) over n_α ∈ {1e3, 1, 1e-3, 1e-8}, n_β/n_α ∈ {1, 0.1, 1e-3, 1e-6, 1e-9, 1e-12, 1e-15}, against the subtraction as printed in 1024-bit BigFloat, (c) from 1.1e-14; with both constant tables. Symmetry: exchanging the channels gives `==` results. Equal channels: `==` the same call (no separate formula). `_stoll_same` against `lda_c_pw`'s polarized energy at (n_σ, 0) within (b) (they differ by the ε_ζ^{4/3} term, below 2e-21 relative).
  - **Cut cases:** weaker channel cut gives T₁ + T₃ + T₄; both cut gives n·ε_c(r_s, ζ); each against BigFloat (b).
  - `Taylor` arguments at orders 0–10 against `Taylor{BigFloat}`; `@test_noalloc`.
- [ ] **Step 2: Measure** with `b97_forms.jl` the forms at orders 3–10 (Q10). A form that fails 1e-6 per entry there is fixed (S3); a fix that changes a spec rule stops for room 1.
- [ ] **Step 3: Implement. Speed:** an A/B of the `lda_c_pw` and `lda_c_pw_mod` cells against the base if `pw92.jl` changed, no cell slower.
- [ ] **Step 4: Mutations** (S6): the q = 1 switch and each branch, each of T₁…T₄, the expm1/log1p forms of r_s − r_α and 1 − f(ζ), the product form of 1 − ζ⁴, the cut selections. **Commit** `Add the B97 expansion variable and the same-spin/opposite-spin split`.

### Task 5: ωB97X-D (`wb97x_d`, Libxc 471)

**Files:** Create `src/gga/wb97x_d.jl`, `test/wb97x_d_tests.jl` (testmodule `WB97Reference`), `test/wb97x_d_rules_tests.jl`. Modify shared files of Tasks 3–6.

**Interfaces:**
- Consumes: `_sr_lda_x`, `_b97_u`, `_stoll_same`, `_stoll_opposite` with `lda_c_pw`'s constants, `_raise`, the GGA seed and domain machinery (`_gga_density_max`, `_gga_domain_ok`).
- Produces: `WB97XD{T,V}(ω, cx, cxs::NTuple{4,V}, css::NTuple{5,V}, cos::NTuple{5,V}, thresholds)` with the stored parameters of D4 (c_x = 0.222036; the leading exchange coefficient 1 − c_x; `cxs` = c_xσ,1…4); `wb97x_d(T = Float64)` with ω = 0.2, c_xσ,1…4 = 0.661160, 0.574541, −5.25671, 11.6386, c_cσσ,0…4 = 1, −6.90539, 31.3343, −51.0533, 26.4423, c_cαβ,0…4 = 1, 1.79413, −12.0477, 14.0847, −8.50809, γ = 0.004, 0.2, 0.006, thresholds `default_thresholds(T, 1.0e-14, 2.1544346900318888e-19, 2.220446049250313e-16)`; `exact_exchange(::WB97XD)` = `ExactExchange(ω, c_x, 1)`; `exx_fraction` throws (D2); its own seed, `_float32_max_order` and domain methods.

- [ ] **Step 0: Evaluation form** (written). Starting form: one cube root per channel gives n_σ^{4/3}, n_σ^{8/3}, r_s(n_σ), k_Fσ; one s_σ² per channel shared by u_x, u_ss and s_av²; the three polynomials by Horner's rule; exchange and the same-spin term per channel in (n_σ, σ_σσ); the opposite-spin term in (n_α, n_β, σ_αα, σ_ββ): four variables, 15 coefficients at order 2 (inlined); restricted two variables, 6, with the channel pieces evaluated once. σ_αβ is never a series variable, so its entries are `== 0` by construction. Elementary calls counted from Tasks 3 and 4. Cells: `wb97x_d` both spins, orders 0–2, Float64 and Float32, Libxc 471 and rustxc.
- [ ] **Step 0b: Plain-kernel profile** of the whole energy in plain Float64 at orders 0–2 against the Libxc 471 and rustxc cells on both machines. Not meeting the speed targets with margin: stop with the profile.
- [ ] **Step 1: Failing tests** (`hyb_gga_xc_wb97x_d.md`, as amended).
  - **Reference rows, (a) 1e-6:** the six rows of the spec's §9 at orders 0–1; the order-2 rows of the design spec §9 (D13), e.g. restricted (0.01, 0.001): v2rho2 = −43.426162194699984, v2rhosigma = 174.2682919530759, v2sigma2 = −415.11711947449186; polarized (0.3, 0.1), (0.02, 0.005, 0.01): v2rho2 = (−0.8322956759681038, −0.1280518083153986, −0.04689253008231955), v2sigma2_ββ,ββ = 17.483524299628147.
  - **Constants:** each coefficient `==` its decimal; the leading exchange coefficient `== 0.777964`; Review Focus 3.
  - **Rule 1:** restricted σ = 0: n = 0.999e-14 zeros; n = 1.0e-14 zk = −1.499965795142489e-5 (a) 1e-6; polarized (6e-15, 3e-15) and (4.995e-15, 4.995e-15) zeros.
  - **Rules 2–3:** polarized (5e-15, 5e-15), (5.005e-15, 5.005e-15), (9.995e-15, 9.995e-15), (8e-15, 3e-15) bit-identical, against the spec's BigFloat values zk = −1.8749837413806697e-5, vrho = −2.444717983232382e-5, vsigma_αα = −3.915925353376499e16 (b); (1.0005e-14, 1.0005e-14) zk = −1.3146997663021878e-5 (BigFloat). (0.01, n_β ∈ {0, 5e-15, 1e-14}), σ = (1e-3, 0, 0) bit-identical through order 2 with zk = −0.14726321572636097 and vrho_α = −0.0367438762502333 (a), vsigma_ββ = 1.155163261e20 to the digits printed (BigFloat, not Libxc's 1.1553341376828916e20); (0.01, 1.0000001e-14) differs.
  - **Rule 3, restricted:** zk = −1.8608513084479e-5 at n = 2.0e-14 and −1.5673545563380693e-5 at 2.001e-14 (σ = 0), (a) 1e-6 (the spec's low-density agreement there is 2.2e-9).
  - **Rule 4:** restricted n = 1e-12, σ ∈ {0, 0.5, 1}×σ_thr² bit-identical (zk = −6.702667541724286e-5, vsigma = 8.637764892559473e15, v2sigma2 = −3.052995261709925e48, (a) 1e-6), 1.5σ_thr² differs; polarized (0.01, 1e-12), σ = (1e-3, 0, f·σ_thr²) identical for f ∈ {0, 0.5, 1}, different for 1.5; restricted against polarized at (n/2, n/2, σ/4, σ/4, σ/4) within (b) outside the band σ ∈ [σ_thr², 4σ_thr²) and different inside it.
  - **σ_αβ:** at (0.3, 0.1), σ_αα = 0.02, σ_ββ = 0.01, σ_αβ ∈ {−1e-3, 0, 3e-4, 0.014} bit-identical; every σ_αβ entry at orders 1–4 `== 0` (Review Focus 7); σ_αβ = 0.02 throws.
  - **Structure:** with all coefficients but one set to zero through the constructor, the u⁰ exchange term equals `_sr_lda_x` summed over channels and the u⁰ opposite-spin term plus the u⁰ same-spin terms equal `lda_c_pw`'s energy within (b) at five polarized points of the spec's "structure" probe.
  - **Near full polarization and large gradient:** the spec's "nearpol", "fullpol" and "largegrad" points against BigFloat per entry within 1e-6 (not Libxc); at n_α = 1e3, n_β = 0, vsigma_ββ is −6.97e20 to the digits printed, not 0.
  - **Parameter gradients:** ∂e/∂c for one coefficient of each polynomial, ∂e/∂ω and ∂e/∂c_x (through 1 − c_x) with `Taylor` parameters against the BigFloat functional with the same `Taylor{BigFloat}` parameter, (b); `exact_exchange` of a functional with a `Taylor` c_x returns that `Taylor`.
  - **Float32:** each rule and range of the amended Float32 section as an item (D12).
  - **The usual items:** BigFloat at orders 0–10 restricted and polarized (`point_bound`), PerEntry sweep, result types, domain limits, `_gga_domain_ok` against `_check_inputs`, `@test_noalloc`.
  - **Libxc sample row:** `wb97x_d` against `:hyb_gga_xc_wb97x_d` at orders 0–2 on a 1/8 sample of the GGA grid's above population (above this functional's thresholds: n ≥ 1e-14, channels above n_thr), (A) 1e-6; the populations of spec §9 routed to BigFloat per entry.
- [ ] **Step 2: Implement** (E2)–(E11) with the forms of the spec's section 4 and rules 1–5 in order.
- [ ] **Step 3: Measure** n_max and s²_max per order (`gga_domain.jl`; a limit below the oracle grid is fixed by a form, S3), the entry-zero zones (open item 5), `_float32_max_order`.
- [ ] **Step 4: Speed.** `wb97x_d` cells, both spins, orders 0–2, Float64 and Float32, against Libxc and rustxc, interleaved, both machines; every cell meets the speed targets; table in the commit body.
- [ ] **Step 5: Mutations** (S6): each coefficient, each γ, ω, c_x and the 1 − c_x derivation, s_av² as a mean, the PW92 constant set (`lda_c_pw` against `lda_c_pw_mod`: the reference rows differ by 1.3e-7 to 6.9e-7 in zk, so the entry `expect`s the structure item), the rule-3 `≤`, the restricted σ/4 after the floor, the raised-total zk. **Run** the suite. **Commit** `Add ωB97X-D` with the speed table.

### Task 6: ωB97M-V (`wb97m_v`, Libxc 531)

After the meta-GGA plan's Tasks 2a–3 and the first functional that creates `mgga_rules.jl`.

**Files:** Create `src/mgga/wb97m_v.jl`, `test/wb97m_v_tests.jl`, `test/wb97m_v_rules_tests.jl`, `test/scans/wb97m_w_forms.jl`. Modify shared files of Tasks 3–6.

**Interfaces:**
- Consumes: `_sr_lda_x`, `_b97_u`, `_stoll_same`, `_stoll_opposite` with `lda_c_pw_mod`'s constants, the rules of `mgga_rules.jl` (σ floor, τ floor, cap σ ≤ 8nτ), `_tau_seed`, the meta-GGA domain machinery.
- Produces: `WB97MV{T,V}` with ω, c_x (D4: 0.15, leading exchange coefficient 1 − c_x `== 0.85`), the nonzero coefficients as named fields or fixed-exponent tuples (exchange w¹u⁰ 0.259, w⁰u¹ 1.007; same-spin w⁰u⁰ 0.443, w¹u⁰ −4.535, w²u⁰ −3.39, w⁴u³ 4.278, w⁰u⁴ −1.437; opposite-spin w⁰u⁰ 1, w¹u⁰ 1.358, w²u⁰ 2.924, w⁶u⁰ −1.39, w²u¹ −8.812, w⁶u¹ 9.142), `nlc_b` = 6, `nlc_C` = 0.01 (D9), thresholds with n_thr = 1e-13, σ_thr = 4.641588833612789e-18, τ_thr = 1e-20; `wb97m_v(T = Float64)`; `_wb97m_w(τ_σ, τ_σ^unif)` returning (p_σ, q_σ, w_σ) in the two-branch form and `_wb97m_w_os(p_α, p_β)` = 1 − 4p_s/(1 + p_s/p_l); `exact_exchange(::WB97MV)` = `ExactExchange(ω, c_x, 1)`; `uses_laplacian` false.

- [ ] **Step 0: Evaluation form** (written). Starting form: as Task 5 with τ_σ^unif from the same cube root (n_σ^{5/3}); the polynomials in fixed sparse form (powers of w by repeated squaring: w², w⁴, w⁶ shared); per-channel pieces in (n_σ, σ_σσ, τ_σ): three variables, 10 coefficients at order 2; the opposite-spin term in six variables, 28 coefficients at order 2, above `_INLINE_MAX`: the form says how it stays inlined, by the route the meta-GGA plan's Task 5 took for `tpss_c` (pieces kept in their own variable sets and combined at the output, or the limit then in force). Restricted: three variables, 10. Risk: the highest of this plan. Cells: `wb97m_v` both spins, orders 0–2, Float64 and Float32, Libxc 531 and rustxc.
- [ ] **Step 0b: Plain-kernel profile** in plain Float64 at orders 0–2 against the Libxc 531 and rustxc cells on both machines. Not meeting the speed targets with margin: stop with the profile.
- [ ] **Step 1: Failing tests** (`hyb_mgga_xc_wb97m_v.md`, as amended).
  - **Reference rows, (a) 1e-6:** the six rows of the spec's §9 at orders 0–1 (e.g. restricted (1, 0.5, 3): zk = −0.5484979694413714, vrho = −0.7918915026712914, vsigma = −0.003582910271186095, vtau = 0.007430157190568238); the order-2 rows of the design spec §9 (D13), e.g. restricted (0.01, 0.001, 0.05): v2rho2 = 3.8411523171449256, v2rhotau = −0.8052408479506082, v2tau2 = 0.1665249711406022; polarized (0.3, 0.1): v2tau2 = (−0.11647556658883813, 0.8051023335684845, 0.5623736589046633).
  - **Constants:** each coefficient `==` its decimal; leading exchange coefficient `== 0.85`; `exact_exchange(wb97m_v()) == ExactExchange{Float64}(0.3, 0.15, 1.0)` (Review Focus 3); the τ^unif constant 4.557799872345597 (b).
  - **R1/P1:** restricted σ = 0, τ = 1e-10: n = 0.99e-13 zeros, n = 1.0e-13 zk = −3.717107201658603e-5; polarized (4.9e-14, 5e-14) zeros; (5e-14, 5e-14) and (0, 1e-13) zk = −4.6625319273391804e-5; each (a) 1e-6 (the spec's agreement there is 5e-10).
  - **R3:** zk = −4.656697936378285e-5 at n = 2.0e-13 and −5.633523013017324e-5 at 2.01e-13 (σ = 0, τ = 1e-10).
  - **P2–P4:** (6e-14, 6e-14) and (4e-14, 9e-14), σ = 0, τ = (1e-10, 1e-10) bit-identical, zk = −4.6625319273391804e-5; restricted n = 1.2e-13, τ = 2e-10 gives −3.9425782456478587e-5 (the two rules differ); (0.01, n_β ∈ {0, 5e-14, 1e-13}), σ = (1e-3, 0, 0), τ = (0.05, 0) bit-identical with zk = −0.1531176927691486 (a), and vrho_β, vtau_β, vsigma_ββ against BigFloat per entry (Libxc is 1.5e-5 and 5.9e-6 off there); (0.01, 1.0000001e-13) differs.
  - **Floors and cap:** restricted n = 1e-12, τ = 1e-15: σ ∈ {0, 0.5, 1}×σ_thr² bit-identical (zk = −9.515628680141424e-5, vsigma = −8.567344215924935e12), 1.5σ_thr² differs; restricted n = 1e-3, σ = 0: τ ∈ {0, 0.5e-20, 1e-20} identical, 1.5e-20 differs; polarized (5e-4, 5e-4): τ_σ ∈ {0.5e-20, 0.75e-20, 1e-20} identical, 1.5e-20 differs; cap: restricted n = 0.1, σ = 0.01, τ = 0.00625 `==` the outputs at σ = 0.005, τ = 0.00625 (zk = −0.17755206747923977, vsigma = −0.09546820600188582, vtau = −0.2649474978042918), not zk = −0.18968097789909832; polarized (0.1, 0.05), σ_ββ = 0.004, τ_β = 0.005 `==` σ_ββ = 0.002.
  - **τ floor derivatives (R4):** restricted n = 1e-3, σ = 0, τ = 0: vtau = −10.416340242662331, v2rhotau = 5052.61, v2sigmatau = 3.170e7, v2tau2 = 3.356e6 to the digits printed (BigFloat of the rule; Libxc's −9.144, −5876.56, 3.575e7, 1.80e21 are its errors).
  - **w forms, helper level:** `_wb97m_w` and `_wb97m_w_os` against 1024-bit BigFloat of the definitions at τ/τ^unif ∈ {1e-12, 1e-8, 1e-4, 0.5, 1, 2, 1e4, 1e8, 1e12} with one and both channels small, value and first and second derivatives within (c) from the spec's 5.1e-13; both branches agree at τ = τ^unif; restricted input gives w_αβ `==` w_σ if the code makes it so, else within (b).
  - **VV10 data (D9):** `nlc_parameters(wb97m_v()) == (6.0, 0.01)` and `VV10Correlation(wb97m_v()).density == 1e-13` when the VV10 plan is on `main`; otherwise the fields `nlc_b == 6.0`, `nlc_C == 0.01` and the ledger names the wiring step the second plan owns.
  - **Uniform gas:** s = 0, τ_σ = τ_σ^unif: g_x = 0.85, g_ss = 0.443, g_os = 1 `==` on the polynomial helpers at (w, u) = (0, 0).
  - **σ_αβ** as Task 5 (Review Focus 7); **near full polarization and small τ:** the spec's weak-channel table points and the τ ≪ τ^unif points against BigFloat per entry within 1e-6.
  - **Parameter gradients**, **Float32** (D12), **the usual items** as Task 5; the meta-GGA plan's D6 applies to the order-10 polarized items (tag `:exhaustive` if they exceed the main suite's budget; if an order cannot be compiled and run within the memory cap, stop and report the measured limit, never lower the order).
  - **Libxc sample row:** `wb97m_v` against `:hyb_mgga_xc_wb97m_v` on a 1/8 sample of the meta-GGA grid's above population (n ≥ 1e-13), (A) 1e-6; the three populations of spec §9 routed to BigFloat per entry.
- [ ] **Step 2: Implement** (E2)–(E11) with the accurate forms and rules R1–R4, P1–P5 in order.
- [ ] **Step 3: Measure** the w forms at orders 3–10 with `wb97m_w_forms.jl` (Q10), domain limits (`mgga_domain.jl`), the zone around w_αβ = 0, `_float32_max_order`.
- [ ] **Step 4: Speed.** `wb97m_v` cells, both spins, orders 0–2, Float64 and Float32, against Libxc and rustxc, interleaved, both machines; every cell meets the speed targets; table in the commit body.
- [ ] **Step 5: Mutations** (S6): each coefficient and its exponent pair, the (3/10) of τ^unif, the w branch switch, the harmonic form of w_αβ, the PW92 constant set, R3's `≤`, the restricted total-τ floor against the per-channel one, the cap, `nlc_b`, `nlc_C`. **Run** the suite. **Commit** `Add ωB97M-V` with the speed table.

### Task 7: Full-grid comparison against Libxc, and rustxc's accuracy report

**Files:** shared files of Task 7. The `lda_x_erf` and `wb97x_d` rows can land before Task 6; the `wb97m_v` row after it.

- [ ] **Step 1:** Full-grid rows `("lda_x_erf", lda_x_erf, (:lda_x_erf,))`, `("wb97x_d", wb97x_d, (:hyb_gga_xc_wb97x_d,))`, `("wb97m_v", wb97m_v, (:hyb_mgga_xc_wb97m_v,))`. `is_above` uses each functional's own thresholds (n_thr = 1e-15, 1e-14 and 1e-13 lie below the grid's smallest total density 1e-10 and below the Float32 band points 1e-12 to 1e-11, so no total density is below them; a channel of a point near full polarization can be, and `is_above` marks such a point below by the existing rule). Band predicates in `grid.jl` for the routed populations of spec §9 (weak channel by n_σ/n, large gradient by s, small and large τ/τ^unif, u₋ near ε_ζ); each routed entry is compared with BigFloat and counted, never relabeled. Existing functionals' counts do not change.
- [ ] **Step 2: Run** the Libxc suite with `--check-bounds=yes` in the memory scope: (A) 1e-6 at orders 0–2; (B) `C_B` against BigFloat; orders 3–4 within 1e-6 of BigFloat; Richardson order 3 within 1e-3; Float32 within `C_32`. An (A) failure where Libxc's error is ≤ 1e-6 is a PureXC failure: fix (S3), never relabel (S2). Report the count per population and Libxc's largest error in each.
- [ ] **Step 3: Bounds.** Each new `C_B`/`C_32` about 10 times its measured maximum with the condition stated (Global Constraints).
- [ ] **Step 4: Runtime.** Project the Libxc suite against the 360-minute job; at or above it, split by functional group as the earlier plans rule, never fewer points or orders.
- [ ] **Step 5: rustxc accuracy** (report, not gate): rustxc's outputs for the ids it provides against PureXC's BigFloat per entry at the grid's above points, through the bench's rustxc arm; "not available" otherwise (D11); in the commit body only. **Commit** `Compare the range-separated functionals with Libxc`.

### Task 8: Gates

**Files:** shared files of Task 8.

- [ ] **Step 1:** Add `lda_x_erf`, `wb97x_d`, `wb97m_v` (Float32 and Float64) to the StrictMode workload, TrimCheck's loop, `ArrayFixtures.functionals(T)` (OffsetArray and view inputs, dense path, allocation, input predicate against input checks) and "shipped functionals satisfy their contracts"; add a `Taylor`-parameter `energy_density` call of `wb97x_d` and the `exact_exchange` calls to the workload. Run the StrictMode items under the two-line policy: a finding is fixed, never exempted.
- [ ] **Step 2: juliac:** `entry.jl` also evaluates `wb97x_d()` and `wb97m_v()` with `xc_evaluate!` at order 2, restricted and polarized, and prints `exact_exchange` of both; output equals the untrimmed run bit for bit (`PUREXC_JULIAC_BUILD=1`).
- [ ] **Step 3: Coverage** rows for the new files and re-measured rows for changed ones (ratchet rule), in PureXC and PureTaylor.
- [ ] **Step 4: Mutations:** the full runner once over the entries of Tasks 1–6, in the memory scope; every entry killed by its `expect` item; recompute the shard count in `mutation.yml` for the 360-minute limit.
- [ ] **Step 5: Run** every gate with `--check-bounds=yes` (main suites of PureXC and PureTaylor under the suite lock, `PUREXC_EXHAUSTIVE=1`, Libxc suite, coverage `check.jl`, mutation smoke), each with its peak resident memory reported. **Commit** `Gate the range-separated functionals`.

### Task 9: Speed gate re-run against Libxc and rustxc

Every cell was gated in its own task. This task re-runs the whole gate once, as one interleaved session per machine, and writes the record; it repairs nothing.

**Files:** shared files of Task 9.

- [ ] **Step 1:** Run every cell of the bench: the existing cells and this plan's 36 (three functionals × two spins × orders 0–2 × Float64 and Float32), against Libxc and rustxc, on the Linux x86 speed host (remote script, clock lock verified before and after the window) and on the Mac; records name the hardware class, Libxc 7.0.0 and rustxc's pinned commit.
- [ ] **Step 2: Gate.** Every cell meets the speed targets on both machines; the rustxc goal of 2.0 is reported per cell; cells rustxc lacks are "not available". A cell below a target here is a stop reported with its profile and with what moved since its task.
- [ ] **Step 3: Commit** `Re-run the speed gate with the range-separated functionals` with median [min, max] speed-ups (reference/PureXC) per reference and machine.

### Task 10: Documentation and repository rules

**Files:** shared files of Task 10.

- [ ] **Step 1: Docs:** `exact_exchange` beside `exx_fraction` (the kernel, the CAM mapping, the composite rule, the statement that no output includes exact exchange, dispersion or VV10); each functional's thresholds rule (the two spin cases of ωB97M-V, the discontinuities at the cut, the Float32 rules); the F rule and `fast_erfcx`; the accuracy tables of Task 7 and the speed table of Task 9, each naming its source; the three specs and the design spec in the process page, with the open items as facts about the specs; what a caller adds for `b97x-d` (the "-D" term) and `wb97m-v` (VV10 with its constant term). Docstrings for every new exported name.
- [ ] **Step 2: AGENTS.md:** the layout lines (`sr_attenuation.jl`, `lda_x_erf.jl`, `b97_parts.jl`, `wb97x_d.jl`, `mgga/wb97m_v.jl`, `exact_exchange.jl`), the gates and juliac lines, the PureTaylor kernel list (`fast_erfcx` and its domain). The roadmap's Track B count is the coordinator's to update when both methods pass their gates.
- [ ] **Step 3: Build** the docs locally. **Commit** `Document range-separated exchange and the ωB97 functionals`.
