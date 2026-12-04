# PureXC meta-GGA base (τ and Laplacian inputs, TPSS, SCAN) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Roadmap steps B6–B8 (`quantum-engine-julia/specs/PLAN.md`, Track B). B6: the kinetic-energy density τ and the Laplacian ∇²n as inputs of PureXC's point layer, array layer (dense path included) and validation, with τ thresholds, the meta-GGA output layout (vtau, vlapl and every mixed second- and higher-order field) and the Libxc comparison extended to meta-GGA outputs. B7: `mgga_x_tpss` (202) and `mgga_c_tpss` (231). B8: `mgga_x_scan` (263) and `mgga_c_scan` (267). Restricted and polarized, Float64 and Float32, derivatives of any order; each entry within 1e-6 of its own exact value in Float64; every timed cell, Float64 and Float32, meets the speed targets (speed-up ≥ 2.0 against Libxc, ≥ 1.05 against rustxc), measured in the task that adds it.

**Architecture:** A third family `AbstractMGGA{T} <: AbstractFunctional{T}`. Each meta-GGA is an immutable parameter struct with one generic `_energy_density(f, ρ, σ, τ)` (or `(ρ, σ, l, τ)` when it uses the Laplacian), evaluated on `PureTaylor.Taylor` numbers by the existing driver, whose seeding and output naming generalize from (ρ, σ) to (ρ, σ, lapl, τ). A correlation that depends on σ only through σ_tot and on τ only through τ_α + τ_β is expanded in those reduced variables and its outputs are replicated exactly into the full layout, if the base decision row D-R1 adopts that facility. The rules shared by the four functionals (τ floor, Fermi-hole-curvature cap) live in one file; the σ_αβ rescale after the cap joins it with the first correlation. TPSS correlation holds a `PBECorrelation` built with its own thresholds and uses `lda_c_pw_mod`'s helpers; the two SCAN functionals share one switching-function kernel.

**Tech Stack:** Julia 1.13 (the only version run on the AVX-512 speed host); PureTaylor (`[sources]` path), StrictMode, TypeContracts; tests with TestItemRunner, StrictModeTest, TrimCheck, Aqua, ExplicitImports, OffsetArrays, ForwardDiff (oracle); Libxc.jl over Libxc 7.0.0 in `PureXC/test/libxc/` and `PureXC/bench/` only; rustxc as a coordinator-built black box reached through Libxc's public C signatures, in `PureXC/bench/` only (its arm from the base plan's bench precursor).

**Specs (room 1, merged and amended on the base by the base plan's Task 1):** `PureXC/specs/mgga/mgga_x_tpss.md`, `mgga_c_tpss.md`, `mgga_x_scan.md`, `mgga_c_scan.md` (each with its amended Float32 section and order-2 reference rows; `mgga_x_scan.md` and `mgga_c_scan.md` with the Float32 form of the switching and tail cutoffs; `mgga_c_tpss.md` with the switch-within-rounding rule), `PureXC/specs/notes/zk-normalization.md`, and the specs they build on (`lda/lda_x.md`, `lda/lda_c_pw.md`, `lda/lda_c_pw_mod.md`, `gga/gga_x_pbe.md`, `gga/gga_c_pbe.md`). Where this plan names an amended section, the amended text binds; this plan states no spec fact the amendment adds. Design: `docs/superpowers/specs/2026-11-20-xc-functionals-design.md` ("Decided by the user on 2026-11-20" applies unchanged except where a decision row below says otherwise). Triage: `docs/superpowers/plans/2026-12-03-purexc-plans-triage.md`.

**Base branch:** `purexc-blyp` after the base plan `docs/superpowers/plans/2026-12-03-purexc-base.md` has landed (specs merged with the room-1 amendments; bench precursor; zero-exempt Task 1; composite layer redesigned for speed; decision rows D-R1 and D-R2 ruled, and implemented on the base if adopted). Work on a new branch `purexc-mgga` from that head.

**Order:** Task 0, then Tasks 2a, 2b, 2c and 3 (B6) before any functional. Tasks 4–7 run one after another (they share `PureXC.jl`, `per_entry_tests.jl`, the scans, `mutations.toml` and `libxc_speed.jl`). Task 8 after Task 7. **Merge order (coordinator ruling 5):** the GGA-hybrids branch merges first; Task 9 rebases this branch onto it and re-runs every gate including the GGA plan's cells on both machines. Tasks 10–11 after Task 9. This plan's Task 3 layout change stays on this branch until the rebase; the GGA rows are written in the old format and ported in Task 9. (There is no Task 1: PureXC's StrictMode policy is zero-exempt Task 1, done on the base.)

**Out of this plan:** r2SCAN, revTPSS, BLOC, the M06 family (B9), range separation (B10–B11), VV10 (B12), any functional that uses the Laplacian (none in B7–B8; the Laplacian path is proved with a test-only functional to order 4; order 10 with the Laplacian, 92378 polarized entries, is not claimed), LDA or GGA terms inside a meta-GGA `XC` (rejected with a tested message until a plan needs them), the KernelAbstractions extension, DftFunctionals (B15).

## Decisions (coordinator rulings of 2026-12-03 unless a row says otherwise)

| # | Question | Ruling | Blocks |
|---|---|---|---|
| D1 | Signature of a meta-GGA that does not use the Laplacian | Family-shaped, as LDA drops σ: `(ρ, σ, τ)`; a functional with `uses_laplacian(f) == true` takes `(ρ, σ, l, τ)` (Libxc's order rho, sigma, lapl, tau). Lapl fields exist only for the latter. Calling the wrong form throws `ArgumentError("xc: …")` naming the right one | Task 2a |
| D2 | Where τ_thr lives | `Thresholds{T}` gains a field `tau`; new 5-argument `Thresholds{T}(density, sigma, zeta, sigma_floor, tau)`, a 6-argument unchecked form `(…, tau, ::Val{:unchecked})` for `_thresholds_in` (the existing 5-argument unchecked form `(…, sigma_floor, ::Val{:unchecked})` dispatches apart from the new checked one and is kept), and `default_thresholds(T, density, sigma, zeta, tau)`; existing forms set `tau = 0`. Holds only if the interleaved A/B of every existing cell (Task 2a) shows no cell slower than at the base and every cell still meeting the speed targets; otherwise the alternative, a separate `MGGAThresholds{T}` wrapping `Thresholds`, is taken in Task 2a (triage Q4) | Task 2a |
| D3 | σ_αβ after the cap (`mgga_c_tpss.md` rule 5, `mgga_c_scan.md` rule 6) | Keep PureXC's rescaling by √(σ'_αα/σ_αα)·√(σ'_ββ/σ_ββ), not Libxc's clamp. Points where the cap acts with σ_αβ ≠ 0 are known differences, checked against BigFloat | Tasks 5, 7 |
| D4 | `mgga_c_tpss.md` rule 8 (ε_σ at exact ζ = 1) | Keep: Libxc's ε_ζ in ε_σ is Libxc's error, not copied. Rule-8 entries of the Libxc rows are compared with BigFloat and counted under their own label `RULE8`, apart from `KNOWN`, so that a PureXC error cannot hide among them | Tasks 5, 8 |
| D5 | The meta-GGA oracle grid's τ | τ = τ_W + α·τ_unif per channel, α ∈ {0.01, 0.1, 0.5, 0.9, 0.97, 0.99, 1, 1.005, 1.1, 2, 5, 10}; ρ = `GRID_RHO`; ζ = `GRID_ZETA`; the cap (τ < τ_W) and α = 0 are rule items, not grid points; points with any τ_σ raised by rule 3/4 are labeled "τ floored" and fall in the below population. **s values: open (triage Q6); the coordinator rules before Task 3** between {0} ∪ 21 log-spaced over [1e-3, 10] and the GGA grid's 41 values (`GRID_S`) | Task 3 |
| D6 | Value items at orders 0–10 for a polarized correlation | Measured in Task 2a, output layer first (19448 entries at K = 10 polarized, whatever the series), then the series cost with a coupled toy (a function of n, ζ, σ_tot and τ_α + τ_β) in the reduced variables of D-R1 and, for comparison, in the seven input variables. If an order cannot be compiled and run within the job-memory cap, **stop** and report the measured limit; never lower the order | Tasks 2a, 5, 7 |
| D7 | (removed) | PureXC's StrictMode policy is zero-exempt Task 1, done once on the base | — |
| D8 | rustxc cells | A functional or order rustxc does not provide is reported "not available" and gates nothing; every cell it provides gates | Tasks 4–9 |
| D9 | Speed gate on Float32 cells | Every timed cell gates, Float32 included, against both references, with the speed targets | Tasks 2a–9 |
| D10 | Composites | `tpss()` = `XC(((1, tpss_x()), (1, tpss_c())))`, `scan()` likewise; reference arm by coordinator ruling 1: the component calls with PureXC's Float64 weights, timed including the sum | Task 8 |
| D11 | Design doc sentence "for meta-GGAs τ is raised to the von Weizsäcker bound" (contradicted by all four specs, which lower σ, matching Libxc) | The specs bind; Task 11 amends the sentence and reports the amendment to the user (no wait) | Task 11 |
| D12 | TPSS-c points within rounding of the switch ε_σ = ε_c^PBE | The amended `mgga_c_tpss.md` switch rule binds (triage Q3 recommended: the BigFloat reference takes the branch PureXC's Float64 evaluation selected, and derivative entries are compared on that branch) | Task 5 |
| D13 | Reduced-variable outputs and `_INLINE_MAX` | As the base plan's decision rows D-R1 and D-R2 rule; each functional task states in its evaluation form how its order-2 series stays at or below the inlining limit then in force | Tasks 2a, 5, 7 |
| D14 | Dense array path for τ (and l) | Built in Task 2b, not optional: `xc_evaluate!` already takes `σ::Vararg{AbstractArray}`, so τ extends the dense path with a 3-argument `_inputs` and pointer load; the checked polarized loads would otherwise keep the loop scalar | Task 2b |

## Open items from the specs (none resolved from Libxc or rustxc)

1. [TPSS-JCP] and [PKZB] not read; [TPSS] read as the arXiv preprint; [SCAN] exchange from arXiv v1, correlation from v3 (v1's G_c differs and is not used). Code cites spec labels (E1)…, not paper equation numbers the specs do not settle.
2. `mgga_x_tpss.md` §7: x ≥ 0 is measured for the default constants only; that it holds over the whole parameter domain the spec states (κ > 0, μ > 0, c ≥ 0, e ≥ 0, 0 ≤ b < 4) is **not checked**, so F_x = 1 + κx/(κ + x) may have an untested pole for some accepted parameter set. Task 4 Step 0 asks the coordinator for room 1's answer (narrow the accepted domain to what was measured, or show it) if the amended spec does not settle it; the constructor accepts exactly the domain the spec states.
3. `mgga_x_scan.md` rule 7 (g_x tail, X_g = 200): whether PureTaylor reaches the 0 × Inf it guards against is **not checked**; the rule is applied as written and tested at helper level (Task 6).
4. `mgga_c_scan.md` rule 8 (σ_tot raised to σ_thr²) and the exact form of Libxc's ζ threshold (rule 7) are **not checked** against Libxc; G = 2.363 is checked against Libxc, its origin is not. χ_∞ is a literal by decision.
5. `mgga_c_tpss.md` §4 (E7): Libxc's restricted and polarized results differ by 4.7e-5 at n = 2.5e-15, σ = 1e-31, τ = 1e-15, cause not checked. No PureXC item depends on it.
6. Entry zeros: TPSS exchange's vtau vanishes at α = 1 (q̃_b = 0); the SCAN spec's (E5) derivatives vanish at α → 1. Near them an entry's own condition is large (α − 1 from τ − τ_W − τ_unif). Their Float64 zones are measured as `pbe_x`'s are (`test/scans/pbe_x_entry_zeros.jl`), never excused by a bound.
7. Not re-run by room 1's verifiers at order 2 in the low-density band n ∈ [1e-10, 1e-6] (all four specs). The oracle grid covers it; any failure there follows Global Constraints.
8. `zk-normalization.md` measures Libxc's e/(n_α + n_thr) for three exchange functionals only; the grid's `is_above` keeps those points out of the 1e-6 comparison, so nothing here depends on it.

## Global Constraints

- **Two rooms.**
  - Implementers and reviewers are in room 2. Dispatch with `PureXC/specs/prompts/implementer.md` and `reviewer.md`.
  - No one opens Libxc's C or Maple source, any file under the package directories of `Libxc` or `Libxc_jll`, any page showing Libxc source, or any rustxc source (boleklolek/rustxc or any `rustxc` checkout). Libxc is reached only through `Libxc.Functional`, `Libxc.evaluate` and `Libxc.evaluate!`; rustxc only through Libxc's public C signatures on the coordinator-built library.
  - Libxc.jl appears only in `PureXC/test/libxc/` and `PureXC/bench/`; rustxc only in `PureXC/bench/`, by a library path from the environment, never as a dependency.
  - A question a spec leaves open goes to the coordinator and from there to room 1. It is never answered from Libxc or rustxc.
- **Dependencies.** No Python in any form. No `_jll` or `Artifacts.toml` in the core closure. PureXC `[deps]` stay PureTaylor, StrictMode and TypeContracts. Any new dependency is a stop.
- **StrictMode.** `@strict_policy (:typestable, :noboxing)` then `@strict_policy :noalloc only = r"!$"` stay the last statements of `PureXC.jl` (set on the base by zero-exempt Task 1). Zero `@strict_exempt` entries. A failing function is fixed, never exempted; a `!` is never removed from a name to escape `:noalloc`.
- **Caller errors** throw `ArgumentError` prefixed `"xc: "`: ρ, σ or τ negative (no clamp; −0.0 is accepted as 0), NaN or ±Inf in any input including the Laplacian (which may be negative); |σαβ| > √σαα·√σββ·(1 + 8·eps(S)); an input beyond a functional's domain limit (including α_max, Task 4); a parameter outside the spec's domain. Mismatched axes throw `DimensionMismatch`. τ < τ_W is not an error (the cap rule).
- **Thresholds.** Each functional follows its spec's "PureXC rule" exactly, in the stated order. All four use n_thr = 1e-15, σ_thr = 1.0000000000000027e-20 (floor σ_thr² = 1.0000000000000052e-40), τ_thr = 1e-20 (not squared), ε_ζ = 2.220446049250313e-16. In Float32 each functional follows the amended Float32 section of its spec (floors, cap and the SCAN cutoffs where q exceeds `fast_exp`'s Float32 domain); `default_thresholds(::Type{Float32}, …)` gives ζ = eps(Float32) and floors raised to floatmin(Float32). A raised or lowered value moves the value only (`_raise`); the series part is kept, so the derivatives are partials at the modified inputs, never derivatives of the clamp.
- **zk.** zk = e/n with the caller's n (`notes/zk-normalization.md`). A test at a point where Libxc normalizes differently compares e.
- **Accuracy (user rulings of 2026-11-25 and the BLYP ledger).**
  - Float64: every output entry within 1e-6 relative of its own exact value, the functional rebuilt in 256-bit BigFloat (`PerEntry`), at orders 0–10; against Libxc to 1e-6 at orders 0–2 at every grid point above the thresholds.
  - Float32: per-entry bounds counted in eps(Float32), each with its stated cause (rounding count × the entry's measured condition); a bound without a stated cause is not fixed.
  - Fix formulas at extremes; do not lower a domain limit to avoid them. A limit below the oracle grid is fixed by a form (S3); it is a stop only if the fix needs a spec change.
  - Libxc's own errors are not copied. Where Libxc's error against BigFloat exceeds 1e-6, the entry is a known difference compared with BigFloat and counted (`KNOWN`), by the existing mechanism of `test/libxc/runtests.jl`; the populations each spec names (near-full polarization, the switching-function bands, the cap with σ_αβ ≠ 0) are expected there; TPSS-c rule-8 entries are counted under `RULE8` (D4).
  - Never raise a bound. Every comparison states its oracle and bound kind ((a), (b), (c) of AGENTS.md); `==` only where exact by construction.
  - **Condition stated.** Every new `C_B` or `C_32` maximum (meta-GGA has no existing range) gets the worst entry's BigFloat condition number Σᵢ|xᵢ·∂out/∂xᵢ|/|out| stated next to its bound. If conditioning does not explain it: find the evaluation error, fix the formula (S3), re-measure.
- **Speed targets (user, 2026-12-03).** Every timed cell: speed-up >= 2.0 against Libxc and >= 1.05 against rustxc, both gates (a cell below either is a stop in its task); 2.0 against rustxc is the goal, reported per cell. "Meets the speed targets" below means exactly this, on the cell's minimum speed-up over the kept interleaved rounds, on both machines.
- **Speed measurement.** Each new functional and composite, both spin cases, orders 0, 1 and 2, Float64 and Float32 (D9), on the Linux x86 speed host and on the Mac, measured with `xc_evaluate!` (validation included) by the interleaved A/B method of AGENTS.md, one thread per child, through `bench/libxc_speed.jl` as the base precursor leaves it (remote script to the speed host, clock lock verified before and after each window). Composite arms by D10. A Float32 cell above `_float32_max_order` is a Float64 evaluation plus conversions, so its margin is the Float64 margin minus the conversions; each task states this per functional. Bench windows on one machine are serialized through the coordinator.
- **Speed by design (user mandate, stated early and repeated 2026-12-03).** Speed is part of the algorithm, not a later task. Every task that adds or changes computing code: (1) states, before coding, the evaluation form it chooses for speed (operation count, shared subexpressions, branch-free hot paths, what the composite or caller layer adds per point) and the reference cells it must beat; (2) measures those cells (interleaved, against Libxc and rustxc) before it commits; (3) commits only when every one of its cells meets the speed targets, with the table in the commit body. A cell below a target is a stop in that task. The final speed task re-runs the whole gate; it does not repair cells. Concretely:
  - **Evaluation form (Step 0 of every functional task, written before any code; the reviewer checks the code against it):** elementary calls per point (cbrt, sqrt, log, exp, expm1, log1p) and which are shared; shared subexpressions; series variables and coefficients at order 2 in each spin case (at or below the inlining limit in force by D13, or how the task keeps it inlined); what is selected with `ifelse`; what the composite layer adds per point.
  - **Plain-kernel profile (Step 0b):** a throwaway kernel of the formula in plain Float64 at orders 0–2 (outside the repository), timed interleaved against the task's Libxc and rustxc cells on both machines, before the accuracy machinery. Not meeting the speed targets with margin: stop there with the profile.
  - **Bench cells (Step "Speed"):** the task's cells (both spins, orders 0–2, Float64 and Float32, both references) measured interleaved on both machines before the commit; table (median [min, max] speed-up per reference and machine, rustxc goal met or not per cell) in the commit body. No JSON record is written by a functional task.
  - **A/B of existing cells:** every change to shared hot code (`composite.jl`, `driver.jl`, `array.jl`, `validate.jl`, `thresholds.jl`, `contracts.jl`, PureTaylor, `pbe_c.jl`, `pw92.jl`) carries an interleaved A/B of all existing cells against the base; a cell slower than at the base, or below a target, is a stop.
- **Standing rulings S1–S6 (coordinator, 2026-12-02; S5 replaced by the user mandate of 2026-12-03), binding on every task and fix round; apply them instead of stopping and record each use in the report:**
  - S1. A locator mismatch (file placement, a renamed constant or table, a symbol that moved) is not a stop. Follow the repository and note it in the report.
  - S2. Options that add an exemption, raise or loosen a bound, relabel a failing entry, or remove an assertion are rejected in advance. If another option fixes the cause inside the task's files without changing a signature the spec states, take it and report DONE_WITH_CONCERNS.
  - S3. Error from a formula's own evaluation (cancellation, overflow of an intermediate, underflowing seed): fix the formula, re-measure, set the bound from the new maximum and never above the old one (user decision 4, 2026-11-25).
  - S4. Exact zero by symmetry: fix the cause so the value is exactly zero and assert `==`. A bound that is vacuous: throw (fail-fast) with a tested message.
  - S5 (user mandate, 2026-12-03, with the speed targets). Faster than the Rust and C references (the oracle, Libxc, rustxc) on every timed cell, by the speed targets. A cell below a target is a stop in every task, never handed on; no change may land that makes a timed cell slower, and no accuracy fix may trade speed below a target: find a form that is both accurate and fast enough, or stop with the profile.
  - S6. Mutations inside a task: the entries whose target lines the task changed, plus its new entries. The full runner runs once, in the gates task.
  - Stops that remain: a public signature or documented behavior in the spec must change; a new dependency; two user rules conflict (accuracy against speed in the same cell); clean room; a cell below a speed target (S5); D6's infeasible order.
- **Float32 stays Float32** up to each type's measured `_float32_max_order` (stated in a comment with its failing entry at the next order); above it, Float64 with each output rounded once.
- **Mutations for new math only:** constants, threshold comparisons, the rule order, the accurate forms, the switching cut-offs. Re-wiring and layout code is covered by value items, not mutations. Each task puts the items its entries `expect` in small test files (one per functional's rule items), so a mutant is killed by a small item set inside the memory cap.
- **Indexing.** Generic; no new `@inbounds`. The dense fast path of `array.jl` keeps its form and extends to the τ and Laplacian inputs in Task 2b (D14).
- **Runs.** `--check-bounds=yes`. Long jobs (Libxc suite, exhaustive tier, order-10 polarized items, mutation runner) run in a 12 GB memory scope with a 6 GB heap hint and at most 4 threads. Julia 1.13 only on the AVX-512 speed host.
- **Comments and records.** Present tense, no history, plan or task labels, no machine names or local paths (the speed host and the rustxc library path come from the environment). `runic -i PureXC` before every commit. Subject ≤ 72 characters; trailers `Assisted-by: Claude <model> <noreply@anthropic.com>` and `Claude-Session: <url>`. A number a comment cites as measured comes from a committed script under `PureXC/test/scans/`, named in the comment. After the whole-branch review, push to `main` and watch every CI job.

## Conventions fixed by this plan

- **New public names.** Exported: `AbstractMGGA`, `uses_laplacian`, `tpss_x`, `tpss_c`, `tpss`, `scan_x`, `scan_c`, `scan`. `public`: `TPSSExchange`, `TPSSCorrelation`, `SCANExchange`, `SCANCorrelation`. `family(::AbstractMGGA) = :mgga`.
- **Inputs (D1).** Restricted: numbers ρ, σ, τ (and l). Polarized: ρ = (ρα, ρβ), σ = (σαα, σαβ, σββ), τ = (τα, τβ), l = (lα, lβ). Array layer: restricted vectors; polarized `2 × n` (ρ, τ, l) and `3 × n` (σ). τ carries the factor ½ (τ_σ = ½Σᵢ|∇ψᵢσ|², Libxc's convention); the docstrings say so and how to convert.
- **Output naming.** Order j has one field per split (a, b, c, d) of j over (rho, sigma, lapl, tau), in descending lexicographic order, named `v[j]rho[a]sigma[b]lapl[c]tau[d]` with exponents shown above 1; a polarized field is the tuple over density multisets of size a, then σ multisets of size b, then lapl multisets of size c, then τ multisets of size d, each lexicographic. This reproduces Libxc's order (`v2rho2, v2rhosigma, v2rholapl, v2rhotau, v2sigma2, v2sigmalapl, v2sigmatau, v2lapl2, v2lapltau, v2tau2`; `v2rhotau` = α-α, α-β, β-α, β-β; `v2sigmatau` = αα-α, αα-β, αβ-α, αβ-β, ββ-α, ββ-β) and leaves LDA and GGA names unchanged.
- **Parameter number types.** `TPSSExchange{T,V}` and `SCANExchange{T,V}` follow `PBEExchange{T,V}` (parameters may be `Taylor` numbers). `TPSSCorrelation{T}` and `SCANCorrelation{T}` follow `PBECorrelation{T}` and `PW92Correlation{T}` (a `Taylor` number type is refused, and the refusal is tested).
- **Constants** that are rationals, roots or derived (10/81, 146/2025, 73/405, (3/4)(3/π)^{1/3}, γ = (1 − ln 2)/π², b₂, b₁, b₄) are computed in 256-bit BigFloat from the printed decimals and rounded once to Float64 and Float32 constants, as `_FZ20_EXACT_FLOAT64` is.
- **XC.** An `XC` of meta-GGA terms only is `:mgga`; a mix of a meta-GGA with an LDA or GGA term throws `ArgumentError("xc: …")` (out of scope).

## Review Focus

1. **SCAN switching near α = 1** (`scan_x`, `scan_c`): at α = 200/(200 + c) · (1 ± 1e-9), 1 ± 1e-12, 1 and (1 + c₂/200)(1 ± 1e-9), every output at orders 0–10 is finite and equals BigFloat of the PureXC rule (X_f = 200) within (b); f and all its derivatives are `== 0` inside the band and at α = 1, asserted on `_scan_f` itself; `fast_exp` never receives an argument outside its domain in either number type (the Float32 rule of the amended specs), and no Inf or NaN reaches a selected branch.
2. **TPSS exchange form 2** at the σ floor: restricted n = 0.1, α = 0.5, v2sigma2 at s ∈ {0 (σ = σ_thr²), 1e-10, 1e-8, 1e-6} equals −7.651333928229437 (exact) within 1e-6 (a), not Libxc's −7.23e22.
3. **The cap and the floors** (all four): the outputs at a capped point equal those at (σ = 8nτ, τ) bit for bit, vsigma there is the partial at 8nτ (not 0) and vtau has no contribution through the cap; the τ floor is τ_thr itself and the σ floor is σ_thr²; polarized per channel.
4. **TPSS correlation, form 3 and the n_r ≈ 9.0072 switch:** vrho_β at (n_α, 0), σ_αα = 0.1·n_α^{8/3}, τ_α = 2τ^W_α, τ_β = 0 equals 72.07836507815433 (9.0), 72.1160867023012 (9.007), −0.5192231790662937 (9.008), −0.5197496475319241 (9.1), −0.5610243721783907 (20), −0.6479631265909008 (100), −0.7770181685145018 (1000), (a) 1e-6 against the spec's BigFloat values.
5. **Exact equalities by construction (S4):** exchange is independent of σ_αβ (vsigma_αβ and every σ_αβ entry `== 0`, every α–β cross entry `== 0`); `tpss_c` and `scan_c` give vtau_α `==` vtau_β (one τ variable or one τ seed scale, Task 2a), and `scan_c` gives vsigma_αα `==` vsigma_ββ `==` vsigma_αβ/2, at orders 1–3.
6. **SCAN g_x tail** at the σ floor with n = 1e3 and n_thr < n ≤ 1e3: every output at orders 0–10 finite; p below (a₁/200)⁴ = 3.74596462783001e-7 gives g_x = 1 and zero p-derivatives exactly, asserted on the g_x helper (`== 0` derivatives just inside the cut, `!= 0` just outside).
7. **Each task's evaluation form** matches its code, and its commit body shows every one of its cells meeting the speed targets on both machines; every change to shared hot code carries the A/B of the existing cells.

Each line has its pinning test in the owning task (Tasks 6/7, 4, 4–7, 5, 4–7, 6, every task's review).

## Files shared between tasks

| Task | Shared files it modifies |
|---|---|
| 2a | `src/PureXC.jl`, `src/thresholds.jl`, `src/validate.jl`, `src/driver.jl`, `src/contracts.jl`, `test/per_entry_tests.jl`, `test/driver_tests.jl`, `test/contract_tests.jl` |
| 2b | `src/array.jl`, `test/array_tests.jl` |
| 2c | `src/composite.jl` (`family`, `_check_arity`, `_inputs_ok`, mixed-family rejection; the GGA plan adds pt2 to the same file) |
| 3 | `test/libxc/grid.jl`, `test/libxc/runtests.jl`, `bench/libxc_speed.jl` (meta-GGA inputs for both arms), `.github/workflows/CI.yml` |
| 4–7 | `src/PureXC.jl`, `test/per_entry_tests.jl`, `test/scans/point_bounds.jl`, `test/scans/point_float32_order.jl`, `test/scans/mgga_domain.jl`, `test/mutation/mutations.toml`, `bench/libxc_speed.jl`, `test/libxc/runtests.jl` (sample rows); Task 5 also `src/gga/pbe_c.jl` and `src/lda/pw92.jl` (helpers only, behavior unchanged) |
| 8 | `src/composite.jl`, `src/PureXC.jl`, `test/libxc/runtests.jl`, `test/scans/xc_float32_order.jl`, `bench/libxc_speed.jl` |
| 9 | every file the GGA-hybrids branch touched (rebase), `bench/results/`, `docs/src/accuracy.md` |
| 10 | `test/strict/workload.jl`, `test/trim_tests.jl`, `juliac/entry.jl`, `test/juliac_tests.jl`, `test/contract_tests.jl`, `test/array_tests.jl`, `test/coverage/thresholds.toml`, `test/mutation/mutations.toml`, `.github/workflows/mutation.yml` |
| 11 | `docs/src/*.md`, `AGENTS.md`, `README.md`, the design doc (D11) |

(Paths under `PureXC/` unless rooted.)

---

### Task 0: Branch, preconditions and rulings

**Files:** this plan only.

- [ ] **Step 1:** Create `purexc-mgga` from the `purexc-blyp` head after the base plan. Confirm on the base: the five spec files with their room-1 amendments (Float32 sections, order-2 reference rows, the SCAN Float32 cutoff rule, the TPSS-c switch rule) and their final review recorded in the ledger (the base plan's Task 1; the triage is this plan's review); the two-line StrictMode policy with no `@strict_exempt`; the bench precursor (speed host by remote script, Float32 cells gated with the speed targets, rustxc arm with "not available", one composite convention); the composite-layer redesign; the coordinator's rulings on D-R1 and D-R2 (and their implementation on the base if adopted). Otherwise stop and report.
- [ ] **Step 2:** The coordinator records D1–D14 in the ledger, and rules D5's s values (triage Q6) before Task 3.
- [ ] **Step 3: Commit** this plan.

### Task 2a: B6 core: point layer, thresholds, contracts and the series measurements

**Files:**
- Create: `PureXC/test/mgga_tests.jl` (testmodule `MGGAFixtures`: test-only functionals `ToyTau` with e = n^{5/3}·(a + b·τ/n^{5/3} + c·σ/n^{8/3})², `ToyLapl` with `uses_laplacian = true` and e = n^{5/3}·(1 + a·l/n^{5/3} + b·τ/n^{5/3})², both restricted and polarized by exact spin scaling, and `ToyCoupled`, a polarized function of n, ζ, σ_tot and τ_α + τ_β that couples the channels), `PureXC/test/scans/mgga_series_cost.jl`.
- Modify: shared files of Task 2a.

**Interfaces:**
- Produces: `AbstractMGGA{T}`; `uses_laplacian(f)` (default false); `_energy_density(f, ρ, σ, τ)` / `(f, ρ, σ, l, τ)` and `_cutoff` with the same arguments; `xc_derivatives`, `energy_density`, `xc_outputs` methods for both meta-GGA forms; `_check_inputs` and branch-free `_inputs_ok` (τ ≥ 0 finite, l finite); `_tau_seed` (one scale shared by τ_α and τ_β, so that a correlation depending on τ_α + τ_β gets vtau_α `==` vtau_β by construction); the generalized `_outputs` generator over (nρ, nσ, nl, nτ); the reduced-variable output map for (n_α, n_β, σ_tot, τ_tot) if D-R1 adopted it (extended from the base's (n_α, n_β, σ_tot) form); `Thresholds` with `tau` and the 6-argument unchecked form (D2) and `_thresholds_in` carrying it; `_mgga_density_max`, `_check_mgga_domain`, `_mgga_domain_ok` with family fallbacks; the contract of `AbstractMGGA` in `contracts.jl`; `PerEntry` support for τ and l variables (`condition_in` over every input).

- [ ] **Step 0: Evaluation form** (written): what the τ field of `Thresholds` and the generalized `_outputs`, `_check_inputs` and `_inputs_ok` add per point to the existing LDA and GGA cells (it must be nothing measurable), and how the meta-GGA output layer is generated (per-entry `ifelse` and `_outputs_in` over up to 19448 entries).
- [ ] **Step 1: Measure the output layer first** (D6) with `mgga_series_cost.jl`: compile time and peak memory of `_outputs`, the cutoff select and `_outputs_in` alone for the polarized meta-GGA layout at K = 2…10, in the memory scope, before any other Task 2a work. If an order K ≤ 10 is infeasible, stop and report (D6).
- [ ] **Step 2: Failing tests** in `mgga_tests.jl`.
  - **Layout:** for `ToyTau` and `ToyLapl` at orders 0–4, restricted and polarized: field names and order as Conventions; each entry equals the BigFloat partial derivative from nested ForwardDiff over BigFloat at the same point (b); `v2rhotau` and `v2sigmatau` component orders as Conventions. The LDA and GGA suites pass unchanged (names, order, values).
  - **Validation:** τ = −1e-300, −Inf, NaN; l = NaN, ±Inf throw with the `"xc: "` message naming the input; l = −1 is accepted; τ = −0.0 accepted; τ < τ_W accepted; σαβ beyond its bound throws; the wrong-arity call of D1 throws its message. `_inputs_ok` agrees with `_check_inputs` on every case.
  - **Thresholds:** `default_thresholds(Float64, 1e-15, 1.0000000000000027e-20, 2.220446049250313e-16, 1e-20)` has `tau == 1e-20` and `sigma_floor == 1.0000000000000052e-40`; the Float32 form keeps `tau == 1f-20`; 3- and 4-argument forms give `tau == 0`; `_thresholds_in` of a τ-carrying `Thresholds` keeps `tau`.
  - **Seeds:** at n = 1e-15…1e3, τ from τ_thr to 1e6·τ_unif, every `ToyTau` and `ToyCoupled` output at orders 0–10 restricted is within its bound against BigFloat, the bound being the entry's rounding count × its `PerEntry` condition (no coefficient leaves the normal range).
  - **Symmetry:** `ToyCoupled` gives vtau_α `==` vtau_β and vsigma_αα `==` vsigma_ββ `==` vsigma_αβ/2 at orders 1–3 (S4).
- [ ] **Step 3: Measure D6 and the inlining** with `mgga_series_cost.jl`: compile time, run time per point and peak memory of `xc_derivatives(ToyCoupled, Val(K), polarized)` in Float64 and BigFloat, K = 2…10, in the reduced variables (D13) and, for comparison, in the seven input variables, under the memory cap; and the order-2 coefficient counts against the inlining limit in force. Record the table in the script's header. If an order K ≤ 10 is infeasible, stop and report (D6).
- [ ] **Step 4: Implement.** τ is seeded by `_tau_seed` at one scale for both channels (from τ_α + τ_β, τ_unif(n) and floatmin); a functional may define its own method where a measurement needs it, as `lyp_c` does for σ, keeping one scale for both channels. l at max(|l|, n^{5/3}, floatmin). The lapl variable is not seeded for a functional with `uses_laplacian == false`.
- [ ] **Step 5: Speed (A/B, D2).** Interleaved A/B of every existing cell against the base on both machines (`Thresholds` gains a field that every LDA and GGA struct holds; `driver.jl`, `validate.jl`, `contracts.jl` change). Every cell no slower than at the base and still meeting the speed targets; otherwise switch to `MGGAThresholds` (D2) and re-measure. Table in the commit body.
- [ ] **Step 6: Run** the suite. **Commit** `Add τ and Laplacian inputs to the point layer`.

### Task 2b: B6 array layer with the dense τ path

**Files:** `src/array.jl`, `test/array_tests.jl`.

**Interfaces:** `xc_evaluate!` methods for both meta-GGA forms; the dense path extended with τ (and l) loads by a 3-argument `_inputs` and pointer load (D14); input predicate and overlap checks for τ and l.

- [ ] **Step 0: Evaluation form** (written): the dense τ load and the predicate per point; nothing added to the LDA and GGA paths.
- [ ] **Step 1: Failing tests.** `xc_evaluate!` equals the point calls `==` with `Array`, view, `OffsetArray` and `reshape` inputs and outputs (τ and l included), polarized `2 × n` τ and l; the dense path and the generic loop give `==` results; mismatched τ axes throw `DimensionMismatch`; overlap of an output with τ or l throws; the input predicate agrees with the input checks; `@test_noalloc` at `Val(2)`, Float32 and Float64.
- [ ] **Step 2: Implement** the dense path for τ and l.
- [ ] **Step 3: Speed.** Interleaved A/B of every existing cell against Task 2a on both machines, no cell slower; the dense path against the generic loop for `ToyTau` polarized at orders 0–2 (the gain recorded). Table in the commit body.
- [ ] **Step 4: Commit** `Extend the array layer and its dense path to meta-GGA inputs`.

### Task 2c: XC family rules for meta-GGA

**Files:** `src/composite.jl`, `test/mgga_tests.jl`.

**Interfaces:** `family(xc)` returns `:mgga` for meta-GGA terms only; `_check_arity` and `_inputs_ok` (which today test N == 1 or any GGA) accept the meta-GGA arities; a mix of a meta-GGA with an LDA or GGA term throws `ArgumentError("xc: …")`. The GGA plan's Task 1 adds pt2 to the same file; Task 9 merges both.

- [ ] **Step 1: Failing tests:** `family(XC(((1, ToyTau()), (1, ToyTau()))))` is `:mgga`; the mixed rejection message; an XC of two `ToyTau` equals the sum of the terms (b); `_inputs_ok` against `_check_inputs` for meta-GGA XCs.
- [ ] **Step 2: Implement.**
- [ ] **Step 3: Speed:** interleaved A/B of the existing composite cells (`pbe()`, `b3lyp()`) against Task 2b on both machines, no cell slower and every cell meeting the speed targets; table in the commit body. **Commit** `Admit meta-GGA terms in an XC`.

### Task 3: B6 harness: the Libxc comparison and the bench for meta-GGA

**Files:** shared files of Task 3.

**Interfaces:**
- Consumes: `Libxc.Functional(id; n_spin)`, `Libxc.evaluate`, `Libxc.evaluate!` only; Libxc's meta-GGA inputs `rho`, `sigma`, `lapl`, `tau` (lapl required by the wrapper, passed as zeros for a τ-only functional) and outputs `zk, vrho, vsigma, vlapl, vtau, v2…` in the order of Conventions; the rustxc arm through Libxc's public C signatures for meta-GGA.
- Produces: `grid_points(:mgga, spin)` per D5 (with the s values the coordinator rules); `is_above` with τ (above only when every τ_σ > τ_thr, plus the existing density, σ and ζ conditions); `layout(nρ, nσ, nl, nτ, K)`; `libxc_fields` for `:mgga`; meta-GGA inputs in both arms of `libxc_speed.jl`, drawing from the above population of the meta-GGA grid.

- [ ] **Step 1: Failing tests** (in the Libxc environment): the layout map applied to Libxc's outputs for `mgga_x_tpss` at the spec's §9 reference rows reproduces the rows' zk, vrho, vsigma, vtau and the amended order-2 rows to 1e-6 (a); every Libxc lapl output of a τ-only functional is `== 0` and is not compared further.
- [ ] **Step 2: Implement** the grid, the labels, the field maps and the bench inputs (the rustxc arm reports "not available" for an id or order it lacks, D8).
- [ ] **Step 3: Runtime projection.** Time the full suite with a 1/8 sample of the meta-GGA grid for one functional, project the four functionals and two composites, and add it to the last CI time of `purexc-libxc`. At or above 360 minutes, split by the pre-ruled rule: one Libxc job per functional group (exchange, correlation, composites), never fewer points or orders; `CI.yml` carries the split.
- [ ] **Step 4: Commit** `Extend the Libxc comparison and bench to meta-GGA`.

### Task 4: TPSS exchange (`tpss_x`, Libxc 202)

**Files:** Create `src/mgga/mgga_rules.jl` (rules shared by the four: total-density cut, per-channel screen, σ floor, τ floor, cap σ ≤ 8nτ, all by `_raise`-style value moves; the σ_αβ rescale joins it in Task 5), `src/mgga/tpss_x.jl`, `test/tpss_tests.jl` (testmodule `TPSSReference`), `test/tpss_x_rules_tests.jl` (the rule items mutations expect), `test/scans/mgga_domain.jl`, `test/scans/tpss_x_entry_zeros.jl`.

**Interfaces:** `TPSSExchange{T,V}(κ, μ, c, e, b, thresholds)`, `tpss_x(T = Float64)` with κ = 0.804, μ = 0.21951 (not PBE's), c = 1.59096, e = 1.537, b = 0.40; the parameter domain the spec states, checked in the constructor (open item 2); `_mgga_domain_ok(::TPSSExchange, …)` with the α_max limit and its caller error, an `ArgumentError` with prefix `"xc: tpss_x: "` naming α and the measured limit (the exact text is fixed in the task and tested).

- [ ] **Step 0: Evaluation form** (written). Starting form: per channel three variables (n_σ, σ_σσ, τ_σ; 10 coefficients at order 2); α from τ − τ_W; the root of form 2 depends on (n, τ) only; one cbrt per channel; F_x = 1 + κx/(κ + x). Risk: a PBE-exchange-like margin (`pbe_x` was recorded at 1.05–1.09 against Libxc at order 2 on the Mac at 532a2e4, below the 2.0 target; the base plan's Task 2 re-measures it). Cells: `tpss_x` both spins, orders 0–2, Float64 and Float32, Libxc 202 and rustxc. Open item 2: if the amended spec does not settle the parameter domain, ask the coordinator for room 1's answer before Step 2.
- [ ] **Step 0b: Plain-kernel profile** of (E1)–(E5) in plain Float64 at orders 0–2 against the Libxc 202 and rustxc cells on both machines. Not meeting the speed targets with margin: stop with the profile.
- [ ] **Step 1: Failing tests** in `tpss_tests.jl` and `tpss_x_rules_tests.jl`.
  - **Reference rows:** every row of §9 including the amended order-2 rows, orders 0–2 restricted and 0–1 polarized as printed, (a) 1e-6.
  - **Rules** (§7, values from the spec): restricted zk = 0 for n ∈ {0.999, 1.0, 1.5, 1.999, 2.0}×1e-15 and −9.632083348323433e-6 at 2.001e-15; polarized (0.01, 0), (0.01, 0.5e-15), (0.01, 1e-15), σ = (1e-3, 0, 0), τ = (0.05, 0) bit-identical with zk = −0.26424329883707526 and vsigma_ββ = vtau_β = 0; σ ∈ {0, 0.5, 1}×σ_thr² at n = 3e-12, τ = 1e-10 identical (zk = −0.00011023769619322469), 1.5σ_thr² differs; τ ∈ {0, 0.5e-20, 1e-20} at n = 1e-3, σ = 1e-30 identical (zk = −0.07491494070785416, vtau = 3.0646461202345127e6), 1.5e-20 differs; the cap at n = 0.1, σ = 1e-3, τ = ½τ^W: zk = −0.38841125012977806, vsigma = −12.004725165571973, vtau = 9.596941188373407 and not −0.3884521654626747; polarized cap per channel at (0.1, 0.05).
  - **Float32:** the amended Float32 section of `mgga_x_tpss.md`, each rule and range as an item.
  - **Restricted against polarized** at (n/2, n/2, σ/4×3, τ/2×2) within (b) outside the bands σ ∈ [σ_thr², 4σ_thr²), τ ∈ [τ_thr, 2τ_thr); inside them the two differ (rule item).
  - **Limits:** σ = 0, τ = τ_unif gives `lda_x` within (b); one-orbital (z = 1, α = 0): the root of dF_x/ds on z = 1 rounds to 0.376 at the paper's three printed digits (a). Large p is covered by the per-entry sweep; there is no truncated-asymptote item.
  - **Domain:** α beyond α_max throws the named message; `_mgga_domain_ok` agrees with `_check_inputs`.
  - **Review Focus 2, 3, 5** pinned here.
  - **Near full polarization:** the §7 table points are compared with BigFloat (not Libxc), within 1e-6 per entry.
  - **The usual items:** BigFloat at orders 0–10 restricted and polarized (`point_bound`), per-entry items (`PerEntry`), parameter gradient ∂e/∂μ with μ a `Taylor` variable against the BigFloat functional with the same `Taylor{BigFloat}` parameter (b), result types, `@test_noalloc` at `Val(2)`.
  - **Libxc sample row:** `tpss_x` against `:mgga_x_tpss` at orders 0–2 on a 1/8 sample of the meta-GGA grid's above population, (A) 1e-6, near-full-polarization entries routed to BigFloat per entry (full grid in Task 8).
- [ ] **Step 2: Implement** (E1)–(E5) with forms 1–4 of §4 (α from τ − τ^W directly; the root as p·√(½(1 + (τ_unif/τ)²)); F_x = 1 + κx/(κ + x); each channel from its own n_σ, σ_σσ, τ_σ), citing the labels. Polarized as a sum of channels as `pbe_x`.
- [ ] **Step 3: Measure** n_max, s²_max and α_max per order with `mgga_domain.jl` (largest power of two with every output within bound against BigFloat); a limit below the oracle grid (n = 1e3, s = 10, α = 10) is fixed by a form (S3). Measure the vtau zero zone at α = 1 with `tpss_x_entry_zeros.jl` (open item 6) and `_float32_max_order` with `point_float32_order.jl`.
- [ ] **Step 4: Speed.** `tpss_x` cells, both spins, orders 0–2, Float64 and Float32, against Libxc and rustxc, interleaved, both machines; every cell meets the speed targets; table in the commit body.
- [ ] **Step 5: Mutations** (S6): each §5 constant, the τ and σ floors (`<` vs `≤`, squared vs not), the cap, form 2, the 10/81, 146/2025 and 73/405 coefficients, the α_max comparison. **Run** the suite. **Commit** `Add TPSS exchange` with the speed table.

### Task 5: TPSS correlation (`tpss_c`, Libxc 231)

**Files:** Create `src/mgga/tpss_c.jl`, `test/tpss_c_rules_tests.jl`. Modify `test/tpss_tests.jl`, `src/mgga/mgga_rules.jl` (the σ_αβ rescale of D3 and its tests), `src/gga/pbe_c.jl` and `src/lda/pw92.jl` only to expose helpers (behavior unchanged; their suites pass bit for bit, and any line moved in `pbe_c.jl` re-runs its mutation entries, S6).

**Interfaces:** `TPSSCorrelation{T}(β, d, C0::NTuple{4,T}, pbe, thresholds)`, `tpss_c(T = Float64)` with β = 0.06672455060314922, d = 2.8, (c₀, c₁, c₂, c₃) = (0.53, 0.87, 0.50, 2.26), γ = (1 − ln 2)/π², PW92 constants of `lda_c_pw_mod`. The field `pbe` is a `PBECorrelation{T}` built with TPSS's thresholds (n_thr = 1e-15), through which `_pbe_H` is called (`_pbe_H` takes a `PBECorrelation`: stored logarithm, B ≥ 0 check, its rule-4 split form). Consumes `_pbe_H`, `_pbe_phi`, `_pw92_eps` (log1p form), `_zeta_parts`, the rules of `mgga_rules.jl`. The min bracket is an `ifelse`; no `Union`, no allocation.

- [ ] **Step 0: Evaluation form** (written). Starting form: ε_σ at ζ = 1 from PW92 set 1 only (one fitting function, not three); restricted ε̃_α = ε̃_β, ε_σ evaluated once; full PBE in (n, ζ, σ_tot); six intrinsic variables (28 coefficients at order 2): either the pieces stay in their own variable sets and are combined at the output, or the inlining limit in force by D13 (D-R2) covers 28; the form says which, with the base measurement it relies on. Risk: the highest of this plan, three PBE evaluations per polarized point and no reduction below six variables. Cells: `tpss_c` both spins, orders 0–2, Float64 and Float32, Libxc 231 and rustxc.
- [ ] **Step 0b: Plain-kernel profile** of (E1)–(E7) in plain Float64 at orders 0–2 against the Libxc 231 and rustxc cells on both machines. Not meeting the speed targets with margin: stop with the profile.
- [ ] **Step 1: Failing tests.**
  - **Reference rows:** every row of §9 (including the amended order-2 rows) against the BigFloat of the PureXC rule (D4: rule 8), and against Libxc to 1e-6 (a), orders as in §9.
  - **Rules:** restricted zk = 0 at n = 0.999e-15 and nonzero for n ∈ [1, 2]×1e-15 (no per-channel cut); polarized (0.1, 0), (0.1, 1e-16), (0.1, 1e-15), σ = (1e-3, 0, small), τ_α = 2τ^W_α give one zk (−0.020511532613817503, (a)); cap at n = 0.1, σ = 1e-3, τ = ½τ^W: zk = −0.037149056575851075, vsigma = 6.2465995178445555, vtau = −4.996071629583457; τ floor at n = 1e-3, σ = 1e-30 (zk = −0.02493608153608927); rule 5 (D3) at (0.1, 0.05), σ = (1e-3, −0.99e-3, 1e-3), τ_α = ¼τ^W_α, τ_β = 2τ^W_β gives zk = −0.05399245825416624 (BigFloat); rule 9 screening vsigma_ββ = 1.453428459419851 at (0.1, 0) and restricted n = 1.5e-15 vtau = −1.6396312613117218e-12; rule 10 (no z cap) at n = 0.1, σ = 8.247848177605938e-6, τ = σ/(8n) against BigFloat.
  - **One-electron point** (0.1, 0), σ = (1e-2, 0, 0), τ = (τ^W_α, 0): zk = −4.448142399537127e-16 by the form or comparison scale the amended `mgga_c_tpss.md` gives for 1 − z there. If the amended spec gives neither, the item is held and the question goes to the coordinator (the value is a cancellation residue a plain Float64 1 − z cannot reach to 1e-6).
  - **Switch within rounding (D12):** at points where ε_c^PBE and ε_σ agree within rounding, the reference takes the branch the amended rule names and every derivative entry is compared on that branch.
  - **Form 3 and its tie convention:** at the §4 form-3 points (n_α = 0.1, n_β ∈ {1e-13, 1e-11, 1e-7}) first derivatives within 1e-6 per entry of BigFloat; the bracket helper called with `Taylor` arguments of equal value gives the bracket and its derivatives `== 0` (kills the strict `<` mutation; no physical point is known to give exact equality).
  - **Seed corner:** the σ seed and raised order of the held `PBECorrelation`, re-measured at TPSS's thresholds (n_thr = 1e-15) and at a single channel with φ = 2^{−1/3}: every output at orders 0–10 within bound at the corner points of `pbe_c`'s seed scan, moved to TPSS's thresholds.
  - **Float32:** the amended Float32 section of `mgga_c_tpss.md`, each rule and range as an item.
  - **Review Focus 4, 5** pinned here. **D6** applies to the order-10 polarized items (tag `:exhaustive` if they exceed the main suite's time budget).
  - **The usual items** as in Task 4 (no parameter gradient: a `Taylor` number type is refused, tested).
  - **Libxc sample row:** `tpss_c` against `:mgga_c_tpss` on a 1/8 sample, (A) 1e-6, rule-8 entries under `RULE8` (D4), cap-with-σ_αβ entries to BigFloat.
- [ ] **Step 2: Implement** (E1)–(E7) with forms 1–5 of §4 and rules 1–11 in order; τ = τ_α + τ_β formed once after the floors so that vtau_α `==` vtau_β; the σ_αβ rescale (D3) in `mgga_rules.jl`.
- [ ] **Step 3: Measure** domain limits and `_float32_max_order`.
- [ ] **Step 4: Speed.** `tpss_c` cells, both spins, orders 0–2, Float64 and Float32, against Libxc and rustxc, interleaved, both machines; every cell meets the speed targets; an A/B of the `pbe_c` and `lda_c_pw_mod` cells against Task 4 (helpers exposed), no cell slower. Table in the commit body.
- [ ] **Step 5: Mutations** (S6): c₀…c₃, d, the min bracket and its strict `<`, the screen `≤ n_thr`, rule 7's `<` and its place in C, rule 8's exact φ(1) = 2^{−1/3}, the σ_αβ rescale, plus the `pbe_c.jl` entries whose lines moved. **Run**, **commit** `Add TPSS correlation` with the speed table.

### Task 6: SCAN exchange (`scan_x`, Libxc 263)

**Files:** Create `src/mgga/scan_switch.jl` (f(α) for both SCAN functionals: q = c₁α/(1 − α) left, q = c₂/(α − 1) right, f = exp(−q) or −d·exp(−q), and f with every derivative 0 where q > X_f = 200 or α = 1, with the Float32 rule of the amended specs for q beyond `fast_exp`'s Float32 domain; branch-free with `ifelse`, the denominator replaced by a safe value before division where the band applies), `src/mgga/scan_x.jl`, `test/scan_tests.jl` (testmodule `SCANReference`), `test/scan_x_rules_tests.jl`, `test/scans/scan_switch.jl`.

**Interfaces:** `SCANExchange{T,V}(c1, c2, d, k1, thresholds)`, `scan_x(T = Float64)` with c₁ = 0.667, c₂ = 0.8, d = 1.24, k₁ = 0.065; fixed h_x⁰ = 1.174, a₁ = 4.9479, μ_AK = 10/81, b₂ = √(5913/405000), b₁ = (511/13500)/(2b₂), b₃ = 0.5, b₄ = μ_AK²/k₁ − 1606/18225 − b₁² (0.12183151020599581… at the default k₁; recomputed from k₁, |b₄| kept as printed). `_scan_f(α, c1, c2, d)`; the g_x helper `_scan_gx(p, a1)` with its X_g cut.

- [ ] **Step 0: Evaluation form** (written). Starting form: per channel three variables (10 coefficients at order 2); four exponentials (f, two in y, g_x) and p^{−1/4} as two square roots; f and g_x cutoffs by `ifelse` on q. Risk: moderate. Cells: `scan_x` both spins, orders 0–2, Float64 and Float32, Libxc 263 and rustxc.
- [ ] **Step 0b: Plain-kernel profile** of (E1)–(E6) in plain Float64 at orders 0–2 against the Libxc 263 and rustxc cells on both machines. Not meeting the speed targets with margin: stop with the profile.
- [ ] **Step 1: Failing tests.**
  - **Reference rows:** every row of §9 including the amended order-2 rows, (a) 1e-6.
  - **Constants:** b₂ = 0.12083045973594572…, b₁ = 0.15663207743548518…, b₄ as above, to the digits printed.
  - **Rules:** restricted zk = 0 for n ∈ {0.999, 1.0, 1.001, 1.999, 2.0}×1e-15 and −7.309459666334353e-6 at 2.001e-15 (σ = 0, τ = τ_unif); polarized (0.01, 0), (0.01, 5e-16), (0.01, 1e-15), σ = (1e-3, 0, 0), τ = (0.01, 1e-20) identical, zk = −0.2301600286493425, vrho_β `== 0` (not Libxc's 8.18e-17); σ ∈ {0, 5e-41, 1e-40} at n = 3e-15 identical (zk = −8.358050362054444e-6, vsigma = −1.230478201368994e17); τ ∈ {0, 5e-21, 1e-20} at n = 1e-6, σ = 0 identical (zk = −0.008670679917295941, vtau = 2.9002068072908855); cap at n = 1, σ = 0.5: τ = 0.03 gives zk = −0.8670679717164037, vsigma = −0.003608210982586586, τ = 0.0625 gives −0.8670676101360438, −0.0035879721429441696; polarized cap (0.3, 0.1), σ = (0.02, 0.005, 0.01), τ = (0.005, 0.005): zk = −0.6752502869838732; uniform gas n = 0.3 equals `lda_x` (−0.4944155737881651).
  - **Switching function, helper level:** `_scan_f` and all its derivatives `== 0` just inside each band end and at q just above X_f, `!= 0` just outside (kills the X_f and band-end mutations, whose effect on outputs is about 1e-87 relative); the band (0.99667608525567, 1.004) for the defaults; Review Focus 1. The check "at q = 200 every derivative to order 10 below 6e-40" (512-bit BigFloat, spec value) stays in `test/scans/scan_switch.jl` (it checks the spec's reason, not code). Points in Libxc's cut-off bands (α_L = 0.9818308872650648, α_R = 1.0220636308242315) are compared with BigFloat at order 2.
  - **g_x, helper level:** `_scan_gx` `== 1` with zero p-derivatives just below (a₁/X_g)⁴ and `!= 1` just above (kills the X_g mutation); −expm1 form against BigFloat at s = 1e4 (b); Review Focus 6.
  - **Float32:** the amended Float32 section of `mgga_x_scan.md` (the switching and tail cutoffs in Float32), each rule as an item; `fast_exp` stays inside its Float32 domain.
  - **Near full polarization:** the §7 β-channel points (n_β/n_α ∈ {1e-12, 1e-11, 1e-8, 1e-4} and (100, 5e-15)) against BigFloat.
  - **The usual items** as in Task 4, parameter gradient ∂e/∂k₁ (through b₄) against the BigFloat functional with a `Taylor{BigFloat}` k₁ (b).
  - **Libxc sample row:** `scan_x` against `:mgga_x_scan` on a 1/8 sample, (A) 1e-6, switching-band entries routed to BigFloat.
- [ ] **Step 2: Implement** (E1)–(E6) with the accurate forms of §4 and rules 1–7.
- [ ] **Step 3: Measure** domain limits, the entry-zero zones near α = 1, `_float32_max_order`.
- [ ] **Step 4: Speed.** `scan_x` cells, both spins, orders 0–2, Float64 and Float32, against Libxc and rustxc, interleaved, both machines; every cell meets the speed targets; table in the commit body.
- [ ] **Step 5: Mutations** (S6): each §5 constant, X_f and X_g, the band ends, the step sides of f, the expm1 form, the cap. **Run**, **commit** `Add SCAN exchange` with the speed table.

### Task 7: SCAN correlation (`scan_c`, Libxc 267)

**Files:** Create `src/mgga/scan_c.jl`, `test/scan_c_rules_tests.jl`. Modify `test/scan_tests.jl`.

**Interfaces:** `SCANCorrelation{T}(thresholds)` (no parameters; a `Taylor` number type is refused and tested), `scan_c(T = Float64)`; constants c₁c = 0.64, c₂c = 1.5, d_c = 0.7, b₁c = 0.0285764, b₂c = 0.0889, b₃c = 0.125541, β₀ = 0.06672455060314922, β(r_s) coefficients 0.1 and 0.1778, γ = (1 − ln 2)/π², χ_∞ = 0.12802585262625815 (constant, not recomputed), G = 2.363, PW92 of `lda_c_pw_mod`. Consumes `_scan_f`, `_pw92_eps`, `_zeta_parts`, `mgga_rules.jl`, the reduced-variable output map (D13).

- [ ] **Step 0: Evaluation form** (written). Starting form: (n_α, n_β, σ_tot, τ_α + τ_β): four variables, 15 coefficients at order 2, 1001 at order 10 instead of 19448; outputs by exact replication into the full layout, which also gives vtau_α `==` vtau_β and vsigma_αβ `==` 2·vsigma_αα; PW92's three fitting functions plus two H forms. Cells: `scan_c` both spins, orders 0–2, Float64 and Float32, Libxc 267 and rustxc.
- [ ] **Step 0b: Plain-kernel profile** of (E1)–(E5) in plain Float64 at orders 0–2 against the Libxc 267 and rustxc cells on both machines. Not meeting the speed targets with margin: stop with the profile.
- [ ] **Step 1: Failing tests.**
  - **Reference rows:** every row of §9 including the amended order-2 rows, (a) 1e-6.
  - **Rules** (PureXC values against BigFloat where the spec states Libxc differs at low density): rule 1 zk at n = 1.0e-15 = −9.130583682731937e-6 (formula), zero at 0.999e-15; rule 2 (0.5005e-15)×2 and (0.9995e-15)×2 identical, (0.4e-15)×2 zero; rule-2 point (0.01, 0), σ = (1e-3, 0, 0), τ = (0.01, 0): zk = −1.4151393375949401e-14 and vtau_β = vtau_α = −0.023926460757700514 (formula); rule 4 at n = 1e-6, σ = 0: zk = −0.0030118023476942194, vtau = −3.9226522118916347; rule 5 restricted n = 1, σ = 0.5, τ ∈ {0.03, 0.0625}: zk = −0.024862730359266276, −0.024828472453431692; rule 6 (D3) at (0.3, 0.1), σ = (0.02, 0.005, 0.01), τ = (0.005, 0.02): zk = −0.02131100860136557, vrho = (−0.014909161548195663, −0.04252801890925955), vsigma = (0.004905035754758587, 0.009810071509517173, 0.004905035754758587), vtau = −0.013550944719294038 (both); and at σ = (0.02, 0.014, 0.01): zk = −0.021142412181497823; rule 7 at fully polarized s = 0.3, α_α = 0.5: n_α = 10 vrho_β = −0.28885763270940845, v2rho2_ββ = 498.35993764368953; n_α = 100 vrho_β = −0.3438163452563669, vtau_β = −0.00045205901686415795, v2rho2_ββ = 114.46188891901778; rule 9 band (0.9968102073365231, 1.0075).
  - **Accurate forms:** the log1p form of the PW92 G against BigFloat at n = 1e-15, 3e-15, 1e-14 within 1e-6 per entry (Libxc's 6.9e-9…2.0e-10 errors not reproduced); 1 − ζ¹² as u₋u₊(1 + ζ²)(1 + ζ⁴ + ζ⁸).
  - **Float32:** the amended Float32 section of `mgga_c_scan.md`, each rule as an item.
  - **Review Focus 1, 3, 5** pinned here; D6 for order-10 polarized items.
  - **The usual items** as in Task 5 (`Taylor` number type refused, tested).
  - **Libxc sample row:** `scan_c` against `:mgga_c_scan` on a 1/8 sample, (A) 1e-6, band and cap-with-σ_αβ entries to BigFloat.
- [ ] **Step 2: Implement** (E1)–(E5) with §4's accurate forms and rules 1–9 in order; α from the channel form τ_unif·d_s = (3/10)(6π²)^{2/3}(n_α^{5/3} + n_β^{5/3}); σ_tot and τ_tot each one series variable (or, if D-R1 is not adopted, the three σ seeded at one scale and the two τ at one scale) so that vsigma_αβ `==` 2·vsigma_αα and vtau_α `==` vtau_β (S4).
- [ ] **Step 3: Measure** domain limits, `_float32_max_order`.
- [ ] **Step 4: Speed.** `scan_c` cells, both spins, orders 0–2, Float64 and Float32, against Libxc and rustxc, interleaved, both machines; every cell meets the speed targets; table in the commit body.
- [ ] **Step 5: Mutations** (S6): each §5 constant, G, χ_∞, rule 7's four replacement sites, the σ_tot raise, the band ends. **Run**, **commit** `Add SCAN correlation` with the speed table.

### Task 8: Composites and the full-grid Libxc rows

**Files:** shared files of Task 8.

- [ ] **Step 0: Evaluation form** (written): the base composite layer over the two terms; nothing functional-specific. Cells: `tpss()` and `scan()`, both spins, orders 0–2, Float64 and Float32 (orders 1–2 Float32 are Float64 evaluations while `_float32_max_order(XC) = 0`), against the D10 arms.
- [ ] **Step 1:** `tpss(T)` and `scan(T)` (D10). Tests: outputs equal the sum of the two terms within (b) relative to Σ|terms|; `_float32_max_order` measured with `xc_float32_order.jl`.
- [ ] **Step 2: Rows** `("tpss_x", tpss_x, (:mgga_x_tpss,))`, `("tpss_c", tpss_c, (:mgga_c_tpss,))`, `("tpss", tpss, ((1, :mgga_x_tpss), (1, :mgga_c_tpss)))`, `("scan_x", scan_x, (:mgga_x_scan,))`, `("scan_c", scan_c, (:mgga_c_scan,))`, `("scan", scan, ((1, :mgga_x_scan), (1, :mgga_c_scan)))`, on the full grid. A composite inherits its components' routing.
- [ ] **Step 3: Run** the Libxc suite: (A) 1e-6 at orders 0–2; (B) `C_B` against BigFloat; orders 3–4 within 1e-6 of BigFloat; Richardson order 3 within 1e-3; Float32 within `C_32`. Known differences counted (`KNOWN`, `RULE8`) by the rules of Global Constraints; each count and Libxc's largest error recorded. An (A) failure where Libxc's error is ≤ 1e-6 is a PureXC failure: fix (S3), never relabel (S2).
- [ ] **Step 4: Bounds.** Each new `C_B`/`C_32` about 10 times its measured maximum with the condition stated (Global Constraints). Measure the wall time against the Task 3 projection; the split rule of Task 3 applies.
- [ ] **Step 5: Speed.** Both composites' cells against the D10 arms of Libxc and rustxc, interleaved, both machines; every cell meets the speed targets.
- [ ] **Step 6: rustxc accuracy** (report only): rustxc's outputs against PureXC's BigFloat per entry at the grid's above points, through the precursor's rustxc arm; "not available" where rustxc lacks a functional; recorded in the commit body. **Commit** `Add TPSS and SCAN composites and compare with Libxc` with the speed table.

### Task 9: Rebase onto the GGA-hybrids merge and re-run every gate

Coordinator ruling 5: the GGA-hybrids branch has merged; this branch rebases and re-runs everything that is a function of the whole package. The speed re-run repairs nothing.

**Files:** see the shared-files table.

- [ ] **Step 1: Rebase.** `composite.jl`: keep pt2 (`XC` field, `_with_number_type`, `_widened`, `_has_taylor`, `pt2_fractions`) through the family changes of Task 2c; the Libxc tables: port the GGA rows to the four-count `layout` and the routed-populations `ROUTED` type; the bench tables; the appended files (`PureXC.jl`, `mutations.toml`, the scans, workload, TrimCheck, contracts, array fixtures, `per_entry_tests.jl`).
- [ ] **Step 2: Re-run** the main suite, `PUREXC_EXHAUSTIVE=1`, the Libxc suite (with the job split of both plans) and coverage `check.jl`, all with `--check-bounds=yes` in the memory scope.
- [ ] **Step 3: Speed gate re-run** (D9): every cell of the bench, including the GGA plan's 72 and this plan's 72 (six functionals × two spins × orders 0–2 × Float64 and Float32), against Libxc and rustxc, on the speed host (remote script, clock lock verified before and after) and on the Mac, in one interleaved session per machine; the records name the hardware class, rustxc's pinned commit and Libxc 7.0.0. Every cell meets the speed targets; the rustxc goal of 2.0 reported per cell. A cell below a target is a stop with its profile (the driver and array changes of Tasks 2a–2c can move the GGA cells).
- [ ] **Step 4: Commit** `Re-run the gates and the speed comparison with TPSS and SCAN`, body with the table (median [min, max] speed-up = reference/PureXC, per reference and machine).

### Task 10: Gates

**Files:** shared files of Task 10.

- [ ] **Step 1:** Add `tpss_x`, `tpss_c`, `tpss`, `scan_x`, `scan_c`, `scan` (Float32 and Float64) to the StrictMode workload, TrimCheck's loop, `ArrayFixtures.functionals(T)` and "shipped functionals satisfy their contracts". Run the StrictMode items under the two-line policy: a finding is fixed, never exempted.
- [ ] **Step 2: juliac:** `entry.jl` also evaluates `scan()` and `tpss()` with `xc_evaluate!` at order 2, restricted and polarized, beside the GGA plan's `dsd_pbep86()`; output equals the untrimmed run bit for bit (`PUREXC_JULIAC_BUILD=1`); the expected output is regenerated after the merge.
- [ ] **Step 3: Coverage** rows for the new files and re-measured rows for changed ones (ratchet rule).
- [ ] **Step 4: Mutations:** run the full runner once over the entries of Tasks 2a–8, in the memory scope; every entry killed by its `expect` item; recompute the PureXC shard count in `mutation.yml` for the 360-minute limit over both plans' entries.
- [ ] **Step 5: Run** every gate with `--check-bounds=yes` (main suite, `PUREXC_EXHAUSTIVE=1`, Libxc suite, coverage `check.jl`, mutation smoke). **Commit** `Gate TPSS and SCAN`.

### Task 11: Documentation and repository rules

**Files:** shared files of Task 11.

- [ ] **Step 1: Docs:** the meta-GGA inputs and τ convention (with ½), the output layout, each functional's thresholds rule (Float32 rules included), the accuracy tables of Task 8 and the speed table of Task 9 naming their sources, the specs in the process page with open items 1–8 as facts about the specs; docstrings for every new exported name.
- [ ] **Step 2: AGENTS.md:** the layout line (`src/mgga/`), the output-naming line with lapl and tau, the gates and juliac lines, the speed line (the speed targets; Float32 cells gate; every functional task gates its own cells; rustxc arm). D11: amend the design doc's sentence to match the specs and report the amendment to the user.
- [ ] **Step 3: Build** the docs locally. **Commit** `Document the meta-GGA functionals`.
