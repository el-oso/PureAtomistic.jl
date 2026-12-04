# PureXC (PZ81, P86, mPW91 and the GGA double hybrids) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add Track B steps B3–B5 to PureXC: `lda_c_pz` (Libxc 9, P86's local part), `gga_c_p86` (Libxc 132), `gga_x_mpw91` (Libxc 119), and the double-hybrid composites `b2plyp`, `dsd_pbep86` and `mpw2plyp` (mPW91 exchange, not the program's B88), with their exact-exchange and PT2 fractions as data. Restricted and polarized, Float64 and Float32, derivatives of any order. Every output entry meets 1e-6 against its own exact value in Float64, an eps-counted bound in Float32, and every timed cell, Float64 and Float32, meets the speed targets (speed-up ≥ 2.0 against Libxc, ≥ 1.05 against rustxc), measured in the task that adds the cell.

**Architecture:** Each functional is an immutable parameter struct with one generic energy-density function evaluated on `PureTaylor.Taylor` numbers by the existing driver; no hand-written derivative. `lda_c_pz` joins the `_ZetaLDA` union of `zeta_lda.jl`. `p86_c` evaluates PZ81 plus the gradient term in (n_α, n_β, σ_tot) with its own seed, domain predicate and output map (Task 3 names them). `mpw91_x` is per channel, as `b88_x`, and reuses `_b88_h` for g(p) = p·h(p). The double hybrids are `XC` sums over the composite layer as the base plan leaves it; `XC` gains PT2 fractions next to `exx`.

**Tech Stack:** Julia 1.13 (the only version run on the AVX-512 speed host: Julia 1.12 miscompiles long straight-line Float32 code there); PureTaylor, StrictMode, TypeContracts; tests with TestItemRunner, StrictModeTest, TrimCheck, Aqua, ExplicitImports, OffsetArrays, ForwardDiff (oracle); Libxc.jl over Libxc 7.0.0 in `PureXC/test/libxc/` and `PureXC/bench/` only; rustxc only through Libxc's public C signatures on the coordinator-built library, in the bench and the coordinator's comparison directory.

**Spec:** `docs/superpowers/specs/2026-11-20-xc-functionals-design.md` (approved; "Decided by the user on 2026-11-20" applies unchanged) and the room-1 specs as merged and amended on the base (base plan Task 1): `PureXC/specs/lda/lda_c_pz.md` (with its Float32 section and the final review of §1–3, 8, 9), `gga/gga_c_p86.md` (with the amended §7 Limits: the large-Φ form and its in-window point), `gga/gga_x_mpw91.md` (with the amended large-p rule), `hyb/hyb_gga_xc_b2plyp.md`, `hyb/hyb_gga_xc_dsd_pbep86.md`, `hyb/hyb_gga_xc_mpw2plyp.md`, `notes/zk-normalization.md`, with `gga_x_pbe.md`, `gga_x_b88.md`, `gga_c_lyp.md` they build on. Where this plan names an amended section, the amended text binds; this plan states no spec fact the amendment adds. Roadmap: quantum-engine-julia `specs/PLAN.md`, Track B rows B3, B4, B5, and "Other references and yardsticks". Triage: `docs/superpowers/plans/2026-12-03-purexc-plans-triage.md`.

**Base:** branch `purexc-gga-hybrids` from `purexc-blyp` after the base plan `docs/superpowers/plans/2026-12-03-purexc-base.md` has landed (specs merged with the room-1 amendments; the bench precursor; zero-exempt Task 1; the composite layer redesigned for speed; the decision rows on reduced-variable outputs and `_INLINE_MAX`). The specs are not cherry-picked here: they land once, on the base. Each task lists the shared files it touches, so a task branch can rebase when the base moves.

**Merge order (coordinator ruling 5, 2026-12-03).** This branch merges first. The meta-GGA branch then rebases onto it and re-runs every gate, including this plan's speed cells on both machines, and writes the one speed record of both plans.

**Out of this plan:** the orbital-dependent terms (exact exchange, PT2, dispersion; QuantumEngine owns them, reading the fractions); `gga_c_p86_ft`, `gga_c_p86vwn(_ft)`, `lda_c_pz_mod`, `gga_x_pw91`; DSD set C; B6–B15.

## Open items (from the specs; none blocks a task unless its line says so)

1. **Primary papers not read:** [P86] and its erratum, [AB98], [G06], [SG06], [KM13]. Formulas rest on secondary sources plus Libxc outputs (≤ 1.4e-12 for P86, ≤ 7.4e-14 for mPW91). Code comments cite spec labels (E1)…, never a paper equation number the spec does not settle.
2. **mPW2PLYP's correlation is LYP** by the spec's decision (name, abstract, [STS11]); no text read states it.
3. **DSD-PBEP86 default is set B** (a_x 0.70); the program's 0.68 is set A's. QuantumEngine's `dsd-pbep86` passes set A (coordinator, 2026-12-03, QE decision step 05); PureXC's default stays set B.
4. **P86 σ floor:** PureXC's σ_thr·σ_thr = 1.0000000000000052e-40, Libxc's 1.0000000000000054e-40; they differ only for σ between the two (≈1e-16 relative). Tests on Libxc's floor values (−1.9279811990561735e19, the rule-3 rows) are kind (a), not `==`.
5. **P86 rule 5** (σ_tot raised to the floor) is PureXC's; Libxc gives v2sigma2 = −Inf at σ_tot = 0.
6. **The ε_ζ band of PZ81 and P86** ([2e-15/ε_ζ·(1 − 1e-3), 20] raised; u± in [0.45 ε_ζ, (1 + 1e-3) ε_ζ] unraised) is checked by room 1 only at the measured points.
7. **mPW91 v2sigma2 at x_σ < 1e-11:** Libxc departs from the formula (up to 1.8e-3 at x_σ ~ 1e-14, 7.4e-4 at the floor); cause not settled. PureXC follows (E1)–(E4).
8. **mPW91 in Float32 at the σ floor:** resolved by D8.
9. **P86 Float32 intermediates above n ≈ 7.7e-10** are not measured by room 1; Task 3 measures `_float32_max_order`.
10. **The program's b2plyp, dsd-pbep86 and mpw2plyp** weight correlation by 1 (and mpw2plyp uses B88). PureXC implements the specs; the program values are information only and are never test targets.
11. **zk normalization** (`notes/zk-normalization.md`) is measured for three exchange functionals only; the grid's `is_above` keeps the other points out of the 1e-6 comparison, so nothing here depends on it.

## Global Constraints

- **Two rooms.**
  - Implementers and reviewers are in room 2. Dispatch with `PureXC/specs/prompts/implementer.md` and `reviewer.md`.
  - No one opens Libxc's C or Maple source, any file under the package directories of `Libxc` or `Libxc_jll`, or any rustxc source (boleklolek/rustxc or a `../rustxc` checkout). Libxc is reached only through `Libxc.Functional`, `Libxc.evaluate`, `Libxc.evaluate!`; rustxc only through Libxc's public C signatures on the library the coordinator built.
  - Libxc.jl appears only in `PureXC/test/libxc/` and `PureXC/bench/`; rustxc only in `PureXC/bench/` (as a library path from the environment) and never as a dependency.
  - A question a spec leaves open goes to the coordinator and from there to room 1, never answered from Libxc or rustxc.
- **Dependencies.** No Python in any form. No `_jll` or `Artifacts.toml` in the core closure. PureXC `[deps]` stay PureTaylor, StrictMode, TypeContracts. No new dependency anywhere in this plan.
- **StrictMode (user, 2026-11-28).** Zero `@strict_exempt` in PureXC (done on the base by zero-exempt Task 1). The module ends with `@strict_policy (:typestable, :noboxing)` and `@strict_policy :noalloc only = r"!$"`. A finding is fixed, never exempted.
- **Caller errors** throw `ArgumentError` with prefix `"xc: "`: ρ < 0, σ < 0, NaN, ±Inf; |σαβ| > √σαα·√σββ·(1 + 8·eps(S)) (also for `mpw91_x`, whose energy ignores σαβ); an input beyond n_max(T, K) or s²_max(T, K). Mismatched axes throw `DimensionMismatch`. ρ = −0.0 is 0.
- **Thresholds** (fields of the functional, `default_thresholds(T, density, sigma, zeta)`; Float32 floors below floatmin(Float32) are raised to it; each functional's Float32 rules as its amended spec states):
  - `lda_c_pz`: `(1.0e-15, 0.0, 2.220446049250313e-16)`; rules 1–4 of its §7.
  - `p86_c`: `(1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16)`; σ floor σ_thr·σ_thr formed in the number type; rules 1–5 of its §7.
  - `mpw91_x`: `(1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16)`; σ floor as B88; ε_ζ stored and unused.
  - Composites have no threshold of their own; each term applies its own.
  - Only the value is raised (`_raise`); a factor replaced by ε_ζ^p has no series part.
  - zk = e/n with the caller's n (`notes/zk-normalization.md`).
- **Accuracy (user decisions and rulings).**
  - Float64: every output entry within 1e-6 relative of its own exact value (256-bit BigFloat of the spec's formula, or of the code converted exactly where the spec says so), at orders 0–10, through the `PerEntry` module. Against Libxc: orders 0–2 within 1e-6 at every grid point above the thresholds.
  - Float32: an eps(Float32)-counted bound per entry with its rounding count and cancellation factor stated next to it. `_float32_max_order` is the largest K at which every entry is within its bound **and** every bound is below 1 relative (U1); above it the functional evaluates in Float64 and rounds each output once.
  - 1 ± ζ from the channels, u₊ = 2n_α/n_r, u₋ = 2n_β/n_r, never from a rounded ζ (decision 1).
  - Extremes: fix the formula, never lower a domain limit to dodge it (decision 4). A domain limit below the oracle grid is fixed by a form (S3); it is a stop only if the fix needs a spec change.
  - Libxc's own errors are not copied. Where Libxc is off (the ε_ζ bands, rule 2's v2rho2_ββ, mPW91's small-x v2sigma2, weak channels of this plan's new functionals), the entry is compared with BigFloat per entry, not relabeled. An entry goes to BigFloat when its exact |value| is below 1e-7 of its field's largest |entry| at that point (Task 6 Q1 ruling); every other entry keeps the Libxc comparison. A composite inherits its components' treatment.
  - A sum's entry is held to 1e-6 where κ_sum = Σ|wᵢ·eᵢ|/|Σ wᵢ·eᵢ| < 1e9 (U4); no tolerance is widened near a zero crossing (R2).
  - A non-finite output is allowed only where the exact value exceeds floatmax(T), with the correct sign; never NaN.
  - **Never raise a bound.** A `C_B` or `C_32` maximum above the existing family range (the largest of its table among shipped functionals at the base commit) gets its worst entry's BigFloat condition number stated next to it. If conditioning does not explain it: find the evaluation error, fix the formula (S3), re-measure.
  - Every numeric comparison states its oracle and bound kind ((a), (b) or (c) of AGENTS.md). `==` only where exact by construction.
- **Speed targets (user, 2026-12-03).** Every timed cell: speed-up >= 2.0 against Libxc and >= 1.05 against rustxc, both gates (a cell below either is a stop in its task); 2.0 against rustxc is the goal, reported per cell. "Meets the speed targets" below means exactly this, on the cell's minimum speed-up over the kept interleaved rounds, on both machines.
- **Speed measurement.** Every new functional and composite, both spins, orders 0, 1, 2, **Float64 and Float32**, on the Linux x86 speed host and on the Mac. Measured with `xc_evaluate!` (validation included) against `Libxc.evaluate!` and rustxc's C call by `PureXC/bench/libxc_speed.jl` as the base plan's precursor leaves it: interleaved rounds, one thread per child, Float32 cells gated, the speed host reached through the precursor's remote script with its clock lock verified before and after each window. Only interleaved rounds count (the Mac drifts run over run).
  - **Composite reference arm (coordinator ruling 1, 2026-12-03).** One convention everywhere: a composite's Libxc and rustxc arm is its component calls with PureXC's own Float64 weights (e.g. 0.30000000000000004), timed including the weighted sum.
  - **rustxc coverage (D12).** A functional or order rustxc does not provide (ids 9, 132, 119 and the composites' components are checked by the precursor's probe) is reported "not available" and gates nothing; every cell it provides gates.
  - **Float32 above `_float32_max_order`** is a Float64 evaluation plus conversions; its margin is the Float64 margin minus the conversions, so it is never better than its Float64 cell. `_float32_max_order(XC) = 0` puts every composite's order 1–2 Float32 cells there, and D8 does the same for mPW91 at order 2. Each task states this per functional when it measures the order.
  - **Bench windows** on one machine are serialized through the coordinator: two timing sessions on one machine disturb each other.
- **Speed by design (user mandate, stated early and repeated 2026-12-03).** Speed is part of the algorithm, not a later task. Every task that adds or changes computing code: (1) states, before coding, the evaluation form it chooses for speed (operation count, shared subexpressions, branch-free hot paths, what the composite or caller layer adds per point) and the reference cells it must beat; (2) measures those cells (interleaved, against Libxc and rustxc) before it commits; (3) commits only when every one of its cells meets the speed targets, with the table in the commit body. A cell below a target is a stop in that task. The final speed task re-runs the whole gate; it does not repair cells. Concretely, every functional task (Tasks 1–5) has these steps:
  - **Evaluation form (Step 0, written before any code, in the report; the reviewer checks the code against it):** the elementary calls per point (cbrt, sqrt, log, exp, expm1, log1p) and which are shared; the shared subexpressions; the number of series variables and coefficients at order 2 in each spin case (≤ 21, PureTaylor's `_INLINE_MAX`, or the task says how it stays inlined under the base decision row D-R2); what is selected with `ifelse`; what the composite layer adds per point. The starting forms are the triage's table (§4) as copied into each task.
  - **Plain-kernel profile (Step 0b):** a throwaway kernel of the formula in plain Float64 at orders 0–2 (outside the repository), timed interleaved against the task's Libxc and rustxc cells on both machines, before the accuracy machinery is added. If the plain kernel does not meet the speed targets with margin, stop there with the profile: nothing added later makes it faster.
  - **Bench cells (Step "Speed"):** the task adds its cells to `libxc_speed.jl` (both spins, orders 0–2, Float64 and Float32, both references), measures them interleaved on both machines before the commit, and puts the table (median [min, max] speed-up = reference/PureXC, per reference, per machine, with the rustxc goal of 2.0 marked met or not per cell) in the commit body. No JSON record is written by a functional task.
  - **A/B of existing cells:** every change to shared hot code (`composite.jl`, `driver.jl`, `array.jl`, `validate.jl`, `thresholds.jl`, PureTaylor) carries an interleaved A/B of all existing cells against the base; a cell that drops below a target, or becomes slower than at the base, is a stop.
- **Allocation-free.** `@test_noalloc` of `xc_derivatives(f, Val(2), …)` and of `xc_evaluate!` for every new functional, T ∈ (Float32, Float64).
- **Indexing.** Generic indexing; no new `@inbounds`; the dense path of `array.jl` unchanged.
- **Runs.** `--check-bounds=yes`. Long jobs (Libxc suite, exhaustive tier, order-10 items, mutation runs) run in a 12 GB memory scope with a 6 GB heap hint and at most 4 threads. Each task puts the items its mutation entries `expect` in small test files (one file per functional's rule items), so a mutant is killed by a small item set inside the cap.
- **Comments and records.** Present-tense comments, no plan or task labels, no machine names or local paths in tracked files (the speed host and the rustxc library path come from the environment). A number a comment cites as measured comes from a committed scan under `PureXC/test/scans/`, named in the comment. `runic -i PureXC` before each commit. Subject ≤ 72 characters; trailers `Assisted-by: Claude <model> <noreply@anthropic.com>` and `Claude-Session: <url>`. After the whole-branch review, push to `main` and watch every CI job.
- **Standing rulings S1–S6** (coordinator, 2026-12-02; S5 replaced by the user mandate of 2026-12-03), binding every task and fix round; apply instead of stopping and record each use in the report:
  - S1. A locator mismatch (file placement, a renamed constant or table, a symbol that moved) is not a stop. Follow the repository and note it in the report.
  - S2. Options that add an exemption, raise or loosen a bound, relabel a failing entry, or remove an assertion are rejected in advance. If another option fixes the cause inside the task's files without changing a signature the spec states, take it and report DONE_WITH_CONCERNS.
  - S3. Error from a formula's own evaluation (cancellation, overflow of an intermediate, underflowing seed): fix the formula, re-measure, set the bound from the new maximum and never above the old one (user decision 4, 2026-11-25).
  - S4. Exact zero by symmetry: fix the cause so the value is exactly zero and assert `==`. A bound that is vacuous: throw (fail-fast) with a tested message.
  - S5 (user mandate, 2026-12-03, with the speed targets). Faster than the Rust and C references (the oracle, Libxc, rustxc) on every timed cell, by the speed targets. A cell below a target is a stop in every task, never handed on; no change may land that makes a timed cell slower, and no accuracy fix may trade speed below a target: find a form that is both accurate and fast enough, or stop with the profile.
  - S6. Mutations inside a task: the entries whose target lines the task changed, plus its new entries. The full runner runs once, in the gates task.
  - Stops that remain: a public signature or documented behavior in the spec must change; a new dependency; two user rules conflict (accuracy against speed in the same cell); clean room; a cell below a speed target (S5).

## Decisions (ruled by the coordinator on 2026-12-03 unless a row says otherwise)

| # | Question | Ruling | Why |
|---|---|---|---|
| D1 | Where the PT2 fractions live | `XC(terms; exx = 0, pt2 = (0, 0))` stores `(c_os, c_ss)` as `NTuple{2, E}`, converted as `exx` is (no `Union`); `pt2_fractions(f)` = own pt2 + Σ wᵢ·pt2_fractions(fᵢ), added in that order; `(zero(T), zero(T))` for a non-composite; exported. B2PLYP and mPW2PLYP report `(c, c)` | mirrors `exx`; one place for every double hybrid; no wrapper type |
| D2 | DSD set A | `dsd_pbep86(T; ax = 0.70, cc = 0.43, co = 0.53, cs = 0.25)`; set A is the exported constant `DSD_PBEP86_SET_A = (ax = 0.68, cc = 0.45, co = 0.51, cs = 0.23)` with a docstring, used as `dsd_pbep86(; DSD_PBEP86_SET_A...)`. Set C is not named | spec §5: "a named constructor or a documented keyword set" |
| D3 | `lda_c_pz` public | yes: exported, with its own Libxc row and speed cells | P86's local part needs the same tests; Libxc 9 is a parity target |
| D4 | Parameter number types | `PZ81Correlation{T}` refuses `Taylor` (as PW92, VWN); `P86Correlation{T,V}` takes `Taylor` a, b, α, β, γ, δ, f̃_P, its PZ81 part in V; `MPW91Exchange{T,V}` takes `Taylor` b, c, β, with the exponent d and C_x in V. One generic kernel serves plain and `Taylor`-parameter evaluation (no second formula) | parameter gradients where they are smooth |
| D5 | Composite reference arm (Libxc, rustxc) | coordinator ruling 1: the component calls with PureXC's own Float64 weights, timed including the weighted sum; the same for `pbe()` and the meta-GGA composites | neither library has a double hybrid; one convention for every composite |
| D6 | Composite weights | derived from the fractions in the promoted type, as `b3lyp` (w = 1 − a_x, 1 − c); `c_C` stored as given | specs §5 |
| D7 | PZ81 branch at r_s = 1 | the test r_s ≥ 1 on PureXC's own r_s (`_seitz_radius` of the raised total); both forms computed and selected with `ifelse` (a branch on r_s in the point loop stops vectorization) | spec rule 4; decided here, not by a later speed task |
| D8 | mPW91 Float32 above order 1 | `_float32_max_order(MPW91Exchange) ≤ 1` (measured; spec says orders 0–1 are unaffected), so orders ≥ 2 evaluate in Float64 and round once; no Float32 point is excluded. Its Float32 order-2 margin is its Float64 margin minus the conversions | spec §7 "Float32 at the σ floor", first resolution |
| D9 | `_b88_h` | consumed where it is (`b88_x.jl`), not moved | no B88 line changes, no rebase surface |
| D10 | juliac entry | adds `dsd_pbep86()` at order 2, restricted and polarized | exercises PZ81, P86 and a weighted sum in one trimmed build |
| D11 | Preconditions at the base | the base plan's Tasks 0–5 and 7 (and Task 6 if D-R1 or D-R2 adopts a change) have landed. If one is missing, Task 0 stops and reports | this plan changes no policy, bench or composite-layer code of the base |
| D12 | rustxc coverage | a functional or order rustxc does not provide is reported "not available" and gates nothing; every cell it provides gates (as the meta-GGA plan's D8) | rustxc is a yardstick, not an oracle |
| D13 | P86 output form | as the base plan's decision row D-R1 rules: with the reduced-variable output facility if adopted; otherwise P86's own output map by exact replication (factor 2 per σ_αβ index), never a five-variable `substitute` | keeps order 2 at 10 coefficients and gives the `==` relations of S4 |

## Review Focus

1. **P86 at the σ floor and at σ_tot = 0.** Restricted n = 0.1 at σ_floor: v2sigma2 = −1.9279811990561735e19 and vsigma → 0.08895894153329376 (closed forms of §4), (b). Polarized σ = (1e-4, −1e-4, 1e-4) at (0.05, 0.05): every output finite (rule 5), vsigma_αα = 0.08895894153329374 to 1e-6. At orders 3–10, σ-derivatives at the floor are finite where the exact value ≤ floatmax, ±Inf with the exact sign otherwise, never NaN. The prefactor is σ_tot, not (√σ_tot)².
2. **P86 and PZ81 near full polarization (u± from channels).** Raised n_β = 0 with σ = (1e-2, 0, 0): v2rho2_ββ = 5.015841923268869e8 (n_α = 5), 4.3925198630299187e8 (n_α = 9), 0.0031540792251060095 (n_α = 9.1, factor replaced), BigFloat values, not Libxc's; at n_α = 100, vrho_β = −0.4107289050872864, v2rho2_ββ = 4.825257958523852e-4, (a) 1e-6.
3. **P86 at large Φ.** `fast_exp` is called only inside its domain. The form is the amended `gga_c_p86.md` §7 Limits form. At the in-window point the amended spec gives (where e^{−Φ} is subnormal or zero while σ_tot·C·e^{−Φ}/(d n^{4/3}) is normal), the output equals the spec's BigFloat value within bound; at a point beyond the window it is 0 where the exact value is below floatmin(T). The large-Φ form does not add to the cost of the common path (its selection is part of Task 3's evaluation form and its cells).
4. **mPW91 at small and large x.** At n = 3e-15, σ at the floor: zk = −1.0653990399051976e-5, vsigma = −7.211157354931654e16, v2sigma2 = −1.5240665875973651e56 (BigFloat (E3)). At n = 1, σ at the floor: v2sigma2 equals (E3) in BigFloat (1.17843…), not Libxc's 1.17836. At s_σ = 1e3…1e6, F from (E2a) within (b) of BigFloat (E2) (spec: (E2a) 1.5e-15–3.3e-15). Neither p^{d/2} nor g(p) passes through √σ. Above the range where p^{d/2} overflows or `_b88_h`'s first coefficient leaves the floor, the amended spec's large-p form gives every output within bound up to s²_max.
5. **mPW91 Float32 at the floor.** With Float32 inputs at σ = floatmin(Float32), restricted v2sigma2 is 0.597 (n = 1), 1.43e-4 (10), 3.40e-8 (100), 2.23e-10 (400), 8.06e-12 (1e3) to the printed digits (kind (a)); no non-finite output where the exact value ≤ floatmax.
6. **PZ81 branch.** Around n = 3/(4π), the selected branch is the one PureXC's r_s ≥ 1 test picks, and the value equals that branch's (E1) or (E2) in BigFloat; no finite-difference check straddles r_s = 1. `_pz_eps(set, one(T))` selects (E1).
7. **Composite cancellation.** B2PLYP vsigma at n = 0.01, σ = 1e-3 (κ_sum 279), DSD vsigma at every reference point (up to 12.3) and v2rhosigma (up to 66.6): bounds relative to Σ|wᵢ·rᵢ|.
8. **Each task's evaluation form** matches its code (elementary-call count, shared subexpressions, coefficient count at order 2, `ifelse` selections), and its commit body shows every one of its cells meeting the speed targets on both machines.

Each line is pinned by a test or a check in its owning task: 1–3 in Task 3 (2 also in Task 2), 4–5 in Task 4, 6 in Task 2, 7 in Tasks 1 and 5, 8 in every task's review.

---

### Task 0: Branch and preconditions

**Files:** none edited.

- [ ] **Step 1:** Create `purexc-gga-hybrids` from the `purexc-blyp` head after the base plan. Add this plan. Confirm `git diff --stat` against the base touches only the plan.
- [ ] **Step 2 (D11):** Confirm on the base: the amended specs of this plan are present (the Float32 section of `lda_c_pz.md`, the large-Φ form and in-window point of `gga_c_p86.md`, the large-p rule of `gga_x_mpw91.md`); the last statements of `PureXC.jl` are the two-line policy and `grep -rn "@strict_exempt" PureXC/src` prints nothing; `bench/libxc_speed.jl` runs on the speed host through the remote script, gates Float32 cells with the speed targets, has the rustxc arm with its "not available" report, and uses the one composite convention; the composite-layer cell is recorded; the coordinator's rulings on D-R1 and D-R2 are in the ledger. Otherwise stop and report.
- [ ] **Step 3:** The coordinator records D1–D13 in the ledger (D1–D10 ruled on 2026-12-03, D5 by ruling 1).

### Task 1: PT2 fractions and `b2plyp`

**Files:** Modify `src/composite.jl` (`XC` field and keyword, `_with_number_type`, `_widened`, `_has_taylor`, the single-`Taylor`-type check, the `XC` docstring, `pt2_fractions`, `b2plyp`), `src/PureXC.jl` (exports), `bench/libxc_speed.jl` (b2plyp cells). Create `test/double_hybrid_tests.jl` (testmodule `DHReference`). Shared with the base and with the meta-GGA plan: `composite.jl` (the meta-GGA branch keeps pt2 through its family changes when it rebases), `PureXC.jl`, `libxc_speed.jl`.

**Interfaces:**
- Consumes: `XC`, `_xc_number`, `_join_weight`, `exx_fraction`, `_with_number_type`, `_widened`, `_has_taylor`, `b88_x`, `lyp_c`, the composite layer as the base plan leaves it.
- Produces: `XC(terms; exx = 0, pt2 = (0, 0))` (pt2 an `NTuple{2, E}` joining the number-type rule exactly as `exx`; `_with_number_type` and `_widened` carry it; a `Taylor` pt2 makes `_has_taylor` true, so `xc_derivatives` refuses the XC; pt2 counts in the single-`Taylor`-type check); `pt2_fractions(f)::NTuple{2}`, `(zero(T), zero(T))` for a non-composite; `b2plyp(T = Float64; ax = 0.53, c = 0.27)` = `XC(((1 − ax, b88_x(T)), (1 − c, lyp_c(T))); exx = ax, pt2 = (c, c))`, weights in S = promote_type(T, typeof(ax), typeof(c)).

- [ ] **Step 0: Evaluation form** (written, per Global Constraints). Starting form: nothing functional-specific; the pt2 field is data, read by no evaluation path; per point the composite layer of the base (validate once, one-pass sum) over B88 and LYP. State that the `XC` struct change adds no work per point, and the cells it must meet the targets on: b2plyp's, and the existing `pbe()` and `b3lyp()` cells (the struct is on every composite's hot path).
- [ ] **Step 0b: Profile:** no new formula; time the base's B88 + LYP pair with the weighted sum against the b2plyp reference arms (D5) on both machines. Not meeting the speed targets with margin: stop with the profile.
- [ ] **Step 1: Failing tests** (`hyb_gga_xc_b2plyp.md`).
  - Reference rows §9: six rows orders 0–1 and four restricted rows order 2, (a) 1e-6; the vsigma entry at n = 0.01 against Σ|wᵢ·rᵢ| (κ_sum 279).
  - Identity (E3) at orders 0–4, restricted and polarized, at the reference inputs and at (0.1, 0), σ = (0.01, 0, 0): equals 0.47·b88_x + 0.73·lyp_c, (b) relative to Σ|wᵢ·rᵢ|.
  - Thresholds §7: restricted n = 5e-15, σ = 1e-30 equals 0.47·b88_x alone (LYP cut); n = 2e-15 gives all-zero outputs (`==`).
  - Fractions: `exx_fraction(b2plyp()) == 0.53`, `pt2_fractions(b2plyp()) == (0.27, 0.27)`, the two weights `== 0.47` and `== 0.73`; `pt2_fractions(pbe()) == (0.0, 0.0)` and `pt2_fractions(b88_x()) == (0.0, 0.0)`; `pt2_fractions(XC(((0.5, b2plyp()),); pt2 = (0.1, 0.2))) == (0.1 + 0.5·0.27, 0.2 + 0.5·0.27)` (exact because the code adds own + Σ in that order, D1).
  - Fraction gradient: with ax a `Taylor` variable, ∂e/∂ax `== -energy_density(b88_x(), ρ, σ)` and with c, ∂e/∂c `== -energy_density(lyp_c(), ρ, σ)`; `exx_fraction` and `pt2_fractions` return the same `Taylor`.
  - `Taylor` pt2: `xc_derivatives` of an XC with a `Taylor` pt2 throws the `_throw_taylor_parameter` message; an XC whose pt2 and a weight are two different `Taylor` types throws "xc: the Taylor numbers of an XC must share one type".
  - Number type: `b2plyp(Float32)` is `XC{Float32}`, its pt2 Float32; `_with_number_type(b2plyp(), Float32)` and `_widened(b2plyp(Float32))` keep exx and pt2.
  - PerEntry: `b2plyp` added to the per-entry sweep at orders 0–10 (Float64 1e-6 per entry with U4; Float32 eps-counted).
  - Libxc sample row: `b2plyp` against `((w₁, :gga_x_b88), (w₂, :gga_c_lyp))` with the weights read from the XC, orders 0–2, on a 1/8 sample of the GGA grid's above population, (A) 1e-6 (the full grid is Task 6).
  - `@test_noalloc` at `Val(2)` and of `xc_evaluate!`, Float32 and Float64.
- [ ] **Step 2: Implement.** Docstrings of `XC`, `pt2_fractions`, `b2plyp` state that no output includes exact exchange or PT2.
- [ ] **Step 3: Measure** `_float32_max_order` of `b2plyp(Float32)` with `test/scans/xc_float32_order.jl` (`run b2plyp`, U1 criterion). Add a type method only if it differs from the generic XC value; the measurement goes in its comment. State the Float32 order 1–2 cells' Float64-evaluation consequence (Global Constraints).
- [ ] **Step 4: Speed.** b2plyp cells (both spins, orders 0–2, Float64 and Float32, against Libxc and rustxc by D5), and an interleaved A/B of the existing `pbe()` and `b3lyp()` cells against the base (the `XC` struct changed), on both machines. Every cell meets the speed targets and no existing cell is slower than at the base; the table goes in the commit body. Otherwise stop.
- [ ] **Step 5: Mutations (S6):** the weights 1 − ax and 1 − c, pt2 nesting and its addition order, the pt2 default, pt2 in `_widened`. **Commit** `Add PT2 fractions and B2PLYP` with the speed table.

### Task 2: PZ81 correlation (`lda_c_pz`)

**Files:** Create `src/lda/pz81.jl` (included before `zeta_lda.jl`: the `_ZetaLDA` union is a `const`), `test/pz_tests.jl`. Modify `src/lda/zeta_lda.jl` (`_ZetaLDA` union), `src/PureXC.jl`, `test/scans/point_bounds.jl`, `test/scans/point_float32_order.jl`, `test/scans/lda_density_max.jl`, `test/mutation/mutations.toml`, `bench/libxc_speed.jl`. Shared with Tasks 3–5: `PureXC.jl`, the scans, `mutations.toml`, `libxc_speed.jl` (append only).

**Interfaces:**
- Consumes: `_ZetaLDA` machinery (`_cutoff`, `_seed_scales`, polarized `_energy_density`, `_zeta_parts`, `_zeta_pow43`), `_seitz_radius`, `fast_cbrt`, `fast_log`, `fast_sqrt`.
- Produces: `PZ81Correlation{T}(U::NTuple{7,T}, P::NTuple{7,T}, thresholds)` (γ, β₁, β₂, A, B, C, D; constructor argument form as the repository's other LDA structs, S1), `lda_c_pz(T = Float64)`, `_eps_c(::PZ81Correlation, rs[, ζ, up, um, εζ])`, `_pz_eps(set, rs)` = (E1) for rs ≥ 1, (E2) otherwise, both computed and selected with `ifelse` (D7); 2^{4/3} − 2 rounded once from BigFloat per type.

- [ ] **Step 0: Evaluation form** (written). Starting form: one `fast_cbrt(n)`; r_s, √r_s and ln r_s from it once, shared by the U and P sets; (E1) and (E2) both evaluated and selected by `ifelse`; restricted is a one-variable series (3 coefficients at order 2), polarized two variables (6 at order 2). Risk: fixed overhead against Libxc's few operations. Cells: `lda_c_pz` both spins, orders 0–2, Float64 and Float32, Libxc 9 and rustxc.
- [ ] **Step 0b: Plain-kernel profile** of (E1)–(E4) in plain Float64 at orders 0–2 against the Libxc 9 and rustxc cells on both machines. Not meeting the speed targets with margin: stop with the profile.
- [ ] **Step 1: Failing tests** (`lda_c_pz.md`, as amended).
  - §9 rows: five restricted (orders 0–2) and three polarized (orders 0–1), (a) 1e-6.
  - Constants §5 `==` their decimals (both columns).
  - Rule 1: n = 0.999e-15 zeros; n = 1.0e-15 zk = −6.79374764063833e-6; polarized (0.5e-15, 0.4999e-15) zeros.
  - Rule 2: (0.5e-15, 0.5e-15) and (1e-15, 1e-15) bit-identical through order 2 (zk = −8.546375912826414e-6, vrho = −1.1375010053436794e-5); (0.01, 0) and (0.01, 1e-15) bit-identical, zk = −0.020440196132731826, vrho_β = −0.13700230938816838 (a), v2rho2_ββ = 1.753989596891958e9 (BigFloat, not Libxc's 1.7549248365245545e9), (b); (0.01, 1.5e-15) differs.
  - Rule 3: n_α = 20 and 100 with raised β (n_α = 100: vrho_β = −0.41072890472109136, v2rho2_ββ = 4.8252579036227967e-4), (a); (1000, 1e-14) v2rho2_ββ = 7.032203678604744e-5; (1000, 1e-13) (u₋ = 0.90 ε_ζ) replaced, equal to BigFloat under the rule (b).
  - Review Focus 6: n stepped one double at a time from 3/(4π) (six doubles): each output equals BigFloat (E1) or (E2), whichever PureXC's r_s selects (b); the branch values at the stated doubles are −0.05963206637891296 or −0.05960000000000001. The helper `_pz_eps(set, one(T))` equals (E1) at r_s = 1 exactly and `_pz_eps(set, prevfloat(one(T)))` equals (E2) (kills the "≥ against >" mutation, which no input n is known to reach).
  - Float32: the rules of the amended Float32 section of `lda_c_pz.md`, each as an item.
  - The usual items: BigFloat at orders 0–10 over the LDA sweep and uneven splits (`point_bound`, measured with `point_bounds.jl` extended); PerEntry sweep; refusal of a `Taylor` number type; result types; `@test_noalloc`.
  - Libxc sample row: `lda_c_pz` against `:lda_c_pz` at orders 0–2 on a 1/8 sample of the LDA grid's above population, (A) 1e-6; entries in the ε_ζ band (open item 6) routed to BigFloat per entry.
- [ ] **Step 2: Implement** from (E1)–(E4); rule 3 through `_zeta_pow43` on u±.
- [ ] **Step 3: Measure** `_float32_max_order` (`point_float32_order.jl`) and the LDA density limit (`lda_density_max.jl`), each stated in a comment beside its method. A limit below the oracle grid is fixed by a form (S3).
- [ ] **Step 4: Speed.** `lda_c_pz` cells, both spins, orders 0–2, Float64 and Float32, against Libxc and rustxc, interleaved, both machines; every cell meets the speed targets; table in the commit body.
- [ ] **Step 5: Mutations (S6):** each U/P constant, 2^{4/3} − 2, the branch test (≥ against >), the rule-1 and rule-3 comparisons. **Commit** `Add PZ81 correlation` with the speed table.

### Task 3: P86 correlation (`p86_c`)

Dispatched after Task 2.

**Files:** Create `src/gga/p86_c.jl`, `test/p86_tests.jl`. Modify `src/PureXC.jl`, `test/scans/gga_domain.jl`, `test/scans/point_float32_order.jl`, `test/mutation/mutations.toml`, `bench/libxc_speed.jl`. Shared with Tasks 4–5: the same scans, `mutations.toml` and `libxc_speed.jl` (append only).

**Interfaces:**
- Consumes: `PZ81Correlation` and its `_eps_c`, `_zeta_parts`, `_raise`, `_gga_density_max(f, R, Val(K))`, `fast_exp`, `fast_sqrt`, `fast_cbrt`; the reduced-variable output facility if D-R1 adopts it (D13).
- Produces: `P86Correlation{T,V}(a, b, α, β, γ, δ, ftilde, pz, thresholds)` with `p86_c(T = Float64)`; `_p86_C(f, rs)` (E2); `_p86_d(up, um, εζ)` (E4) with each u±^{5/3} replaced by ε_ζ^{5/3} below ε_ζ; P86's own methods, none borrowed from `pbe_c` (whose `_pbe_c_energy_flagged`, `_pbe_c_mu_series`, `_pbe_c_sigma_seed` are PBE-specific): its σ_tot seed scale (a `_default_seed_scales` method seeding σ_tot at its own scale, with a raised-seed test), `_seeds_raised` and `_may_raise` if it raises a seed, `_gga_domain_ok` (the branch-free predicate the array layer needs), and the composition of the three-variable (n_α, n_β, σ_tot) series into the five-input outputs by D13; `_float32_max_order(::Type{<:P86Correlation})`. One generic kernel serves `energy_density` with `Taylor` parameters and the series path (D4).

- [ ] **Step 0: Evaluation form** (written). Starting form: the cube root of PZ81 gives r_s, n^{4/3} and n^{7/6} = n·√(n^{1/3}); one √σ_tot, one exp. Polarized in (n_α, n_β, σ_tot): three variables, 10 coefficients at order 2; restricted two variables, 6. The five-input outputs filled by exact replication (factor 2 per σ_αβ index, D13), which also gives the `==` relations of S4. The amended large-Φ form is selected without adding to the common path; the form says how. Cells: `p86_c` both spins, orders 0–2, Float64 and Float32, Libxc 132 and rustxc.
- [ ] **Step 0b: Plain-kernel profile** of (E1)–(E6) plus PZ81 in plain Float64 at orders 0–2 against the Libxc 132 and rustxc cells on both machines. Not meeting the speed targets with margin: stop with the profile.
- [ ] **Step 1: Failing tests** (`gga_c_p86.md`, as amended).
  - §9 rows: six restricted rows orders 0–2 and three polarized rows orders 0–1, (a) 1e-6 (measured 4.6e-16…5.5e-14).
  - Constants: a, b, α, β, γ, δ `==` decimals; `1.745 * 0.11 == 0.19195` and `1e4 * 7.389e-6 == 0.07389` in Float64; a + b against 0.004235 with kind (b), one rounding: |a + b − 0.004235| ≤ eps(0.004235).
  - Rule 1: n = 0.999e-15 zeros; n = 1.0e-15, σ = 1e-35 zk = 0.0010168613945294237; n = 1.0e-15, σ = 0 zk = −6.7771033103075105e-6; polarized (0.5e-15, 0.4999e-15) zeros.
  - Rule 2: (0.01, 0), (0.01, 0.5e-15), (0.01, 1e-15) with σ = (1e-4, 0, 0) bit-identical through order 2: zk = −0.011417642110552002, vrho_β = −0.13614111814172844 (a), v2rho2_ββ = BigFloat 1.753978797021134e9 at σ = (1e-4, 0, 0) (b); (0.01, 1.5e-15) differs. (0.5e-15, 0.5e-15) and (0.6e-15, 0.6e-15), σ = 0: zk = −8.539766833851508e-6. At (0.01, n_β ∈ {0, 0.5e-15, 1e-15}), σ = (1e-2, 0, σ_floor): vsigma_αα = −0.019247733024050247, v2rhosigma α-αα = −3.9440896089017947, β-αα = −5.548067357450317, v2sigma2 αα-αα = 2.6503615892327255 (BigFloat, (b)).
  - σ symmetry (S4): ∂e/∂σ_αα `==` ∂e/∂σ_ββ `==` ½ ∂e/∂σ_αβ, and the σ_αβ entries of vsigma, v2rhosigma `==` 2× and of v2sigma2 `==` 2× or 4× the αα ones, at orders 1–4, at even and uneven splits (exact by D13's construction).
  - Rule 3: restricted n = 1e-11, σ ∈ {0, 0.5, 1}×1e-40 bit-identical (zk = −0.00013985330759581474, vsigma = 7.737864930956975e11, v2sigma2 = −1.9279811136553847e44), 1.5e-40 differs. Polarized (0.05, 0.05), σ = (0, 0, 0) equals restricted n = 0.1 at σ = 2σ_floor in v2sigma2_αα,αα (−1.3632885798527912e19), (b).
  - Rules 4–5 and Review Focus 1–3 (values above; Review Focus 3 at the amended spec's in-window point and its BigFloat values), plus n_α = 5, 9 vrho_β = −0.30657542811738675, −0.32619233707710726 (BigFloat).
  - Float32: the amended `gga_c_p86.md` Float32 paragraph, each stated range as an item.
  - Parameter gradients: with each of a, b, α, β, γ, δ, f̃_P a `Taylor` variable, ∂e equals the BigFloat functional evaluated with the same `Taylor{BigFloat}` parameter (exact derivative, no step), at n = 0.01, σ = 1e-3 and n = 1, σ = 0.5, restricted and polarized, (b).
  - The usual items: BigFloat at orders 0–10 over the PBE sweep points; PerEntry sweep; result types; domain limits; `_gga_domain_ok` against `_check_inputs`; `@test_noalloc`.
  - Libxc sample row: `p86_c` against `:gga_c_p86` at orders 0–2 on a 1/8 sample of the GGA grid's above population, (A) 1e-6; ε_ζ-band entries and polarized points with σ_tot below the floor routed to BigFloat per entry.
- [ ] **Step 2: Implement** (E1)–(E6). Prefactor σ_tot; √σ_tot only in Φ; n^{4/3}, n^{7/6}, r_s from n_r; u± from the raised channels; e = n·ε with the caller's n. The amended large-Φ form where e^{−Φ} leaves `fast_exp`'s domain.
- [ ] **Step 3: Measure** n_max and s²_max per order (`gga_domain.jl`; a per-functional `_gga_density_max` only if below the family value; a limit below the oracle grid is fixed by a form, S3) and `_float32_max_order` (`point_float32_order.jl`, U1).
- [ ] **Step 4: Speed.** `p86_c` cells, both spins, orders 0–2, Float64 and Float32, against Libxc and rustxc, interleaved, both machines; every cell meets the speed targets; table in the commit body.
- [ ] **Step 5: Mutations (S6):** each constant of §5, 10⁴β, f̃_P, d(ζ)'s exponent 5/3 and ½, σ_tot as prefactor (√σ² form), rule 5's floor, the rule-4 comparison, the large-Φ selection. **Commit** `Add P86 correlation` with the speed table.

### Task 4: mPW91 exchange (`mpw91_x`)

Its implementation may run beside Tasks 2–3 (one implementer per shared scan file at a time; the ledger's pre-flight orders the appends); its bench windows (Steps 0b and 4) are serialized with theirs through the coordinator.

**Files:** Create `src/gga/mpw91_x.jl`, `test/mpw91_tests.jl`. Modify `src/PureXC.jl`, `test/scans/gga_domain.jl`, `test/scans/point_float32_order.jl`, `test/mutation/mutations.toml`, `bench/libxc_speed.jl`.

**Interfaces:**
- Consumes: `_b88_h` (D9), `_reduced_gradient2`, `_exchange_seed_scales`, `_check_exchange_domain`, `_exchange_s2_max(f, R, k)`, `_exchange_domain_ok`, `_gga_domain_ok`, `_lda_x_cx`, `fast_expm1`, `fast_log`, `fast_exp`, `power_series`.
- Produces: `MPW91Exchange{T,V}(b, c, d, β, thresholds)` with `mpw91_x(T = Float64)` (b = 0.00426, d = 3.72, c = 100·X_s², β = 5(36π)^{−5/3}, the last two rounded once from BigFloat per type); the channel energy e_σ = −C_x n_σ^{4/3}·F(p) in the (E2a) form, and the amended spec's large-p form.

- [ ] **Step 0: Evaluation form** (written). Starting form: reuse B88's h(y) and its coefficients unchanged; p^{d/2} and expm1(−cp) share ln p where possible (p^{d/2} = exp(1.86 ln p)); per channel two variables (3 coefficients at order 2). Risk: the highest of this plan, strictly more work than B88, which is already 40 % of B3LYP's time. Cells: `mpw91_x` both spins, orders 0–2, Float64 and Float32 (order 2 Float32 is a Float64 evaluation, D8), Libxc 119 and rustxc.
- [ ] **Step 0b: Plain-kernel profile** of (E2a) with B88's h in plain Float64 at orders 0–2 against the Libxc 119 and rustxc cells on both machines, before anything else. Not meeting the speed targets with margin: stop with the profile.
- [ ] **Step 1: Failing tests** (`gga_x_mpw91.md`, as amended).
  - §9 rows: four restricted and two polarized orders 0–1; four restricted order 2; (a) 1e-6 (last polarized row's 1.2e-13 stated).
  - Constants: c = 1.6455307846020557, β = 0.0018903811666999262, C_x = 0.9305257363491000, 10⁻⁶/C_x = 1.0746613026776463e-6, β/(C_x·X_s²) = 10/81 to the digits printed.
  - Spin scaling: restricted (0.4, 0.08) and polarized (0.2, 0.2), (0.02, 0.02, 0.02) zk = −0.547527204383528 both; (E3) against (E4) at orders 0–3 within (b).
  - Rules: restricted σ = 0 zeros for n ∈ {0.999, 1.0, 1.001, 1.999, 2.0}×1e-15; n = 2.001e-15 zk = −9.31348019236007e-6, vsigma = −1.6477024549436957e17 (BigFloat). Polarized (0.6, 0.3)e-15 and 0.9995e-15 pairs zero; 1.0005e-15 pair zk = −9.343936946268306e-6. (0.01, n_β ∈ {0, 5e-16, 1e-15}), σ = (1e-3, 0, 0): zk = −0.28469587014581527, and vrho_β, vsigma_ββ, v2rho2_ββ, v2sigma2_ββ,ββ `== 0` (S4; Libxc's 7.8e-17 is noise). Floor at (0.01, 3e-15), σ_ββ = f·σ_floor: vsigma_ββ = −5.255140071604288e16 for f ∈ {0, 1}.
  - σ_αβ independence: σ_αβ ∈ {−1e-3, 0, 3e-4} at (0.3, 0.1), (0.02, ·, 0.01) bit-identical; vsigma_αβ and every σ_αβ derivative at orders 2–4 `== 0`.
  - Limit: n = 1, σ at the floor, vsigma = −0.002381731024250066 (a).
  - Small-x singularity: restricted v2sigma2·n⁴ = −0.01539 (x_σ = 1e-2), −0.01338 (1e-10), −0.00807 (1e-12), +0.0112 (1e-14), +0.0812 (1e-16), +1.178 (floor, n = 1), each to the printed digits (a), and against BigFloat (b).
  - Review Focus 4 and 5; large-x F = 1.7068, 0.3916, 4.75e-2, 8.68e-4, 1.64e-5, 5.96e-9 at s_σ = 10, 30, 100, 1e3, 1e4, 1e6 (printed digits).
  - Large p (amended rule): where p^{d/2} overflows in the number type, and at y above the point where `_b88_h`'s first coefficient falls below the coefficient floor (the comment at `_b88_large_y` in `b88_x.jl`), every output up to s²_max is finite and within bound against BigFloat (b); no Inf/Inf.
  - Parameter discrimination: with b = 0.0046, d = 3.73 or c = 1.6455, at least one row of §9 fails by more than 1e-6 (kills the misprint values; §5 measured 3.9e-2, 2.3e-2, 2.2e-5).
  - Parameter gradients in b, c, β against the BigFloat functional with the same `Taylor{BigFloat}` parameter (exact derivative), (b).
  - The usual items: BigFloat orders 0–10, PerEntry sweep, result types, domain limits, `_gga_domain_ok` against `_check_inputs`, `@test_noalloc`.
  - Libxc sample row: `mpw91_x` against `:gga_x_mpw91` at orders 0–2 on a 1/8 sample of the GGA grid's above population, (A) 1e-6; v2sigma2 at x_σ < 1e-11 and weak-channel entries routed to BigFloat per entry.
- [ ] **Step 2: Implement** (E2a): F = [1 + 6b·g + N/C_x]/[1 + 6b·g + 10⁻⁶·p^{d/2}/C_x], N = βp − (b − β)·p·expm1(−cp), g = p·`_b88_h`(p), p = σ_σσ/n_σ^{8/3}; p^{d/2} by `power_series` on p, never through √p; the amended large-p form where p^{d/2} or h's coefficients leave range. Restricted (E3), polarized (E4) per channel with the rules of `pbe_x`.
- [ ] **Step 3: Measure** n_max, s²_max (`gga_domain.jl`) and `_float32_max_order` (D8; U1). An intermediate (p, p^{d/2}, h's coefficients) that underflows or overflows at an accepted point where an output is normal is fixed by its form (S3), not by the limit.
- [ ] **Step 4: Speed.** `mpw91_x` cells, both spins, orders 0–2, Float64 and Float32, against Libxc and rustxc, interleaved, both machines; every cell meets the speed targets; table in the commit body (Float32 order 2 stated as a Float64 evaluation, D8).
- [ ] **Step 5: Mutations (S6):** b, d, c, β, 10⁻⁶, the 6 of 6b, the expm1 form, C_x in the denominator term, the large-p selection. **Commit** `Add mPW91 exchange` with the speed table.

### Task 5: `dsd_pbep86` and `mpw2plyp`

Dispatched after Tasks 1, 3 and 4.

**Files:** Modify `src/composite.jl`, `src/PureXC.jl` (exports including `DSD_PBEP86_SET_A`), `test/double_hybrid_tests.jl`, `bench/libxc_speed.jl`.

**Interfaces:**
- Produces: `dsd_pbep86(T = Float64; ax = 0.70, cc = 0.43, co = 0.53, cs = 0.25)` = `XC(((1 − ax, pbe_x(T)), (cc, p86_c(T))); exx = ax, pt2 = (co, cs))`; `DSD_PBEP86_SET_A` (D2, exported, docstring); `mpw2plyp(T = Float64; ax = 0.55, c = 0.25)` = `XC(((1 − ax, mpw91_x(T)), (1 − c, lyp_c(T))); exx = ax, pt2 = (c, c))`.

- [ ] **Step 0: Evaluation form** (written). Nothing functional-specific: the base composite layer over PBE-x + P86 and mPW91 + LYP. Risk: inherits the margins of mPW91, LYP and `pbe_x` (recorded 1.05–1.09 against Libxc at order 2 on the Mac at 532a2e4, below the 2.0 target; the base plan's Task 2 re-measures every existing cell against the targets). Cells: both composites, both spins, orders 0–2, Float64 and Float32 (orders 1–2 Float32 are Float64 evaluations while `_float32_max_order(XC) = 0`), against the D5 arms.
- [ ] **Step 0b: Profile** the component pairs with the weighted sum against the D5 arms on both machines before the tests. Not meeting the speed targets with margin: stop with the profile.
- [ ] **Step 1: Failing tests.**
  - DSD §9: set B and set A rows (six orders 0–1, four restricted order 2 each), (a) 1e-6, cancelling entries (vsigma everywhere, v2rhosigma at n ≥ 0.01, v2sigma2 at n = 0.01) against Σ|wᵢ·rᵢ|.
  - mPW2PLYP §9: six rows orders 0–1, four restricted order 2, (a); vsigma at n = 0.01 (κ_sum 8.38) against Σ|wᵢ·rᵢ|. Its first-row v2rhosigma is negative (−1.0351241018128878e10), the sign that separates mPW91 from B88.
  - Identity (E3) at orders 0–4 at the reference inputs and at a raised channel (a polarized channel at 1e-15, where `pbe_x` drops it and `p86_c` raises it), (b) relative to Σ|wᵢ·rᵢ|. One item: it also covers the thresholds case.
  - Weights and fractions: DSD weights `== 0.30000000000000004` and `== 0.43`; set A `== 0.31999999999999995`, `== 0.45`; `exx_fraction` 0.70 and 0.68; `pt2_fractions` (0.53, 0.25) and (0.51, 0.23). mPW2PLYP weights `== 0.44999999999999996` and `== 0.75`, exx 0.55, pt2 (0.25, 0.25).
  - c_C is independent: `dsd_pbep86(; cc = 0.5)` changes only the P86 weight; ∂e/∂cc `== energy_density(p86_c(), …)` and ∂e/∂ax `== -energy_density(pbe_x(), …)` with `Taylor` fractions.
  - PerEntry sweep (U4); `@test_noalloc`; Float32 result types; `DSD_PBEP86_SET_A` has a docstring.
  - Libxc sample rows: both composites against their weighted component ids on a 1/8 sample, (A) 1e-6, each component's entries routed as its own row routes them.
- [ ] **Step 2: Implement.** Docstrings name the set and the components, and state that the outputs are the semilocal part only.
- [ ] **Step 3: Measure** `_float32_max_order` of both composites (`xc_float32_order.jl`, U1).
- [ ] **Step 4: Speed.** Both composites' cells, both spins, orders 0–2, Float64 and Float32, against the D5 arms of Libxc and rustxc, interleaved, both machines; every cell meets the speed targets; table in the commit body.
- [ ] **Step 5: Mutations (S6):** each weight form, c_C, the set-A constant, the pt2 order (os, ss). **Commit** `Add DSD-PBEP86 and mPW2PLYP` with the speed table.

### Task 6: Full-grid comparison against Libxc, and rustxc's accuracy report

Each functional's Libxc row on a sample is already in its task; this task runs the full grid, fixes the bounds and the runtime split.

**Files:** Modify `test/libxc/runtests.jl` (FUNCTIONALS with weighted component rows, C_B, C_32, TIE_COUNT, KNOWN, ROUTED), `test/libxc/grid.jl` only for the band predicates, `.github/workflows/CI.yml` (Libxc job split). Shared with the base and the meta-GGA plan: both test files (the meta-GGA branch ports these rows to its four-count layout when it rebases).

**Interfaces:** a row's reference is either one Libxc id or `((w₁, id₁), (w₂, id₂))` with the weights read from the XC (D5). New rows: `lda_c_pz` (`:lda_c_pz`), `p86_c` (`:gga_c_p86`), `mpw91_x` (`:gga_x_mpw91`), `b2plyp` (`:gga_x_b88`, `:gga_c_lyp`), `dsd_pbep86` (`:gga_x_pbe`, `:gga_c_p86`), `mpw2plyp` (`:gga_x_mpw91`, `:gga_c_lyp`). `ROUTED` changes type from one field and one component set per (name, spin) to a list of routed populations per (name, spin), each with its field, components and count; existing entries convert unchanged.

- [ ] **Step 1:** Add the full-grid rows and route to BigFloat per entry (never relabel), for the new rows only: points in the ε_ζ band of PZ81 and P86 (open item 6), polarized P86 points with σ_tot below the floor, mPW91 v2sigma2 at x_σ < 1e-11, weak-channel entries of mPW91, and entries below 1e-7 of their field's maximum. A composite inherits its components' routing. Existing functionals' KNOWN, TIE and ROUTED counts do not change; a change to one is a finding to report, not to absorb.
- [ ] **Step 2: Run** with `--check-bounds=yes` in the memory scope. Every item passes: (A) 1e-6 against Libxc at orders 0–2; (B) `C_B` against BigFloat; orders 3–4 within 1e-6 of BigFloat; Richardson at order 3 within 1e-3; Float32 within `C_32` on the grid and band points. An (A) entry where Libxc's own error exceeds 1e-6 is routed by the rule of Global Constraints and counted; an (A) failure where Libxc's error is ≤ 1e-6 is a PureXC failure: fix (S3), never relabel (S2). Report the counts per population.
- [ ] **Step 3: Bounds.** Each `C_B`/`C_32` maximum above the family range gets its worst entry's condition number stated; an unexplained one is an evaluation error fixed by its form (S3) and re-measured. Then each new bound about 10× its maximum (kind (c)), never above an existing one for the same functional.
- [ ] **Step 4: Runtime.** Project the Libxc suite against the 360-minute job as BLYP Task 6 Step 5 did. At or above the limit, split the job: one Libxc job per functional group (LDA, GGA exchange, GGA correlation, composites), never fewer points or orders; `CI.yml` carries the split.
- [ ] **Step 5: rustxc accuracy** (report, not gate): the coordinator's comparison directory evaluates rustxc at the same above-threshold points through Libxc's public C signatures; the report gives, per functional and field, rustxc's largest per-entry error against PureXC's BigFloat reference and PureXC's own; functionals rustxc lacks are listed as "not available" (D12). No rustxc number enters a tracked file other than the commit body.
- [ ] **Step 6: Commit** `Compare PZ81, P86, mPW91 and the double hybrids with Libxc` with counts, maxima, condition numbers and the projection.

### Task 7: Gates: StrictMode, TrimCheck, juliac, contracts, array layer, coverage, mutations

**Files:** `test/strict/workload.jl`, `test/trim_tests.jl`, `juliac/entry.jl`, `test/juliac_tests.jl`, `test/contract_tests.jl`, `test/array_tests.jl` (`ArrayFixtures.functionals(T)`), `test/coverage/thresholds.toml`, `test/mutation/mutations.toml`, `.github/workflows/mutation.yml`. All shared with the base and the meta-GGA plan; the shard count and juliac's expected output are recomputed again by the meta-GGA branch after its rebase (ruling 5).

- [ ] **Step 1:** Add the six functionals to the workload's `functionals(T)`, TrimCheck's loop and `ArrayFixtures.functionals(T)` (OffsetArray and view inputs, dense path, allocation, input predicate against input checks), Float32 and Float64; add a `Taylor`-fraction `energy_density` call of `dsd_pbep86` to the workload; add the new types to "shipped functionals satisfy their contracts". Run "StrictMode policy holds in PureXC": a finding is fixed (no exemption).
- [ ] **Step 2: juliac** (D10): output equal to the untrimmed run bit for bit, nothing on stdout or stderr.
- [ ] **Step 3: Coverage** rows for `pz81.jl`, `p86_c.jl`, `mpw91_x.jl` and re-measured rows for changed files (ratchet).
- [ ] **Step 4: Mutations:** the full runner once over the entries of Tasks 1–5, in the memory scope; every entry killed by its `expect` item; recompute the PureXC shard count for the 360-minute limit.
- [ ] **Step 5: Run** the main suite, `PUREXC_EXHAUSTIVE=1`, the Libxc suite and coverage `check.jl`, all with `--check-bounds=yes`. **Commit** `Gate PZ81, P86, mPW91 and the double hybrids`.

### Task 8: Speed gate re-run against Libxc and rustxc

Every cell was gated in its own task. This task re-runs the whole gate once, as one interleaved session per machine, and writes the record; it repairs nothing.

**Files:** `bench/results/` (the per-machine records the precursor defines), `docs/src/accuracy.md` (speed table). Shared with the base and the meta-GGA plan (the meta-GGA branch rewrites the records after its rebase).

- [ ] **Step 1:** Run every cell of the bench: the existing cells and this plan's 72 (six functionals × two spins × orders 0–2 × Float64 and Float32), against Libxc and rustxc, on the Linux x86 speed host (remote script, clock lock verified before and after the window) and on the Mac; records name the hardware class, Libxc 7.0.0 and rustxc's pinned commit.
- [ ] **Step 2: Gate.** Every cell meets the speed targets on both machines; the rustxc goal of 2.0 is reported per cell; cells rustxc lacks are "not available" (D12). A cell below a target here is a stop reported with its profile (it passed in its task, so the report also names what moved since).
- [ ] **Step 3: Commit** `Re-run the speed gate with PZ81, P86, mPW91 and the double hybrids` with median [min, max] speed-ups (reference/PureXC) per reference and machine.

### Task 9: Documentation and repository rules

**Files:** `docs/src/{index,api,outputs,thresholds,accuracy,process}.md`, `AGENTS.md`, `README.md`. Shared with the base and the meta-GGA plan.

- [ ] **Step 1:** Thresholds of each new functional (P86 rule 5 as PureXC's own); `pt2_fractions` beside `exx_fraction`, with the statement that no output includes exact exchange, PT2 or dispersion; DSD sets A and B and the dispersion parameters as information; mPW2PLYP built with mPW91; the accuracy and speed tables, each naming its source; the six specs and open items 1–11 as facts about the specs. Every new exported name has a docstring.
- [ ] **Step 2: AGENTS.md:** layout (`pz81.jl`, `p86_c.jl`, `mpw91_x.jl`), gates (new test files), juliac line (`dsd_pbep86`), speed line (the speed targets; one composite convention; rustxc; Float32 cells gate; every functional task gates its own cells).
- [ ] **Step 3:** Build the docs. **Commit** `Document PZ81, P86, mPW91 and the double hybrids`.
