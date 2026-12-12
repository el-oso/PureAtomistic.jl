# PureXC SCAN Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Roadmap step B8 (`quantum-engine-julia/specs/PLAN.md`, Track B): `mgga_x_scan` (Libxc 263), `mgga_c_scan` (267) and the composite `scan()`, on the meta-GGA τ layer of `docs/superpowers/plans/2026-12-12-purexc-mgga-tpss.md`. Restricted and polarized, Float64 and Float32, derivatives of any order; Float64 entries within 1e-6 of their own exact value; the 36 new speed cells (three functionals × two spins × orders 0–2 × Float64 and Float32) meet the speed targets on both machines, and every existing cell is unchanged.

**Architecture:** Two new `AbstractMGGA` functionals and an `XC`, built on what the TPSS plan leaves on `main`: the three-input driver, array and composite methods (its Tasks 2–3), the meta-GGA Libxc comparison and bench (Task 4), the rules file `src/mgga/mgga_rules.jl` with the floors, the cap and the σαβ rescale (Tasks 5–6), and the output merge of pieces evaluated in their own variable sets (Task 6). No shared infrastructure task is repeated here. SCAN adds one branch-free switching-function kernel used by both functionals, evaluated with a single exponential on a selected argument; exchange evaluates each channel in its own three variables and merges them as `tpss_x` does; correlation is one piece in (n_α, n_β, σ_tot, τ_tot), at most 15 coefficients at order 2, merged into the seven-input layout by exact replication.

**Tech Stack:** as the TPSS plan: Julia 1.13; PureTaylor, StrictMode, TypeContracts (PureXC `[deps]`, unchanged); tests with TestItemRunner, StrictModeTest, TrimCheck, Aqua, ExplicitImports, OffsetArrays, ForwardDiff; Libxc.jl over Libxc 7.0.0 in `PureXC/test/libxc/` and `PureXC/bench/` only; the self-built Libxc 7.0.0 and rustxc through Libxc's public C signatures in `PureXC/bench/xclib.jl`.

**Specs:** `PureXC/specs/mgga/mgga_x_scan.md`, `mgga_c_scan.md`, and the specs they build on (`lda/lda_x.md`, `lda/lda_c_pw.md`, `lda/lda_c_pw_mod.md`, `gga/gga_x_pbe.md`, `gga/gga_c_pbe.md`, `mgga/mgga_x_tpss.md` section 7 "Float32", `mgga/mgga_c_tpss.md` rule 5), `PureXC/specs/notes/zk-normalization.md`. Design: `docs/superpowers/specs/2026-11-20-xc-functionals-design.md` as amended by the TPSS plan's D11. This plan replaces Tasks 6–8 (SCAN parts) of `docs/superpowers/plans/2026-12-03-purexc-mgga-base.md`.

**Base:** `main` after the TPSS plan's Task 9. Task 1 may start once the TPSS plan's Task 4 is on `main` (it changes no `src/` file and adds only a scan script). Each task works on a branch from the current `main`, is reviewed, and is pushed to `main` (no long-lived branch).

**Shipping:** per functional. Tasks 2, 3 and 4 each push when all 12 of the functional's cells meet the targets on the Mac (binding, on the exact commit). The Linux gate of the same commit runs when the host lock frees; a Linux cell below target is a stop before the next task lands.

**Out of this plan:** r2SCAN, rSCAN, SCAN0 and other hybrids of SCAN, revTPSS, the M06 family; the Laplacian; an LDA or GGA term inside a meta-GGA `XC`; range separation, VV10, the KernelAbstractions extension, DftFunctionals.

## Decisions

Rows D1–D14 and Q1–Q3 of the TPSS plan bind here unchanged where they name the τ layer, the harness or the proof rules (D1 signature, D2 τ threshold field, D3 σαβ rescale, D5 grid, D6 order-10 feasibility, D8 rustxc, D9 Float32 cells, D12 decision in the evaluation type, D14 dense path, Q3 no partial ship). The rows below are SCAN's own. "Proposed" marks a row the coordinator rules before the task named; none needs the user (see the end of this section).

| # | Question | Ruling | Task |
|---|---|---|---|
| S1 | `mgga_c_scan.md` rule 6 (σαβ after the cap; the spec's open item "settle together with TPSS") | Settled by TPSS D3: PureXC's rescale √(σ'αα/σαα)·√(σ'ββ/σββ), the helper of `mgga_rules.jl` reused unchanged; points where the cap acts with σαβ ≠ 0 are compared with BigFloat | 3 |
| S2 (proposed) | Switching-function form | One helper `_scan_switch(α, c₁, c₂, d, X)` used by both functionals: the scalar test `cut = !(q₀ ≤ X)` on the value q₀ of q (true at α = 1 and for NaN), one series division by a denominator replaced by 1 where `cut`, one `fast_exp` of −`ifelse(cut, 0, q)`, then f = `ifelse(cut, 0, s·e)` with s = 1 (α < 1) or −d (α > 1). One exponential and one division per call, branch-free, every lane's `fast_exp` argument inside its domain. X = 200 in Float64 and 85 in Float32 (`mgga_x_scan.md` rule 6 and "Float32") | 1, 2 |
| S3 (proposed) | Libxc points between Libxc's cutoff band and PureXC's (`mgga_x_scan.md` α ∈ (α_L, 200/(200 + c₁)) ∪ (1 + c₂/200, α_R); `mgga_c_scan.md` vtau in its band) | Compared with BigFloat and counted under their own label `SWITCH`, apart from `KNOWN` (as TPSS `RULE8`), so a PureXC error cannot hide among them. The grid's α = 0.99 and 1.005 fall in the exchange bands | 2, 3, 4 |
| S4 (proposed) | `scan_c` polarized evaluation | One piece in (n_α, n_β, σ_tot, τ_tot) (4 variables, 15 coefficients at order 2, 1001 at order 10), merged into the seven-input layout by the TPSS Task 6 merge with the exact linear map σ_tot = σαα + 2σαβ + σββ, τ_tot = τα + τβ. This gives vsigma_αβ `==` 2·vsigma_αα `==` 2·vsigma_ββ and vtau_α `==` vtau_β by construction. If the merge does not admit this piece as built, stop and report the needed change; never a seven-variable series above `_INLINE_MAX` | 3 |
| S5 (proposed) | τ seeds of `scan_x` with a skewed split (τα = 1e-20, τβ = 2) | The shared τ seed of the layer (`_tau_seed` of τα + τβ) stays unless the skewed-split seed items of Task 2 fail; then `scan_x` defines its own `_seed_scales` with one τ scale per channel (exchange has no vtau_α = vtau_β requirement), and the commit names the failing entry | 2 |
| S6 (proposed) | α domain | α is unbounded above (τ is not capped). `_check_mgga_domain`/`_mgga_domain_ok` of each SCAN functional enforce the measured limits (`mgga_domain.jl`) on n, s² and α, with an `"xc: scan_x: "`/`"xc: scan_c: "` message naming the input and the limit; the density limit defaults to `_mgga_density_max` (the GGA value `_gga_density_max`). A limit below the grid (n = 1e3, s = 10, α = 10) is fixed by a form, never lowered | 1, 2, 3 |
| S7 | rustxc for 263/267 | D8: an id or order rustxc lacks is reported "not available" and its cells gate against Libxc only; Task 1 records the probe | 1 |
| S8 (proposed) | Composite reference | `scan()` = `XC(((1, scan_x()), (1, scan_c())))`; the bench's composite convention (the faster of a native id and the component calls with PureXC's Float64 weights, the sum included). Whether Libxc has a native id for the pair is read from `xc_funcs.h` (public header) in Task 1; without one the component arm alone | 4 |
| S9 (proposed) | `_float32_max_order` | Measured per functional with `point_float32_order.jl`; at most 7 by the specs' Float32 paragraphs (the f cutoff at q = 85 is admissible to order 7). The bench's Float32 cells are orders 0–2; an order below 2 makes those cells Float64 evaluations, and their margin is stated in the task | 2, 3 |

**Needs the user:** nothing. Every row above is the coordinator's to rule: S1 follows TPSS D3, S3 follows the user's rule that Libxc's errors are not copied, and the rest are evaluation forms and harness labels. A cell below a speed target or an infeasible order is a stop that goes to the user when it happens; it is not decided in advance.

## Spec items this plan measures (none resolved from Libxc or rustxc)

1. `mgga_x_scan.md` rule 7: whether PureTaylor reaches the 0 × Inf that the g_x tail guards against is not checked. Task 1 measures it; the rule is applied either way and tested at helper level.
2. Both specs, "Float32": whether an intermediate overflows where the exact outputs are in range is not checked. Task 1 measures it at orders 0–2 over the grid; Tasks 2–3 set `_float32_max_order` from it.
3. `mgga_x_scan.md` section 7: how much the derivatives of f amplify a relative error of α near α = 1 is not measured. Task 1 measures it (BigFloat condition of each f derivative at the band edges), and the Float32 bounds state it as a cause.
4. `mgga_c_scan.md` rule 8 (σ_tot raised to σ_thr²) and the exact form of Libxc's ζ threshold (rule 7) are not checked against Libxc; G = 2.363's origin is not checked. Applied as written.
5. Entry zeros: at p = 0, α = 1 every α-derivative of F_x vanishes (vtau of `scan_x` is zero at the uniform gas); near it an entry's own condition is large. Its Float64 zone is measured (`scan_x_entry_zeros.jl`), never excused by a bound.

## Global Constraints

The TPSS plan's Global Constraints bind unchanged; the list below restates each one as it applies here.

- **Clean room.** No one opens Libxc's C or Maple source, any file under the package directories of `Libxc` or `Libxc_jll`, or any rustxc source. Libxc's public headers (`xc.h`, `xc_funcs.h`) and binary inspection of the built library are allowed. Libxc is reached through `Libxc.Functional`/`Libxc.evaluate`/`Libxc.evaluate!` and the C functions of `PureXC/bench/xclib.jl`; rustxc only through the latter. A question a spec leaves open goes to the coordinator. Implementers and reviewers dispatch with `PureXC/specs/prompts/implementer.md` and `reviewer.md`.
- **Dependencies.** No Python in any form. PureXC `[deps]` stay PureTaylor, StrictMode, TypeContracts; no `_jll` in the core closure. A new dependency is a stop.
- **StrictMode.** `(:typestable, :noboxing)` on everything and `:noalloc` on `!` names stay the last statements of `PureXC.jl`; zero `@strict_exempt`. A finding is fixed, never exempted, and a `!` is never dropped to escape `:noalloc`.
- **Caller errors** throw `ArgumentError` prefixed `"xc: "`: ρ, σ or τ negative (−0.0 is accepted), NaN or ±Inf in any input, |σαβ| > √σαα·√σββ·(1 + 8·eps), a parameter outside the spec's domain (`mgga_x_scan.md` section 7: c₁, c₂, d, k₁ > 0 and finite), an input beyond a measured domain limit (S6). Mismatched axes throw `DimensionMismatch`. τ < τ^W is not an error (the cap rule).
- **Thresholds.** Each functional follows its spec's "PureXC rule" in the stated order. n_thr = 1e-15, σ_thr = 1.0000000000000027e-20 (floor σ_thr² = 1.0000000000000052e-40), τ_thr = 1e-20 (not squared), ε_ζ = 2.220446049250313e-16; X_f = X_g = X_b = 200; in Float32 the spec's Float32 paragraph (X = 85, ε_ζ = eps(Float32)). A raised or lowered value moves the value only (`_raise`); derivatives are partials at the modified inputs. The cutoff tests are decided on values in the evaluation type (TPSS D12).
- **zk** = e/n with the caller's n (`notes/zk-normalization.md`).
- **Accuracy.** Float64: every entry within 1e-6 relative of its own exact value (256-bit BigFloat, `PerEntry`) at orders 0–10, and against Libxc to 1e-6 at orders 0–2 at every grid point above the thresholds. Float32: per-entry bounds counted in eps(Float32), each with its stated cause (rounding count × the entry's measured condition). Libxc's own errors are not copied: an entry where Libxc's error against BigFloat exceeds 1e-6 is compared with BigFloat and counted (`KNOWN`, `SWITCH`). Fix formulas at extremes; never raise a bound or tolerance, relabel a failing entry or remove an assertion. Every new `C_B`/`C_32` maximum states the worst entry's BigFloat condition number next to it. `==` only where exact by construction.
- **Derivatives by AD** (PureTaylor); no finite differences in `src/`. No fast-math (`@fastmath`, `-ffast-math`, `-Ofast`) anywhere, plain kernels included. No new `@inbounds` without a measured end-to-end gain and a `--check-bounds=yes` test.
- **Indexing.** Generic (`eachindex`, `axes`); the array fixtures that include the new functionals run `OffsetArray`, `view` and `reshape` inputs and outputs.
- **Speed targets.** Every new cell: speed-up ≥ 1.75 against Libxc and ≥ 1.05 against rustxc, on the minimum over kept interleaved rounds, with `xc_evaluate!` (validation included). The Mac (Apple M6) gate on the exact commit is binding and blocks the push; the Linux gate (`remote_speed.sh`) runs when the host lock frees, and a Linux cell below target is a stop before the next task lands. Mac runs use `PUREXC_SPEED_CAL_TOLERANCE=1.0,1.0`; reference times are reused from the cache when the library version, build label, inputs and clock match. Report speed-ups (reference/PureXC, > 1 faster) as median [min, max] per reference and machine.
- **No slower cell.** No commit may make any existing cell slower, on either machine; a slower cell is a stop and a bug. Proof for every commit that touches shared code (`driver.jl`, `validate.jl`, `array.jl`, `composite.jl`, `thresholds.jl`, `contracts.jl`, `PureXC.jl`, `lda/pw92.jl`, `lda/zeta_lda.jl`, `gga/pbe_c.jl`, `mgga/mgga_rules.jl`, PureTaylor): masked native-code hashes (`PureXC/bench/hashes.jl`) of every existing cell, base and head each in fresh processes, first compile only. Only the cells whose hashes differ are timed: fresh-process interleaved A/B of base against head, with an A/A of the base in the same session to set the noise band; a differing cell below its A/A band is slower.
- **Bench cells.** New functionals are appended at the end of `FUNCTIONALS` in `PureXC/bench/points.jl` (cell seeds are positional; inserting would redraw every later cell): `"scan_x"`, then `"scan_c"`, then `"scan"`. 240 cells at the base, 276 at the end.
- **Code shape.** Each new cell gets its operation budget (`fdiv`, `sqrt`, `calls`, `branches`, `stack_loads`, `stack_stores`) in `PureXC/test/codeshape_budget.toml`, written on each vetted host (`aarch64-128-apple-m1`, `x86_64-512-znver5`) by `CodeShape.write_budget()`; existing entries do not change. `calls = 0` for every new cell (`fast_exp`, `fast_expm1`, `fast_cbrt`, `fast_log1p` inline). `KNOWN_SCALAR` stays shrink-only: every new point loop vectorizes at the host's full width on both hosts, and a new loop that does not is a stop.
- **Allocation.** Every cell's `xc_evaluate!` allocates nothing, by the item `"every bench cell allocates nothing"`, which covers each new cell as it is appended.
- **Tests.** Filtered runs only (the task's items plus the items of each file it touched), with `--check-bounds=yes`; CI on `main` is the full-suite gate, watched after every push (every workflow, Documentation included). Long jobs (Libxc suite, order-10 polarized items, mutation runner) in a 12 GB memory scope, 6 GB heap hint, at most 4 threads.
- **Seeds.** Every functional's seed items include skewed τ splits: polarized τ = (1e-20, 2), (2, 1e-20) and (τ_thr, 1e6·τ_unif) at n_α, n_β from n_thr to 1e3 and at a nearly empty channel, orders 0–10, within rounding count × `PerEntry` condition.
- **Mutations** for new math only (constants, cutoffs and their comparisons, band ends, rule order, accurate forms): each task adds its entries to `test/mutation/mutations.toml`, each killed by a small `expect` item set; the full runner runs once, in Task 5.
- **Commits.** `runic -i PureXC` first; commit by path; subject ≤ 50 characters where possible (≤ 72); the body states the change, its invariant, the hash proof and the speed table, and ends `Refs #7.` followed by `Assisted-by: Claude <model> <noreply@anthropic.com>` and `Claude-Session: <url>`. Comments state present facts: no plan, task or decision labels, no history, no machine names or local paths. A number a comment cites as measured comes from a committed script under `PureXC/test/scans/`, named in the comment.

## Review Focus

1. **Switching near α = 1** (`scan_x`, `scan_c`): at α = X/(X + c₁)·(1 ± 1e-9), 1 ± 1e-12, 1 and (1 + c₂/X)(1 ± 1e-9), X = 200 (Float64) and 85 (Float32), every output at orders 0–10 (Float32: to its `_float32_max_order`) is finite and equals BigFloat of the PureXC rule within (b); f and all its derivatives are `== 0` inside the band and at α = 1, asserted on `_scan_switch` itself; `fast_exp` never receives an argument outside its domain on any lane, in either number type. → Tasks 1, 2, 3.
2. **One exponential per switch, no calls, full width:** the code shape of every new cell has `calls = 0`, and the point loop's vector type has the width that `CodeShape` reports for the host's existing vectorized cells of the same precision. → Tasks 2, 3, 4.
3. **Tails:** g_x `== 1` with every p-derivative `== 0` just below p = (a₁/X_g)⁴ and `!= 1` just above; the b₄ term `== 0` with zero derivatives above u = X_b and the b₃ term above |1 − α| = √(X_b/b₃); at the σ floor with n = 1e3 every output at orders 0–10 finite. → Task 2.
4. **The cap and the floors:** at a capped point the outputs equal those at (σ = 8nτ, τ) bit for bit, vsigma there is the partial at 8nτ (not 0), vtau has no contribution through the cap; per channel when polarized; `scan_c` with σαβ ≠ 0 under the rescale (S1). → Tasks 2, 3.
5. **Exact equalities (`==`):** `scan_x` is independent of σαβ (every σαβ and α–β cross entry `== 0`) and gives vrho_β `== 0` for an empty channel (not Libxc's 8.18e-17); `scan_c` gives vsigma_αβ `==` 2·vsigma_αα `==` 2·vsigma_ββ and vtau_α `==` vtau_β at orders 1–3, including at the skewed splits. → Tasks 2, 3.
6. **`scan_c` rule 7 switch** (u± < ε_ζ): fully polarized s = 0.3, α_α = 0.5: n_α = 10 vrho_β = −0.28885763270940845, v2rho2_ββ = 498.35993764368953; n_α = 100 vrho_β = −0.3438163452563669, vtau_β = −0.00045205901686415795, v2rho2_ββ = 114.46188891901778, each within 1e-6 (a). → Task 3.

## Files shared between tasks

| Task | Shared files it modifies (under `PureXC/` unless rooted) |
|---|---|
| 1 | `test/scans/scan_switch.jl` (new) |
| 2–3 | `src/PureXC.jl`, `bench/points.jl` (`FUNCTIONALS`), `bench/libxc_speed.jl`, `test/codeshape_budget.toml`, `test/per_entry_tests.jl`, `test/scans/point_bounds.jl`, `test/scans/point_float32_order.jl`, `test/scans/mgga_domain.jl`, `test/mutation/mutations.toml`, `test/libxc/runtests.jl`, `test/strict/workload.jl`, `test/trim_tests.jl`, `test/contract_tests.jl`, `test/array_tests.jl` (fixtures); Task 3 also `src/lda/pw92.jl` and `src/lda/zeta_lda.jl` only to expose helpers |
| 4 | `src/composite.jl`, `src/PureXC.jl`, `test/scans/xc_float32_order.jl`, `test/libxc/runtests.jl`, `bench/points.jl`, `bench/libxc_speed.jl` (`COMPOSITES`), `test/codeshape_budget.toml` |
| 5 | `bench/results/`, `docs/src/accuracy.md`, `juliac/entry.jl`, `test/juliac_tests.jl`, `test/coverage/thresholds.toml`, `.github/workflows/mutation.yml`, `.github/workflows/CI.yml` (only if the Libxc job is split) |
| 6 | `docs/src/*.md`, `AGENTS.md`, `README.md` |

Tasks run one after another; each starts from the `main` its predecessor pushed.

---

### Task 1: Measure the SCAN risks before code

No `src/` change. The measurements decide S2, S5, S6 and S9 and the forms of Tasks 2–3; a failed stop condition stops the plan with the table.

**Files:**
- Create: `PureXC/test/scans/scan_switch.jl` (header records every table below; run by hand, not by the suite)

**Interfaces:**
- Consumes: PureTaylor `Taylor`, `fast_exp` (domain |x| ≤ 700 Float64, ≤ 85 Float32), `fast_expm1`; the bench's seed scales (`_seed_scales` of an `AbstractMGGA` on `main`); `bench/xclib.jl` and `Libxc.Functional` for the reference probe.

- [x] **Step 1: Switching function in BigFloat.** f_x and f_c at q = X for X ∈ {200, 85}, orders 0–10, 512-bit: reproduce the specs' numbers (6e-40 and 8.4e-40 at X = 200; the Float32 tables at X = 85). The BigFloat condition of each derivative of f in α at the band edges and at α ∈ {0.9, 0.97, 0.99, 1.005, 1.01, 1.02} (spec item 3).
- [x] **Step 2: The S2 form in PureTaylor.** Evaluate the S2 helper as a series in α, and in τ through α at the bench's τ seed scale, in Float64 (orders 0–10) and Float32 (orders 0–7), at the Review Focus 1 points and at 200 α values log-spaced toward each band edge from both sides: every coefficient finite, every `fast_exp` argument on every lane within its domain (record min/max), each entry within rounding count × condition of BigFloat. Compare the S2 form with two alternatives on the same points: two branch series selected after evaluation, and the S2 form without the value-level `cut`. The record names the form taken; one that produces Inf or NaN on an unselected lane is rejected.
- [x] **Step 3: Tails and α range.** g_x without rule 7 at the σ floor with n = 1e3, orders 0–10 in Float64: does PureTaylor reach 0 × Inf (spec item 1)? The b₄ and b₃ terms across their cutoffs. α at n = n_thr…1e3 with τ up to floatmax: where α, 1 − α or (1 − α)² overflow, and the seeds' scaled coefficients of α at order 10 (S6). Float32 intermediates at orders 0–2 over the meta-GGA grid (spec item 2).
- [x] **Step 4: Skewed τ split (S5).** A plain per-channel `scan_x` channel energy at polarized τ = (1e-20, 2), (2, 1e-20) with the layer's shared τ seed: largest scaled coefficient at order 10 and each entry against BigFloat. Record whether the shared seed holds.
- [x] **Step 5: Reference availability.** Probe ids 263 and 267 on the self-built Libxc and rustxc through `xclib.jl` at orders 0, 1, 2 (`exc`, `exc_vxc`, `fxc`), restricted and polarized, and through Libxc.jl; read `xc_funcs.h` for a native SCAN exchange-correlation id (S8). Record "available" or "not available" per id, order and spin (D8). Check rustxc's outputs against Libxc's at the §9 reference rows of both specs (1e-6) and record any row it misses.
- [x] **Step 6: Plain-kernel profiles** (outside the repository, no fast-math): `scan_x` (E1)–(E6) per channel and `scan_c` (E1)–(E5), in plain Float64 and Float32 at orders 0–2 with the S2 switch, in a dense loop over the bench's draw for each cell; timed interleaved against the Libxc and rustxc cells on the Mac. Read the loop's optimized IR: vector width and no calls. Elementary operations per point written beside the times (cbrt, sqrt, exp/expm1, log1p, divisions). Not meeting both targets with margin on every cell, or a scalar or calling loop: stop with the profile.
- [x] **Step 7:** Commit `Measure SCAN's switching function and tails` (body: the tables of Steps 1–6, the probe results, the speed-ups of Step 6 as median [min, max] per reference).

**Task 1 record** (`PureXC/test/scans/scan_switch.jl`, header): S2 taken (rounding ≤ 24 × componentwise condition in Float64, ≤ 4.6 in Float32; both alternatives leave non-finite coefficients on unselected lanes). Rule 7 is needed (PureTaylor reaches 0 × Inf without it). α has no limit below τ's own range. No Float32 intermediate overflow at orders 0–2 on the grid. S5: the shared τ seed fails for `scan_x` at (n_α, n_β) = (1.0000001e-15, 1e3), τ = (τ_thr, 1e6·τ_unif(n_β)) (∂τα^10 overflows); a per-channel τ seed holds. Both ids are available at orders 0–2 in Libxc and rustxc; there is no native SCAN XC id; rustxc misses §9 order-2 rows (BigFloat agrees with Libxc). Every plain-kernel loop vectorizes at full width with no calls once PureTaylor inlines its products with a scalar (287af6c5). The first plain kernels left five Float64 cells below 1.75 against Libxc; the forms recorded in the script's Step 6 (powers of n by composition from one cube root, univariate-then-composed functions of p and α, restricted scan_c at ζ = 0 in closed form, 1 − (1 + x)^(−1/4) without log1p and expm1, and two passes for polarized scan_x at order 1 in Float64) bring every one of the 24 cells to at least 1.88 against Libxc and 2.99 against rustxc. Task 2 needs the per-cell two-pass trait in the array layer (`_channel_passes`, dense loop only, measured opt-in).

### Task 2: SCAN exchange (`scan_x`, Libxc 263)

**Files:**
- Create: `PureXC/src/mgga/scan_switch.jl` (`_scan_switch` by S2, the cutoff X per number type), `PureXC/src/mgga/scan_x.jl`, `PureXC/test/scan_tests.jl` (testmodule `SCANReference`), `PureXC/test/scan_x_rules_tests.jl`, `PureXC/test/scans/scan_x_entry_zeros.jl`
- Modify: the Task 2–3 shared files

**Interfaces:**
- Produces: `SCANExchange{T,V}(c1, c2, d, k1, thresholds, tau_threshold)` (public; parameters may be `Taylor` numbers, as `PBEExchange{T,V}` and `TPSSExchange{T,V}`), checked against `mgga_x_scan.md` section 7 (c₁, c₂, d, k₁ > 0, finite); `scan_x(T = Float64)` (exported) with c₁ = 0.667, c₂ = 0.8, d = 1.24, k₁ = 0.065. Fixed h_x⁰ = 1.174, a₁ = 4.9479, μ_AK = 10/81, b₂ = √(5913/405000), b₁ = (511/13500)/(2b₂), b₃ = 0.5, b₄ = μ_AK²/k₁ − 1606/18225 − b₁² (recomputed from k₁; |b₄| kept as printed), each rational or derived constant computed in 256-bit BigFloat and rounded once per type.
- Produces: `_scan_switch(α, c1, c2, d, X)`; `_scan_gx(p, a1, X)` (rule 7, −expm1 form); `_check_mgga_domain`/`_mgga_domain_ok` for `SCANExchange` by S6; `_float32_max_order(::Type{<:SCANExchange})` from Step 3.
- Polarized evaluation: each channel in its own variables (n_σ, σ_σσ, τ_σ), merged into the seven-input layout as `tpss_x` does, so every σαβ and cross entry is an exact zero; a channel with n_σ ≤ n_thr contributes exact zeros.
- `FUNCTIONALS` gains `"scan_x"` at the end.

- [ ] **Step 0: Evaluation form** (written in the task report before code, checked by the reviewer against the code): per channel three variables (10 coefficients at order 2); one cbrt per channel (n^{1/3} gives n^{4/3}, n^{5/3}, n^{8/3}); p^{−1/4} from two square roots; exponentials: f (one, by S2), the b₄ and b₃ terms (one each), g_x (one `fast_expm1`); h_x¹ = 1 + k₁y/(k₁ + y); what is selected with `ifelse` (the cap, the floors, the four cutoffs, the channel screen); divisions per point. Cells: `scan_x`, both spins, orders 0–2, Float64 and Float32, against Libxc 263 and rustxc (as Task 1 Step 5 recorded). Task 1's profile is the speed reference this form must keep.
- [ ] **Step 1: Failing tests** in `scan_tests.jl` and `scan_x_rules_tests.jl`:
  - every §9 reference row including the order-2 rows, (a) 1e-6;
  - constants: b₂ = 0.12083045973594572…, b₁ = 0.15663207743548518…, b₄ = 0.12183151020599581… at the default k₁, to the printed digits;
  - rules (section 7 values): restricted zk = 0 for n ∈ {0.999, 1.0, 1.001, 1.999, 2.0}×1e-15 and −7.309459666334353e-6 at 2.001e-15 (σ = 0, τ = τ_unif); polarized (0.01, 0), (0.01, 5e-16), (0.01, 1e-15), σ = (1e-3, 0, 0), τ = (0.01, 1e-20) identical, zk = −0.2301600286493425, vsigma_ββ = vtau_β = 0 and vrho_β `== 0`; σ ∈ {0, 5e-41, 1e-40} at n = 3e-15, τ = τ_unif identical (zk = −8.358050362054444e-6, vsigma = −1.230478201368994e17), 1.5e-40 differs; τ ∈ {0, 5e-21, 1e-20} at n = 1e-6, σ = 0 identical (zk = −0.008670679917295941, vtau = 2.9002068072908855), 1.5e-20 differs; cap at n = 1, σ = 0.5: τ = 0.03 gives zk = −0.8670679717164037, vsigma = −0.003608210982586586, τ = 0.0625 gives −0.8670676101360438, −0.0035879721429441696; polarized cap (0.3, 0.1), σ = (0.02, 0.005, 0.01), τ = (0.005, 0.005): zk = −0.6752502869838732; uniform gas n = 0.3 equals `lda_x` (−0.4944155737881651);
  - helper level (they kill the cutoff mutations, whose effect on outputs is near 1e-87 relative): `_scan_switch` and every derivative `== 0` just inside each band end and at α = 1, `!= 0` just outside; the band (0.99667608525567, 1.004) at X = 200 and (0.9922140, 1.0094118) at X = 85; `_scan_gx` `== 1` with zero p-derivatives just below (a₁/X)⁴ and `!= 1` just above, for X = 200 and 85; the b₄ and b₃ cutoffs likewise; the −expm1 form of g_x against BigFloat at s = 1e4 (b);
  - Review Focus 1, 3, 4, 5;
  - Libxc's cutoff bands: points at α_L = 0.9818308872650648 and α_R = 1.0220636308242315 (× (1 ± 1e-7)) and between them and PureXC's band, compared with BigFloat at order 2 (S3);
  - the Float32 paragraph of section 7, each rule and range as an item; `fast_exp` stays inside its Float32 domain;
  - near full polarization: n_β/n_α ∈ {1e-12, 1e-11, 1e-8, 1e-4} and (100, 5e-15), against BigFloat;
  - restricted against polarized at (n/2, n/2, σ/4 ×3, τ/2 ×2) within (b) outside the threshold bands, and differing inside them;
  - the domain errors of S6 and the parameter errors, each message tested;
  - seeds: BigFloat at orders 0–10 both spins (`point_bound`), the skewed τ splits of Global Constraints, per-entry items, ∂e/∂k₁ (through b₄) with k₁ a `Taylor` variable against the BigFloat functional (b), result types, `@test_noalloc` at `Val(2)`;
  - Libxc sample row: `scan_x` against `:mgga_x_scan` at orders 0–2 on a 1/8 sample of the above population, (A) 1e-6, `SWITCH` entries to BigFloat.
- [ ] **Step 2: Implement** (E1)–(E6) with the accurate forms of section 4 and rules 1–9 in order, citing the spec labels; the floors and the cap through `mgga_rules.jl` unchanged.
- [ ] **Step 3: Measure** n_max, s²_max and α_max per order with `mgga_domain.jl` (S6), the vtau zero zone at p = 0, α = 1 with `scan_x_entry_zeros.jl`, and `_float32_max_order` with `point_float32_order.jl` (S9).
- [ ] **Step 4: Gates of the new cells:** StrictMode workload, TrimCheck loop, contracts and `ArrayFixtures.functionals(T)` include `scan_x`; codeshape budget sections on both hosts with `calls = 0`; every new loop vectorizes at full width; the allocation item covers the 12 new cells.
- [ ] **Step 5: Speed and proof:** the 12 cells on the Mac (binding) and Linux; every cell meets the targets; hashes of all 240 existing cells identical (`PureXC.jl` changes), any differing cell timed by A/B with A/A. Mutations: each §5 constant, X_f, X_g, X_b and each comparison's `<` against `≤`, the band ends, the step sides of f (s = 1 and −d swapped), the expm1 form, |b₄|, the floors and the cap. Filtered tests. Commit `Add SCAN exchange` with the speed table; push when all 12 cells pass the Mac gate.

### Task 3: SCAN correlation (`scan_c`, Libxc 267)

**Files:**
- Create: `PureXC/src/mgga/scan_c.jl`, `PureXC/test/scan_c_rules_tests.jl`
- Modify: `PureXC/test/scan_tests.jl`, `PureXC/src/lda/pw92.jl` and `PureXC/src/lda/zeta_lda.jl` only to expose helpers, and the Task 2–3 shared files

**Interfaces:**
- Produces: `SCANCorrelation{T}(thresholds, tau_threshold)` (public; no parameters; a `Taylor` number type is refused, as `PBECorrelation{T}`, and the refusal is tested); `scan_c(T = Float64)` (exported) with c₁c = 0.64, c₂c = 1.5, d_c = 0.7, b₁c = 0.0285764, b₂c = 0.0889, b₃c = 0.125541, β₀ = 0.06672455060314922, β(r_s) coefficients 0.1 and 0.1778, γ = (1 − ln 2)/π², χ_∞ = 0.12802585262625815 (a literal), G = 2.363, the PW92 constants of `lda_c_pw_mod`.
- Consumes: `_scan_switch` (Task 2), `_pw92_eps` (log1p form of the fitting functions) and the f(ζ) helper of `lda_c_pw_mod` with rule 7's replacements, the rules and the σαβ rescale of `mgga_rules.jl` (S1), the TPSS output merge (S4).
- Polarized evaluation (S4): one piece in (n_α, n_β, σ_tot, τ_tot), after rules 2–8 applied to the seven inputs; u± = 2n_σ/n_r from the raised channels; τ_unif·d_s from the channel form (3/10)(6π²)^{2/3}(n_α^{5/3} + n_β^{5/3}); 1 − ζ¹² = u₋u₊(1 + ζ²)(1 + ζ⁴ + ζ⁸).
- `FUNCTIONALS` gains `"scan_c"` at the end.

- [ ] **Step 0: Evaluation form** (written): the piece's variables and coefficient counts at order 2 (restricted 3 → 10; polarized 4 → 15); elementary calls per point (cbrt for r_s and the spin powers, √r_s, the three PW92 fitting functions with one `fast_log1p` each, w₁ and w₀ by `fast_expm1`, 1 − g and 1 − g_∞ by `fast_log1p` and `fast_expm1`, H₁ and H₀ by `fast_log1p`, the switch by S2); what is selected with `ifelse` (rule 2's raise, rule 7's replacements, the cap, the rescale, the switch); what the merge costs per point. Cells: `scan_c`, both spins, orders 0–2, Float64 and Float32, against Libxc 267 and rustxc.
- [ ] **Step 1: Failing tests:**
  - every §9 reference row including the order-2 rows, (a) 1e-6;
  - rules (PureXC values against BigFloat where the spec states Libxc differs at low density): rule 1 zk at n = 1.0e-15 = −9.130583682731937e-6 (formula), zero at 0.999e-15; rule 2 (0.5005e-15)×2 and (0.9995e-15)×2 identical, (0.4e-15)×2 zero; (0.01, 0), σ = (1e-3, 0, 0), τ = (0.01, 0): zk = −1.4151393375949401e-14, vtau_β = vtau_α = −0.023926460757700514; rule 4 at n = 1e-6, σ = 0: zk = −0.0030118023476942194, vtau = −3.9226522118916347; rule 5 restricted n = 1, σ = 0.5, τ ∈ {0.03, 0.0625}: zk = −0.024862730359266276, −0.024828472453431692; rule 6 (S1) at (0.3, 0.1), σ = (0.02, 0.005, 0.01), τ = (0.005, 0.02): zk = −0.02131100860136557, vrho = (−0.014909161548195663, −0.04252801890925955), vsigma = (0.004905035754758587, 0.009810071509517173, 0.004905035754758587), vtau = −0.013550944719294038 (both); and σ = (0.02, 0.014, 0.01): zk = −0.021142412181497823; the α < 0 points of section 7 under rule 6 (zk = −0.0002303513987584479 and −0.004147097684989331, BigFloat); rule 9 band (0.9968102073365231, 1.0075) and in Float32 (0.9925269, 1.0176471) at helper level;
  - accurate forms: the log1p form of the PW92 fitting functions against BigFloat at n = 1e-15, 3e-15, 1e-14 within 1e-6 per entry; 1 − ζ¹² against BigFloat at ζ near ±1;
  - Review Focus 1, 4, 5, 6; vtau in Libxc's band (α_L = 0.9825535370424728, α_R = 1.0420321379212383) against BigFloat (S3);
  - the Float32 paragraph of section 7, each rule and range as an item;
  - seeds: BigFloat at orders 0–10 both spins, the skewed τ splits, per-entry items, result types, `@test_noalloc` at `Val(2)`; D6 for the order-10 polarized items (tag `:exhaustive` if beyond the main suite's budget);
  - Libxc sample row on a 1/8 sample, (A) 1e-6, weak-channel (n_β/n < 1e-10), fully polarized, rule-6 and `SWITCH` entries to BigFloat.
- [ ] **Step 2: Implement** (E1)–(E5) with the accurate forms of section 4 and rules 1–9 in order; σ_tot and τ_tot formed once after the rules.
- [ ] **Step 3: Measure** domain limits (S6) and `_float32_max_order` (S9).
- [ ] **Step 4: Gates of the new cells** as Task 2 Step 4.
- [ ] **Step 5: Speed and proof:** the 12 cells on the Mac (binding) and Linux; every cell meets the targets; hashes of every existing cell (the helpers exposed from `pw92.jl` and `zeta_lda.jl` must leave the `lda_c_pw`, `lda_c_pw_mod`, `pbe_c`, `pbe`, `tpss_c`, `tpss` and other composite cells identical; any differing cell gets its A/B with A/A). Mutations: each §5 constant, G, χ_∞, β(r_s)'s 0.1 and 0.1778, rule 1's strict `<`, rule 7's four replacement sites and its strict `<`, the σ_tot raise, the band ends, the expm1 and log1p forms. Filtered tests. Commit `Add SCAN correlation` with the speed table; push when all 12 cells pass the Mac gate.

### Task 4: The `scan` composite and the full-grid Libxc rows

**Files:** `PureXC/src/composite.jl`, `PureXC/src/PureXC.jl`, `PureXC/test/scan_tests.jl`, `PureXC/test/scans/xc_float32_order.jl`, `PureXC/test/libxc/runtests.jl`, `PureXC/bench/points.jl`, `PureXC/bench/libxc_speed.jl` (`COMPOSITES`), `PureXC/test/codeshape_budget.toml`

**Interfaces:**
- Produces: `scan(T = Float64)` (exported) by S8; `FUNCTIONALS` gains `"scan"` at the end; `COMPOSITES` gains `"scan"`.
- Rows `("scan_x", scan_x, (:mgga_x_scan,))`, `("scan_c", scan_c, (:mgga_c_scan,))`, `("scan", scan, ((1, :mgga_x_scan), (1, :mgga_c_scan)))` on the full grid; a composite inherits its components' routing.

- [ ] **Step 1:** `scan` and tests: outputs equal the sum of the terms within (b) relative to Σ|terms|; `_float32_max_order` measured with `xc_float32_order.jl`.
- [ ] **Step 2: Libxc suite** on the full grid: (A) 1e-6 at orders 0–2; (B) `C_B` against BigFloat; orders 3–4 within 1e-6 of BigFloat; Float32 within `C_32`. `KNOWN` and `SWITCH` counts and Libxc's largest error recorded. An (A) failure where Libxc's own error is ≤ 1e-6 is a PureXC failure: fix it.
- [ ] **Step 3: Bounds:** each new `C_B`/`C_32` set near ten times its measured maximum with the condition stated; the job's wall time against the current `purexc-libxc` job time: at or above 360 minutes, split the job by functional group (exchange, correlation, composite), never by fewer points or orders.
- [ ] **Step 4: Gates of the new cells** as Task 2 Step 4.
- [ ] **Step 5: Speed and proof:** the 12 composite cells on the Mac (binding) and Linux; every cell meets the targets; hashes of every existing cell (`composite.jl` changes). rustxc accuracy against BigFloat per entry at the above points, in the commit body only. Commit `Add the SCAN composite and Libxc rows`; push when all 12 cells pass the Mac gate.

### Task 5: Whole-package gates and the speed records

**Files:** the Task 5 shared files.

- [ ] **Step 1: juliac:** `entry.jl` also evaluates `scan()` with `xc_evaluate!` at order 2, both spins; output equals the untrimmed run bit for bit (`PUREXC_JULIAC_BUILD=1`).
- [ ] **Step 2: Coverage** rows for the new files and re-measured rows for changed ones (ratchet rule).
- [ ] **Step 3: Mutations:** the full runner once over the entries of Tasks 2–4, in the memory scope; every entry killed; the shard count in `mutation.yml` recomputed for the 360-minute limit.
- [ ] **Step 4: Speed gate:** all 276 cells, 3 rounds, on the Mac and on Linux; every cell meets the targets; records `PureXC/bench/results/libxc_speed_{mac,linux}.json` (no host names or paths), and the speed table in `PureXC/docs/src/accuracy.md` naming its sources.
- [ ] **Step 5:** Filtered tests of the touched files; commit `Re-run the gates with SCAN`.

### Task 6: Documentation and repository rules

**Files:** the Task 6 shared files.

- [ ] **Step 1: Docs:** each SCAN functional's thresholds rule (Float32 included), the switching-function and tail cutoffs as facts about the code, the S1 rescale and where `scan_c` differs from Libxc (the band, the rescale, the weak channel), the Task 4 accuracy table, the specs in the process page with their open items stated as facts about the specs; docstrings for every new exported name.
- [ ] **Step 2: AGENTS.md:** the functional list, the juliac and gates lines, the speed line (276 cells).
- [ ] **Step 3:** Build the docs locally; commit `Document the SCAN functionals`.
