# PureXC per-entry accuracy: amendment to the BLYP plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Every output entry of every shipped functional (`lda_x`, `lda_c_pw`, `lda_c_pw_mod`, `lda_c_vwn`, `lda_c_vwn_rpa`, `pbe_x`, `pbe_c`, `b88_x`, `lyp_c`, and the `XC` composites) meets its own accuracy bound against its own exact value: 1e-6 relative in Float64, an eps(Float32)-counted bound with its rounding count and cancellation factor stated in Float32. The suite checks this per entry.

**Architecture:** A shared per-entry oracle check (`PerEntry` test module) replaces nothing and adds a per-entry gate next to the existing per-order checks. That gate is what shows the failures. The fixes then follow the mechanisms the sweep verified:
- 1 ± ζ formed from the channels (`zeta_lda.jl`, `pbe_c.jl`);
- the constants of a widened Float32 functional rebuilt in the wider type;
- seeds and floors that keep every normalized Taylor coefficient on an output's path normal;
- cancellation-free forms of the LYP and PBE-correlation derivatives;
- Float32 bounds counted in eps.

A final sweep covers the composites, the array path and orders 5 to 10. BLYP Task 5 follows.

**Tech Stack:** Julia 1.13; PureTaylor, StrictMode, TypeContracts; tests with TestItemRunner, ForwardDiff and BigFloat oracles; Libxc.jl over Libxc 7.0.0 in `PureXC/test/libxc/` only.

**Spec:** `docs/superpowers/specs/2026-11-20-xc-functionals-design.md` and the specs under `PureXC/specs/`. This plan amends `docs/superpowers/plans/2026-11-25-purexc-blyp.md` (the BLYP plan): it runs after that plan's Task 4 (complete: 803050d, 8973436, with debfbba from Task 3b) and before its Task 5.

**Evidence:** These are the coordinator's records, not repository files. Their paths go in each task brief, never into a tracked file.
- The per-entry sweep workflow's journal: the sweep ran on a snapshot of 803050d, with 34 agents and 26 verified failures.
- The sweep's scripts.
- `.superpowers/sdd/2026-11-25-purexc-blyp/task-4-rereview.md`.

The reproducer points below are copied from the journal. Since 803050d:
- debfbba changed `_b88_h` to a branch, with bit-identical outputs;
- 8973436 gave `lyp_c` its own σ seed.

So A0 re-measures every point at HEAD before it marks any point.

**Why the tests missed all of this:** the existing `point_error` / `error_eps` helpers (`blyp_tests.jl`, `pbe_tests.jl`) and the LDA `error_eps` scale each entry by the largest normalized coefficient of its order, or by the largest entry of its output. An entry far below that scale can be wrong by any amount and still pass. The existing checks stay, because they bound the large entries. The per-entry gate is added next to them.

## Global Constraints

The BLYP plan's Global Constraints, copied:

- **Two rooms.**
  - Implementers and reviewers are in room 2 (AGENTS.md "Two rooms"). Dispatch with `PureXC/specs/prompts/implementer.md` and `reviewer.md`.
  - No one opens Libxc's C or Maple source, any file under the package directories of `Libxc` or `Libxc_jll`, or any page showing Libxc source. Libxc is reached only through `Libxc.Functional`, `Libxc.evaluate` and `Libxc.evaluate!`.
  - Libxc.jl appears only in `PureXC/test/libxc/` and `PureXC/bench/`.
  - A question a spec leaves open goes to the coordinator, and from there to room 1. It is never answered from Libxc.
- **Dependencies.**
  - No Python in any form. No `_jll` or `Artifacts.toml` in the core closure.
  - PureXC `[deps]` stay PureTaylor, StrictMode and TypeContracts. `[compat] julia = "1.13"`, `StrictMode = "0.5.21"`, `TypeContracts = "0.14.7"`. `[compat] PureTaylor` is raised in Task 1.
  - No new dependency in PureTaylor.
- **StrictMode policy.**
  - `@strict_policy (:typestable, :noalloc)` stays the last statement of `PureXC.jl` and of `PureTaylor.jl`.
  - PureXC's only `@strict_exempt` entries stay `xc_outputs` and `_outputs_like`. No new exemption.
- **Caller errors** throw `ArgumentError` with the prefix `"xc: "`:
  - ρ < 0 or σ < 0 (no clamp), NaN or ±Inf in any input;
  - |σαβ| > √σαα·√σββ·(1 + 8·eps(S));
  - an input beyond a functional's domain limit n_max(T, K) or s²_max(T, K);
  - mismatched axes throw `DimensionMismatch`.
  - ρ = −0.0 is accepted as 0.
- **Thresholds.** Each functional follows its spec's "PureXC rule" exactly. Thresholds are fields of the functional (`Thresholds{V}`, with V its value type), built by `default_thresholds(T, density, sigma, zeta)`:
  - `lda_c_vwn`, `lda_c_vwn_rpa`: `(1.0e-15, 0.0, 2.220446049250313e-16)`.
  - `b88_x`: `(1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16)`; σ floor 1.0000000000000052e-40.
  - `lyp_c`: `(1.0e-14, 2.1544346900318888e-19, 2.220446049250313e-16)`; σ floor 4.6415888336128007e-38. ε_ζ is stored and unused (LYP rule 4).
  - Float32 thresholds come from the existing `default_thresholds(::Type{Float32}, …)`, which raises a floor below floatmin(Float32) to floatmin(Float32).
  - Where a rule raises a value to a floor, only the value is raised (`_raise`). The series part stays, so the derivatives are those at the floor.
  - A factor replaced by the constant ε_ζ^p has no series part.
- **Accuracy (decided by the user).**
  - Float64 orders 0–2: relative error ≤ 1e-6 against Libxc at every grid point above the thresholds, for every output component.
  - Orders ≥ 3: the same floor against the same functional in 256-bit BigFloat.
  - Float32 has its own conditioning-based bound (`C_32`, as now).
  - Every numeric comparison states its oracle and bound kind ((a), (b) or (c) of AGENTS.md) in a comment. `==` only where the result is exact by construction.
  - A tolerance is never raised to make a test pass.
  - **Cause first (user decision of 2026-11-20).** A Float32 or `C_B` maximum of a new functional above the existing range is not fixed into a bound until its cause is stated. The existing range is the largest measured maximum of the same table among the existing functionals of the same family: LDA `C_B` 5.758 and `C_32` 31.45; GGA and composites `C_B` 1121 and `C_32` 4653. For each such maximum, the worst entry's condition number Σᵢ|xᵢ·∂out/∂xᵢ|/|out| is measured in BigFloat and stated next to the bound, as the `pbe_c` comment of `C_32` does. If conditioning does not explain the error, the task stops and reports the entry for a ruling.
- **Speed (decided by the user).**
  - Each new functional, and `b3lyp()`, in both spin cases at orders 0, 1 and 2 in Float64 has a minimum speed-up (Libxc time / PureXC time) above 1.
  - The measure is `xc_evaluate!`, input validation included, against `Libxc.evaluate!`, with `PureXC/bench/libxc_speed.jl` (interleaved A/B method of AGENTS.md, one thread per child).
  - No cell is accepted at or below 1.
  - A cell is optimized by measured steps: profile, change one thing, re-measure interleaved, and keep the change only if the measurement shows it faster.
- **Float32 stays Float32.** At K ≤ `_float32_max_order` a Float32 functional with Float32 inputs never widens. Above it, it evaluates in Float64 and rounds each output once. Each new type's `_float32_max_order` is a measurement, stated in a comment next to the method.
- **Indexing.** Generic indexing; no new `@inbounds`. The dense fast path of `array.jl` is unchanged.
- **Comments and records.**
  - Comments state what the code is: no history, no plan or task labels.
  - No machine names or local paths in tracked files (comments, scan scripts, bench JSON records, commit messages).
  - Run `runic -i PureXC` (and `runic -i PureTaylor` in Task 1) before every commit.
  - Commit subject ≤ 72 characters. Trailers `Assisted-by: Claude <model> <noreply@anthropic.com>` and `Claude-Session: <url>`.
  - Work on branch `purexc-blyp`. After the whole-branch review, push to `main` and watch every CI job.
  - A number that a code comment cites as measured comes from a committed scan script under `PureXC/test/scans/` (or, for PureTaylor's coefficients, the script of Task 1), named in that comment.

**The user's decisions of 2026-11-25 (verbatim; where they differ from the copied lines above, they bind):**

1. **Near full spin polarization:** form 1 − ζ = 2n_β/n and 1 + ζ = 2n_α/n directly, as Taylor series, instead of from the rounded ζ.
   - This applies to PW92, PW_MOD, VWN and VWN-RPA (shared code in PureXC/src/lda/zeta_lda.jl), and to pbe_c's φ(ζ).
   - Accuracy wins over Libxc's rounding. The Libxc comparison records Libxc's error at those points.
   - The specs' sections that prescribe the Libxc form get an amendment stating the PureXC form and why.
2. **Accuracy floors:**
   - Float64 keeps the 1e-6 relative floor for every output entry, measured against that entry's own exact value.
   - Float32 uses bounds counted in eps(Float32), with the rounding count and any cancellation factor stated.
3. **Order:** fix first, then a sweep of the composites (`XC`, `pbe()`) and of the array path, then Task 5 of the BLYP plan.
4. **Extremes:** where a failure appears only at extreme but accepted inputs (Float64 densities above about 1e26, huge gradients), fix the formulas. Do not lower the domain limits.

**Added by this plan:**
- The BLYP plan's "Conventions fixed by this plan" apply unchanged.
- No task here changes a public name, a struct's type parameters, or a domain limit (decision 4). A domain limit measured with the per-entry criterion that falls below its current value stops the task.
- Each task that changes an evaluation path in `src/` first records a **bit-identity witness**: the outputs, as bits, at the task's control points, evaluated at the parent commit before any src edit. The task compares against the witness after the change. The witness script lives in the scratchpad and is not committed.
- Each such task also reports an interleaved speed-up (parent/new, > 1 is faster) of the functionals it changed, at orders 0–2 in Float64, restricted and polarized. A speed-up below 0.95 is reported to the coordinator. The Libxc speed gate stays in BLYP Task 7.
- The test comment of a `@test_broken` reproducer names its cause class (for example "1 − ζ formed from the rounded ζ"), never a task label. A reproducer that starts to pass makes `@test_broken` report an unexpected pass. The fixing task must then turn it into `@test`.
- Spec text is room 1's. The spec amendments of A1 are drafted by room 1 (the spec-writer prompt) from decision 1 and this plan's A1 text, before A1 is dispatched, as in BLYP Task 0. A1 commits them.

## Review Focus

1. **Rule 3/4 at the switch, with 1 ± ζ formed from the channels.** The rule must be decided on u₋ = 2n_β/n_r, not on the rounded ζ. At n_α = 1000, n_β = 1.1e-13 gives u₋ = 2.2e-16 < ε_ζ, so the factor is replaced; n_β = 1.2e-13 gives u₋ = 2.4e-16, so it is kept. Every output must be finite, and each must agree with the BigFloat oracle that applies the same rule. Owner: A1.
2. **A Float32 functional at `_float32_max_order` and one order above** computes the same function. Each entry of order ≤ max that both calls return agrees within the sum of the two calls' Float32 bounds, for every shipped Float32 functional, at the A0 points and at (n, n/2), n ∈ {1e-10, 1, 1e10}. Owner: A2.
3. **Polarized Float32 inputs whose exact channel sum straddles n_thr.** Rule 1 must decide the same at every order, and the same as the exact comparison n_α + n_β < n_thr. Example: (2.5f-16, 7.5f-16) for the LDAs, plus one straddling pair per functional at its own Float32 n_thr. Owner: A2.
4. **The array path at a reproducer point.** `xc_evaluate!` with `Array`, `view`, `OffsetArray` and `reshape` outputs must equal `xc_derivatives` (`==`) at every reproducer point. The points must include one that is cut off, one with a raised channel and one at a widened Float32 order, in one call. Owner: A6.
5. **σ_αβ at ±√σ_αα·√σ_ββ·(1 + 8 eps)** in `pbe_c` and `lyp_c` at n ∈ {1, 1e30} and at a split of 1e-6. The total σ is near zero there. Every entry must be within its per-entry bound, or 0 where the exact value is 0 by rule 5. Owner: A6.

---

### Task A0: Per-entry oracle check, reproducers and triage

**Files:**
- Create: `PureXC/test/per_entry_tests.jl` (`@testmodule PerEntry` and its self-check item).
- Modify:
  - `PureXC/test/lda_tests.jl` (lda_x, PW92);
  - `PureXC/test/vwn_tests.jl`;
  - `PureXC/test/pbe_tests.jl` (pbe_x, pbe_c);
  - `PureXC/test/blyp_tests.jl` (b88_x, lyp_c).

  In each, one item "<functional>: per-entry accuracy at the reproducer points", `setup = [PerEntry]`.
- No `src/` change.

**Interfaces (Produces, in `PerEntry`):**
- `exact_spec(f)`: the functional rebuilt in BigFloat from its spec's parameters, never from `f`'s fields.
  - It is the default constructor of `f`'s type and variant in BigFloat (`lda_c_pw` versus `lda_c_pw_mod` is told apart by its parameters), with `f`'s thresholds converted exactly.
  - It throws for a functional whose parameters, rounded to its type, are not a default's.
- `entry_errors(f, Val(K), ρ[, σ]; got = xc_derivatives(f, Val(K), ρ[, σ]))`: a NamedTuple in the output layout. Each entry is the relative error of `got` against `exact_spec(f)`, evaluated at 512 bits at the exact inputs (`big` of each input, so Float32 inputs are taken exactly), as a Float64:
  - |exact| in [floatmin(T), floatmax(T)]: |got − exact|/|exact|;
  - |exact| < floatmin(T), including 0: 0 if |got − exact| ≤ floatmin(T), else Inf. This is the accuracy to which a T output can hold such a value;
  - |exact| > floatmax(T): 0 if `got` is the infinity of exact's sign, else Inf;
  - NaN: Inf.

  It also re-evaluates at 1024 bits. If any entry differs from the 512-bit value by more than 1e-40 relative (or absolute, below floatmin), it throws "PerEntry: oracle precision", so a cancellation beyond 512 bits cannot pass silently.
- `condition_in(f, Val(K), ρ[, σ])`: per entry, κ_in = Σᵢ|xᵢ·∂out/∂xᵢ|/|out|. It reads ∂out/∂xᵢ from the order-K+1 fields of the BigFloat evaluation.
- `param_shift(f, Val(K), ρ[, σ])`: per entry, δ_p = |exact(f's parameters as stored) − exact_spec(f)|/|exact_spec(f)|. Both are evaluated in BigFloat; the first is the existing `exact_big(f)`.
- `float32_bound(f, Val(K), ρ[, σ])`: per entry, the provisional Float32 bound in eps(Float32):
  - (b) N = 8·(K + 1)·max(1, κ_in) + δ_p/eps(Float32);
  - the δ_p term enters only where K ≤ `_float32_max_order(typeof(f))`.

  The comment states it as c = 8 per Taylor layer, with K + 1 layers, times the input condition κ_in, plus the stored-parameter rounding δ_p. A5 replaces it per functional with derived bounds.
- `entries_ok(f, Val(K), ρ[, σ]; got)`: true when every entry of `entry_errors` meets its bound: 1e-6 in Float64, `float32_bound`·eps(Float32) in Float32. On a failure it prints the worst entry (field, index, error, exact).

The reproducer points. "(oracle)" means the journal gave no full value, and the exact value comes from `exact_spec`. "U" marks a point no verifier checked; Step 4 triages these. Owner is the task that makes the point pass.

| ID | call | entries | exact (independent oracle, journal) | class | owner |
|---|---|---|---|---|---|
| X1 | `lda_x(Float32)`, Val(6), 1.4470649f-8 | v6rho6 | −1.369587e37 | rounding growth with order | A5 |
| X2 | `lda_x(Float32)`, Val(5), (114.82279f0, 0.00011482279f0) | v5rho5[6] | 3.4263817954e14 | same | A5 |
| P1 | `lda_c_pw()`, Val(3), (1.0, 1.0e-12) | v3rho3[3] | −1.5535452090652343e6 | G1, ζ series along the large channel | A1 |
| P2 | `lda_c_pw()`, Val(3), (1e-6, 1e10) and Val(4), (1e11, 1e27) | v3rho3[2]; v4rho4[2] | (oracle; the second is 9.50e-56, and PureXC's sign is wrong) | G1 | A1 |
| P3 | `lda_c_pw()`, Val(2), (10.0, 1.5e-15) | v2rho2[3] | 3.3244006560166717e8 | G1, value of 1 − ζ | A1 |
| P4 | `lda_c_pw(Float32)`, Val(2), (9.999999f-8, 9.999999f-15) | v2rho2[3] | 8.4357867668061519e8 | G1 | A1 |
| P5 | `lda_c_pw(Float32)`, Val(4), (3.1619615f-7, 3.1619613f-11) | v4rho4[3] | 3.5917375137407915e15 | G2 | A2 |
| P6 | `lda_c_pw(Float32)` and `lda_c_pw_mod(Float32)`, Val(2), (3.0f-15, 3.1622776f-14) | v2rho2[1] | −8.7137230311932620e6 (pw) | (n, ζ) chain rule in Float32, ×343 | A5 |
| P7 U | `lda_c_pw(Float32)`, Val(0) to Val(4), (2.5f-16, 7.5f-16) | every entry | 0 (the exact sum is below Float32 n_thr) | rule 1 decided on the rounded sum | A2 |
| V1 | `lda_c_vwn()`, Val(2), (1.0, 0.0) and (0.01, 0.0) | v2rho2[3] | 7.3751253989052022e8; 1.7387418291245089e9 (Libxc: 1.7396689385198042e9) | G1 | A1 |
| V2 | `lda_c_vwn_rpa()`, Val(3), (1.0, 0.0) | v2rho2[3], v3rho3[4] | 7.1392675380589795e8; −4.7595116919525347e23 | G1 | A1 |
| V3 | `lda_c_vwn_rpa(Float32)`, Val(2), and `lda_c_vwn(Float32)`, Val(1), (1.0f0, 1.0f-6) | v2rho2[3]; vrho[2] | 713.93873236675313; −0.31560210 | G1 | A1 |
| V4 | `lda_c_vwn(Float32)`, Val(3), (1.1345487f-10, 3.781829f-11) | v3rho3[3] | 5.5497935350235078e13 | G2 | A2 |
| V5 U | `lda_c_vwn(Float32)`, Val(1), 1.0f-14; `lda_c_vwn_rpa(Float32)`, Val(2), 1.0f-15 | e; v2rho2 | −1.4178808327534204e-19; −1.0099757879382807e10 | large-x cancellation of (E1) in Float32 | A5 |
| V6 U | `lda_c_vwn_rpa(Float32)`, Val(2), (8.92f-9, 0.0f0); `lda_c_vwn(Float32)`, Val(2), (1.0f10, 1.0f4) | v2rho2[3]; v2rho2[2] | (oracle) | not traced (the critic's side findings) | triage |
| X3 | `pbe_x(Float32)`, Val(1), 2.000002f-15, 2.4308328f-14 | vsigma | −2.2545081565667813e-30 (got 0) | σ coefficient of P subnormal | A3 |
| X4 | `pbe_x(Float32)`, Val(2), (1.0f0, 1.0f-12), (1.0f-3, 0.0f0, 1.0f-6) | v2sigma2[6] | 3.3304300708057032e-28 | same | A3 |
| X5 | `pbe_x(Float32)`, Val(3), 3.0f-15, 7.166888f-14 | v2sigma2 | 3.66406716315562e-17 | same | A3 |
| X6 | `pbe_x()`, Val(2), 1.0, 46.73884442818695 | v2rhosigma | −2.382125786022395e-13 | Float64 zero crossing (x = (1/3)(1 + 1e-10)) | A5, ruling R2 |
| X7 U | `pbe_x(Float32)`, Val(3), 2.2166304f-7, 6.889527f-16 | v3rho3 | 1.6398214928058014e10 | Float32 zero crossing | A5 |
| B1 | `b88_x(Float32)`, Val(2), 1.0f0, 1.077574f16 | v2rho2, v2rhosigma, v2sigma2 | 52956.35558111494; −2.5552187588514693e-12; 1.9115955435645613e-27 | c₂ of `_b88_h` subnormal | A3 |
| B2 | `b88_x(Float32)`, Val(1), 1.0f0, 1.4810064f27 | vrho, vsigma | −8.245311281016231e9; −6.514962330257898e-17 | c₁ subnormal | A3 |
| B3 | `b88_x(Float32)`, Val(2), 1.0f0, 9800.479f0; Val(1), 1.0f0, 6.4228416f8 | v2rho2; vrho | 0.2487503576440997; −46.9206714930198 | algorithmic loss, cause open | A5 |
| B4 | `b88_x(Float32)`, Val(3), (9.094947f-13, 1.0001001f-15), (9.57078f0, 0f0, 0f0); Val(4), (2.000002f-15, 1.5000001f-15), (0f0, 0f0, 0f0) | v3rho3[4]; v4rho4[5] | −1.1256906390741722e23; 1.434573397521949e38 | G2 (β rounded) | A2 |
| C1 | `pbe_c()`, Val(3), (2.147483647999939e9, 6.109619140625e-5), (1.152921504606847e18, 0.0, 0.0) | v3rho3[4] | 1691944.7394415943 | G1 | A1 |
| C2 | `pbe_c()`, Val(4), (1.4204504251974006e64, 1.4204504251974006e50), (3.7388426568391437e142, 4.027546160232613e123, 1.7354170326619704e105) | v4rho4[3] | 2.0859234755005916e-186 | G1 | A1 |
| C3 | `pbe_c()`, Val(3), (1.0e70, 0.0), (2.1384073882139547e174, 0.0, 0.0); (1.0e60, 0.0), (9.925607854848956e150, 0.0, 0.0) | v3rho2sigma[4:6] | (oracle; journal 1.278e-267, and −1.1933953005856549e-230 where PureXC gives 0) | rule-4 chain-rule cancellation | A4 |
| C4 | `pbe_c(Float32)`, Val(3), 1.0f-12, 8.26064f-22; and ((2.25f-12, 7.5f-13), (8.585868f-21, 1.4560541f-21, 9.87713f-22)) | v3sigma3, v2sigma2 | 1.0487641950622817e31 (got 0); −2165865839.3807268 | σ coefficients at the t-scale seed underflow | A3 |
| C5 U | `pbe_c(Float32)`, Val(3), (1.0f0, 1.0f-4), (0f0, 0f0, 0f0) | v3rho3[4], vrho[2] | −225280.29173218561; −0.29953243690750686 | G1 in Float32 | A1 |
| C6 U | `pbe_c(Float32)`, Val(3), 0.016639212f0, 4.1918862f-5 | v2rho2 | −0.04546495740050318 | Float32 arithmetic, cause open | A5 |
| L1 | `lyp_c()`, Val(1), (6.203818848886622e110, 1.5e-14), (0.0, 0.0, 0.0) | vrho[1] | −1.9960218783121754e-163 | class A, majority-channel cancellation | A4 |
| L2 | `lyp_c()`, Val(1), (1.0e30, 1.0e18), (0.0, 0.0, 0.0) | vrho[1], v2rho2[2] | −8.105398449277284e-24 | class A | A4 |
| L3 | `lyp_c(Float32)`, Val(1), (1.0f12, 1.0f6), (0f0, 0f0, 0f0) | vrho[1] | −8.104764102649607e-12 | class A | A4 |
| L4 | `lyp_c(Float32)`, Val(1), (1.0f12, 0.0f0), (3.828312f35, −2.6771386f35, 3.828312f35) | vrho[2] | 1.9225811909297787 | class B, minority coefficients of W underflow | A3 |
| L5 U | `lyp_c(Float32)`, Val(2), (1.0f9, 0.0f0), (3.828312f25, −2.6771386f25, 3.828312f25); (1.0f12, 0.0f0), (0f0, 0f0, 0f0) | v2rho2[3]; v2rhosigma[6] | 1.8244394978287334e-9; (oracle, about −2.452e-34) | class B | A3 |
| L6 U | `lyp_c()`, Val(2), (1.0e82, 0.0), (1.7769450231950482e232, −1.242617654720297e232, 1.7769450231950482e232) | v2rho2[3] | −3.0342304095108134e-71 | class B | A3 |
| L7 U | `lyp_c()`, Val(3), (1.0e62, 0.0), (8.247848177605938e178, −5.767720230599832e178, 8.247848177605938e178); (3.120861012569055e83, 0.0), (0.0, 0.0, 0.0) | v3rho3[4]; v3rho2sigma[9] | 2.37285429869568e-112; (oracle, about 7.186e-308) | class B | A3 |
| L8 U | `lyp_c()`, Val(4), (1.0e102, 0.0), (0.0, 0.0, 0.0) | v4rho4[5] | −1.193636290825436e-267 (got −0.0) | class B | A3 |
| L9 U | `lyp_c(Float32)`, Val(2), (1.5506774f0, 0.00015506774f0), (1.6397583f38, 1.6397551f38, 1.6397583f38) | v2rho2[1] | 1.1565059717226934e36 (got Inf) | intermediate overflow | A4 |
| L10 U | `lyp_c(Float32)`, Val(0) to Val(2), 1.3640536f-7, 1887.5183f0 | e | 5.8856857601774446e-12 | input conditioning κ_in | A5 |
| L11 U | `lyp_c()`, Val(1), 4.073802778041122e-11, 0.0; `lyp_c(Float32)`, Val(1), 1.2589254f-8, 0.0f0; and n ∈ {9.1e-11, 9.5e-11} (Float64) and {8.7e-8, 9.1e-8} (Float32) at σ ∈ {0, 1e-20}, Val(1) to Val(4) | σ entries | 1.86427738158157e-306; 3.4845468768663656e-38 | low-density σ band, expected fixed at HEAD | A0 (pass) |
| N1 | `lyp_c(Float32)`, Val(2), (1.999999f-8, 1.01f-14) and (2.599999f-8, 1.01f-14), σ = (1f-20, 1f-21, 1f-20) | v2rhosigma[6] | (oracle; 708 and 822 eps measured) | Float32 X floor e^(−85) | A3 |

Every item also evaluates a **control point** for its functional, restricted and polarized at (0.3, 0.1) with ordinary σ, which must pass at HEAD.

- [ ] **Step 1: Write `PerEntry` and its self-check item** "PerEntry: the per-entry check". Its assertions:
  - `entries_ok` passes `lda_x()` at Val(3), n = 0.3 (closed form (E2), (b));
  - it fails when `got` has one entry multiplied by 1 + 1e-5;
  - a structural zero that comes back as 1e-300 fails;
  - an entry beyond floatmax that comes back with the wrong sign fails;
  - NaN fails;
  - `exact_spec(lda_c_pw(Float32)).params == lda_c_pw(BigFloat).params`, and likewise for each shipped type;
  - `exact_spec` throws for a `PBEExchange{Float64}(0.9, 0.2, …)`.
- [ ] **Step 2: Add the reproducer items** to the four test files. For each row, assert `entries_ok` at the listed call, plus the control points. Check the independent journal value against `exact_spec` at that entry, (a): 1e-12 relative, the journal's 17 digits. Where the journal gives fewer digits, use their count.
- [ ] **Step 3: Run red.** Run `julia --check-bounds=yes --project=PureXC/test` with the four files filtered to the new items. Record, per row, the worst entry and its error at HEAD.
  - Expected: every row fails except L11 and the control points.
  - A row that passes at HEAD is reported (a 803050d-only failure) and kept as `@test`.
- [ ] **Step 4: Triage the 12 U rows, plus V6.** For each, confirm with `entry_errors` that the failure is real at HEAD. Then confirm its class with the diagnostic the journal names:
  - V5: the error is below x·eps(Float32), x = r_s^(1/2);
  - P7: K ≤ 2 and K ≥ 3 decide rule 1 differently;
  - C5: the error tracks eps/(1 − |ζ|);
  - C6: Val(4) gives at most 6e-8;
  - L5–L8: `_seed_scales` and the zero W coefficients, as for L4;
  - L9: which sub-term exceeds floatmax;
  - L10: the error is ≤ 30·eps·κ_in;
  - X7: |x/x₀ − 1| < 0.1.

  Assign V6 to A1 or a named class. A row whose class is new is reported to the coordinator before A1 is dispatched, with its point, error and cause. The owner column then gets a ruling.
- [ ] **Step 5: Mark** each failing row `@test_broken`, with a comment naming its class. Keep L11 and the controls as `@test`. Run the four files: all pass or broken.
- [ ] **Step 6: Commit** `Add per-entry accuracy checks and failing reproducers`. The body lists the classes and the count of broken points per class.

### Task A1: 1 ± ζ formed from the channels (G1), with the spec amendments

**Files:**
- Modify:
  - `PureXC/src/lda/zeta_lda.jl`: `_energy_density` polarized, `_zeta_f`, `_zeta_pow43`;
  - `PureXC/src/lda/pw92.jl` and `PureXC/src/lda/vwn.jl`: the polarized `_eps_c` and the 1 − ζ⁴ factor;
  - `PureXC/src/gga/pbe_c.jl`: `_energy_density` polarized, `_pbe_phi`, `_pbe_pow23`, and every φ((a − b)/n) of the seed and t-scale code;
  - `PureXC/src/validate.jl`: the `_lda_density_max` docstring's 8κ sentence.
- Specs (room-1 text, committed here):
  - `PureXC/specs/lda/lda_c_pw.md` §7 rule 3 and §8 first bullet;
  - `lda_c_pw_mod.md` where it restates rule 3;
  - `lda_c_vwn.md` and `lda_c_vwn_rpa.md` §7 rule 3;
  - `gga/gga_c_pbe.md` §7 rule 4.

  Each amendment states the PureXC form: 1 ± ζ is u± = 2n_α/n_r and 2n_β/n_r of the raised channels, and the rule compares u± < ε_ζ strictly. It states why: rounding ζ first gives an error of eps/(1 − |ζ|) in the small-channel derivatives, 5.3e-4 at (0.01, 0) for VWN. The "Libxc behavior" paragraphs stay, as information.
- Tests:
  - `lda_tests.jl`, `vwn_tests.jl`, `pbe_tests.jl`;
  - `PureXC/test/libxc/runtests.jl`;
  - scans `point_bounds.jl`, `lda_density_max.jl`, `pbe_c_t2_max.jl` and `point_float32_order.jl` (each drops its 8κ term).

**Interfaces:**
- Consumes: `PerEntry` (A0).
- Produces: `_zeta_parts(a, b)` → `(ζ, up, um)`, Taylor series in the density variables:
  - `um = 2b/n_r` and `up = 2a/n_r`;
  - `ζ = 1 − um` where `value(a) ≥ value(b)`, else `up − 1`.

  No coefficient is formed as a difference of O(1) terms.
- Produces: the inner (n, ζ) expansion takes the values `up₀ = value(up)` and `um₀ = value(um)`. `_zeta_f(ζ, up₀, um₀, εζ)`, `_eps_c(f, rs, ζ, up₀, um₀, εζ)` and `_pbe_phi(ζ, up₀, um₀, εζ)`:
  - form 1 ± ζ as `_with_value(1 ± ζ, up₀ or um₀)`, so the series part stays exact;
  - form 1 − ζ⁴ as (1 − ζ)(1 + ζ)(1 + ζ²) from those factors;
  - apply rule 3/4 as `up₀ < εζ` and `um₀ < εζ`.

  The restricted methods are unchanged.

- [ ] **Step 1: Witness.** Record bits at the parent commit:
  - the restricted points of the four test files;
  - lda_x, pbe_x, b88_x and lyp_c at every A0 point;
  - the polarized points with 1 − |ζ| > 1e-3 of the LDA and pbe_c BigFloat items.
- [ ] **Step 2: Failing tests.**
  - Review Focus 1: n_α = 1000, n_β ∈ {1.1e-13, 1.2e-13}, for lda_c_pw, lda_c_vwn, lda_c_vwn_rpa and pbe_c (σ = (1e-3, 0, 0)), at Val(0) to Val(3). `entries_ok`, plus `isfinite` of every entry.
  - The VWN (0.01, 0) Libxc row: v2rho2_ββ compared with `exact_spec`, not Libxc, (a) 1e-6. The comment gives Libxc's 1.7396689385198042e9 and its error of 5.3e-4.
  - `point_bound` of `lda_tests.jl` and `pbe_tests.jl` with the 8κ term removed, at all their existing points.
  - Run. Expect P1–P4, V1–V3, C1, C2, C5 and the 8κ-free bounds to fail.
- [ ] **Step 3: Implement** the interfaces above. Every place that forms 1 ± ζ, (a − b)/n_r or 1 − ζ⁴ from a rounded ζ uses `_zeta_parts` or u±. Comments cite (E3) and the amended rule.
- [ ] **Step 4: Libxc comparison.**
  - The known-difference set becomes the points where Libxc's own error against `exact_spec` exceeds 1e-6, together with the points where Libxc's rounded 1 ± ζ and PureXC's u± straddle ε_ζ.
  - PureXC is compared with `exact_spec` there, (a) 1e-6.
  - The run prints and asserts, per functional and spin case, the count of such points and Libxc's largest error. These are measured, with the measurement in the comment.
  - Run: `julia --check-bounds=yes --project=PureXC/test/libxc PureXC/test/libxc/runtests.jl`.
- [ ] **Step 5: Re-run the scans** that dropped 8κ, with ≤ 10 processes:
  - `point_bounds.jl`: update the measured maxima in the comments of `point_bound`;
  - `lda_density_max.jl` and `pbe_c_t2_max.jl`: every limit and t² table entry unchanged; stop if one falls (decision 4);
  - `point_float32_order.jl lda`: update the PW92 and VWN `_float32_max_order` comments if their numbers change. The value may only rise; report if it falls.
- [ ] **Step 6: Bit identity.**
  - Restricted outputs of every functional, and every output of lda_x, pbe_x, b88_x and lyp_c: `==` the witness.
  - The polarized points with 1 − |ζ| > 1e-3: within their existing per-order bound of the witness. Otherwise stop and report.
- [ ] **Step 7: Unmark** P1–P4, V1–V3, C1, C2, C5 (and V6 if triaged here). A row still failing for another class stays broken; the report names the class. Run the suite: all pass or broken.
- [ ] **Step 8: Commit** `Form 1 ± ζ from the channel densities` (src, specs, tests, scans). Report the speed-up.

### Task A2: One function per Float32 functional (G2 and rule 1)

**Files:**
- Modify:
  - `PureXC/src/driver.jl` (`_functional_in` for the widening case);
  - `PureXC/src/lda/pw92.jl`, `vwn.jl`, `src/gga/pbe_x.jl`, `pbe_c.jl`, `b88_x.jl`, `lyp_c.jl` (a `_widened` method each);
  - `PureXC/src/composite.jl` (terms widen through `_widened`);
  - the polarized `_cutoff` methods (n_α + n_β < n_thr): `lda_x.jl`, `zeta_lda.jl`, `pbe_x.jl`, `pbe_c.jl`, `b88_x.jl`, `lyp_c.jl`.
- Tests: the four test files' "Float32 above `_float32_max_order`" items, whose oracle becomes `exact_spec`; `test/libxc/runtests.jl` (the Float32 comparison above the max order against `exact_spec`); scans `point_bounds.jl` ("pbe Float32" and the LDA 5 eps(Float32) bound).

**Interfaces:**
- Produces: `_widened(f, S)`.
  - When `f`'s parameters equal, bit for bit, those of a default constructor of its type built in `f`'s type (variant included), it is that default constructor built in S, with `_thresholds_in(S, f.thresholds)`. Otherwise it is `_with_number_type(f, S)`.
  - The fallback for any type is `_with_number_type`.
  - `_functional_in(f, ::Type{Float32}, ::Type{Float64})` calls `_widened`. `_with_number_type` keeps converting and stays the contract entry.
  - **Ruling R1** governs this choice; see the report.
- Produces: rule 1, polarized, compares the exact sum. With (s, e) the error-free sum (TwoSum) of n_α and n_β, the cut is `s < n_thr || (s == n_thr && e < 0)`, in every type. The spec's "n_α + n_β < n_thr" is read as the exact sum. The restricted cutoffs are unchanged.

- [ ] **Step 1: Witness:** every Float64 and BigFloat output at the A0 points and controls, and every pure-Float32 output (K ≤ max order) at those points.
- [ ] **Step 2: Failing tests.**
  - For each shipped Float32 functional, `_functional_in(f32, Float32, Float64)` has parameters `==` those of the Float64 default, and thresholds `==` the converted Float32 thresholds.
  - A non-default `PBEExchange{Float32}(0.9f0, 0.2f0, …)` widens by conversion (`==`).
  - Review Focus 2 and 3 items.
  - The widened-order items against `exact_spec`, bound (b) 5 eps(Float32): 0.5 for the output rounding plus the Float64 evaluation, as now.
  - Run. Expect P5, V4, B4, P7 and these items to fail.
- [ ] **Step 3: Implement** `_widened` per type and the exact-sum `_cutoff`.
- [ ] **Step 4: Bit identity.**
  - The Float64 and BigFloat witness is `==`, except at rule-1 straddle points. Each straddle point that changes is listed in the report, with a check that the new decision is the exact comparison.
  - The pure-Float32 witness is `==` except at straddles.
  - Only the widened Float32 outputs change.
- [ ] **Step 5: Re-run** `point_bounds.jl` for the Float32-widened bounds and update their comments. Re-run the Libxc comparison.
- [ ] **Step 6: Unmark** P5, V4, B4 and P7. Run the suite.
- [ ] **Step 7: Commit** `Widen a Float32 functional with its exact constants`. Report the speed-up, including Float32 at max order + 1.

### Task A3: Seeds, floors and underflow (including N1, N2, N3, M1 nits, M5)

**Files:**
- Modify:
  - `PureXC/src/gga/lyp_c.jl`: `_seed_scales`, the Float32 X floor of `_lyp_exp` / `_lyp_exponential`, and the comment at the "2^32 covers…" sentence;
  - `PureXC/src/gga/pbe_c.jl`: the σ seed;
  - `PureXC/src/gga/pbe_x.jl`: the σ seed or P at the `(n·n/σ)·(n·n)` product;
  - `PureXC/src/gga/b88_x.jl`: `_b88_h` coefficient normalization;
  - `PureXC/src/driver.jl` only if the default `_seed_scales` changes, which it should not. Per-functional methods are preferred.
- Tests: `blyp_tests.jl`, `pbe_tests.jl`.
- Scans:
  - `gga_domain.jl`, which adds a per-entry criterion (mode `entry`) next to `point_error`;
  - `pbe_c_t2_max.jl`;
  - `point_float32_order.jl gga`.

**Interfaces:**
- Consumes: `PerEntry`; `_widened` (A2).
- Produces: per-functional `_seed_scales` methods for `PBEExchange`, `PBECorrelation` and `LYPCorrelation`, and a scale-normalized `_b88_h`.

The invariant for every class: wherever an output's exact value is normal in the evaluation type S, every normalized Taylor coefficient on its path is at least 2^(p+2)·floatmin(S) and at most floatmax(S)/2^(p+2), with p the significand bits of S. Elsewhere the seed equals the default, so the outputs there are bit-identical.

The mechanism decided per class:
- **lyp class B (L4–L8):** raise the minority channel's seed above max(n_σ, n_thr) to the smallest value that keeps W's minority-direction coefficients (∝ n^(−5/3)·(s_σ/n)^k) normal. Clamp it so the minority-power terms (∝ n_σ^p·(s_σ/n_σ)^k) stay below floatmax/2^(p+2). **Stop** if, at some (n, K) in the domain, the two conditions leave no seed. Report the two bounds and the point.
- **N1:** in a type where e^(−D)·2^(p+2) < floatmin(S) (Float32), floor X at e^(−D/2). The remaining factor goes into q and W, which `_lyp_exp` already supports down to −2D. Correct the "2^32 covers the smaller polarized coefficients" comment so it states what holds.
- **pbe_c Float32 (C4):** seed σ at max(t-scale, g). g is the smallest seed that keeps the order-K σ coefficients normal; it is the default where the t-scale already does.
- **pbe_x Float32 (X3–X5):** seed σ as for pbe_c, so the σ coefficients of P stay normal. Apply the constant κ²c/μ before the product, so no intermediate is subnormal. The value of P may itself be subnormal: it is negligible against (1 + κ)·n^(4/3), and the per-entry check covers e.
- **b88 Float32 (B1, B2):** above the switch, `_b88_h` composes with y normalized at y₀ (coefficients c_j·y₀^j), so c_K stays normal up to s²_max. Below it, the outputs stay bit-identical. Decision 4: s²_max(Float32, K) = 2^85, 2^48 stays. **Stop** if the normalized form misses the per-entry bound at the top two powers of two.

Tests:
- L4–L8, N1, X3–X5, C4, B1 and B2.
- The re-review's N1 test points: (n − n_thr', n_thr') with n_thr' ∈ {1.01e-14, 1e-12} at the Float32 n of `LYP_LOW_DENSITIES`, and the matching Float64 points, `entries_ok`.
- **N2:** the order-6-to-10 subset of "lyp_c at orders 0 to 10" thins only the interior polarized splits of `sweep_points`. Every restricted point, n_thr, 2n_thr, the band points and the n_max points are kept at every order.
- **N3:** the comment at the Float32 bound of the low-density item names the parameter-rounding term (about 30 of the 43.4 eps at cm = 81.5).
- **M1 nits:** "eight elementary terms" and "κ ≤ 16.1" at the two comments.
- **M5:** report that item's runtime after N2. If it exceeds 5m47 (the current runtime), report it; it is not moved to `:exhaustive` without a ruling.

- [ ] **Step 1: Witness** at the parent: every A0 point and control, and the scans' point sets at K = 0 to 4.
- [ ] **Step 2: Failing tests** (as above). Run. Expect the listed rows to fail.
- [ ] **Step 3: Implement** the per-class mechanisms above.
- [ ] **Step 4: Bit identity.** Where the new seed equals the default (checked by a seed-difference witness, as in the re-review's band-edge check), outputs are `==` the witness. List the bands where the seed differs.
- [ ] **Step 5: Scans** (≤ 10 processes, foreground, up to 900 s per command, in chunks):
  - `gga_domain.jl` with the `entry` criterion, for b88_x, lyp_c, pbe_x and pbe_c: s²_max and n_max per order unchanged; stop if one falls;
  - `pbe_c_t2_max.jl` unchanged;
  - `point_float32_order.jl gga`: update the comments. The value may only rise; report if it falls.
- [ ] **Step 6: Unmark** the fixed rows. Run the suite.
- [ ] **Step 7: Commit** `Keep normalized coefficients normal in the GGA seeds`. Report the speed-up.

### Task A4: Float64 cancellations and extremes (decision 4)

**Files:**
- Modify: `PureXC/src/gga/lyp_c.jl` (polarized `_energy_density`), `PureXC/src/gga/pbe_c.jl` (the polarized composition under rule 4).
- Tests: `blyp_tests.jl`, `pbe_tests.jl`.
- Scans: `gga_domain.jl` (entry mode) for the changed functionals.

**Interfaces:** Consumes `_zeta_parts` (A1), the seeds (A3) and `PerEntry`. No new names.

Decisions:
- **lyp class A (L1–L3).** Each product of (E1) whose majority-channel derivative is O(x_min²) is formed from the minority channel so that no coefficient comes out of a difference of O(x_min) terms. These products are 4a·i·n·P, and the n·q·P term of X·Y. For example, n·P = n_min − n_min·x_min with x_min = n_min/n: its majority derivative comes from the quotient recurrence and has no subtraction. The form is chosen by `value(n_α) ≥ value(n_β)` and mirrored.
  - The restricted (E4) path is unchanged and bit-identical.
  - Polarized outputs at 1e-3 ≤ x_min ≤ 0.5 stay within their existing per-order bound of the witness.
  - Comments cite (E1); the spec is unchanged, since the equation is the same.
  - The journal's watch point stays below the floor: `lyp_c()`, Val(3), (9.948001165707006e24, 9.948001165707006e12), v3rho3[1], 9.9e-7 at HEAD.
- **pbe_c rule 4 (C3).** Where rule 4 replaces the minority factors, the exact ∂ρα∂ρβ∂σ is a remainder 1e10 to 1e21 times smaller than the chain-rule terms G_nζ·ζ_β and G_ζ·ζ_αβ. Form the composition so that this remainder is computed directly. One candidate: expand the ζ-dependent factors in (n, u₋) instead of (n, ζ) when rule 4 holds for the minority factor. **Stop** if no form removes it. Report the entries, the measured cancellation ratio, and the nα range 1e47–1e80 where it exceeds 1e-6. That needs a ruling against decision 2.
- **lyp Float32 overflow (L9).** At σ near floatmax(Float32), regroup the σ terms of X·Y so that no intermediate series term exceeds floatmax before cancelling. This is the same regrouping as the existing polarized σ substitution. **Stop** if that is not possible within s²_max(Float32, 2).

- [ ] **Step 1: Witness** at the parent (A0 points, controls, the polarized BigFloat item points).
- [ ] **Step 2: Failing tests:**
  - L1–L3, C3 and L9;
  - a Float64 grid r = x_min ∈ 10^(−1…−30), n ∈ 10^(0, 10, 26, 30, 48, 80, 110) at σ = 0 and s² = 1, Val(1) to Val(4), `entries_ok`;
  - the same in Float32 at n ∈ 10^(0, 2, 8, 12) with the A0 bound.

  Run.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Bit identity** as stated in the decisions. **Scans:** `gga_domain.jl` entry mode for lyp_c and pbe_c; limits unchanged.
- [ ] **Step 5: Unmark** the fixed rows. Run the suite.
- [ ] **Step 6: Commit** `Remove majority-channel cancellation in LYP and PBE` (or two commits, one per functional). Report the speed-up.

### Task A5: Float32 bounds and the inherent classes

**Files:**
- Modify: `PureXC/test/per_entry_tests.jl` (per-functional `float32_bound` methods) and the four test files.
- Scans: `point_float32_order.jl` and `xc_float32_order.jl` (per-entry criterion); possibly the `_float32_max_order` methods and their comments in `src/`.

**Interfaces:**
- Produces: `float32_bound(f, Val(K), ρ[, σ])` per functional. Each is N = c·R·κ + δ_p/eps(Float32), with the rounding count R, the constant c and the factor κ stated in the comment:
  - κ is κ_in where the input condition explains the error;
  - otherwise it is the measured cancellation ratio of a named intermediate, Σ|terms|/|result|.

  Bound kind (b).

Per class, the cause is stated first (Global Constraints, cause first):
- **lda_x (X1, X2):** R grows with K. Measured 1.3 to 11.7 eps(Float32) at K = 0 to 6. Measure K = 7 to 10, which run in pure Float32 and were not swept.
- **PW92 chain rule (P6):** κ = Σ|terms|/|entry| of v2rho2_αα = E_nn + 2E_nζ ζ_a + E_ζζ ζ_a² + E_ζ ζ_aa, measured 343 and 285.
- **VWN large x (V5):** κ = x = r_s^(1/2), the cancellation of −b/x and +b/x in (E1).
- **lyp input conditioning (L10):** κ_in, measured up to 85300 at large s².
- **Float32 zero crossings (X7):** κ_in.
- **b88 mid-range (B3) and pbe_c ordinary points (C6):** the cause is open. The verifier found the function only mildly sensitive (v2rho2 changes by −2.9δ for h·(1 + δ)), so κ_in does not explain 125 eps. Find the intermediate whose rounding is amplified, and measure its ratio. **Ruling R3** decides the remedy when the cause is algorithmic: an eps bound with that factor, a fix, or a lower `_float32_max_order`.
- **Float64 zero crossings (X6):** decision 2 keeps 1e-6 for Float64, and the evidence says an entry near its own zero needs a root factored out of the formula (pbe_x v2rhosigma ∝ (3x − 1)/(1 + x)³). **Ruling R2** decides; X6 stays broken until it does.

Steps:
- [ ] **Step 1:** Measure each class's cause and factor with BigFloat diagnostics, as the journal did, and write the per-functional bounds. A class whose cause cannot be stated stops the task for that class, with a report.
- [ ] **Step 2:** Re-measure `_float32_max_order` of every functional and of `XC` with the per-entry bounds (`point_float32_order.jl`, `xc_float32_order.jl`, ≤ 10 processes). A changed value goes into src with its comment, and is reported. Lowering it makes those orders evaluate in Float64.
- [ ] **Step 3:** Unmark X1, X2, P6, V5, X7, L10, and B3 and C6 per ruling R3. Run the suite.
- [ ] **Step 4: Commit** `State the Float32 per-entry bounds`.

### Task A6: Composites, array path and higher orders; full per-entry sweep

**Files:**
- Create: `PureXC/test/scans/per_entry_sweep.jl`. It is built from the sweep's scripts, which the coordinator supplies in the brief. The oracles are independent per functional, written from the specs (BigFloat with ForwardDiff or closed forms, no PureXC in the oracle), on the sweep's grids. Modes:
  - `functional`;
  - `xc`: `pbe()` and two-term `XC` sums in Float64 and Float32;
  - `array`: `xc_evaluate!` with `Array`, `view`, `OffsetArray` and `reshape` outputs against `xc_derivatives`, `==`;
  - `orders`: K = 5 to 10, and K = 11 for the fallback; Float32 widened at K ≥ 5;
  - `thresholds`: n_thr × 1e3, ε_ζ ∈ {0, 1e-10}, σ floor × 1e3;
  - `gga_edges`: σ floor and rule 5, the points next to s²_max and t²_max, σ_αβ = ±√σ_αα σ_ββ·(1 + 8 eps), n_max, the `_lyp_exp` cutoff, and the pbe_c `zlarge` / `value(y) ≤ 1` switches.
- Modify: `PureXC/test/array_tests.jl` (Review Focus 4), `pbe_tests.jl` and `blyp_tests.jl` (Review Focus 5), `AGENTS.md`.
  - In AGENTS.md, the PureXC gates line names the per-entry items and their bounds.
  - The Libxc line states that the known differences are the points where Libxc's error against BigFloat exceeds 1e-6, and the ε_ζ straddles.

**Interfaces:** Consumes everything above. Produces the sweep script, and the `PerEntry` harness for BLYP Task 5's `b3lyp()` tests. The coordinator adds that to the Task 5 brief.

- [ ] **Step 1: Failing tests:** the Review Focus 4 and 5 items. Run.
- [ ] **Step 2: Run** every mode of the sweep (≤ 10 processes, foreground, up to 900 s per command).
  - Expected: zero failures, except entries of classes documented as inherent with their A5 bounds.
  - An `XC` entry in Float64 that fails only through cancellation between terms (κ_sum = Σ|wᵢ·outᵢ|/|Σ wᵢ·outᵢ|) is reported for a ruling; the sum's formula cannot be changed.
  - A failure of a known class at a new point goes back to that class's fix, re-opened in this task.
  - A new class **stops** the task with a report: point, entry, error, cause.
- [ ] **Step 3: Fix** what Step 2 attributes to a known class. Re-run that mode.
- [ ] **Step 4:** Run the full suite with `julia --check-bounds=yes --project=PureXC -e 'using Pkg; Pkg.test()'`, and the Libxc comparison. No `@test_broken` remains, unless a ruling keeps it.
- [ ] **Step 5: Commit** `Add the per-entry sweep and cover composites and arrays`. The body gives the sweep's counts per mode.

**After A6:** BLYP Task 5 (mixed-family XC, exact exchange and B3LYP), with its tests using `PerEntry` next to its existing items.
