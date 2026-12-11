# PureXC Speed on Both Machines Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Every speed cell (204) meets ≥ 1.75× Libxc and ≥ 1.05× rustxc, minimum over kept rounds, on the Apple M6 and on the AMD Ryzen AI 7 350.

**Architecture:** Four changes to hot code, each measured on both machines before it lands: an interleave hint on the dense point loops; a cheaper raised-seed pass; a 2-step cube root with an exact Newton residual; fixes for the cells still below target after those (profile first). A final task re-runs the gate on both machines.

**Tech Stack:** Julia 1.13, PureXC, PureTaylor, Chairmarks; bench `PureXC/bench/libxc_speed.jl`.

**Spec:** the GGA-hybrid plan's speed rules (`docs/superpowers/plans/2026-12-03-purexc-gga-hybrids.md`, "Speed targets", "Speed by design", S5) and the user's rulings in its ledger (2026-12-10/11): the gate holds on both machines; references are self-built Libxc 7.0.0 (`-O3 -mcpu=native` on the Mac; `-O3 -march=native` + AOCL-LibM 6.0.0 on Linux) and rustxc 03d7ff0, loaded with RTLD_DEEPBIND on Linux.

## Global Constraints

- Targets per cell: speed-up ≥ 1.75 against Libxc and ≥ 1.05 against rustxc, on the minimum over kept interleaved rounds, both machines; a cell below a target is a stop.
- No change may make any timed cell slower than at the base commit (interleaved A/B of all cells for changes to shared hot code: `array.jl`, `composite.jl`, `driver.jl`, `validate.jl`, `thresholds.jl`, PureTaylor).
- No fast-math. No `@inbounds` without measured end-to-end evidence. Derivatives by AD. Never raise a tolerance.
- Accuracy contract unchanged (`purexc-accuracy-floor`): Float64 per-entry 1e-6 against the exact value; Float32 eps-counted. PureTaylor kernel bounds: 4 ulps (`fast_atan` 2).
- StrictMode: (:typestable, :noboxing) everywhere, :noalloc only on `!` names, no `@strict_exempt`.
- Tests run with `--check-bounds=yes`. Mac speed runs: `PUREXC_SPEED_CAL_TOLERANCE=1.0,1.0`. Linux timing only on the speed host under `~/.bench.lock`, 12G scope, through `remote_speed.sh` for gate runs.
- Commits: runic-formatted, by path, subject ≤ 50 chars, body ends `Refs #7.`, then `Assisted-by:` and `Claude-Session:` trailers. No machine names or local paths in tracked files. Comments state present facts.

## Review Focus

1. Inputs at the domain ends (smallest positive normal, largest finite, values whose cube overflows) through the new cube root: same domain behavior as today, never `Inf`/`NaN` on a positive normal input. → Task 3 Step 1.
2. Point counts not a multiple of vector width × interleave (n = 1, 7, 63, 65, 16385) through the hinted loops: results identical to the un-hinted loop. → Task 1 Step 1.
3. Arrays where every point is raised, and where exactly one point per block is raised: raised outputs identical to today's. → Task 2 Step 1.
4. Float32 cells whose orders 1–2 are computed in Float64 (`_float32_max_order`): the new cube root changes their Float64 path too; Float32 eps-counted bounds still hold. → Task 3 Step 4.
5. Polarized inputs with one channel zero (ζ = ±1) through every changed loop: outputs identical (Tasks 1–2) or within contract (Task 3). → Tasks 1–3 existing per-entry and sweep tests.

---

### Task 1: Interleave count 4 on the dense point loops

**Files:**
- Modify: `PureXC/src/array.jl` (the `@simd ivdep` loops of `_point_loop_dense!` both methods, ~line 386 and ~411)
- Test: `PureXC/test/array_tests.jl`

**Interfaces:**
- Produces: a macro or helper `@interleave4` (name free) that emits the loop with `Expr(:loopinfo, Symbol("julia.simdloop"), Symbol("julia.ivdep"), (Symbol("llvm.loop.interleave.count"), 4))`; no public name.

- [ ] **Step 1:** Test `"dense loop: interleave hint leaves results bit-identical"`: for lda_x, pbe_x, pbe_c, b88_x, lyp_c (both spins, k = 0:2, Float64 and Float32), n ∈ (1, 7, 63, 65, 16385), outputs `isequal` those of the same call on a `view` input (the checked loop, which carries no hint).
- [ ] **Step 2:** Run with `--check-bounds=yes`; it passes before the change too (it pins behavior).
- [ ] **Step 3:** Add the hint to both dense loops. Measure the block loop of tested functionals (lyp_c, b3lyp) separately with and without the hint; keep it there only if no cell gets slower.
- [ ] **Step 4:** Verify the IR: `code_llvm` of `_point_loop_dense!` for pbe_x k=2 shows 4 independent vector chains per iteration; `CHECK width` self-check of the bench still passes.
- [ ] **Step 5:** Interleaved A/B of all 204 cells against the base on both machines (Mac: bench with the base and the change as arms, or two interleaved runs of 3 rounds; Linux: `remote_speed.sh` per commit). No cell slower; report the gain per cell.
- [ ] **Step 6:** Full PureXC suite with `--check-bounds=yes`, StrictMode audit; commit `Interleave the dense point loops by four`.

### Task 2: Raised-seed pass

**Files:**
- Modify: `PureXC/src/array.jl` (`_point_loop_dense!` block method, `_raised_points_dense!`, ~lines 241–415)
- Test: `PureXC/test/array_tests.jl`

**Interfaces:**
- Consumes: Task 1's hinted loops.
- Produces: unchanged signatures of `_evaluate_points!` and `_raised_points_dense!`.

- [ ] **Step 0:** Read the measured split from the lyp_c Float32 profile (flag pass, main loop, block re-test, raised re-evaluation; flagged fractions per cell) and state the chosen form before coding. Candidates: re-evaluate only the raised points, compacted into a buffer and vectorized; smaller blocks; select the raised result inside the vector loop.
- [ ] **Step 1:** Tests `"raised pass: all points raised"` and `"raised pass: one raised point per block"`: outputs `isequal` to today's (saved from the base commit in the test as a computed reference via the checked path).
- [ ] **Step 2:** Implement the chosen form.
- [ ] **Step 3:** A/B on both machines for every tested-seed cell (lyp_c, b3lyp, b2plyp, mpw2plyp, dsd_pbep86, pbe_c family); target: lyp_c restricted k=0 Float32 ≥ 1.05× rustxc on the Mac, lyp_c polarized k=1 Float32 ≥ 1.75× Libxc on Linux. No cell slower.
- [ ] **Step 4:** Suite, StrictMode, commit `Evaluate only the raised points`.

### Task 3: Cube root with an exact Newton residual

**Files:**
- Modify: `PureTaylor/src/fast.jl:50-84` (`_invcbrt_steps`, `fast_cbrt`)
- Modify: `PureTaylor/docs/src/fast.md:42-46` (measured bounds)
- Test: `PureTaylor/test/fast_tests.jl`

**Interfaces:**
- Produces: `fast_cbrt(x::_FastFloat)` same signature, `fast_invcbrt` unchanged (3 steps in Float64; it is used alone).

The form (measured 2026-12-11, 1.2M samples 2⁻¹⁰⁰…2¹⁰⁰: max 0.5006 ulp, 0.0035 % not correctly rounded; lda_x-style loop 1.06× Mac, 1.22× Linux):

```julia
y = _invcbrt_step(x, _invcbrt_step(x, _invcbrt_guess(x)))   # Float64: 2 steps
c = x * (y * y)
c2 = c * c; c2l = fma(c, c, -c2)
c3 = c2 * c; c3l = fma(c2, c, -c3) + c2l * c
return fma(((x - c3) - c3l) * (y * y), 1/3, c)
```

- [ ] **Step 1:** Tests: `"fast_cbrt Float64 bound"` max ulp ≤ 0.51 over 10⁷ log-uniform samples plus the ends, the powers of two, `floatmin`, `prevfloat(floatmax)`, `floatmax`; finite and positive on the whole positive normal domain. Float32 exhaustive bound unchanged (≤ 1 ulp).
- [ ] **Step 2:** Run; Step 1's bound fails on today's code (1.32 ulp).
- [ ] **Step 3:** Implement. If `c3` overflows near `floatmax` or `c2l`/`c3l` lose bits near `floatmin`, scale `x` by an exact power of two around the residual; keep Float32 on its current form unless it measures faster and within its bound.
- [ ] **Step 4:** PureTaylor suite; PureXC suite (Float32 cells via Float64 orders included); per-entry accuracy tests unchanged or better.
- [ ] **Step 5:** A/B of all cells that call `fast_cbrt` on both machines; no cell slower.
- [ ] **Step 6:** Update `fast.md` with the new measured `cbrt` bound; commit `Compute the cube root's Newton residual exactly`.

### Task 4: Remaining cells

**Files:** determined by the profile (kernels under `PureXC/src/lda`, `PureXC/src/gga`, PureTaylor's `_power_series`).

- [ ] **Step 0:** Rebase on Tasks 1–3; run the Mac gate (3 rounds) and the Linux gate; list the cells still below a target.
- [ ] **Step 1:** For each family left (expected: `lda_c_vwn_rpa`, `lda_c_vwn`, `lda_x` k≥1, `pbe_x`, `b88_x`, `lyp_c` F64), profile on the Mac warm session (`julia_profile_code`) and count divides/sqrt/transcendentals in the loop IR. Known candidate: `_power_series` divides by `value(a)` per point; for the cube root, `1/x = y³` from the inverse cube root removes that divide (measure accuracy: `y³` carries ~3× the error of `y`).
- [ ] **Step 2:** One fix per family, each with its A/B on both machines and the accuracy suite; a fix that cannot reach the target is a stop reported with its profile.
- [ ] **Step 3:** Commit per family.

### Task 5: Gate on both machines

- [ ] **Step 1:** Mac: full bench, 3 rounds, `PUREXC_SPEED_CAL_TOLERANCE=1.0,1.0`, references as in the Spec line. Linux: `remote_speed.sh start <commit> PUREXC_SPEED_ROUNDS=3 PUREXC_LIBXC_LIB=… PUREXC_LIBXC_BUILD=7.0.0_O3_march=native_aocl-libm-6.0.0`.
- [ ] **Step 2:** 204/204 on both machines. Otherwise stop with the list.
- [ ] **Step 3:** Commit both records, update the speed table in `PureXC/docs/src/accuracy.md` (median [min, max] per reference and machine); commit `Re-run the speed gate with PZ81, P86, mPW91 and the double hybrids` (GGA-hybrid Task 8), then GGA-hybrid Task 9.

### Task 6: Remove PureTaylor's StrictMode exemptions

The rule "no `@strict_exempt`" covers every package of the repository, PureTaylor included (user, 2026-12-11).

**Files:**
- Modify: `PureTaylor/src/PureTaylor.jl:26` (`@strict_exempt` on generated functions, "code generation: runs when a method is generated") and `:30` (`@strict_exempt :noalloc _loop_tuple`, "stack array: a Ref written through a pointer"), and the code they cover.
- Test: PureTaylor's StrictModeTest proofs.

- [ ] **Step 1:** Remove both lines; run the StrictMode audit and list what fails.
- [ ] **Step 2:** Fix each failure at its cause (for `_loop_tuple`: a non-allocating form, e.g. an `NTuple` built without a heap `Ref`; for the generator: code that passes the policy). Never remove a `!` to dodge `:noalloc`; a `!` function that cannot stop allocating is a stop.
- [ ] **Step 3:** PureTaylor and PureXC suites with `--check-bounds=yes`; A/B of all cells on both machines (PureTaylor is shared hot code): no cell slower.
- [ ] **Step 4:** Commit `Remove PureTaylor's StrictMode exemptions`.

### Task 1b: Code-shape guarantees as tests (after Task 1)

Noise-free checks that every later speed change keeps (user, 2026-12-11).

**Files:**
- Create: `PureXC/test/codeshape_tests.jl` (one `@testitem` per guarantee), helpers beside the bench's `point_loop_width` (`PureXC/bench/passes.jl`) or in the test file.

- [ ] **Step 1: Vectorized loops.** For every functional × spin × order × precision, the optimized LLVM IR of `_point_loop_dense!` (and of the raised-point kernel) contains vector arithmetic at the host's width for that type (`<2 x double>`/`<4 x float>` on aarch64, `<8 x double>`/`<16 x float>` with AVX-512). A cell that does not vectorize today is listed in a `known_scalar` table with the measured reason, and the test fails if the table grows (it may only shrink).
- [ ] **Step 2: Dense = checked, bit for bit.** For every functional × spin × order × precision on the bench's population at 4096 points plus n ∈ (1, 7, 65): `isequal` outputs of the `Array` path and the checked (`view`) path.
- [ ] **Step 3: Operation budget.** Per cell, counts in the loop IR of `fdiv`, `sqrt`, calls and branches per iteration, compared with a committed table (`PureXC/test/codeshape_budget.toml`); a count above its table entry fails; regenerate the table only in a commit that states why.
- [ ] **Step 4:** Run on both architectures (Mac locally; Linux via a CI job or the speed host), commit `Test the shape of the point loops`.
