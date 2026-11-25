# PureXC (VWN, B88, LYP and B3LYP) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add `lda_c_vwn`, `lda_c_vwn_rpa`, `gga_x_b88`, `gga_c_lyp` and the B3LYP composite (semilocal part, with its exact-exchange fraction carried and reported) to PureXC, restricted and polarized, Float64 and Float32, derivatives of any order. Each agrees with Libxc 7.0.0 to 1e-6 relative above its thresholds at orders 0–2 and is faster than Libxc at orders 0–2.

**Architecture:** Each new functional is an immutable parameter struct with one generic energy-density function, evaluated on `PureTaylor.Taylor` numbers by the existing driver, as `lda_x`, `lda_c_pw` and `pbe_x` are. VWN shares PW92's (n, ζ) machinery; B88 follows `pbe_x`'s per-channel structure; LYP is evaluated directly in the channel densities. `XC` gains mixed-family sums (LDA terms inside a GGA sum) and an exact-exchange fraction; `b3lyp()` is an `XC`. PureTaylor gains `atan` and a public `compose`.

**Tech Stack:** Julia 1.13; PureTaylor (`[sources]` path), StrictMode, TypeContracts; tests with TestItemRunner, StrictModeTest, TrimCheck, Aqua, ExplicitImports, OffsetArrays, ForwardDiff (oracle); Libxc.jl over Libxc 7.0.0 in `PureXC/test/libxc/` and `PureXC/bench/` only.

**Spec:** `docs/superpowers/specs/2026-11-20-xc-functionals-design.md` (approved; every requirement of "Decided by the user on 2026-11-20" applies unchanged), with the room-1 specs `PureXC/specs/lda/lda_c_vwn.md`, `PureXC/specs/lda/lda_c_vwn_rpa.md`, `PureXC/specs/gga/gga_x_b88.md`, `PureXC/specs/gga/gga_c_lyp.md`, `PureXC/specs/hyb/hyb_gga_xc_b3lyp.md`, and the existing `lda_x.md`, `lda_c_pw.md`, `gga_x_pbe.md` they build on.

**Order of work (user decision of 2026-11-25):** BLYP and the B3LYP hybrid come before the design's step 3 (PBEsol, revPBE). The design's "First functional set" order is otherwise unchanged.

**Out of this plan:** P86 (Libxc 132), the next track-B item; PBEsol, revPBE, SCAN, r2SCAN, PBE0, HSE06; `hyb_gga_xc_b3lyp3` and `hyb_gga_xc_b3lyp5`; a `blyp()` composite; the KernelAbstractions extension; the DftFunctionals wrapper.

## Open items (from the spec verifications and the final review)

None of these blocks a task unless its line says so. Each stays open in the specs; nothing here is resolved from Libxc's source.

1. **[SDCF] not read** (paywall; DTIC copy refused with HTTP 403). B3LYP's (E2), its equation number and what [SDCF] says about the VWN variant are checked only against Libxc's public API and outputs. Code follows the spec: Libxc 402, `lda_c_vwn_rpa`.
2. **[B88], [LYP], [MSSP] not read.** Their equation numbers are not settled. Code comments cite the spec labels (E1)…, never a paper equation number these specs do not settle.
3. **VWN RPA fit misses [VWN] Table 3** at r_s = 50 and 100 (up to 9.5 %) and C_RPA by 3e-4 to 6e-4. Not settled from the paper. The printed parameters are used; they match Libxc to 2.5e-15 in zk.
4. **VWN-variant sensitivity of B3LYP** was compared at restricted points only. It does not affect this plan, which implements 402 alone.
5. **The B93 text** came from a third-party scan, not compared with the publisher's version.
6. **Float32 B3LYP was not measured by room 1.** Task 5 measures it and fixes `_float32_max_order` from the measurement.
7. **Whether Libxc's B3LYP density-threshold setter reaches VWN and LYP** is not distinguished. PureXC's thresholds are per component, so no code depends on it.
8. **LYP near full polarization:** how Libxc's ζ threshold and ζ-based formulation enter is not settled. PureXC evaluates (E1) with (E3) exactly. LYP v2rhosigma β-ββ differs from the exact value by up to 1.3e-4 at |ζ| = 1 − 1e-6 (Libxc rounding).
9. **B88 v2sigma2 at x_σ ≲ 1e-12:** Libxc gives 0.625 of the exact limit, and B3LYP inherits it. PureXC follows the exact limit (spec).
10. **B3LYP v2rhosigma α-ββ and β-αα:** Libxc's B88 noise under LYP's value reached 6.9e-7 relative on the verifier's 320 points. The oracle grid is denser and was not checked.
11. **The 1e-6 floor against Libxc is the user's.** Items 8–10 are places where correct code may differ from Libxc by more than 1e-6. On the oracle grid, s = 0 points are "below" (`is_above` requires σ > σ_thr²) and the rows ζ = ±(1 − eps) are excluded known differences, so items 8 and 9 do not reach a gated point. Item 10 may. **Blocking for Task 6:** if any gated (A) entry fails where Libxc's own error against BigFloat exceeds 1e-6, stop and report the entries to the user. Do not exclude, re-label or loosen.
12. **Not re-run by room 1's verifiers:** the LYP σ_αβ clamp probe, the LYP low-density underflow values, and the VWN-RPA rule-3 numbers other than the two v2rho2_ββ values. Tests that use these numbers take them from the spec as written.
13. **Corrected by room 1 and committed in Task 0:** `gga/gga_x_pbe.md` §7 said a channel below n_thr is "first raised to n_thr", which contradicted its rule 2 and PureXC's `pbe_x` (the channel contributes zero). `lda/lda_c_pw.md` §7 rule 3 said "1 − ζ = 2e-16 after rounding", the wording the VWN verifier found self-contradictory. The new VWN and B88 specs cite these rules, so Tasks 2 and 3 are not dispatched before Task 0 commits the corrected text. Only the spec text changes; the code is unaffected.

## Global Constraints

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

## Conventions fixed by this plan

- **New public names.**
  - Exported: `lda_c_vwn`, `lda_c_vwn_rpa`, `b88_x`, `lyp_c`, `b3lyp`, `exx_fraction`.
  - `public`: `VWNCorrelation`, `VWNRPACorrelation`, `B88Exchange`, `LYPCorrelation`.
  - In PureTaylor: export `fast_atan`; `atan(::Taylor)` is a Base method; `compose` becomes `public`.
- **Parameter number types.** `B88Exchange{T,V}` and `LYPCorrelation{T,V}` follow `PBEExchange{T,V}`: their parameters may be `Taylor` numbers (parameter gradients through `energy_density`), and their thresholds are in the value type V. The VWN types refuse a `Taylor` number type, as `PW92Correlation` does.
- **GGA density limit per functional.** `_gga_density_max(f, R, Val(K))` is the n_max of the GGA functional `f`; its fallback is the family value `_gga_density_max(R, Val(K))` (2^381 in Float64, 2^45 in Float32). `_check_gga_density_max` and each `_inputs_ok` of a GGA use the per-functional method. A functional whose measured n_max is below the family value adds its own method.
- **Mixed-family XC.**
  - `family(xc)` is `:gga` when any term is a GGA, `:lda` otherwise.
  - A GGA-family XC takes (ρ, σ). An LDA term in it, including an LDA-family XC term, is checked and evaluated at ρ alone. Its outputs fill every field that has no σ derivative, and every field with b ≥ 1 σ-derivatives is an exact zero of the field's shape.
  - An LDA-family XC keeps its current signature (ρ only).
- **XC number type.**
  - The number type of `XC` is the promotion over the terms' number types.
  - A plain (non-`Taylor`) weight or `exx` is converted to that number type at construction, so a Float32 XC with Float64 literal weights stays `XC{Float32}`.
  - A `Taylor` weight or `exx` joins the promotion, so it makes `XC{<:Taylor}`.
  - `_has_taylor(xc)` is true when a term, a weight or `exx` is a `Taylor`. `_with_number_type(xc, S)` carries the weights and `exx` with the terms.
- **Exact exchange.**
  - `XC` stores its own exact-exchange fraction `exx` (default 0).
  - `exx_fraction(xc) = xc.exx + Σᵢ wᵢ·exx_fraction(fᵢ)`, and the generic fallback `exx_fraction(::AbstractFunctional{T}) = zero(T)` covers every non-composite functional. `exx_fraction` is not an entry of the functional contract in `contracts.jl`.
  - No output field includes exact exchange (B3LYP spec (E5)).

## Review Focus

1. **B88 at σ = 0 and at the σ floor** (restricted and polarized, also inside B3LYP): every output at every order is finite. v2sigma2 at σ = σ_thr² equals (E3)'s (restricted) or (E4)'s channel (polarized) v2sigma2 at σ_thr², evaluated independently in 2000-bit BigFloat, within (b). At n ≥ 1e-6 (restricted) or n_σ ≥ 1e-6 (per channel) that value is also checked against the closed-form limit 4γβ²n⁻⁴ restricted and 2γβ²n_σ⁻⁴ per channel; at lower density the floor value differs from the limit (−4.5e-2 relative at n = 3e-15), so the limit is not the oracle there. It is not Libxc's 0.625 of the limit.
2. **LYP at low density**, where c·n^(−1/3) leaves `fast_exp`'s domain (|v| ≤ 700 in Float64, i.e. n below about 4.7e-11; |v| ≤ 85 in Float32, i.e. n below about 2.6e-8). Valid inputs reach n_thr = 1e-14. Outputs are finite and equal the exact value within the bound, or are 0 where the exact value is below floatmin(T). The argument passed to `fast_exp` is never outside its domain.
3. **B3LYP between the component thresholds:** restricted n = 5e-15, σ = 0 gives zk = −1.758553890019077e-5 (LYP cut off), and n = 1.5e-15 gives −5.049046235088316e-6 (only VWN left). Tolerance (a) 1e-6, the floor.
4. **`b3lyp(Float32)` with Float32 inputs** is `XC{Float32}` and stays Float32 up to its measured `_float32_max_order`. On the Float32 band points 1e-12 to 1e-11 it has no NaN: a sum of terms beyond floatmax with opposite signs is formed in Float64, as for `pbe(Float32)`.
5. **VWN at large r_s** (n from 1e-15 to 1e-10): G is formed without the cancellation of ln x² − ln X(x). It agrees with BigFloat within (b) at orders 0–3.

Each line has its pinning test in the owning task (Tasks 3, 4, 5, 5 and 2).

---

### Task 0: Commit the room-1 specs and the implementer prompt

**Files:** `PureXC/specs/lda/lda_c_vwn.md`, `PureXC/specs/lda/lda_c_vwn_rpa.md`, `PureXC/specs/gga/gga_x_b88.md`, `PureXC/specs/gga/gga_c_lyp.md`, `PureXC/specs/hyb/hyb_gga_xc_b3lyp.md` (untracked, approved by the final review); `PureXC/specs/gga/gga_x_pbe.md` and `PureXC/specs/lda/lda_c_pw.md` (§7 corrected by room 1, open item 13); `PureXC/specs/prompts/implementer.md`.

- [ ] **Step 1:** The coordinator confirms that the five new files and the two corrected §7 texts are the reviewed versions, with no Libxc code, code structure or local paths in them.
- [ ] **Step 2:** The coordinator confirms that `implementer.md` states the Float32 rule this plan uses, as a present-tense fact: a Float32 functional given Float32 inputs evaluates in Float32 up to its `_float32_max_order`, and above it evaluates in Float64 and rounds each output once.
- [ ] **Step 3: Commit** `Add room-1 specs for VWN, B88, LYP and B3LYP`. The body names the five functionals, the open items 1–3, the two corrected §7 rules of `gga_x_pbe.md` and `lda_c_pw.md`, and the corrected Float32 rule of the implementer prompt.

### Task 1: PureTaylor: `atan` and a public `compose`

**Files:**
- Modify: `PureTaylor/src/fast.jl`, `PureTaylor/src/univariate.jl`, `PureTaylor/src/PureTaylor.jl`, `PureTaylor/Project.toml` (version).
- Modify: `[compat] PureTaylor` in `PureXC/Project.toml`, `PureXC/test/Project.toml`, `PureXC/test/libxc/Project.toml`, `PureXC/bench/Project.toml` and `PureXC/docs/Project.toml` (which has no entry today and gains one).
- Create: `PureTaylor/scripts/atan_coefficients.jl`.
- Test: `PureTaylor/test/fast_tests.jl`, `PureTaylor/test/fast_taylor_tests.jl`, PureTaylor's coverage rows and `mutations.toml`.

**Interfaces:**
- Produces:
  - `fast_atan(x::T) where {T <: Union{Float32, Float64}}`: branch-free, inlined, no calls. Domain: every finite x. Other `Real`s fall back to `Base.atan`, as the other kernels do.
  - `Base.atan(a::Taylor)` and `fast_atan(a::Taylor)`: the series of atan, with values from `Base.atan` and `fast_atan`.
  - `PureTaylor.compose(a, d::NTuple{K+1,T}, s::T)`, now `public`: Σₖ d[k+1]·(s·(a − value(a)))ᵏ, with `d` the normalized derivatives fᵏ(x)/k! at x = value(a).

- [ ] **Step 1: Failing tests.**
  - `fast_atan` joins the existing kernel items: "keep the precision of their argument", "fall back to Base", "compile to branch-free code without calls", "Float32 accuracy, exhaustive" (tag `:exhaustive`), and the sampled Float32 and Float64 items. Bound: ≤ 2.0 ulp against `atan(big(x))`, the bound the design states for the other kernels. The sampled items include points on both sides of each reduction boundary (|x| = tan(π/8) and |x| = 1).
  - `atan` and `fast_atan` on Taylor numbers agree with BigFloat derivatives at orders 0–10, at t ∈ {0, 1e-3, 0.0034, 0.058, 0.67, 1, 1.65, 6.3, 1e3}. These include Q/b of every VWN set. Bound (b), with c and N in the comment.
  - `compose` with `d` = (exp(x)/k!)ₖ equals `exp(a)` coefficient by coefficient (`==`, the same arithmetic).
- [ ] **Step 2: Generate the polynomial coefficients.** `PureTaylor/scripts/atan_coefficients.jl` is a Julia script that uses only Base and BigFloat (no package). It computes, in BigFloat, the minimax polynomial of atan on the reduced interval |t| ≤ tan(π/8) for Float64 and for Float32, prints the coefficients rounded to each type, and prints the polynomial's maximum error on the interval. The degree for each type is the smallest the script finds that meets the 2-ulp bound after the reductions' own rounding (Step 3). Its header states how to run it. The coefficients in `fast.jl` are the script's output, and their comment names the script and its printed maximum error.
- [ ] **Step 3: Implement.**
  - The series coefficients of atan at t₀ are d₀ = atan(t₀) and dₖ = q_{k−1}/k, with q the series of 1/(1 + t²):
    - q₀ = 1/(1 + t₀²);
    - q_j = −(2t₀·q_{j−1} + q_{j−2})/(1 + t₀²), with q₋₁ = 0.
  - The scalar kernel reduces in two steps, each selected with `ifelse`:
    - |x| > 1: atan(x) = sign(x)·π/2 − atan(1/x);
    - then, for a reduced argument u ∈ (tan(π/8), 1]: atan(u) = π/4 + atan((u − 1)/(u + 1)).
    - It then evaluates the polynomial of Step 2 on |t| ≤ tan(π/8). π/2 and π/4 are each split into a high and a low part rounded once from BigFloat, as `LN2_HI64`/`LN2_LO64` are.
  - Add the docstring of `compose` and move it to `public`.
- [ ] **Step 4: Version.** Bump PureTaylor's minor version (0.1.0 to 0.2.0) and set `[compat] PureTaylor = "0.2"` in every PureXC project listed under Files. Run `Pkg.resolve()` in each of those projects.
- [ ] **Step 5: Run** `julia --check-bounds=yes --project=PureTaylor -e 'using Pkg; Pkg.test()'`, then the PureTaylor exhaustive items with `PURETAYLOR_EXHAUSTIVE=1`. Expect all to pass, StrictMode gates included.
- [ ] **Step 6: Measure the cost** of `fast_atan` in ns per call, Float32 and Float64, against `Base.atan`, by the interleaved method of AGENTS.md, and record it in the commit body. The number decides nothing here; the speed gate of Task 7 decides whether VWN's three atan calls per point are affordable.
- [ ] **Step 7: Coverage and mutations.**
  - Add coverage rows (ratchet rule).
  - Add mutations for the recurrence's sign, its factor 2, the first reduction's π/2, the second reduction's π/4, the second reduction's boundary tan(π/8), and one polynomial coefficient. Each must be killed by its intended item.
- [ ] **Step 8: Commit** `Add atan to PureTaylor and make compose public`. The body lists the new public names for the PureBLAS handoff, the version bump, and the measured cost of Step 6.

### Task 2: VWN correlation (`lda_c_vwn`, `lda_c_vwn_rpa`)

Dispatched only after Task 0 (open item 13).

**Files:**
- Create: `PureXC/src/lda/zeta_lda.jl` (rules 1–3 and the (n, ζ) evaluation shared by PW92 and VWN), `PureXC/src/lda/vwn.jl`, `PureXC/test/vwn_tests.jl`, `PureXC/test/scans/point_float32_order.jl`, `PureXC/test/scans/lda_density_max.jl`.
- Modify: `PureXC/src/lda/pw92.jl` (its generic parts move to `zeta_lda.jl`; behavior unchanged), `PureXC/src/PureXC.jl` (includes, exports), `PureXC/test/mutation/mutations.toml` (update the `find` strings of moved PW92 code), `PureXC/test/scans/point_bounds.jl` (VWN bounds).

**Interfaces:**
- Consumes: `_raise`, `_with_value`, `_seitz_radius`, `_fz20_exact`, `default_thresholds`, `fast_atan` (Task 1).
- Produces:
  - `const _ZetaLDA = Union{PW92Correlation, VWNCorrelation, VWNRPACorrelation}`. `_cutoff`, `_seed_scales` and the polarized `_energy_density` are defined once on it.
  - `_eps_c(f, rs, ζ, εζ)`: ε_c of each type. PW92's is today's `_pw92_eps`, which keeps its name for `pbe_c`.
  - `_zeta_pow43(y, εζ)`: today's `_pw92_pow43`, renamed.
  - `VWNCorrelation{T}(sets::NTuple{3, NTuple{6,T}}, fz20::T, thresholds)` (sets P, F, α) with `lda_c_vwn(T = Float64)`.
  - `VWNRPACorrelation{T}(sets::NTuple{2, NTuple{6,T}}, thresholds)` (sets P_RPA, F_RPA) with `lda_c_vwn_rpa(T = Float64)`.
  - Each set is `(A, x₀, b, c, Q, b·x₀/X(x₀))`.
  - `_vwn_G(x, set)`: (E1) at x = r_s^(1/2).

- [ ] **Step 1: Failing tests** in `vwn_tests.jl`, from the specs alone.
  - **Reference values:** every row of both specs' section 9 tables, orders 0–1. Tolerance (a) 1e-6; the comment states the measured ≤ 2.1e-15. The polarized rows are the test that discriminates the ζ form of each functional: the alternative forms (with and without spin stiffness) differ there by 8.6e-4 to 3.4e-2 (`lda_c_vwn_rpa.md` (E4)), far above 1e-6.
  - **Constants** (`lda_c_vwn.md` §5, `lda_c_vwn_rpa.md` §5): each set's A, x₀, b, c with `==` against the decimal parsed as Float64. A of set α equals −1/(6π²) rounded once from BigFloat. f''(0) is `_fz20_exact(T)`. Q and X(x₀) agree with the spec's derived values (6.15199081975908, 4.730926909560113, 7.123108917818118, 0.0448998886412873, 1.171685277708993; 12.5549141492, 15.8687885, 12.99914055888256, 37.537128437796, 87.173106479036) to the digits printed.
  - **Fits against [VWN]:** G(set α) at r_s = 1, 2, 5 agrees with the "Fit" row of [VWN] Table 6, 79.4, 60.1, 38.0 mRy (×½ hartree), within 0.05 mRy, half the table's last printed digit. Kind (a): the table's printed resolution.
  - **Rule items:** every case of section 7 "Libxc behavior" of each spec, including:
    - the cut-offs at n = 0.999e-15 and 1.0e-15 with the stated zk and vrho;
    - restricted n from 1.001e-15 to 2.001e-15 gives distinct values (no per-channel raise applied to restricted input);
    - the raised polarized pairs (0.5…1.0)e-15, equal to restricted n = 2e-15, and the pair 0.4995e-15, which gives zeros;
    - bit-identical outputs through order 2 at (0.01, 0), (0.01, 0.5e-15) and (0.01, 1e-15), with the stated values, and (0.01, 1.5e-15) differing from them;
    - rule 3 at n_α = 1000: n_β = 1e-13 keeps the factor and 1e-14 replaces it. Check the stated v2rho2_ββ to 1e-6.
  - **The ζ form of `lda_c_vwn_rpa`:** at the five probe points of its (E4), the outputs agree within (b) with an independent BigFloat evaluation of (E4) (no spin stiffness) written in the test from the spec, not with BigFloat of the implementation.
  - **Review Focus 5:** BigFloat agreement at n ∈ {1e-15, 1e-13, 1e-10} at orders 0–3 (b).
  - **The usual items:** BigFloat agreement at orders 0–10 over the LDA sweep and uneven splits (`point_bound`, measured with `test/scans/point_bounds.jl` extended to VWN); fully polarized and zero-density points; result types; `@test_noalloc` at `Val(2)` in Float32 and Float64; refusal of a `Taylor` number type.
  - **The existing LDA and PBE suites** pass unchanged after the move to `zeta_lda.jl`.
- [ ] **Step 2: Implement** from the specs, citing (E1)–(E5).
  - In (E1), form ln[x²/X(x)] as −log1p((b·x + c)/x²) and ln[(x − x₀)²/X(x)] as log1p(((−2x₀ − b)·x + x₀² − c)/X(x)), so that neither is a difference of nearly equal logarithms at large x.
  - Q and b·x₀/X(x₀) of each set are computed in 256-bit BigFloat from the printed decimals (parsed, not via Float64), and rounded once at load to Float64 and to Float32 constants, as `_FZ20_EXACT_FLOAT64` and `_FZ20_EXACT_FLOAT32` are in `pw92.jl`, so that building the functional in Float32 or Float64 converts no BigFloat. Other types convert from the BigFloat value. Q² = 4c − b² loses 1.3e-11 relative in Float64 for set P_RPA (spec §5).
- [ ] **Step 3: Measure `_float32_max_order`** of each VWN type with `test/scans/point_float32_order.jl`: for each order K, whether every output in pure Float32 stays within its bound against BigFloat over the splits of `_lda_density_max`, by the method of `PW92Correlation`'s comment. The script has a header with its run and summary commands, in the form of `xc_float32_order.jl`. The measured value and its failing entry at the next order go in the comment next to each method.
- [ ] **Step 4: Measure the LDA density limit** for VWN with `test/scans/lda_density_max.jl`: whether `_lda_density_max` holds at every split of its docstring at orders 0–10. If it does, add VWN to the docstring. If it does not, give the LDA density limit a per-functional method, with VWN's measured exponents.
- [ ] **Step 5: Run** the PureXC suite. Expect all to pass.
- [ ] **Step 6: Commit** `Add VWN and VWN-RPA correlation`.

### Task 3: Becke 88 exchange (`b88_x`)

Dispatched only after Task 0 (open item 13).

**Files:**
- Create: `PureXC/src/gga/b88_x.jl`, `PureXC/test/blyp_tests.jl` (testmodule `BLYPReference`, shared with Task 4), `PureXC/test/scans/b88_h_switch.jl`, `PureXC/test/scans/gga_domain.jl`.
- Modify: `PureXC/src/gga/pbe_x.jl` (its two `_seed_scales` bodies become `_exchange_seed_scales`, used by both, and its density checks call the per-functional `_gga_density_max`; behavior unchanged), `PureXC/src/gga/pbe_c.jl` (its density checks call the per-functional method; behavior unchanged), `PureXC/src/validate.jl` (the per-functional `_gga_density_max`), `PureXC/src/PureXC.jl`, `PureXC/test/scans/point_float32_order.jl` (B88).

**Interfaces:**
- Consumes: `_pow43`, `_reduced_gradient2`, `_raise`, `compose` (Task 1), `fast_log1p`, `fast_sqrt`.
- Produces:
  - `B88Exchange{T,V}(β, γ, thresholds)` with `b88_x(T = Float64)` (β = 0.0042, γ = 6).
  - `_exchange_seed_scales(f, Val(K), ρ, σ)`.
  - `_b88_h(y)`: h(y) = asinh(√y)/√y for a `Real` or a `Taylor` y ≥ 0.
  - `_gga_density_max(f, R, Val(K))` (Conventions), with its family fallback.

- [ ] **Step 1: Failing tests** in `blyp_tests.jl`.
  - **Reference values:** every row of `gga_x_b88.md` §9, orders 0–1, (a) 1e-6. The last row's measured 1.2e-13 is stated in the comment.
  - **Rule items:**
    - every case of §7 "Libxc behavior" except the weak-channel and small-x Libxc differences, which are information only;
    - restricted cut-off for n ≤ 2e-15, and the stated values at 2.001e-15;
    - polarized zero below n_thr;
    - the β channel contributes zero at (0.01, 0), (0.01, 5e-16) and (0.01, 1e-15), with vrho_β == 0;
    - the σ floor at restricted n = 3e-15 and at polarized (0.01, 3e-15), with the stated values;
    - σ_αβ independence: identical outputs for σ_αβ ∈ {−1e-3, 0, 3e-4}, and vsigma_αβ and every σ_αβ second derivative `== 0`.
  - **Parameter roles** (spec §5 "ext-params"): `B88Exchange{Float64}(0.0042, 3, thr)` at n = 0.01, σ = 0.001 gives zk = −0.2924985105175144, and (0.0053, 6) gives −0.2583409071036814, both (a) 1e-6.
  - **Review Focus 1:**
    - at σ = σ_thr², restricted v2sigma2 equals (E3)'s v2sigma2 at σ_thr², evaluated independently in the test in 2000-bit BigFloat from the spec, (b), at n ∈ {3e-15, 1e-12, 1e-10, 1e-6, 1};
    - polarized v2sigma2 αα-αα and ββ-ββ equal (E4)'s channel v2sigma2 at the floor, evaluated the same way, at the same channel densities;
    - at n ≥ 1e-6 (restricted) and n_σ ≥ 1e-6 (per channel), those values also equal the closed-form limit 4γβ²n⁻⁴ and 2γβ²n_σ⁻⁴ within (b); the comment states that below about n = 1e-10 the floor value departs from the limit (−4.5e-2 relative at n = 3e-15);
    - every output at orders 0–10 is finite at σ = 0 and at σ = σ_thr².
  - **`_b88_h`:** agrees with `asinh(sqrt(big(y)))/sqrt(big(y))` and its BigFloat derivatives at orders 0–10 for y ∈ {1e-40, 1e-20, 1e-6, y_s/2, y_s, 2y_s, 0.3, 1, 5, 1e4, 1e30}, (b).
  - **Parameter gradient:** ∂e/∂β with β a `Taylor` variable equals a BigFloat central difference (step 1e-20, (c)).
  - **The usual items:** BigFloat agreement at orders 0–10 over the PBE sweep points and s² ∈ {0, 1, limit}; mixed ρ–σ partials; result types and promotion; `@test_noalloc` at `Val(2)`; domain-limit items, including the density limit through the per-functional method.
- [ ] **Step 2: Implement** from the spec.
  - Restricted: (E3). Polarized: (E4), channel by channel, with the per-channel rules of `pbe_x`.
  - Write the channel energy in y = x_σ² = σ_σσ/n_σ^(8/3), formed with `_reduced_gradient2`:
    e_σ = −n_σ^(4/3)·[C_x + β·y/(1 + γβ·y·h(y))],
    so that no series passes through √σ. The series of √σ at the floor has coefficients growing like (scale/σ)ᵏ.
  - `_b88_h` builds the normalized coefficients c_j of h at y₀ = value(y) and calls `compose(y, c, one)`. Both forms below are computed, and the result is selected with `ifelse` (no branch in the point loop):
    - **y₀ ≤ y_s:** from the Maclaurin series h(y) = Σₖ aₖ yᵏ, with aₖ = (−1)ᵏ(2k)!/(4ᵏ(k!)²(2k+1)): c_j = Σ_{k=j}^{j+M} aₖ·binomial(k, j)·y₀^(k−j). M is fixed at generation time from K.
    - **y₀ > y_s:** c₀ = log1p(t + y₀/(1 + √(1 + y₀)))/t with t = √y₀, and c₁ = ((1 + y₀)^(−1/2) − c₀)/(2y₀). Then the forward recurrence of h's equation 4y(1 + y)h'' + (6 + 8y)h' + h = 0:
      4y₀(1 + y₀)(j + 1)(j + 2)·c_{j+2} = −(j + 1)(4j(1 + 2y₀) + 6 + 8y₀)·c_{j+1} − (2j + 1)²·c_j.
      The equation was checked in 512-bit BigFloat to a residual of 1e-73 at y = 0.001, 0.3 and 5.
  - The GGA density limit becomes per functional (Conventions); `pbe_x` and `pbe_c` use the family fallback, unchanged.
- [ ] **Step 3: Measure y_s and M** with `test/scans/b88_h_switch.jl`, against BigFloat at orders 0–10: the forward recurrence loses accuracy as y₀ → 0 (division by 4y₀(1 + y₀)), and its growth has not been measured. The measured maxima go in a comment next to the constants, naming the script. If no y_s meets the bounds at every order, stop and report the measurement.
- [ ] **Step 4: Measure the domain limits** n_max and s²_max per order with `test/scans/gga_domain.jl` (largest power of two with every output within bound against BigFloat, as for `pbe_x`). s²_max goes in tables like `_PBE_X_S2_EXPONENT_FLOAT64`; n_max goes in a `_gga_density_max(::B88Exchange, …)` method only if it is below the family value. If n_max or s²_max is below the oracle grid's largest point (n = 1e3, s = 10), stop and report.
- [ ] **Step 5: Measure `_float32_max_order`** with `test/scans/point_float32_order.jl` extended to B88, and state it in the comment next to the method.
- [ ] **Step 6: Run** the suite. Expect all to pass, with the PBE items unchanged after the move to `_exchange_seed_scales` and the per-functional density limit.
- [ ] **Step 7: Commit** `Add Becke 88 exchange`.

### Task 4: LYP correlation (`lyp_c`)

**Files:**
- Create: `PureXC/src/gga/lyp_c.jl`.
- Modify: `PureXC/test/blyp_tests.jl`, `PureXC/src/PureXC.jl`, `PureXC/test/scans/gga_domain.jl` and `PureXC/test/scans/point_float32_order.jl` (LYP).

**Interfaces:**
- Consumes: `_raise`, `_with_value`, `fast_exp`, `fast_invcbrt`, the default GGA `_seed_scales`, `_gga_density_max(f, R, Val(K))` (Task 3).
- Produces: `LYPCorrelation{T,V}(a, b, c, d, thresholds)` with `lyp_c(T = Float64)` (a = 0.04918, b = 0.132, c = 0.2533, d = 0.349).

- [ ] **Step 1: Failing tests.**
  - **Reference values:** every row of `gga_c_lyp.md` §9, orders 0–1, (a) 1e-6. Include the positive zk at n = 0.01, σ = 0.001.
  - **Constants:**
    - C_F = (3/10)(3π²)^(2/3), rounded once from BigFloat, agrees with 2.871234000188191815942… to the digits printed, and 2^(11/3)·C_F with 36.46239897876477;
    - a, b, c, d `==` their decimals.
  - **(E4) against (E1):** restricted (E4) and polarized (E1) at n_α = n_β = n/2, σ_αα = σ_αβ = σ_ββ = σ/4 agree within (b) in Float64 at orders 0–3. The polarized derivatives are mapped to the restricted ones by ∂/∂n = ½(∂/∂n_α + ∂/∂n_β) and ∂/∂σ = ¼(∂/∂σ_αα + ∂/∂σ_αβ + ∂/∂σ_ββ), applied once per derivative order (a mixed partial of order (p, q) in (n, σ) is the sum over the polarized partials with weights (½)ᵖ(¼)^q).
  - **Affinity in σ:** v2sigma2 and every higher pure or mixed derivative of order ≥ 2 in the σ variables are `== 0` (e is affine in σ by construction), restricted and polarized, at orders 2–4.
  - **Rule items** (§7 "Libxc behavior"):
    - n = 0.999e-14 gives zeros;
    - n = 1.0e-14 gives the stated zk and vrho;
    - 1.999e-14, 2.0e-14 and 2.001e-14 are distinct;
    - polarized (0.4995e-14)×2 gives zeros, and (0.5…0.9995e-14)×2 equal restricted n = 2e-14;
    - bit-identical outputs through order 2 at (0.01, 0), (0.01, 5e-15) and (0.01, 1e-14), with the stated values;
    - rule 3: outputs at σ ∈ {0, 0.5, 1, 1.5, 2}×σ_thr² are bit-identical at n = 1e-12.
  - **Fully polarized point (E3):** at n_β = 0 with the raised channel, every output at orders 0–4 is finite. At n_α = 1e3, n_β = 1e-14, σ_αα = 1, the result is within (b) of the BigFloat (E1), −4.130879321184712e-18. It is not Libxc's value (open item 8).
  - **Review Focus 2:**
    - Float64 restricted at n ∈ {1e-14, 3e-11, 5e-11, 1e-10} and Float32 at n ∈ {1e-10, 1e-8, 2.6e-8, 1e-7}: every output is finite;
    - each equals the BigFloat value within the bound of its type, or is 0 where |BigFloat| < floatmin(T);
    - the spec's Libxc vsigma 4.5e-99 at n = 1e-9 (σ = 1e-20) is reproduced to 1e-6.
  - **Parameter gradients:** with each of b, c and d in turn a `Taylor` variable, ∂e/∂b, ∂e/∂c and ∂e/∂d equal a BigFloat central difference of (E1) (restricted and polarized, at n = 0.01, σ = 1e-3 and at n = 1, σ = 0.5; (c), step and margin in the comment). ∂e/∂a equals e/a within (b) (e is linear in a).
  - **The usual items:** BigFloat agreement at orders 0–10; result types; `@test_noalloc` at `Val(2)`; domain-limit items, including the density limit through the per-functional method.
- [ ] **Step 2: Implement** from the spec, citing (E1)–(E4).
  - Polarized: (E1), with the last three brace terms in the right-hand form of (E3).
  - Restricted: the second form of (E4).
  - Neither form computes a product of total degree 14/3 in the densities: not n^(14/3) of (E4)'s first form, and not n_α·n_β·n_σ^(8/3) of (E1)'s first brace term as a product before ω's n^(−11/3) is applied. Such a product overflows Float32 near n = 1e8 (restricted) and 1.6e8 (polarized), below the family's Float32 n_max of 2^45. The factor ω is combined with the density powers it multiplies, as (E4)'s second form does.
  - Rule 2: the value is the caller's n times ε at the raised channels, as `gga_c_pbe` does.
  - `fast_exp` is called only on an argument inside its domain. Where −c·n^(−1/3) is below the domain, the exponential factor is formed so that every output is the exact value rounded, or 0 where that is below floatmin(T). For example, the exponential is combined with the power of n it multiplies wherever the product is representable and the factor alone is not. If no form meets Review Focus 2, stop and report.
- [ ] **Step 3: Measure the domain limits** n_max and s²_max per order, restricted and polarized, with `test/scans/gga_domain.jl` extended to LYP, as in Task 3 Step 4. n_max goes in a `_gga_density_max(::LYPCorrelation, …)` method only if it is below the family value. If a limit falls below the oracle grid, stop and report.
- [ ] **Step 4: Measure `_float32_max_order`** with `test/scans/point_float32_order.jl` extended to LYP, and state it in the comment next to the method.
- [ ] **Step 5: Run** the suite. Expect all to pass.
- [ ] **Step 6: Commit** `Add LYP correlation`.

### Task 5: Mixed-family XC, exact exchange and B3LYP

**Files:**
- Modify: `PureXC/src/composite.jl`, `PureXC/src/PureXC.jl`, `PureXC/test/array_tests.jl` (the one-family test), `PureXC/test/scans/xc_float32_order.jl`.
- Create: `PureXC/test/hybrid_tests.jl`.

**Interfaces:**
- Consumes: Tasks 2–4; `_term_sum`, `_weighted`, `_evaluate_unrounded`.
- Produces:
  - `XC(terms; exx = 0)`. Its number type, the conversion of plain weights and `exx`, `_has_taylor` and `_with_number_type` follow Conventions ("XC number type"). A mixed-family XC is allowed. Its `family` and evaluation follow Conventions.
  - `_lda_in_gga(Val(K), Val(nρ), r)`: a generated function that maps an LDA term's outputs into the GGA field layout, with zero σ fields.
  - `exx_fraction(f)`, with the generic fallback of Conventions.
  - `b3lyp(T = Float64; a0 = 0.2, ax = 0.72, ac = 0.81)`: the XC of `lda_x`, `b88_x`, `lda_c_vwn_rpa` and `lyp_c` in T, with weights 1 − a0 − ax, ax, 1 − ac and ac and exx = a0. The weights and exx are computed in S = promote_type(T, typeof(a0), typeof(ax), typeof(ac)) (spec §6, fact 3), then pass to `XC`, which converts them to T when they are plain numbers. In Float64 the first and third weights are 0.08000000000000007 and 0.18999999999999995, Libxc's reported weights.

- [ ] **Step 1: Failing tests** in `hybrid_tests.jl`, and the change in `array_tests.jl`.
  - **Reference values:** every row of `hyb_gga_xc_b3lyp.md` §9, orders 0–1, (a) 1e-6.
  - **Identity (E4):** `b3lyp()` outputs equal the weighted sum of the four component calls at orders 0–3. Restricted and polarized, at the reference inputs, at a fully polarized point and at each Review Focus 3 point. Bound (b), relative to Σᵢ|wᵢ·rᵢ| (the sum of the absolute weighted component outputs), not to the result: one rounding per term. The spec measures cancellation of about 2000× (v2rho2_αα = 3.15 against Σᵢ|wᵢ·rᵢ| = 6.6e3).
  - **Review Focus 3:** the two stated zk values, (a) 1e-6.
  - **Mixed layout:**
    - `keys(xc_derivatives(b3lyp(), Val(3), ρ, σ)) == keys(xc_derivatives(b88_x(), Val(3), ρ, σ))`;
    - an XC of `lda_x` alone with weight 1 inside a GGA sum has every σ field `== 0`;
    - an LDA-family XC, `XC(((1, lda_x()), (1, lda_c_pw())))`, nested as a term of a GGA XC with `pbe_c()`: its outputs equal the sum of `lda_x`, `lda_c_pw` and `pbe_c` within (b), and its σ fields equal those of `pbe_c` alone;
    - `family(XC(((1, lda_x()), (1, lda_c_pw()))))` is `:lda`, and that XC accepts ρ alone.
  - **Acceptance of mixed families** (in `array_tests.jl`, in place of the `@test_throws "share one family"` test of "pbe equals the sum of its terms"): `XC(((1, lda_x()), (1, pbe_c())))` is accepted, its `family` is `:gga`, and its outputs equal the sum of the two terms within (b).
  - **XC number type:**
    - `XC(((0.5, lda_x(Float32)), (0.5, pbe_c(Float32))))` (Float64 literal weights) is `XC{Float32}`, and its weights are Float32;
    - `b3lyp(Float32)` is `XC{Float32}`, and `exx_fraction(b3lyp(Float32))` is a Float32 equal to `0.2f0`;
    - an XC with a `Taylor` weight is `XC{<:Taylor}`, `_has_taylor` is true for it, and `xc_derivatives` refuses it with the existing `"xc: "` message (not a `MethodError`);
    - `_with_number_type(b3lyp(), Float32)` keeps exx and the weights, converted.
  - **Exact exchange:**
    - `exx_fraction(b3lyp()) == 0.2`, and `exx_fraction(pbe()) == 0`;
    - `exx_fraction(XC(((0.5, b3lyp()),); exx = 0.1)) == 0.2` (exact in Float64: 0.1 + 0.5·0.2);
    - `b3lyp(; a0 = 0.25, ax = 0.5, ac = 0.7)` has weights (0.25, 0.5, 0.30000000000000004, 0.7) `==` and exx 0.25, and its outputs equal the weighted component sum at n = 0.01, σ = 1e-3; n = 1, σ = 0.5; and n = 0.3, σ = 0.07 (spec §5).
  - **Fraction gradient:** with a0 a `Taylor` variable, `energy_density(b3lyp(; a0), ρ, σ)` has ∂e/∂a0 `== -energy_density(lda_x(), ρ)`, and `exx_fraction` returns the same `Taylor` a0. `xc_derivatives` refuses with the existing `"xc: "` message.
  - **Errors:** an input that any term rejects throws, for example ρ beyond LYP's n_max and σ < 0.
  - **Review Focus 4:**
    - `b3lyp(Float32)` with Float32 inputs is `@inferred` Float32 at K ≤ its `_float32_max_order`;
    - at the band points 1e-12 to 1e-11 of the Libxc runner, no output at orders 0–3 is NaN, and an infinity occurs only where |BigFloat| > floatmax(Float32).
  - **The usual items:** `@test_noalloc` of `xc_derivatives(b3lyp(T), Val(2), …)` and of `xc_evaluate!` for T ∈ (Float32, Float64). The array-layer items (OffsetArray, view, dense path) come from `ArrayFixtures.functionals(T)` (Task 8).
- [ ] **Step 2: Implement.**
  - Relax the one-family check in `XC`'s inner constructor to the rule of Conventions.
  - Add the `exx` field and keyword, and the number-type rule of Conventions in the outer constructor; extend `_has_taylor(::XC)` and `_with_number_type(::XC, S)` to the weights and `exx`.
  - Add the `_check_inputs`, `_inputs_ok` and `_term_outputs` methods for an LDA term given (ρ, σ).
  - Add `exx_fraction` with its generic fallback on `AbstractFunctional`.
  - Update the `XC` docstring.
- [ ] **Step 3: Measure** `_float32_max_order` for `b3lyp(Float32)` with `test/scans/xc_float32_order.jl`, extended to it. Use the measured value whatever it is: if it is 1, the generic `XC` method covers b3lyp and its comment adds b3lyp's measurement; otherwise add a method for b3lyp's XC type with the measured value and its measurement in the comment.
- [ ] **Step 4: Run** the suite. Then **commit** `Add mixed-family sums, exact exchange and B3LYP`.

### Task 6: Oracle comparison against Libxc

**Files:**
- Modify: `PureXC/test/libxc/runtests.jl` (the `FUNCTIONALS`, `C_B`, `C_32` and `KNOWN_COUNT` tables and the header comment), `.github/workflows/CI.yml` (`timeout-minutes: 360` stated on the `purexc-libxc` job, GitHub's default made explicit).
- `grid.jl` changes only if a new family needs it; none is expected.

**Interfaces:**
- Consumes: `Libxc.Functional(id; n_spin)` and `Libxc.evaluate` only.
- New rows: `("lda_c_vwn", lda_c_vwn, (:lda_c_vwn,))`, `("lda_c_vwn_rpa", lda_c_vwn_rpa, (:lda_c_vwn_rpa,))`, `("b88_x", b88_x, (:gga_x_b88,))`, `("lyp_c", lyp_c, (:gga_c_lyp,))`, `("b3lyp", b3lyp, (:hyb_gga_xc_b3lyp,))`. B3LYP is compared with Libxc's single functional 402, not with a sum of components. Libxc reports its family as `hyb_gga`; it is evaluated with the GGA inputs.

- [ ] **Step 1:** Add the rows. `thresholds_of(b3lyp())` gives the four components' thresholds, so a point is above only when it is above for every component.
- [ ] **Step 2: Run** `julia --check-bounds=yes --project=PureXC/test/libxc PureXC/test/libxc/runtests.jl` and record each new maximum. Every existing item and every new item passes:
  - (A) 1e-6 against Libxc at orders 0–2;
  - (B) `C_B` against BigFloat;
  - orders 3 and 4 within 1e-6 of BigFloat;
  - Richardson at order 3 within 1e-3;
  - Float32 within `C_32`, with no non-finite output except permitted infinities, on the grid and the band points.
  - Each `KNOWN_COUNT` is the count of the ζ = ±(1 − eps) rows, as now.
  - **Stop condition (open item 11):** if an (A) entry fails where Libxc's own error against BigFloat exceeds 1e-6, stop and report every such entry (functional, point, field, component, both errors) to the coordinator for the user. Do not change the grid, the population labels or the tolerance.
- [ ] **Step 3: Cause of each large maximum** (Global Constraints, "Cause first"). For each new `C_B` or `C_32` maximum above the existing range, measure the worst entry's BigFloat condition number Σᵢ|xᵢ·∂out/∂xᵢ|/|out| and state it in the comment next to the table. If conditioning does not explain the error, stop and report the entry (functional, spin, point, field, order, error, condition number) for a ruling.
- [ ] **Step 4: Fix the bounds.** Each new `C_B` and `C_32` constant is about 10 times its measured maximum, stated in the comment (kind (c)).
- [ ] **Step 5: Runtime against the job limit.** Measure the wall time of the full Libxc suite with the new rows, and of the suite without them, in the same session. Project the CI time as the last CI run's time of the `purexc-libxc` job times the ratio of the two local times. If the projection is not below 360 minutes, stop and report the measurements; do not drop grid points or orders.
- [ ] **Step 6: Commit** `Compare VWN, B88, LYP and B3LYP with Libxc`. The commit body gives the counts, the maxima, the condition numbers of Step 3 and the runtime projection of Step 5. After the push, the job's measured CI time is checked against the projection.

### Task 7: Speed gate

**Files:** `PureXC/bench/libxc_speed.jl` (`FUNCTIONALS` and the Libxc id table), `PureXC/bench/results/libxc_speed_mac.json`, `PureXC/docs/src/accuracy.md` (speed table).

- [ ] **Step 1:** Add the five cells, with b3lyp's Libxc arm as `:hyb_gga_xc_b3lyp` (one functional). Run the bench by hand on macOS with the method of AGENTS.md "Measured speed and memory". Rerun the existing cells in the same session, so the record is one interleaved run. The JSON record names the hardware class, not the machine.
- [ ] **Step 2: Gate.** Every Float64 cell has a minimum speed-up above 1.
  - A failing cell is profiled and optimized by measured steps (Global Constraints, "Speed").
  - If a cell still fails, stop and report it with its measurements.
- [ ] **Step 3: Commit** `Add VWN, B88, LYP and B3LYP to the speed comparison`. The commit body has the table (median [min, max] speed-up = Libxc/PureXC).

### Task 8: Gates: StrictMode, TrimCheck, juliac, contracts, array layer, coverage, mutations

**Files:** `PureXC/test/strict/workload.jl`, `PureXC/test/trim_tests.jl`, `PureXC/juliac/entry.jl`, `PureXC/test/juliac_tests.jl`, `PureXC/test/contract_tests.jl`, `PureXC/test/array_tests.jl`, `PureXC/test/coverage/thresholds.toml`, `PureXC/test/mutation/mutations.toml`, `.github/workflows/mutation.yml`.

- [ ] **Step 1: Workload, TrimCheck, contracts and the array layer.**
  - Add `lda_c_vwn`, `lda_c_vwn_rpa`, `b88_x`, `lyp_c` and `b3lyp` to the workload's `functionals(T)` and to TrimCheck's loop, in Float32 and Float64.
  - Add the same five to `ArrayFixtures.functionals(T)` in `array_tests.jl`, so the items "array layer equals the point calls", "array layer on OffsetArray and view inputs", the dense-path and allocation items, and "the input predicate agrees with the input checks" cover them.
  - Add a nested hybrid and a Taylor-fraction `energy_density` call to the workload.
  - Add the new types to "shipped functionals satisfy their contracts".
  - Run "StrictMode policy holds in PureXC". A finding that the scan reports and the proof does not: stop and report it, with no exemption.
- [ ] **Step 2: juliac.** `entry.jl` also evaluates `b3lyp()` with `xc_evaluate!` at order 2, restricted and polarized. The output must equal the untrimmed run bit for bit (`PUREXC_JULIAC_BUILD=1`).
- [ ] **Step 3: Coverage rows** for `src/lda/zeta_lda.jl`, `src/lda/vwn.jl`, `src/gga/b88_x.jl` and `src/gga/lyp_c.jl`, and re-measured rows for the files changed. Ratchet rule: a row below 1.00 says which lines keep it there.
- [ ] **Step 4: Mutations**, each killed by the item named in `expect`:
  - every constant of each new spec's §5 (x₀, b, c and A of each VWN set; A_α; β, γ; a, b, c, d and C_F);
  - each new threshold comparison (`<` against `≤`), and the σ floor's square for B88 (VWN has no σ threshold);
  - VWN's (E4) for each variant (spin stiffness present or absent);
  - the log1p forms of (E1);
  - the B88 y-form switch (y_s) and one recurrence coefficient;
  - LYP's (E3) form and the exponential's domain handling;
  - the B3LYP weights (1 − a0 − ax and 1 − ac) and `exx`;
  - the zero σ fields of an LDA term;
  - PureXC `libxc = true` entries where only the Libxc suite can kill them.
  - The LYP σ floor's square is an equivalent mutant and gets no entry. A comment in `mutations.toml`, next to the LYP entries, states the reason: at n = 1e-12, the smallest density of rule 3, e^(−cm) underflows, so the σ term is exactly 0 whatever the floor; at every other accepted point the floor changes e by at most |vsigma|·4.6e-38, below the rounding of e.
  - Recompute the PureXC shard count in `mutation.yml` so that each shard stays under the 360-minute job limit at the measured time per entry.
- [ ] **Step 5: Run** every gate with `--check-bounds=yes`: the main suite, `PUREXC_EXHAUSTIVE=1`, the Libxc suite, coverage `check.jl` and the mutation smoke check. Then **commit** `Gate VWN, B88, LYP and B3LYP`.

### Task 9: Documentation and repository rules

**Files:** `PureXC/docs/src/{index,api,outputs,thresholds,accuracy,process}.md`, `AGENTS.md`, `README.md`.

- [ ] **Step 1: Docs.**
  - The thresholds rule of each new functional.
  - Mixed-family sums and `exx_fraction`, with the statement that no output includes exact exchange.
  - The accuracy tables from Task 6 and the speed table from Task 7, each naming its source.
  - The five specs in the process page, with open items 1–3 stated there as facts about the specs.
  - Every new exported name has a docstring.
- [ ] **Step 2: AGENTS.md.**
  - The layout line: `src/lda/zeta_lda.jl` and composites of mixed families.
  - The gates line: `point_bound` of `vwn_tests.jl` and `blyp_tests.jl`.
  - The juliac line (b3lyp).
  - The speed line: Libxc evaluates `b3lyp` as one functional.
  - The PureTaylor public names, and `PureTaylor/scripts/atan_coefficients.jl` as the source of `fast_atan`'s coefficients.
- [ ] **Step 3: Build** the docs locally. Then **commit** `Document VWN, B88, LYP and B3LYP`.
