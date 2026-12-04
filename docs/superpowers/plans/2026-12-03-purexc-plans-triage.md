# Triage of the PureXC GGA-hybrids and meta-GGA plans (2026-12-03)

Read-only review before execution of `2026-12-03-purexc-gga-hybrids.md` (B3–B5) and
`2026-12-03-purexc-mgga-base.md` (B6–B8), and the final review of the room-1 specs they
implement. Nothing was run: no Julia, no Libxc, no rustxc. Every statement about code is from
reading `purexc-blyp` at ddcd174 and PureTaylor in the same checkout; every number that is my
own arithmetic says so. No Libxc or rustxc source was opened.

Severity: **B** blocks the task named; **A** amend the plan or spec before the task is
dispatched; **I** information.

Read: both plans (as they stood, including the "Speed by design" and replaced S5 lines added
during the review), the two coordinator rulings of 2026-12-03 and the user mandate that
replaces S5, S1–S6, the specs `gga_c_p86`, `gga_x_mpw91`, `b2plyp`, `dsd_pbep86`, `mpw2plyp`,
`mgga_x_tpss`, `mgga_c_tpss`, `mgga_x_scan`, `mgga_c_scan`, `zk-normalization`, and
`lda_c_pz` (sections 4–7 only; it is implemented by Task 2 of the GGA plan but was not in the
review list, so its sections 1–3, 8, 9 have had no final review). Of `mgga_c_scan.md` the
"Libxc behavior" bullets were skimmed, not read line by line.

---

## 1. Spec review

### 1.1 Findings that apply to several specs

- **A. No Float32 section in any meta-GGA spec.** `mgga_x_tpss`, `mgga_c_tpss`, `mgga_x_scan`,
  `mgga_c_scan` (and `lda_c_pz`) contain the word Float32 zero times; `gga_c_p86` and
  `gga_x_mpw91` each have a measured Float32 paragraph. The plan fills the gap with one
  sentence ("Float32 thresholds come from `default_thresholds`"). What is missing and matters:
  - SCAN rules 6, 7 and 9 use X_f = X_g = 200. `fast_exp` accepts |x| ≤ 85 in Float32
    (`_seed_exp_bound`, `driver.jl`), and exp(−q) is below floatmin(Float32) for q > 87.3, while
    the derivatives f·P_k(q) of orders ≥ 1 are not small there. The spec states no Float32 rule
    for 85 < q ≤ 200, and Review Focus 1 of the plan requires that `fast_exp` never leaves its
    domain. Room 1 has to state it (a Float32 band, or "orders ≥ 1 in Float64"), because the
    Float32 cells now gate speed.
  - The τ floor, the cap 8nτ and the σ floor in Float32 (σ floor = floatmin(Float32), cap
    ≥ 8e-35) are consistent by my arithmetic, but no spec says so and no Float32 output range
    is given (the P86 spec gives one for v2sigma2).
- **A. Reference tables without second-order values.** The four meta-GGA specs print
  zk; vrho; vsigma; vtau only. The "rel. diff" column says orders 0–2 were compared, but no
  v2 value is printed. The plan's "every row of §9, orders 0–2 restricted" (Task 4) therefore
  has no order-2 targets. Either room 1 adds the order-2 rows (as the GGA specs do) or the plan
  says orders 0–1.
- **I. Statements "read in Libxc's source".** `mgga_x_tpss` §7 (order of rules 3–4),
  `mgga_c_tpss` §7 (ε_ζ replacement in C, σ_αβ clamp, z cap, screening condition, the undamped C
  below 1e-12), `mgga_x_scan` §7 (cutoff at 2^−52), `gga_c_p86` §2 (an equation label),
  `lda_c_pz` §8. They are facts, not code, and AGENTS.md lets room 1 read source for gaps; the
  BLYP run forbade it. The plan's Task 0 Step 1 asks the coordinator to confirm "no Libxc code
  structure": the sentences about where Libxc switches C and how it forms its cutoff are the
  ones to judge. Room 2 does not need any of them to implement.
- **I. Specs cite files of the quantum_engine program** (`vxc.rs`, `config.rs`, …) in the three
  hybrid specs. The clean-room ruling says that program uses rustxc from 7e8013b on; confirm
  that room 1 read it at the pinned be9ed6b.

### 1.2 `gga/gga_c_p86.md`

- **A. Limits, "no rearrangement is needed" contradicts the per-entry rule and the plan.** The
  spec says exp(−Φ) may underflow because σ_tot·0 = 0 is the correct limit. That is true only
  where the exact term is below floatmin. Between Φ ≈ 708 and Φ ≈ 708 + ln P, with
  P = σ_tot·C/(d·n^{4/3}), exp(−Φ) is subnormal or zero while the term is normal, and the 1e-6
  per-entry rule fails; `fast_exp` is also outside its domain (|x| ≤ 700). The plan's Review
  Focus 3 decides the opposite of the spec (a combined exponential) without a spec change.
  Room 1 should replace the Limits sentence by the form to use.
- **A. Review Focus 3's example point does not exercise that form.** At n = 1e3, s ≈ 3e4 my
  arithmetic (not run) gives Φ ≈ 3.7·s ≈ 1.1e5, so the exact term is about 1e-48500 and the
  expected output is 0: the test is vacuous for the combined path. A point inside the window,
  by the same arithmetic: n = 1e3, s ≈ 193 (Φ ≈ 720, P ≈ 6e7, term ≈ 1e-305). Room 1 should
  give a measured point and its BigFloat values.
- **I.** The BigFloat v2rho2_ββ = 1.753978797021134e9 "at (0.01, 0)" stands in the bullet
  headed σ = (1e-2, 0, 0), but it belongs to σ = (1e-4, 0, 0): it differs from the PZ81 value
  1.753989596891958e9 by −1.08e4, as Libxc's two values do. The plan uses it at (1e-4, 0, 0),
  which is right; the spec wording should say so.
- **I.** Values at "the floor" (−1.9279811990561735e19, the rule-3 rows) are Libxc's, at
  Libxc's floor one ulp above PureXC's. v2sigma2 ∝ σ^{−1/2}, so the difference is about 1e-16;
  tests on them are kind (a), not `==`.
- **I.** [P86] and its erratum unread; the formula rests on two secondary sources and Libxc
  outputs. Acceptable for parity; stays an open provenance item.

### 1.3 `gga/gga_x_mpw91.md`

- **A. No large-p rule.** p^{d/2} = p^{1.86} overflows Float64 above p ≈ 2^550 and Float32
  above p ≈ 2^69 (my arithmetic), giving Inf/Inf in (E2a). The exchange family accepts s² up to
  2^1023 (`_pbe_x_s2_max`), and `_b88_h`'s first coefficient falls below the coefficient floor
  above y = 2^649 (comment at `b88_x.jl`, `_b88_large_y`; B88 has a separate large form for
  that reason). The spec covers large x only to s = 1e6. Under user decision 4 the answer is a
  form (divide numerator and denominator by p^{d/2}), not a lower limit; the spec should state
  it, or state the measured limit it intends.
- **I.** The v2sigma2 small-x disagreement with Libxc (cause "not settled") is correctly routed
  to BigFloat. The Float32 floor problem is resolved by D8.
- **I.** [AB98] unread; b, d rest on a footnote of [LM23] plus Libxc. c = 100·X_s² is shown to
  be required (1.6455 fails at 2.2e-5).

### 1.4 `hyb/hyb_gga_xc_b2plyp.md`, `hyb_gga_xc_dsd_pbep86.md`, `hyb_gga_xc_mpw2plyp.md`

- No defect that makes an implementation wrong. Weights, fractions, thresholds and
  cancellation ratios are consistent with each other and with the plan's test values
  (0.30000000000000004, 0.31999999999999995, 0.44999999999999996 checked against the spec
  text, not recomputed).
- **I.** mPW2PLYP's correlation (LYP) is the spec's decision; DSD default set B differs from the
  program's 0.68. Both are recorded as plan open items 2 and 3; the coordinator has ruled that
  QuantumEngine passes set A.
- **I.** DSD set C stays unnamed until [KM13] is read; the plan follows that.

### 1.5 `lda/lda_c_pz.md` (sections 4–7)

- **A. The branch at r_s = 1 is defined on a rounded r_s that the spec does not fix.** The spec
  reports Julia's `cbrt(3/(4πn))`; PureXC forms r_s as `cbrt(3/(4π))·fast_invcbrt(n)`
  (`_seitz_radius`), a third rounding. D7 settles it (PureXC's own r_s), and the test can only
  assert "whichever branch PureXC selects". That is acceptable, with one consequence: the
  mutation "≥ against >" is killable only if some test has r_s == 1.0 exactly; no input n is
  known to produce it. Test `_pz_eps(set, one(T))` directly.
- **I.** The ε_ζ band is checked only at the measured densities (plan open item 6).

### 1.6 `mgga/mgga_x_tpss.md`

- **A.** No order-2 reference values (1.1). No Float32 section (1.1).
- **A. The parameter domain is asserted, not shown.** x ≥ 0 is measured for the default
  constants only; the constructor will accept every (κ, μ, c, e, b) in the stated ranges
  (plan open item 2). Either the spec narrows the accepted domain to what was measured, or
  F_x = 1 + κx/(κ + x) has an untested pole for some accepted parameter set.
- **I.** Form 2 (the root as p·√(½(1 + (τ_unif/τ)²))) and the Libxc v2sigma2 table are clear and
  testable.

### 1.7 `mgga/mgga_c_tpss.md`

- **A. The switch ε_σ = ε_c^PBE has no rule for points within rounding of it.** The spec says
  such oracle points "are compared in value only"; the plan has no such item, and S2 rejects
  dropping an assertion. Decide now, as D7 does for PZ81: the BigFloat reference takes the
  branch PureXC's Float64 test selected, and derivative entries are compared on that branch.
- **A. Rule 8 against the 1e-6 Libxc gate.** The rule-8 difference is measured up to 2.6e-7
  (polarized vsigma, n = 3.2e-9) on a sparse grid; the spec itself says it grows at polarized
  low density. On the 131-point oracle grid it may pass 1e-6. D4 routes this through KNOWN,
  but KNOWN is defined as "Libxc's error against BigFloat exceeds 1e-6". Count rule-8 entries
  under their own label so that a PureXC error cannot hide among them.
- **A. The one-electron value −4.448142399537127e-16** is a cancellation residue (1 − z² is
  about 2e-14 at that point by my arithmetic, formed from n_r = 0.1 + 1e-15). A Float64
  evaluation cannot reach 1e-6 of it unless 1 − z is formed without that cancellation (for
  example 8nτ − σ_tot split by channel). The spec gives no such form; the plan lists the value
  as a test target without a bound kind. Room 1: give the form, or state the comparison scale
  (|ε_c^PBE|·eps count).
- **A.** No Float32 section; no order-2 values.
- **I.** `gga_c_pbe`'s evaluation (`_pbe_H`, its σ seed, its measured corner at n_thr = 1e-12)
  is reused at n_thr = 1e-15 and at single channels with ζ = 1. The spec says only the
  formulas are reused; the measured properties of the code do not carry over (see 2.2, Task 5).
- **I.** [TPSS-JCP] unread; open item (E7) 4.7e-5 unexplained, no item depends on it.

### 1.8 `mgga/mgga_x_scan.md`, `mgga/mgga_c_scan.md`

- **A.** Float32 form of the switching and tail rules (1.1).
- **A. Rule 7 of exchange (g_x tail) is "not checked" against PureTaylor's scaling** (plan open
  item 3). It is a rule with a mutation target (X_g); at 200 the discarded value is 1e-87, so
  only a helper-level test can see the cutoff (2.2, Task 6).
- **I.** `mgga_c_scan` rule 8 and the form of Libxc's ζ threshold are unchecked; G = 2.363 has
  no source beyond Libxc outputs (plan open item 4). χ_∞ is a literal by decision.
- **I.** The SCAN-c rule-2 value zk = −1.4151393375949401e-14 is proportional to u₋ formed from
  the channels, so it is well conditioned (my reading, not run).

### 1.9 `notes/zk-normalization.md`

- No defect. Libxc's e/(n_α + n_thr) is measured for three exchange functionals only; "other
  functionals were not checked" applies to all ten functionals of these plans. The grid's
  `is_above` keeps those points out of the 1e-6 comparison, so nothing depends on it.

---

## 2. Plan triage

### 2.0 Both plans

- **B. The speed text is not yet reflected in the tasks.** Both plans now carry "Speed by
  design" and the replaced S5, but the task steps still defer: GGA plan Speed line ("A slower
  cell is a stop for Task 8"), D7 ("chosen by measurement in Task 8"), Task 8 Step 2 ("profiled
  and changed one measured step at a time"), 36 Float64 cells only; meta-GGA plan Speed line
  ("a stop for Task 9, which owns every cell"), Task 9 title and Step 2, the dense array path
  left optional in Task 2. Section 4 lists the per-task replacement.
- **B. The bench cannot serve the tasks as written.** `bench/libxc_speed.jl` at ddcd174 is
  macOS-only (it reads `sysctl`), has no rustxc arm (no occurrence of "rustxc" in `bench/` or
  `test/`), gates Float64 cells only (its JSON says so), and takes a composite as Libxc ids
  without the sum. Every functional task now needs it. BLYP Task 7 may add the rustxc arm; I
  have not seen that work. Add a precondition step to the meta-GGA plan as the GGA plan's
  Task 0 Step 2 has, and make "bench runs on the x86 speed host, Float32 cells gate, rustxc
  arm reports missing functionals" a precursor (section 3).
- **A. Composite reference arm is defined two ways.** GGA D5: component calls "timed including
  the weighted sum". Meta-GGA D10: "the two ids summed, as `pbe()`". The existing `pbe` cell
  is two calls **without** the sum (bench header and AGENTS.md). One convention is needed for
  pbe, tpss, scan and the double hybrids. With-sum is what a Libxc user must do to get the
  same output; without-sum is the harder gate. This is a ruling for the coordinator or user.
- **A. rustxc coverage.** Only the meta-GGA plan (D8) says what happens when rustxc lacks a
  functional or order. Copy it to the GGA plan (ids 9, 132, 119 and the composite components).
- **A. Stops that S1–S6 or later rulings already settle (remove):**
  - "a limit below the oracle grid is a stop" (GGA Task 3 Step 3; meta-GGA Task 4 Step 3): S3
    and user decision 4 say fix the form. A stop remains only if the fix needs a spec change.
  - "Cause first … if conditioning does not explain it, stop" (both Global Constraints, GGA
    Task 6 Step 3): BLYP Task 6 stopped twice on this and both ended as S3 (regroup G, accurate
    h(p)). Replace by: find the evaluation error, fix the formula (S3), re-measure.
  - GGA Task 6 Step 2, "(A) fails where Libxc's own error exceeds 1e-6 … stop": settled by the
    Task 6 Q1 ruling and the KNOWN mechanism; report the counts.
  - Runtime projection ≥ 360 min is a stop (GGA Task 6 Step 4, meta-GGA Task 3 Step 3): pre-rule
    the split (one Libxc job per functional group; never fewer points or orders).
  - Meta-GGA Task 11 Step 2 and D11, "after the user's approval": the ruling says amend and
    report.
  - Meta-GGA Task 1, its row in the shared-files table, the "Order" line, D7's "Task 1" and the
    Dependencies sentence about Task 1's `[compat]`: dropped by the D7 ruling; still in the
    file. Task 0 Step 1 (Fable review) is this document.
- **A. Job memory.** The GGA plan has no memory cap; the meta-GGA plan states 12 GB. The BLYP
  ledger records about 30 GB per process for the VWN mutation run. S6 mutation steps inside
  tasks may not fit the cap. Put each task's `expect` items in small test files so a mutant is
  killed by a small item set, and state the cap in the GGA plan.
- **I. Julia 1.12.** The design lists 1.12 and 1.13; the plans say 1.13. Long generated
  straight-line Float32 code on the AVX-512 host under 1.12 has a known miscompile; run only
  1.13 there.

### 2.1 GGA-hybrids plan, per task

**Task 0.** Cherry-picking 3af482d brings the meta-GGA specs too; the meta-GGA plan commits
the same five files separately. Land the specs once on the base (section 3).

**Task 1 (PT2 fractions, b2plyp).**
- Interfaces exist: `XC`, `_xc_number`, `_join_weight`, `exx_fraction`, `b88_x`, `lyp_c`.
- A. `XC{T, TS, E}` gains a field. Not listed in the task: `_with_number_type`, `_widened`
  (both rebuild with `exx = xc.exx` and would drop pt2), `_has_taylor` (a `Taylor` pt2 must
  make the XC refuse `xc_derivatives`), the single-`Taylor`-type check, and the XC docstring.
  Only `_with_number_type` is tested; add `_widened` and the `Taylor` pt2 case.
- No Union: store pt2 as `NTuple{2, E}` converted like `exx`. `pt2_fractions` of a
  non-composite is `(zero(T), zero(T))`.
- A. The XC struct is on every composite's hot path. Under the mandate this task re-measures
  the existing `pbe` and `b3lyp` cells (A/B against the base) and the new b2plyp cells before
  it commits.
- I. `pt2_fractions(XC(((0.5, b2plyp()),); pt2 = (0.1, 0.2))) == (0.1 + 0.5·0.27, …)` is exact
  only if the code adds own + Σ in that order; say so in the task.

**Task 2 (PZ81).**
- Interfaces exist (`_ZetaLDA`, `_cutoff`, `_seed_scales`, `_zeta_parts`, `_zeta_pow43`,
  `_seitz_radius`). `pz81.jl` must be included before `zeta_lda.jl` (the union is a `const`).
- A. Vacuous mutation: branch "≥ against >" (1.5). Test the helper at r_s = 1.
- A. D7 decides the branch form in Task 8. Decide here: both forms computed and selected with
  `ifelse` (a branch on r_s in the point loop stops vectorization, the design's largest gain).
- I. The interface `PZ81Correlation{T}(U::NTuple{7,T}, P::NTuple{7,T}, thresholds)` constrains
  constructor arguments; the repository's other functionals may do the same, follow them.

**Task 3 (P86).**
- A. "As `pbe_c` does" is not an interface. `pbe_c` expands in its own (n, ζ, σ_tot), seeds σ at
  a t-scale with a raised-seed test, and `substitute`s into five variables; none of that is
  generic (`_pbe_c_energy_flagged`, `_pbe_c_mu_series`, `_pbe_c_sigma_seed` are PBE-specific).
  The task must name what P86 builds: its own σ_tot seed scale, `_default_seed_scales`,
  `_seeds_raised`/`_may_raise` if it raises a seed, `_gga_domain_ok` (the branch-free predicate
  the array layer needs; not in the Consumes list), and the composition.
- A. D4 gives P86 `Taylor` parameters, which `pbe_c` refuses. P86 then needs a plain-input
  path for `energy_density` beside the series path. Require one generic kernel for both, or
  the parameter-gradient path is a second, weakly tested formula.
- A. Inconsistent assertion: the rule-2 item asserts σ_αβ entries `==` 2× (S4); the next item
  allows "`==` where the code forms them from one σ_tot derivative, else (b)". S4 decides:
  `==`. That also fixes the evaluation form (section 4).
- A. `a + b = 0.004235` has no comparison kind; whether the Float64 sum equals the literal is
  not measured in the spec.
- A. Parameter gradients "(c)" against a BigFloat central difference: state the step and the
  bound's source, or use the BigFloat functional with a `Taylor` parameter as the oracle.
- A. Review Focus 3 point (1.2).
- Remove the Step 3 stop (2.0).

**Task 4 (mPW91).**
- Interfaces exist: `_b88_h` (same h(y), y = σ/n^{8/3}), `_reduced_gradient2`,
  `_exchange_seed_scales`, `_check_exchange_domain`, `_lda_x_cx`, `fast_expm1`, `power_series`.
  Missing from the list and required: `_exchange_s2_max(f, R, k)`, `_exchange_domain_ok`,
  `_gga_domain_ok`.
- A. Large p (1.3): Step 3 mentions underflow only. Add overflow of p^{d/2} and the
  `_b88_h` coefficient floor above y = 2^649, with S3 as the action.
- A. "Runs beside Tasks 2–3" cannot hold for the bench: two timing sessions on one machine
  disturb each other. Serialize the bench windows through the coordinator, or run the task
  after Task 3.
- I. D8 makes every Float32 order-2 cell of mpw91 a Float64 evaluation plus conversions; its
  Float32 margin is then the Float64 margin (section 4).

**Task 5 (dsd_pbep86, mpw2plyp).** No interface gap once Tasks 1, 3, 4 land. The "thresholds"
item is the identity (E3) again; keep one of the two. `DSD_PBEP86_SET_A` needs an export line
and a docstring.

**Task 6 (Libxc comparison).**
- A. `ROUTED` holds one field and one component set per (name, spin)
  (`runtests.jl:181`). The task routes six populations; that is a change of the table's type,
  in a file the meta-GGA plan also restructures.
- A. Step 1 re-routes entries of shipped functionals (B88, PBE weak channels, LYP near |ζ| = 1).
  That changes existing KNOWN and TIE counts outside this plan's functionals. Restrict the
  routing to the new rows; a composite inherits its components' treatment.
- A. Discovering a formula difference here is late (BLYP Task 6 had two fix rounds). Move each
  functional's Libxc row on a sample of the grid into its own task; Task 6 keeps the full
  grid, the bounds and the projection.
- Remove the Step 2, 3 and 4 stops (2.0).

**Task 7 (gates).** Shard count and the juliac expected output are recomputed again after the
merge with the other plan (section 3).

**Task 8 (speed).** Becomes a re-run of the whole gate on both machines. 72 cells, not 36
(Float32 gates). The JSON file name and its "gate" text change.

**Task 9 (docs).** No finding.

**Merge or split.** Keep 2 and 3 separate. Fold the Libxc row and bench cell of each functional
into Tasks 1–5. Add a precursor (section 3) for the harness changes.

### 2.2 Meta-GGA plan, per task

**D6 and Task 2 Step 2.**
- **B. The measurement does not measure the case it guards.** `ToyTau` is "restricted and
  polarized by exact spin scaling": per channel it is a 3-variable series. The 7-variable
  product (19448 coefficients at K = 10; the unrolled product table grows with the square) is
  reached only by a correlation that couples the channels. Add a coupled toy (a function of
  n, ζ, σ_tot and τ_α + τ_β) or measure the reduced form of section 4.
- **B. Output size.** Whatever the series, a polarized meta-GGA at K = 10 returns 19448
  entries (2 + 3 + 2 inputs); today's largest is 3003 (five inputs). `_outputs`, the `ifelse`
  over all entries and `_outputs_in` are generated per entry. Measure compile time and memory
  of the output layer alone, first, before any other Task 2 work.
- A. A Laplacian functional has nine polarized inputs (92378 entries at K = 10). `ToyLapl` is
  tested to order 4 only; say that order 10 with the Laplacian is not claimed by this plan.

**Task 2 (B6 core).**
- A. Too large for one task and one review: driver, validation, thresholds, array layer,
  composite, contracts, PerEntry. Split: (2a) point layer, thresholds, contracts, toys, the D6
  and inlining measurements; (2b) array layer with the dense path and the A/B of existing
  cells; (2c) XC family rules.
- **B. No speed check of existing cells.** The task changes `driver.jl`, `array.jl`,
  `validate.jl`, `thresholds.jl` and `composite.jl`, and D2 adds a field to `Thresholds`, which
  every LDA and GGA struct holds. The mandate forbids a change that slows a timed cell.
  Recorded margins are thin (Mac record at 532a2e4: pbe_x restricted order 2 Float64 1.05,
  polarized 1.09; lda_x restricted 1.43). Require an interleaved A/B of every existing cell
  against the base before the commit; if a cell drops, D2's alternative (`MGGAThresholds`) is
  the fix.
- **B. The dense path is optional in the plan** ("otherwise meta-GGA takes the generic loop").
  The checked polarized loads keep the loop scalar (comment in `array.jl`); every polarized
  meta-GGA cell would start behind. `xc_evaluate!` already takes `σ::Vararg{AbstractArray}`,
  so τ extends the dense path with a 3-argument `_inputs` and pointer load. Build it here.
- A. D2: `Thresholds{T}` already has a 5-argument inner constructor
  (`…, sigma_floor, ::Val{:unchecked}`). The new 5-argument form with τ dispatches apart from
  it, but `_thresholds_in` needs a 6-argument unchecked form; "no existing signature changes"
  is not exact.
- A. "Seeds: every `ToyTau` output … within its bound": no bound is defined for a toy. State
  it (rounding count × the PerEntry condition).
- A. `_tau_seed` seeds each τ_σ at its own scale. The correlations need vtau_α `==` vtau_β
  (Review Focus 5); that holds by construction only with one τ variable or one scale. Say so
  here, where the seed is designed.

**Task 3 (harness).** The step-1 test checks the layout map against Libxc's own numbers, which
is its purpose. D5 uses 21 log-spaced s values; the GGA grid has 41 (`GRID_S`). The ruling did
not mention the count; the plan elsewhere says "never fewer points". By my estimate (not
measured) the polarized grid is about 6 times the GGA one with larger BigFloat series; expect
the projection to exceed 360 minutes, and pre-rule the job split.

**Task 4 (TPSS exchange).**
- A. `mgga_rules.jl` is created here with the σ_αβ rescale that only Tasks 5 and 7 use and
  test. Move that part to Task 5.
- A. Order-2 reference rows do not exist (1.1).
- A. "dF_x/ds = 0 at s = 0.376 within 1e-3": an absolute tolerance on a zero with no stated
  scale. Test that the root of dF_x/ds on z = 1 rounds to 0.376 (kind (a), the paper's
  digits).
- A. "p → ∞ … (b) with the truncation stated": the next-order term is not in the spec. Cut the
  item (the per-entry sweep covers large p) or have room 1 give the coefficient.
- A. α_max is a new domain limit with a caller error; the spec defines none. Name the message
  and the predicate (`_mgga_domain_ok`).
- Remove the Step 3 stop.

**Task 5 (TPSS correlation).**
- **B. `_pbe_H` is not a formula, it is `pbe_c`'s evaluation.** It takes a `PBECorrelation`
  (stored logarithm, B ≥ 0 check), has a rule-4 split form, and its σ seed and raised order
  are measured at PBE's corner (n_thr = 1e-12, t²_max). TPSS calls it at n_thr = 1e-15 and at
  a single channel with φ = 2^{−1/3}. The interface line has no PBE field. State how
  `TPSSCorrelation` holds it and re-measure the seed corner at TPSS's thresholds in Step 3.
  Any line moved in `pbe_c.jl` re-runs its mutation entries (S6); 14 minutes each.
- A. The tie item ("at exact equality the bracket and its derivatives are `== 0`") and the
  mutation of the strict `<` need inputs with ε_c^PBE == ε_σ, which no physical point is known
  to give. Test the bracket helper with `Taylor` arguments of equal value.
- A. The switch within rounding (1.7), the one-electron value (1.7), the rule-8 label (1.7).
- A. Restricted: ε̃_α = ε̃_β; evaluate ε_σ once. ε_σ at ζ = 1 is PW92 set 1 alone (one fitting
  function, not three).
- No Union and no allocation is forced; the min bracket is an `ifelse`.

**Task 6 (SCAN exchange).**
- A. Mutations of X_f, X_g and the band ends change outputs by about 1e-87 relative; only
  tests on `_scan_f` and the g_x helper (`== 0` just inside, `!= 0` just outside) can kill
  them. Review Focus 1's ±1e-9 points do this for `_scan_f` if they are asserted on the helper.
- A. Float32 (1.1): `scan_switch.jl` cannot be written for Float32 from the spec.
- I. The test "at q = 200 every derivative below 6e-40" checks the spec's reason, not code;
  keep it in the scan script.

**Task 7 (SCAN correlation).** "The three σ seeded at one scale" is stated; the same is needed
for τ. `SCANCorrelation{T}(thresholds)` has no parameters while exchange has four; fine, say
that a `Taylor` type is refused and tested. Rule-7 replacement sites (four) are a good
mutation list.

**Task 8.** Move each functional's Libxc row into its task, as in the GGA plan. The composite
arm (2.0). `family(xc)` and the arity logic of `composite.jl` (`_check_arity`, `_inputs_ok`
test N == 1 or any GGA) are rewritten here and in the GGA plan's Task 1 file.

**Task 9.** Re-run only. **Task 10.** As GGA Task 7. **Task 11.** D11 without the wait.

---

## 3. Running the two plans in parallel

**They can run in parallel worktrees on two machines for the functional work, not for the
harness work.** New source files are disjoint (`lda/pz81.jl`, `gga/p86_c.jl`, `gga/mpw91_x.jl`
against `mgga/*`). The shared files:

| File | GGA plan | Meta-GGA plan | Conflict |
|---|---|---|---|
| `src/composite.jl` | pt2 field, constructors, `_with_number_type`, `_widened`, `_has_taylor`, three composites | `family`, arity and input rules for τ, mixed-family rejection, `tpss`, `scan` | semantic; the worst one |
| `test/libxc/runtests.jl`, `grid.jl` | weighted composite rows, ROUTED/KNOWN/C_B/C_32/TIE_COUNT | `layout` with four counts, `nvars`, `libxc_fields`, `is_above` with τ, six rows | semantic |
| `bench/libxc_speed.jl` | six functionals, weighted arms | meta-GGA inputs, six functionals | semantic |
| `bench/results/libxc_speed_mac.json` | rewritten whole | rewritten whole | cannot be merged; one run must cover both |
| `test/per_entry_tests.jl` | new sweeps | τ and l variables in `condition_in` | textual and semantic |
| `src/PureXC.jl` | includes, exports | family type, includes, exports | textual |
| `test/mutation/mutations.toml`, `coverage/thresholds.toml`, `strict/workload.jl`, `trim_tests.jl`, `contract_tests.jl`, `array_tests.jl` | append | append | textual |
| `juliac/entry.jl`, `juliac_tests.jl` | dsd_pbep86 | scan, tpss | textual; expected output regenerated |
| `.github/workflows/mutation.yml` | shard count | shard count | recompute after merge |
| `test/scans/point_bounds.jl`, `point_float32_order.jl`, `xc_float32_order.jl` | append | append | textual |
| `docs/src/*.md`, `AGENTS.md`, `README.md` | yes | yes | textual |
| `src/thresholds.jl`, `validate.jl`, `driver.jl`, `array.jl`, `contracts.jl`, `gga/pbe_c.jl`, `lda/pw92.jl` | read only | modified | none, but GGA cells must be re-timed after the merge |
| `PureXC/specs/**` | cherry-pick of 3af482d | five files of the same commit | none if identical; conflict once room 1 amends |

**Order.**

1. On the base, once, before either branch: the specs commit with the room-1 amendments of
   section 1; the bench precursor (runs on the x86 speed host, Float32 cells gate, rustxc arm
   with "not available", one composite convention); zero-exempt Task 1.
2. Both branches from that head. GGA Tasks 1–5 and meta-GGA Tasks 2, 4–7 proceed in parallel,
   each machine timing its own cells.
3. **Merge GGA-hybrids first.** It is shorter, additive, and changes no driver or array code.
   Before its harness tasks (6–8) start, the meta-GGA branch should have landed its Task 3
   layout change on its own branch only; the GGA rows are written in the old format.
4. The meta-GGA branch then rebases: `composite.jl` (keep pt2 through its family changes),
   the Libxc tables (port the GGA rows to the four-count layout), the bench, the appended
   files.
5. After the rebase the meta-GGA branch re-runs everything that is a function of the whole
   package: main suite, Libxc suite, juliac expected output, shard count, and the full speed
   gate including the GGA plan's cells on both machines, since its driver and array changes
   can move them. That run writes the one JSON record.

Two cautions. A cell above 1 on one machine can be below 1 on the other (different vector
width, different Libxc and rustxc builds); each functional task should time its cells on both
machines before it commits, which takes minutes, rather than learn it in the final gate. And
the Mac drifts run over run: only interleaved rounds count.

---

## 4. Speed

What the code shows today, relevant to the new functionals:

- `PureTaylor/src/loops.jl`: `_INLINE_MAX = 21`. Taylor operations are forced inline only up
  to 21 coefficients; above it the comment in `arith.jl` reports out-of-line calls "cost up to
  2.1 times at order 2 … and keep its loop from vectorizing". 21 is exactly five variables at
  order 2. A polarized meta-GGA at order 2 in its seven inputs has 36 coefficients, in six
  variables 28, in four 15. **A polarized meta-GGA correlation written in the input variables
  loses inlining and vectorization at order 2.** This is the meta-GGA plan's main designed-in
  risk and it is not mentioned in the plan.
- An `XC` evaluates each term through its own driver: its own seeds, its own unscaling
  (`derivatives`), its own output tuple and cutoff select, then `_weighted` and `_sum` as two
  passes, an LDA term expanded to the GGA layout with zeros, and `_inputs_ok` per term, which
  repeats the sign checks and the two square roots of the σ_αβ bound for every GGA term. That
  is where a per-point composite overhead comes from by reading; which part is the 15 ns is
  not measured by me.
- B88 is `_b88_h` (a log1p, two square roots, and for orders ≥ 1 both a centered polynomial
  and a recurrence computed and selected) plus n^{4/3}. mPW91 is that plus a power p^{1.86}
  (a logarithm and an exponential) plus an expm1, per channel: more work than the functional
  that is already 40 % of B3LYP's time.
- Recorded margins of cheap exchange are thin (2.2, Task 2), and rustxc is unmeasured.

**Rules for both plans (replace the late speed tasks).**

1. Each functional task opens with a written evaluation form: the list of elementary calls
   per point (cbrt, sqrt, log, exp), which are shared, the number of series variables and
   coefficients at order 2 in each spin case (it must be ≤ 21 or the task says how it stays
   inlined), and what is selected with `ifelse`. The reviewer checks the code against it.
2. Profile first, on a throwaway kernel of the formula in plain Float64 at orders 0–2, against
   the Libxc and rustxc cells, before the accuracy machinery is added. If the plain kernel is
   not above 1 with margin, stop there: nothing added later makes it faster.
3. The task's bench cells (both spins, orders 0–2, Float64 and Float32, both references) are in
   the task, measured interleaved before the commit, table in the commit body.
4. Every change to shared hot code (`composite.jl`, `driver.jl`, `array.jl`, `validate.jl`,
   `thresholds.jl`, PureTaylor) carries an A/B of all existing cells.
5. A Float32 cell above `_float32_max_order` is a Float64 evaluation plus conversions. Its
   margin is the Float64 margin, minus. `_float32_max_order(XC) = 0` puts every composite's
   order 1–2 Float32 cells there, and D8 does the same for mPW91 at order 2. State this per
   functional when the order is measured; a Float32 cell is then never better than its
   Float64 one.

**Composites (GGA Task 1 and meta-GGA Task 8, before any double hybrid is timed).**

- Validate once per point: signs, finiteness and the σ_αβ bound for the XC, then only each
  term's domain predicate.
- One pass for the weighted sum (accumulate w·r per entry) instead of scale then add; decide
  whether a fused multiply-add is allowed (it changes rounding; identity tests are (b), so it
  is permitted by the plan's own bounds).
- An LDA term in a GGA sum should add into the fields it has, not build a zero-filled GGA
  tuple.
- Measure what remains with a two-term XC of the same functional at weights (1, 0) against the
  functional alone: that isolates the composite layer and becomes its own gated number.
- This work belongs on the base (it also closes the open B3LYP cells of BLYP Task 7), not in
  either new plan; both plans depend on it.

**Per functional, the form to state first.**

| Task | Speed-first form | Risk |
|---|---|---|
| PZ81 | One `fast_cbrt(n)`; r_s, √r_s and ln r_s from it once, shared by the U and P sets; (E1) and (E2) both evaluated and selected by `ifelse`; restricted is a one-variable series | fixed overhead; Libxc's PZ is a few operations |
| P86 | The same cube root gives r_s, n^{4/3} and n^{7/6} = n·√(n^{1/3}); one √σ_tot, one exp. Polarized in (n_α, n_β, σ_tot), three variables, 10 coefficients at order 2; the five-input outputs filled by exact replication (factor 2 per σ_αβ index) rather than a five-variable `substitute`. This also gives the `==` relations of S4 | the combined exponential of Review Focus 3 must not sit in the common path |
| mPW91 | Reuse B88's h(y) and its coefficients unchanged; p^{d/2} and expm1(−cp) share ln p where possible (p^{d/2} = exp(1.86 ln p)); per channel two variables | highest of the GGA plan: strictly more work than B88. Profile the plain kernel against Libxc 119 and rustxc before anything else |
| b2plyp, mpw2plyp, dsd_pbep86 | the composite layer above; nothing functional-specific | inherit B88, mPW91, and the pbe_x margin of 1.05–1.09 |
| meta-GGA core | dense pointer path for τ from the start; reduced-variable outputs as a driver facility (below) | existing cells |
| TPSS exchange | per channel three variables (10 coefficients); α from τ − τ_W; the root of form 2 depends on (n, τ) only; one cbrt per channel | PBE-exchange-like margin |
| TPSS correlation | ε_σ at ζ = 1 from PW92 set 1 only; restricted evaluates ε_σ once; full PBE in (n, ζ, σ_tot); six intrinsic variables (28 coefficients): either the pieces stay in their own variable sets and are combined at the output, or `_INLINE_MAX` is raised with its compile-time cost measured | highest of the meta-GGA plan: three PBE evaluations per polarized point and no reduction below six variables |
| SCAN exchange | per channel three variables; four exponentials (f, two in y, g_x) and p^{−1/4} as two square roots; f and g_x cutoffs by `ifelse` on q | moderate |
| SCAN correlation | (n_α, n_β, σ_tot, τ_α + τ_β): four variables, 15 coefficients at order 2, 1001 at order 10 instead of 19448; outputs by exact replication, which also gives vtau_α `==` vtau_β and vsigma_αβ `==` 2·vsigma_αα | PW92 three fitting functions plus two H forms |

**Reduced-variable outputs.** For a functional that depends on the σ only through σ_tot, or on
τ only through τ_α + τ_β, the derivatives in the reduced variables determine every output entry
exactly (integer multiplicities). A generated output map from the reduced derivative tuple to
the full layout replaces the composition into the input variables. It keeps the order-2 series
under the inlining limit, removes most of D6's series cost (the 19448 output entries remain),
and makes the symmetry equalities exact by construction. It is a driver interface neither plan
has; I have not prototyped it. It should be designed in meta-GGA Task 2a and used by P86.

**Where the plans still rely on a late speed task** (to edit): GGA Speed line, D7, Task 8
Steps 1–2; meta-GGA Speed line, Task 2 Step 3 (dense path), Task 9 title and Steps 1–2,
"Task 9, which owns every cell"; both plans' bench tables appear only in the last tasks.

---

## 5. Questions that are the coordinator's or room 1's

1. Composite reference arm: with or without the sum, for pbe, tpss, scan and the double
   hybrids alike (2.0).
2. Room 1: Float32 rules for SCAN's cutoffs and a Float32 paragraph for the four meta-GGA
   specs; order-2 reference rows; the P86 large-Φ form and a point inside its window; the
   mPW91 large-p form; the TPSS-c 1 − z form at the one-electron point; a final review of
   `lda_c_pz.md` sections 1–3, 8, 9.
3. TPSS-c switch within rounding: reference follows PureXC's branch (recommended), or value
   only.
4. D2 stands only if the existing cells do not move; otherwise `MGGAThresholds`.
5. Whether `_INLINE_MAX` may be raised (a PureTaylor change with compile-time cost) if TPSS
   correlation cannot stay at 21 coefficients.
6. s grid of D5: 21 or the GGA grid's 41 values.
