# PureXC Meta-GGA τ Input and TPSS Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Roadmap steps B6 and B7 (`quantum-engine-julia/specs/PLAN.md`, Track B). B6: the kinetic-energy density τ as an input of PureXC's point layer, array layer (dense path included), composite layer, validation, Libxc comparison and speed bench. B7: `mgga_x_tpss` (Libxc 202), `mgga_c_tpss` (231) and the composite `tpss()`. Restricted and polarized, Float64 and Float32, derivatives of any order; Float64 entries within 1e-6 of their own exact value; the 36 new speed cells (three functionals × two spins × orders 0–2 × Float64 and Float32) meet the speed targets, and the 204 existing cells are unchanged.

**Architecture:** A third family `AbstractMGGA{T} <: AbstractFunctional{T}` whose functionals define `_energy_density(f, ρ, σ, τ)`, evaluated on `PureTaylor.Taylor` numbers by new three-input methods of the existing driver. The LDA and GGA methods keep their code: the τ threshold is a field of each meta-GGA struct, not of `Thresholds`, and every shared-file change adds methods rather than editing the existing ones, proved by masked native-code hashes of every existing cell. TPSS exchange evaluates each channel in its own three variables and merges them into the polarized layout (the `pbe_x` pattern); TPSS correlation evaluates its pieces in their own variable sets and combines them at the output, which keeps every series at or below PureTaylor's `_INLINE_MAX` of 21 coefficients.

**Tech Stack:** Julia 1.13; PureTaylor, StrictMode, TypeContracts (PureXC `[deps]`, unchanged); tests with TestItemRunner, StrictModeTest, TrimCheck, Aqua, ExplicitImports, OffsetArrays, ForwardDiff; Libxc.jl over Libxc 7.0.0 in `PureXC/test/libxc/` and `PureXC/bench/` only; the self-built Libxc 7.0.0 and rustxc reached through Libxc's public C signatures in `PureXC/bench/xclib.jl`.

**Specs:** `PureXC/specs/mgga/mgga_x_tpss.md`, `mgga_c_tpss.md` (both amended for Float32, order 2 and extreme inputs), `PureXC/specs/notes/zk-normalization.md`, and the specs they build on (`lda/lda_x.md`, `lda/lda_c_pw.md`, `lda/lda_c_pw_mod.md`, `gga/gga_x_pbe.md`, `gga/gga_c_pbe.md`). Design: `docs/superpowers/specs/2026-11-20-xc-functionals-design.md`, unchanged except where a decision below says otherwise. This plan replaces `docs/superpowers/plans/2026-12-03-purexc-mgga-base.md` for B6–B7; SCAN (B8) is deferred to a later plan.

**Base:** `main` at e07afe26. Each task works on a branch from the current `main`, is reviewed, and is pushed to `main` (no long-lived branch, no rebase task).

**Out of this plan:** SCAN, r2SCAN, revTPSS and the M06 family; the Laplacian (no input, field or output until a functional needs it); an LDA or GGA term inside a meta-GGA `XC` (rejected with a tested message); range separation, VV10, the KernelAbstractions extension, DftFunctionals.

## Decisions

Rows carried from the 2026-12-03 plan keep their number; "changed" marks a row the coordinator's rulings of 2026-12-12 replace.

| # | Question | Ruling | Task |
|---|---|---|---|
| D1 (changed) | Signature | `(ρ, σ, τ)`: restricted numbers; polarized `ρ = (ρα, ρβ)`, `σ = (σαα, σαβ, σββ)`, `τ = (τα, τβ)`. No Laplacian argument, field or output (Q2). `xc_derivatives(f::AbstractMGGA, k, ρ, σ)` throws `ArgumentError("xc: …")` naming the `(ρ, σ, τ)` form | 2 |
| D2 (changed) | Where τ_thr lives | A field `tau_threshold::T` of each meta-GGA struct, read through `_tau_threshold(f)`, converted by its `_with_number_type` and `_widened`. `Thresholds` and `default_thresholds` are unchanged, so every LDA and GGA cell stays hash-identical | 2, 5, 6 |
| D3 | σ_αβ after the cap (`mgga_c_tpss.md` rule 5) | PureXC's rescale by √(σ'αα/σαα)·√(σ'ββ/σββ), not Libxc's clamp; points where the cap acts with σ_αβ ≠ 0 are compared with BigFloat | 6 |
| D4 | `mgga_c_tpss.md` rule 8 (ε_σ at exact ζ = 1) | Kept; rule-8 entries of the Libxc rows are compared with BigFloat and counted under their own label `RULE8`, apart from `KNOWN` | 6, 7 |
| D5 (changed) | Oracle grid | ρ = `GRID_RHO`, s = `GRID_S` (ruled), ζ = `GRID_ZETA`; τ_σ = τ^W_σ + α·τ^unif_σ per channel, α ∈ {0.01, 0.1, 0.5, 0.9, 0.97, 0.99, 1, 1.005, 1.1, 2, 5, 10}. The cap (τ < τ^W) and α = 0 are rule items, not grid points. A point with any τ_σ raised by the τ floor is below threshold | 4 |
| D6 | Orders 0–10 for polarized TPSS correlation | Measured in Task 2 (output layer at K = 2…10, 19448 entries at K = 10 over seven inputs) and again in Task 6 (the functional). If an order cannot be compiled and run within the job-memory cap, **stop** and report the measured limit; never lower the order | 2, 6 |
| D8 | rustxc cells | A functional or order rustxc does not provide is reported "not available" and gates against Libxc only; every cell it provides gates. rustxc provides 202 and 231, both spins, orders 0–2, and stays a timing arm for the tpss cells (1.05× gate unchanged), although its outputs disagree with Libxc's on much of the meta-GGA grid (`test/scans/rustxc_mgga_disagreement.jl`): the bench self-check enforces Libxc against PureXC for tpss and records rustxc-against-Libxc disagreement counts per field for the tpss cells as a measured disagreement, not an error of either library, without failing on them. Which side is right is decided in Tasks 5–6 against BigFloat; rustxc's per-entry accuracy goes in the Task 7 commit body | 4–8 |
| D9 | Float32 cells | Every timed cell gates, Float32 included, against both references | 5–8 |
| D10 | Composite | `tpss()` = `XC(((1, tpss_x()), (1, tpss_c())))`; reference arm by the bench's composite convention (the faster of a native id, which Libxc lacks here, and the component calls with PureXC's Float64 weights including the sum); `"tpss"` joins `COMPOSITES` | 7 |
| D11 | Design doc "for meta-GGAs τ is raised to the von Weizsäcker bound" | The specs bind (they lower σ to 8nτ); Task 9 amends the sentence and reports it to the user | 9 |
| D12 | TPSS-c points within rounding of a switch | `mgga_c_tpss.md` section 7, "Limits" ("Points within rounding of a switch") binds: both switches are decided in the evaluation type, and the reference takes PureXC's branch | 6 |
| D14 | Dense array path for τ | Built, not optional: the dense loads extend to three inputs | 3 |
| Q1 | Polarized `tpss_c` at order 2 (6 intrinsic variables, 28 coefficients > `_INLINE_MAX` = 21) | (a) Evaluate the pieces in their own variable sets and combine them at the output. (b) Raising `_INLINE_MAX` is a fallback only after (a) is measured below target, and only with every cell's hash or A/B proof | 6 |
| Q2 | Laplacian | τ only; the Laplacian waits for the first functional that uses it | all |
| Q3 | A B7 cell below target, or slower than base | A stop. No partial ship: no cell, spin case, order or precision of a functional is held back, exempted or deferred | 5–8 |
| — | τ validity in the loop test | Folded into `_inputs_excess` (no separate pass) | 2 |

Rows D7 and D13 of the 2026-12-03 plan are dropped (D7 was already removed; D13's reduced-variable map and composite redesign were withdrawn and Q1 replaces it). Its open item 2 (TPSS-x parameter domain) is settled by the amended spec's (P1)–(P2), and its held one-electron item is settled by form 6 of `mgga_c_tpss.md` section 4.

## Global Constraints

- **Clean room.** No one opens Libxc's C or Maple source, any file under the package directories of `Libxc` or `Libxc_jll`, or any rustxc source. Libxc's public header (`xc.h`, `xc_funcs.h`) and binary inspection of the built library are allowed. Libxc is reached through `Libxc.Functional`/`Libxc.evaluate`/`Libxc.evaluate!` and the C functions of `PureXC/bench/xclib.jl`; rustxc only through the latter. A question a spec leaves open goes to the coordinator, never to Libxc or rustxc. Implementers and reviewers dispatch with `PureXC/specs/prompts/implementer.md` and `reviewer.md`.
- **Dependencies.** No Python. PureXC `[deps]` stay PureTaylor, StrictMode, TypeContracts; no `_jll` in the core closure. A new dependency is a stop.
- **StrictMode.** `(:typestable, :noboxing)` on everything and `:noalloc` on `!` names stay the last statements of `PureXC.jl`; zero `@strict_exempt`. A finding is fixed, never exempted, and a `!` is never dropped to escape `:noalloc`.
- **Caller errors** throw `ArgumentError` prefixed `"xc: "`: ρ, σ or τ negative (−0.0 is accepted), NaN or ±Inf in any input, |σαβ| > √σαα·√σββ·(1 + 8·eps), a parameter outside the spec's domain (`mgga_x_tpss.md` section 7, (P1)–(P2)), an input beyond a measured domain limit. Mismatched axes throw `DimensionMismatch`. τ < τ^W is not an error (the cap rule).
- **Thresholds.** Each functional follows its spec's "PureXC rule" in the stated order. n_thr = 1e-15, σ_thr = 1.0000000000000027e-20 (floor σ_thr² = 1.0000000000000052e-40), τ_thr = 1e-20 (not squared), ε_ζ = 2.220446049250313e-16; in Float32 the spec's Float32 paragraph. A raised or lowered value moves the value only (`_raise`); derivatives are partials at the modified inputs.
- **zk** = e/n with the caller's n (`notes/zk-normalization.md`).
- **Accuracy.** Float64: every entry within 1e-6 relative of its own exact value (256-bit BigFloat, `PerEntry`) at orders 0–10, and against Libxc to 1e-6 at orders 0–2 at every grid point above the thresholds. Float32: per-entry bounds counted in eps(Float32), each with its stated cause (rounding count × the entry's measured condition). Libxc's own errors are not copied: an entry where Libxc's error against BigFloat exceeds 1e-6 is compared with BigFloat and counted (`KNOWN`, `RULE8`). Fix formulas at extremes; never raise a bound or tolerance, relabel a failing entry or remove an assertion. Every new `C_B`/`C_32` maximum states the worst entry's BigFloat condition number next to it. `==` only where exact by construction.
- **Derivatives by AD** (PureTaylor); no finite differences in `src/`. No fast-math. No new `@inbounds` without a measured end-to-end gain and a `--check-bounds=yes` test.
- **Indexing.** Generic (`eachindex`, `axes`); the array layer's tests include `OffsetArray`, `view` and `reshape` inputs and outputs.
- **Speed targets.** Every new cell: speed-up ≥ 1.75 against Libxc and ≥ 1.05 against rustxc, on the minimum over kept interleaved rounds. The Mac (Apple M6) gate on the exact commit is binding and blocks the push; the Linux gate (AMD Ryzen AI 7 350 speed host, through `remote_speed.sh`) runs when the host lock frees and does not block the push, but a Linux cell below target is a stop before the next task lands. Mac runs use `PUREXC_SPEED_CAL_TOLERANCE=1.0,1.0`; reference times are reused from the cache when the library version, build label, inputs and clock match.
- **No slower cell.** No commit may make any existing cell slower, on either machine; a slower cell is a stop and a bug. Proof for every commit that touches shared code (`driver.jl`, `validate.jl`, `array.jl`, `composite.jl`, `thresholds.jl`, `contracts.jl`, `PureXC.jl`, `lda/pw92.jl`, `lda/zeta_lda.jl`, `gga/pbe_c.jl`, PureTaylor): masked native-code hashes (`PureXC/bench/hashes.jl`, Task 1) of `_evaluate_points!` and the raised passes it selects, for every existing cell, base and head each in fresh processes, first compile only. Only the cells whose hashes differ are timed: fresh-process interleaved A/B of base against head, with an A/A of the base in the same session to set the noise band; a differing cell below its A/A band is slower.
- **Bench cells.** New functionals are appended at the end of `FUNCTIONALS` in `PureXC/bench/points.jl` (cell seeds are positional; inserting would redraw every later cell). 204 cells at the base, 240 at the end.
- **Code shape.** Each new cell gets its operation budget (`fdiv`, `sqrt`, `calls`, `branches`, `stack_loads`, `stack_stores`) in `PureXC/test/codeshape_budget.toml`, written on each vetted host (`aarch64-128-apple-m1`, `x86_64-512-znver5`) by `CodeShape.write_budget()`; existing entries do not change. `KNOWN_SCALAR` stays shrink-only: every new point loop vectorizes at the host's width on both hosts, and a new loop that does not is a stop.
- **Allocation.** Every cell's `xc_evaluate!` allocates nothing, by the test item of Task 1, which covers each new cell as it is appended.
- **Tests.** Filtered runs only (the task's items plus the items of each file it touched), with `--check-bounds=yes`; CI on `main` is the full-suite gate, watched after every push (every workflow, Documentation included). Long jobs (Libxc suite, order-10 polarized items, mutation runner) in a 12 GB memory scope, 6 GB heap hint, at most 4 threads.
- **Mutations** for new math only (constants, threshold comparisons, rule order, accurate forms, switches): each task adds its entries to `test/mutation/mutations.toml`, each killed by a small `expect` item set; the full runner runs once, in Task 8.
- **Commits.** `runic -i PureXC` first; commit by path; subject ≤ 50 characters where possible (≤ 72); the body states the change, its invariant, the hash proof and the speed table (median [min, max] speed-up = reference/PureXC, per reference and machine), and ends `Refs #7.` followed by `Assisted-by: Claude <model> <noreply@anthropic.com>` and `Claude-Session: <url>`. Comments state present facts: no plan, task or decision labels, no history, no machine names or local paths. A number a comment cites as measured comes from a committed script under `PureXC/test/scans/`, named in the comment.

## Review Focus

1. **Existing cells untouched.** Every commit of Tasks 2–7 carries the hash table; any differing cell has its A/B and A/A, and none is slower. → every task's speed step.
2. **The cap and the floors.** At a capped point the outputs equal those at (σ = 8nτ, τ) bit for bit, vsigma there is the partial at 8nτ (not 0), and vtau has no contribution through the cap; the τ floor is τ_thr itself and the σ floor σ_thr²; per channel when polarized. → Tasks 5, 6.
3. **TPSS exchange form 2 at the σ floor:** restricted n = 0.1, α = 0.5, v2sigma2 at s ∈ {0 (σ = σ_thr²), 1e-10, 1e-8, 1e-6} equals −7.651333928229437 within 1e-6, not Libxc's −7.23e22. → Task 5.
4. **TPSS correlation at the n_r ≈ 9.0072 switch:** vrho_β at (n_α, 0), σαα = 0.1·n_α^{8/3}, τα = 2τ^W_α, τβ = 0 equals 72.07836507815433 (n_α = 9.0), 72.1160867023012 (9.007), −0.3205221244415634 (9.008), −0.32087540666437786 (9.1), −0.34864441279806657 (20), −0.40754203864300215 (100), −0.49576815580435124 (1000), 1e-6; without the replacement vrho_β would be about 72.6 at 9.1 and 365.3 at 100. → Task 6.

   Note: these are the values of the exact formula (256-bit BigFloat) with rule 7 as `gga/gga_c_pbe.md` rule 4 states it. Past the switch the exact vrho_β is A·n_β^(−1/3) + B, and B equals the values above (measured over twelve decades of n_β at n_α = 20). The values first listed here (−0.519… to −0.777…) also replaced the bare 1 − ζ inside 1 − ζ⁴ by ε_ζ, which drops a finite term (+0.199 to +0.281) that the formula contains. The TPSS paper (PRL 91, 146401) uses standard PBE correlation and specifies no cutoff. Libxc's outputs past its own switch (n_α = 16) are a Libxc defect, not a reference: there vtau_β = 0 while vtau_α ≠ 0 and vsigma_ββ ≠ vsigma_αα, so they are not the derivatives of one function.
5. **Exact equalities (`==`):** exchange is independent of σαβ (every σαβ and α–β cross entry `== 0`); `tpss_c` gives vtau_α `==` vtau_β and the mixed τ entries symmetric at orders 1–3. → Tasks 5, 6.
6. **Q1 form:** no series in `tpss_c` has more than 21 coefficients at order 2; the combination at the output equals the seven-variable series within (b) at orders 0–4. → Task 6.
7. **τ in the loop test:** `_inputs_excess` and `_inputs_ok` agree with `_check_inputs` on every invalid τ (−1e-300, −Inf, NaN), restricted and polarized, Float32 and Float64. → Tasks 2, 3.

## Files shared between tasks

| Task | Shared files it modifies (under `PureXC/` unless rooted) |
|---|---|
| 1 | `bench/hashes.jl` (new), `test/codeshape_tests.jl` |
| 2 | `src/PureXC.jl`, `src/driver.jl`, `src/validate.jl`, `src/contracts.jl`, `test/per_entry_tests.jl`, `test/contract_tests.jl` |
| 3 | `src/array.jl`, `src/composite.jl`, `test/array_tests.jl` |
| 4 | `test/libxc/grid.jl`, `test/libxc/runtests.jl`, `bench/points.jl`, `bench/xclib.jl`, `bench/libxc_speed.jl`, `bench/passes.jl`, `bench/hashes.jl` |
| 5–7 | `src/PureXC.jl`, `bench/points.jl` (`FUNCTIONALS`), `bench/libxc_speed.jl`, `test/codeshape_budget.toml`, `test/per_entry_tests.jl`, `test/scans/point_bounds.jl`, `test/scans/point_float32_order.jl`, `test/mutation/mutations.toml`, `test/libxc/runtests.jl`, `test/strict/workload.jl`, `test/trim_tests.jl`, `test/contract_tests.jl`, `test/array_tests.jl` (fixtures); Task 6 also `src/gga/pbe_c.jl`, `src/lda/pw92.jl`, `src/lda/zeta_lda.jl` (helpers only); Task 7 also `src/composite.jl` (`tpss`) |
| 8 | `bench/results/`, `docs/src/accuracy.md`, `juliac/entry.jl`, `test/juliac_tests.jl`, `test/coverage/thresholds.toml`, `.github/workflows/mutation.yml`, `.github/workflows/CI.yml` (only if the Libxc job is split) |
| 9 | `docs/src/*.md`, `AGENTS.md`, `README.md`, the design doc |

Tasks run one after another; each starts from the `main` its predecessor pushed.

---

### Task 1: Commit the proof tools

**Files:**
- Create: `PureXC/bench/hashes.jl`
- Modify: `PureXC/test/codeshape_tests.jl`

**Interfaces:**
- Produces: `julia --project=PureXC/test PureXC/bench/hashes.jl <out.tsv>`, one row per cell of `FUNCTIONALS` (read from `bench/points.jl`, not a copied list): the masked native-code hash of `_evaluate_points!` and of each raised pass it selects, for the cell's argument types. Masking drops comments, `.set` lines, gensym numbers and whitespace runs. A companion mode compares two TSVs and lists the differing cells.
- Produces: test item `"every bench cell allocates nothing"` (tag `:checks`, setup `CodeShape`): for each cell, on the bench's own draw, `@allocated` of `xc_evaluate!` behind a compiled function barrier is 0, and `@test_noalloc` proves the call.

- [ ] **Step 1:** Port the masked-hash script and the allocation check from the coordinator's handover records into the two files above; no host names or paths.
- [ ] **Step 2:** Run the hash script twice on e07afe26 in fresh processes: all 204 rows identical between the runs. Run the allocation item: 204/204.
- [ ] **Step 3:** No hot code changes, so no timing. Commit `Commit the cell hash and allocation checks`.

### Task 2: τ in the point layer

**Files:**
- Create: `PureXC/test/mgga_tests.jl` (testmodule `MGGAFixtures`: test-only `ToyTau`, e = n^{5/3}·(a + b·τ/n^{5/3} + c·σ/n^{8/3})², polarized by exact spin scaling; `ToyCoupled`, a polarized function of n, ζ, σ_tot and τα + τβ), `PureXC/test/scans/mgga_series_cost.jl`
- Modify: the Task 2 shared files

**Interfaces:**
- Produces: `AbstractMGGA{T}` (exported), `family(::AbstractMGGA) = :mgga`; `_energy_density(f, ρ, σ, τ)` and `_cutoff(f, ρ, σ, τ)` for both spin forms in the contract of `contracts.jl`; `xc_derivatives`, `energy_density`, `xc_outputs` for `(ρ, σ, τ)`; the D1 wrong-arity error; `_tau_threshold(f)`.
- Produces in the driver, as new methods beside the unchanged LDA/GGA ones: `_group` for (1, 1, 1) and (2, 3, 2) inputs; `_derive`/`_derive_default`/`_derived` with a τ group count; `_outputs(Val(K), Val(nρ), Val(nσ), Val(nτ), d)`; `_derivatives_at` and `_derivatives_default` for `AbstractMGGA`; `_seed_scales(f::AbstractMGGA, k, ρ, σ, τ)` with `_tau_seed`, one scale for τα and τβ (max(τα + τβ, τ_unif(n), floatmin)), so a functional of τα + τβ gets vtau_α `==` vtau_β by construction. The raise hooks (`_may_raise`, `_seeds_raised`, …) keep their defaults and accept the three-input form.
- Output naming: order j has one field per split a + b + d = j over (rho, sigma, tau), in descending lexicographic order, named `v[j]rho[a]sigma[b]tau[d]` with exponents above 1 shown; a polarized field is the tuple over density multisets, then σ multisets, then τ multisets, each lexicographic. This is Libxc's order with the lapl fields left out (`v2rho2, v2rhosigma, v2rhotau, v2sigma2, v2sigmatau, v2tau2`; `v2rhotau` = αα, αβ, βα, ββ). LDA and GGA names are unchanged.
- Produces in validation: `_check_inputs`, `_inputs_ok`, `_inputs_excess`, `_inputs_key`, `_inputs_key_limit` for `AbstractMGGA` (τ ≥ 0 and finite, named `τ`, `τα`, `τβ`; σ as GGA; τ folded into `_inputs_excess`); `_check_mgga_domain`/`_mgga_domain_ok` with no-op defaults.
- Produces in `PerEntry`: τ variables (`condition_in` over every input).

- [ ] **Step 0: Evaluation form** (written in the task report before code): what the new methods add per point (nothing to LDA/GGA cells, which keep their code), and how the meta-GGA output layer is generated.
- [ ] **Step 1: Measure the output layer first (D6)** with `mgga_series_cost.jl`: compile time and peak memory of `_outputs`, the cutoff select and `_outputs_in` for the polarized seven-input layout at K = 2…10, in the memory scope. An infeasible K ≤ 10 is a stop.
- [ ] **Step 2: Failing tests** in `mgga_tests.jl`: layout (names, order, each entry against nested ForwardDiff over BigFloat, (b), orders 0–4, both spins); validation (each invalid τ throws its named message; τ = −0.0 and τ < τ^W accepted; σαβ bound; the D1 wrong arity; `_inputs_ok` and `_inputs_excess` agree with `_check_inputs`); seeds (`ToyTau` and `ToyCoupled` at n = 1e-15…1e3, τ from τ_thr to 1e6·τ_unif, orders 0–10, within rounding count × `PerEntry` condition); symmetry (`ToyCoupled`: vtau_α `==` vtau_β at orders 1–3).
- [ ] **Step 3: Measure D6** for `ToyCoupled` polarized at K = 2…10 (compile time, time per point, peak memory, Float64 and BigFloat); record the table in the script header. An infeasible K ≤ 10 is a stop.
- [ ] **Step 4: Implement.** Filtered tests: `mgga_tests.jl`, `driver_tests.jl`, `per_entry_tests.jl`, `contract_tests.jl`, the strict items.
- [ ] **Step 5: Proof.** Hashes of all 204 cells, base against head: expected identical. Any differing cell: A/B with A/A; slower is a stop. Allocation item 204/204. Commit `Add τ to the point layer`.

### Task 3: τ in the array and composite layers

**Files:** `PureXC/src/array.jl`, `PureXC/src/composite.jl`, `PureXC/test/array_tests.jl`, `PureXC/test/mgga_tests.jl`

**Interfaces:**
- Produces: `xc_evaluate!` for meta-GGAs (restricted vectors; polarized `2 × n` ρ and τ, `3 × n` σ): three-input `_inputs`, `_dense_inputs` and `_zero_inputs`; axes checks and output–input overlap checks covering τ; the dense path for three inputs (D14).
- Produces: the interleave count of three-input loops through `_wide_interleave`/`_interleave_count`, with a more specific method only where a measurement shows it faster.
- Produces: `family(xc)` is `:mgga` when every term is a meta-GGA; a mix with an LDA or GGA term throws `ArgumentError("xc: …")`; `_check_arity`, `_inputs_ok` and `_inputs_excess` of `XC` accept the meta-GGA arity.

- [ ] **Step 0: Evaluation form** (written): the dense τ load and loop test per point; nothing added to the LDA and GGA paths.
- [ ] **Step 1: Failing tests:** `xc_evaluate!` equals the point calls `==` for `ToyTau` with `Array`, `view`, `OffsetArray` and `reshape` inputs and outputs, both spins; dense and checked loops agree `==` at n ∈ (1, 7, 63, 65, 16385); mismatched τ axes throw `DimensionMismatch`; an output overlapping τ throws; `@test_noalloc` at `Val(2)`, Float32 and Float64; `family` of an all-`ToyTau` `XC` is `:mgga`, the mixed rejection message, an `XC` of two `ToyTau` equals the sum of its terms (b).
- [ ] **Step 2: Implement.** Filtered tests: `array_tests.jl`, `mgga_tests.jl`, composite items of `hybrid_tests.jl`, codeshape items.
- [ ] **Step 3: Proof** as Task 2 Step 5 (hashes of all 204 cells; A/B with A/A of any differing cell). Commit `Add τ to the array and composite layers`.

### Task 4: Meta-GGA in the Libxc comparison and the bench

**Files:** the Task 4 shared files.

**Interfaces:**
- Consumes: Libxc's meta-GGA inputs `rho`, `sigma`, `lapl` (passed as zeros), `tau` and outputs in Libxc's order; the C functions `xc_mgga_exc`, `xc_mgga_exc_vxc`, `xc_mgga_fxc` with the argument order of Libxc's public header.
- Produces: `grid_points(:mgga, spin)` by D5; `is_above` with the τ condition (above only when every τ_σ > τ_thr of the functional, plus the density, σ and ζ conditions); `libxc_fields` and the layout map for `:mgga` (lapl outputs of a τ-only functional asserted `== 0` and not compared further); `arrays` and `draw` in `points.jl` for three inputs; the `mgga` arm in `xclib.jl` (rustxc reports "not available" for an id or order it lacks, D8) and in the Libxc.jl arm of `libxc_speed.jl`; `passes.jl` and `hashes.jl` for three-input cells.

- [ ] **Step 1: Failing tests** (Libxc environment): the layout map on Libxc's `mgga_x_tpss` outputs at the §9 reference rows of `mgga_x_tpss.md` reproduces the rows to 1e-6 (a); every Libxc lapl output is `== 0`.
- [ ] **Step 2: Implement.** Probe the C arm on Libxc and rustxc for ids 202 and 231 at orders 0–2 and record which are available.
- [ ] **Step 3: Runtime projection:** deferred to Task 5 (coordinator ruling 2026-12-12): no PureXC meta-GGA exists before `tpss_x`, so the projection is made there from the real `tpss_x` 1/8-sample row, with no proxy.
- [ ] **Step 4:** No `src/` change, so no hash proof. Commit `Compare and bench meta-GGA inputs`.

Notes (coordinator rulings 2026-12-12):
- Laplacian buffers: Libxc's C functions and Libxc.jl leave every Laplacian output of a τ-only functional untouched, so the buffers are zeroed once at allocation, outside the timed region; `== 0` is asserted on the Libxc arms only. rustxc writes the Laplacian outputs (nonzero at order 2); they are ignored there and their size recorded in `test/scans/rustxc_mgga_disagreement.jl`, not checked. The C arms pass every Laplacian output of the order; the Libxc.jl arm passes none (it evaluates without them). Both pass a Laplacian input of zeros.
- `richardson_order3` throws for `:mgga`: the τ steps (scale, direction near the cap τ ≥ τ^W) are designed in Task 7.
- rustxc's meta-GGA outputs disagree with Libxc's: see D8 and the scan, whose counts and four example points Task 5 rechecks against BigFloat.

### Task 5: TPSS exchange (`tpss_x`, Libxc 202)

**Files:**
- Create: `PureXC/src/mgga/mgga_rules.jl` (the rules shared by both TPSS functionals: total-density cut, per-channel screen, σ floor, τ floor, cap σ ≤ 8nτ, all as `_raise`-style value moves), `PureXC/src/mgga/tpss_x.jl`, `PureXC/test/tpss_tests.jl` (testmodule `TPSSReference`), `PureXC/test/tpss_x_rules_tests.jl`, `PureXC/test/scans/mgga_domain.jl`, `PureXC/test/scans/tpss_x_entry_zeros.jl`
- Modify: the Task 5–7 shared files

**Interfaces:**
- Produces: `TPSSExchange{T,V}(κ, μ, c, e, b, thresholds, tau_threshold)` (public; parameters may be `Taylor` numbers, as `PBEExchange{T,V}`), checked against `mgga_x_tpss.md` section 7 (κ > 0, μ > 0, c ≥ 0, 0 ≤ b < 4, (P1), (P2), finite); `tpss_x(T = Float64)` (exported) with κ = 0.804, μ = 0.21951, c = 1.59096, e = 1.537, b = 0.40. Rational and derived constants (10/81, 146/2025, 73/405, (3/4)(3/π)^{1/3}) computed in 256-bit BigFloat and rounded once per type.
- Polarized evaluation: each channel in its own variables (n_σ, σ_σσ, τ_σ), merged into the seven-input layout as `_pbe_x_merge` does, so every σαβ and cross entry is an exact zero.
- `FUNCTIONALS` gains `"tpss_x"` at the end.

- [ ] **Step 0: Evaluation form** (written): per channel three variables (10 coefficients at order 2); α from τ − τ^W; the root of form 2 from (n, τ) only; one cube root per channel; F_x = 1 + κx/(κ + x); what is selected with `ifelse`. Cells: `tpss_x`, both spins, orders 0–2, Float64 and Float32, against Libxc 202 and rustxc.
- [ ] **Step 0b: Plain-kernel profile:** (E1)–(E5) in plain Float64 at orders 0–2, outside the repository, timed interleaved against the Libxc and rustxc cells on the Mac. Not meeting the targets with margin: stop with the profile.
- [ ] **Step 1: Failing tests** in `tpss_tests.jl` and `tpss_x_rules_tests.jl`:
  - every §9 reference row including the order-2 rows, (a) 1e-6;
  - the §7 rule values: restricted zk = 0 for n ∈ {0.999, 1.0, 1.5, 1.999, 2.0}×1e-15 and −9.632083348323433e-6 at 2.001e-15; polarized (0.01, 0), (0.01, 0.5e-15), (0.01, 1e-15), σ = (1e-3, 0, 0), τ = (0.05, 0) bit-identical with zk = −0.26424329883707526 and vsigma_ββ = vtau_β = 0; σ ∈ {0, 0.5, 1}×σ_thr² at n = 3e-12, τ = 1e-10 identical (zk = −0.00011023769619322469), 1.5σ_thr² differs; τ ∈ {0, 0.5e-20, 1e-20} at n = 1e-3, σ = 1e-30 identical (zk = −0.07491494070785416, vtau = 3.0646461202345127e6), 1.5e-20 differs; the cap at n = 0.1, σ = 1e-3, τ = ½τ^W: zk = −0.38841125012977806, vsigma = −12.004725165571973, vtau = 9.596941188373407; polarized cap per channel at (0.1, 0.05);
  - the Float32 paragraph of section 7, each rule and range as an item;
  - restricted against polarized at (n/2, n/2, σ/4 ×3, τ/2 ×2) within (b) outside the threshold bands, and differing inside them;
  - limits: σ = 0, τ = τ_unif gives `lda_x` within (b); the parameter-domain errors;
  - Review Focus 2, 3, 5; near-full-polarization points of §7 against BigFloat;
  - BigFloat at orders 0–10 both spins (`point_bound`), per-entry items, ∂e/∂μ with μ a `Taylor` variable against BigFloat (b), result types, `@test_noalloc` at `Val(2)`;
  - seeds per entry at skewed τ splits, each channel at its own extreme (for example τα = 1e-20 with τβ = 2, and the mirror), both precisions, orders 0–10, next to the balanced splits;
  - Libxc sample row: `tpss_x` against `:mgga_x_tpss` at orders 0–2 on a 1/8 sample of the above population, (A) 1e-6.
  - The runtime projection deferred from Task 4 Step 3: time this sample row and project three functionals plus the composite onto the current `purexc-libxc` job time; at or above 360 minutes, split the job by functional group (exchange, correlation, composite), never by fewer points or orders.
  - The τ floor's restricted form decides `is_above`: `test/libxc/grid.jl` now labels a restricted point above when the total τ > τ_thr (spec rule 3 as written: restricted τ raised to max(τ, τ_thr)), and a polarized point when each τ_σ > τ_thr. If the implementation floors the restricted τ per channel (τ/2 against τ_thr) instead, `is_above` changes with it in this task, so that no point the implementation raises is labeled above.
  - The rustxc disagreements of `test/scans/rustxc_mgga_disagreement.jl` (counts and its four example points) rechecked against BigFloat of the spec; Task 6 does the same for `tpss_c`.
- [ ] **Step 2: Implement** (E1)–(E5) with the forms of section 4, citing the spec labels.
- [ ] **Step 3: Measure** n_max and s² limits per order with `mgga_domain.jl` (a limit below the grid is fixed by a form, not by lowering it), the vtau zero zone at α = 1 with `tpss_x_entry_zeros.jl`, and `_float32_max_order` with `point_float32_order.jl`.
- [ ] **Step 4: Gates of the new cells:** StrictMode workload, TrimCheck loop and contracts include `tpss_x`; its array-layer coverage lives in its own items of `tpss_tests.jl` (coordinator ruling 2026-12-12: `ArrayFixtures.functionals(T)` stays LDA/GGA), one for each property the shared items of `array_tests.jl` check (point-call equality over Array, view, OffsetArray and reshape inputs and outputs with output axes, several blocks, dense against checked at n ∈ (1, 7, 63, 65, 16385), mismatched axes, shared outputs, invalid-input messages from both loops, the loop's input tests against `_check_inputs`, no allocation, XC composites); codeshape budget sections on both hosts; every new loop vectorizes; allocation item covers the 12 new cells.
- [ ] **Step 5: Speed:** the 12 cells on the Mac (binding) and Linux; every cell meets the targets; hashes of all 204 existing cells identical (`PureXC.jl` changes). Mutations (each §5 constant, the floors' `<` against `≤` and squared against not, the cap, form 2, the 10/81, 146/2025 and 73/405 coefficients). Filtered tests. Commit `Add TPSS exchange` with the speed table.

Notes (Task 5, 2026-12-12):
- `tau_threshold` is a field of the value type V of `TPSSExchange{T,V}` (the type of its `thresholds`), not of T as D2 states: a `Taylor` number type T, which a parameter may be, would hold a threshold as a series. `_tau_threshold` and the `AbstractMGGA` docstring say so.
- Runtime projection of the Libxc comparison: the `tpss_x` sample row (1/8 of the above points, 8,057 restricted and 34,672 polarized, orders 0 to 2 against Libxc and BigFloat) takes 6.4 s of compute (14.6 s with start-up) on Apple M6. A full row compares 8 times the points and adds orders 3 and 4 against BigFloat and Float32 at orders 0 to 4; taken as at most 10 times the order-0-to-2 cost, a full `tpss_x` row is about 9 minutes there; `tpss_c` (more series, the BigFloat Q1 combination) taken as 3 times that and the composite as their sum gives about 72 minutes on the Mac for the three functionals and `tpss()`, about 2.5 hours at an assumed factor 2 for the CI runner. With the `purexc-libxc` job at 38 minutes (CI run of 859324ca), the projection is about 3.1 hours, below 360 minutes: the job is not split. These factors are estimates; Task 7 times the full rows and repeats the decision.

### Task 6: TPSS correlation (`tpss_c`, Libxc 231)

**Files:**
- Create: `PureXC/src/mgga/tpss_c.jl`, `PureXC/test/tpss_c_rules_tests.jl`
- Modify: `PureXC/test/tpss_tests.jl`, `PureXC/src/mgga/mgga_rules.jl` (the σαβ rescale of D3), `PureXC/src/gga/pbe_c.jl`, `PureXC/src/lda/pw92.jl` and `PureXC/src/lda/zeta_lda.jl` only to expose helpers, and the Task 5–7 shared files

**Interfaces:**
- Produces: `TPSSCorrelation{T}(β, d, C0::NTuple{4,T}, pbe, thresholds, tau_threshold)` (public; a `Taylor` number type is refused, as `PBECorrelation{T}`, and the refusal is tested); `tpss_c(T = Float64)` (exported) with β = 0.06672455060314922, d = 2.8, (c₀, c₁, c₂, c₃) = (0.53, 0.87, 0.50, 2.26), γ = (1 − ln 2)/π², PW92 constants of `lda_c_pw_mod`. `pbe` is a `PBECorrelation{T}` built with TPSS's thresholds (n_thr = 1e-15).
- Consumes: `_pbe_H`, `_pbe_phi`, `_pw92_eps` (log1p form), `_zeta_parts`, the rules of `mgga_rules.jl`. The bracket of form 3 is an `ifelse` with the strict `<` tie convention; no `Union`, no allocation.
- Polarized evaluation (Q1 (a)): full PBE in (n_α, n_β, σ_tot), ε_σ per channel in (n_σ, σ_σσ), C(ζ, ξ) in its own inputs, z and 1 − z by form 6, each a series of at most 21 coefficients at order 2, combined at the output by a generated merge over the seven-input layout. τα and τβ share one seed scale, so vtau_α `==` vtau_β.
- `FUNCTIONALS` gains `"tpss_c"` at the end.

- [ ] **Step 0: Evaluation form** (written): the pieces, their variable sets and coefficient counts at order 2 in each spin case; how the combination is formed and what it costs; elementary calls per point (three PBE evaluations per polarized point, one ε_σ when restricted). Cells: `tpss_c`, both spins, orders 0–2, Float64 and Float32, against Libxc 231 and rustxc.
- [ ] **Step 0b: Plain-kernel profile** of (E1)–(E7) at orders 0–2 against the Libxc and rustxc cells on the Mac. Not meeting the targets with margin: stop with the profile. If (a) is measured below target in the repository form, Q1 (b) is the fallback: raise `_INLINE_MAX` only with all-cell hashes (and A/B with A/A of every differing cell, none slower) and PureTaylor's own filtered tests.
- [ ] **Step 1: Failing tests:**
  - every §9 reference row (including order 2) against BigFloat of the PureXC rule and against Libxc to 1e-6 (rule-8 entries under `RULE8`, D4);
  - rules: restricted zk = 0 at n = 0.999e-15 and nonzero for n ∈ [1, 2]×1e-15; polarized (0.1, 0), (0.1, 1e-16), (0.1, 1e-15), σ = (1e-3, 0, small), τα = 2τ^W_α give one zk (−0.020511532613817503); cap at n = 0.1, σ = 1e-3, τ = ½τ^W: zk = −0.037149056575851075, vsigma = 6.2465995178445555, vtau = −4.996071629583457; τ floor at n = 1e-3, σ = 1e-30 (zk = −0.02493608153608927); rule 5 (D3) at (0.1, 0.05), σ = (1e-3, −0.99e-3, 1e-3), τα = ¼τ^W_α, τβ = 2τ^W_β: zk = −0.05399245825416624 (BigFloat); rule 9 vsigma_ββ = 1.453428459419851 at (0.1, 0) and restricted n = 1.5e-15 vtau = −1.6396312613117218e-12; rule 10 (no z cap) at n = 0.1, σ = 8.247848177605938e-6, τ = σ/(8n) against BigFloat;
  - the one-electron point (0.1, 0), σ = (1e-2, 0, 0), τ = (τ^W_α, 0) with form 6, against BigFloat;
  - points within rounding of a switch (D12), every entry on PureXC's branch;
  - form 3 at n_α = 0.1, n_β ∈ {1e-13, 1e-11, 1e-7}; the bracket helper with equal `Taylor` arguments gives the bracket and its derivatives `== 0`;
  - the held `PBECorrelation`'s seeds at TPSS's thresholds and at a single channel (φ = 2^{−1/3}), orders 0–10, within bound;
  - the Float32 paragraph of section 7, each rule and range as an item;
  - Review Focus 4, 5, 6; D6 for the order-10 polarized items (tag `:exhaustive` if beyond the main suite's budget);
  - the usual items as in Task 5 (no parameter gradient), the skewed τ splits of the seeds included;
  - Libxc sample row on a 1/8 sample, (A) 1e-6, cap-with-σαβ entries to BigFloat.
- [ ] **Step 2: Implement** (E1)–(E7) with forms 1–6 of section 4 and rules 1–11 in order; τ = τα + τβ formed once after the floors.
- [ ] **Step 3: Measure** domain limits and `_float32_max_order`.
- [ ] **Step 4: Gates of the new cells** as Task 5 Step 4.
- [ ] **Step 5: Speed:** the 12 cells on the Mac (binding) and Linux; every cell meets the targets; hashes of every existing cell (the helpers moved out of `pbe_c.jl`, `pw92.jl` and `zeta_lda.jl` must leave the `pbe_c`, `pbe`, `lda_c_pw`, `lda_c_pw_mod`, `b3lyp`, `p86_c` and composite cells identical; any differing cell gets its A/B with A/A). Mutations: c₀…c₃, d, the bracket and its strict `<`, the screen `≤ n_thr`, rule 7's `<` and its place in C, rule 8's exact φ(1), the σαβ rescale, plus the `pbe_c.jl` entries whose lines moved. Filtered tests. Commit `Add TPSS correlation` with the speed table.

### Task 7: The `tpss` composite and the full-grid Libxc rows

**Files:** `PureXC/src/composite.jl`, `PureXC/src/PureXC.jl`, `PureXC/test/tpss_tests.jl`, `PureXC/test/scans/xc_float32_order.jl`, `PureXC/test/libxc/runtests.jl`, `PureXC/bench/points.jl`, `PureXC/bench/libxc_speed.jl` (`COMPOSITES`), `PureXC/test/codeshape_budget.toml`

**Interfaces:**
- Produces: `tpss(T = Float64)` (exported) by D10; `FUNCTIONALS` gains `"tpss"` at the end; `COMPOSITES` gains `"tpss"`.
- Rows `("tpss_x", tpss_x, (:mgga_x_tpss,))`, `("tpss_c", tpss_c, (:mgga_c_tpss,))`, `("tpss", tpss, ((1, :mgga_x_tpss), (1, :mgga_c_tpss)))` on the full grid.

- [ ] **Step 1:** `tpss` and tests: outputs equal the sum of the terms within (b) relative to Σ|terms|; `_float32_max_order` measured with `xc_float32_order.jl`.
- [ ] **Step 2: Libxc suite** on the full grid (first define the Richardson steps in τ of `richardson_order3`, which throws for `:mgga` until then: the step scale and its direction near the cap τ ≥ τ^W): (A) 1e-6 at orders 0–2; (B) `C_B` against BigFloat; orders 3–4 within 1e-6 of BigFloat; Float32 within `C_32`. `KNOWN` and `RULE8` counts and Libxc's largest error recorded. An (A) failure where Libxc's own error is ≤ 1e-6 is a PureXC failure: fix it.
- [ ] **Step 3: Bounds:** each new `C_B`/`C_32` set near ten times its measured maximum with the condition stated; the job's wall time against the Task 4 projection (split rule applies).
- [ ] **Step 4: Gates of the new cells** as Task 5 Step 4.
- [ ] **Step 5: Speed:** the 12 composite cells on the Mac (binding) and Linux; every cell meets the targets; hashes of every existing cell (`composite.jl` changes). rustxc accuracy against BigFloat per entry at the above points, reported in the commit body only. Commit `Add the TPSS composite and Libxc rows`.

### Task 8: Whole-package gates and the speed records

**Files:** the Task 8 shared files.

- [ ] **Step 1: juliac:** `entry.jl` also evaluates `tpss()` with `xc_evaluate!` at order 2, both spins; output equals the untrimmed run bit for bit (`PUREXC_JULIAC_BUILD=1`).
- [ ] **Step 2: Coverage** rows for the new files and re-measured rows for changed ones (ratchet rule).
- [ ] **Step 3: Mutations:** the full runner once over the entries of Tasks 2–7, in the memory scope; every entry killed; the shard count in `mutation.yml` recomputed for the 360-minute limit.
- [ ] **Step 4: Speed gate:** all 240 cells, 3 rounds, on the Mac and on Linux; every cell meets the targets; records `PureXC/bench/results/libxc_speed_{mac,linux}.json` (no host names or paths), and the speed table in `PureXC/docs/src/accuracy.md` naming its sources.
- [ ] **Step 5:** Filtered tests of the touched files; commit `Re-run the gates with TPSS`.

### Task 9: Documentation and repository rules

**Files:** the Task 9 shared files.

- [ ] **Step 1: Docs:** the meta-GGA inputs and the τ convention (τ_σ = ½Σᵢ|∇ψᵢσ|², Libxc's, and how to convert), the output layout, each functional's thresholds rule (Float32 included), the Task 7 accuracy table, the specs in the process page with their open items stated as facts about the specs; docstrings for every new exported name.
- [ ] **Step 2: AGENTS.md:** the layout line (`src/mgga/`), the output-naming line with tau, the juliac and gates lines, the speed line (240 cells). D11: amend the design doc's τ sentence to match the specs and report it to the user.
- [ ] **Step 3:** Build the docs locally; commit `Document the TPSS functionals`.
