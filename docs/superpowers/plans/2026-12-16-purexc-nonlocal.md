# PureXC nonlocal correlation (VV10 and vdW-DF) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Roadmap step B12 for methods 13-15: the grid-level nonlocal correlation of `wb97m_v` (VV10, b = 6, C = 0.01) and of `pbe_vdw`, `b88_vdw` (vdW-DF1), as energy plus per-point `vrho`, `vsigma`, orders 0 and 1, restricted and polarized, Float64 and Float32.

**Design:** `docs/superpowers/specs/2026-12-16-purexc-nonlocal-design.md` (this plan cites its sections and decisions D1-D7; D1 and D3 as ruled 16 Dec). Technical base: `docs/superpowers/specs/2026-12-05-purexc-vv10.md` (equations (V1)-(V10), rules N1-N6, reference rows of its section 11) and `docs/superpowers/plans/2026-12-05-purexc-vv10.md` (Tasks 1-5 are re-used as the VV10 track; its Task 2 bench and Task 7 gates move to Task G here). Where this plan and the 5 Dec plan differ, this plan governs: execution is batched (spec section 9), not per-task timed and pushed.

**Architecture:** One shared grid layer `src/nlc/nlc.jl` (validation, thresholds, structure-of-arrays workspace, range loop, output layout) with two kernels: `src/nlc/vv10.jl` and `src/nlc/vdw_df*.jl`. Each kernel supplies a pointwise function (parameters p and their first derivatives, PureTaylor) and a pair function (kernel value and first partials with respect to the outer point's p). Terms are not `AbstractFunctional`s. `XC` gains `nlc`, `nonlocal_term(f)` reports it, `xc_evaluate!` ignores it.

**Tech stack:** Julia 1.13; PureTaylor (`[sources]` path), StrictMode, TypeContracts as `[deps]` (no others: a new dependency is a stop); tests with TestItemRunner, StrictModeTest, TrimCheck, Aqua, ExplicitImports, OffsetArrays; Chairmarks and the reference loops in `bench/` only; Libxc.jl in `test/libxc/` and `bench/` only, never on GitHub.

## Global constraints (bind every task)

- No Python in any form (not even `python3 --version`). Never open Libxc or rustxc source or any file under the `Libxc`/`Libxc_jll` package directories; the public `xc_funcs.h` may be read. Libxc is reached only through `Libxc.Functional` properties. No equation or parameter from another program's source: papers and the specs only. Reference loops are written from the spec alone.
- StrictMode: `@strict_policy (:typestable, :noboxing)` then `@strict_policy :noalloc only = r"!$"` stay the last statements of `PureXC.jl`; zero `@strict_exempt`; a failing function is fixed, never exempted; StrictMode.jl is not edited. Code outside `src/` (generators, prototypes) lives in a module with the same policy and passes StrictModeTest `test_signatures` before any timing.
- Derivatives by automatic differentiation with PureTaylor only (pointwise p and derivatives; per-pair derivative for VV10 U, W per the 5 Dec D4; for vdW-DF the pair derivative is the analytic derivative of the interpolant, whose table values are PureTaylor-checked in tests). Test oracles use PureTaylor over BigFloat; ForwardDiff only where a test file already uses it.
- No fast-math anywhere. No new `@inbounds` unless the end-to-end measurement, local proof, test under `--check-bounds=yes` and minimal wrapping of the repository rule all hold.
- Caller errors: `ArgumentError` prefixed `"xc: "`; mismatched axes `DimensionMismatch`; all array arguments `AbstractArray` with arbitrary axes (`eachindex`, `axes`, `similar`).
- Accuracy: Float64 every output entry within 1e-6 relative of its own exact value (BigFloat, same grid, same rules), cancellation rule of the 5 Dec spec section 9; Float32 eps-counted with a stated cause; never raise a bound; every comparison states oracle and bound kind.
- Memory/time: each test file at most 5 min and 2 GB; BigFloat live grids at most 300 points (energy) and 60 points (derivative oracle); report peak RSS of heavy files. Full suite only in Task G (CI is the gate).
- Per task: filtered tests only, warm Julia session via the MCP, `--check-bounds=yes` for tests, `runic -i PureXC`, commit by path. **No timing, no Libxc runs, no pushes before Task G.** Hourly: commit a checkpoint.
- Comments: present tense, no history/plan/task labels, no machine names, addresses or local paths in tracked files; American spelling. Commit trailers: `Assisted-by:` and `Refs #7.` as the repository requires.
- Branches: `purexc-nonlocal-vv10` (Track A) and `purexc-nonlocal-vdw` (Track B), both from the head Task 0 leaves; Task G merges them.

## File map (paths under `PureXC/`)

| Path | Task | Content |
|---|---|---|
| `src/nlc/nlc.jl` | 0, A2 | abstract type, workspace, prepare/accumulate/evaluate, validation, thresholds |
| `src/nlc/vv10.jl` | A1-A4 | `VV10Correlation`, `vv10`, point and pair functions |
| `src/nlc/vdw_q0.jl` | B3 | `q0` point function |
| `src/nlc/vdw_kernel.jl` | B2 | table type, interpolant, asymptote, loader |
| `src/nlc/data/` | B2 | committed kernel table (generated) |
| `src/nlc/vdw_df.jl` | B4-B5 | `VdWDF`, `vdw_df1`, pair function |
| `src/composite.jl`, `src/mgga/wb97m_v.jl`, `src/PureXC.jl` | A5, B6 | `nlc` on `XC`, `nonlocal_term`, exports |
| `specs/nlc/vdw_df.md` | B1 | building-block spec (equations, constants, sources) |
| `test/nlc_tests.jl` (testmodule `NLCReference`), `test/vv10_*_tests.jl`, `test/vdw_*_tests.jl` | per task | |
| `test/scans/vv10_reference.jl`, `test/scans/vdw_kernel_generator.jl`, `test/scans/vdw_kernel_reference.jl`, `test/scans/nlc_grid_reference.jl` | A1, B2, B1, A2/B4 | BigFloat references and the table generator |
| `bench/nlc_speed.jl`, `bench/nlc_limit.jl`, `bench/erkale/*`, `bench/erkale_compare.jl` | A7, B8, E | written early, run in Task G |
| `test/libxc/runtests.jl` | A5 | VV10 parameter and threshold parity rows (local) |

---

### Task 0: Shared grid layer skeleton (Track A agent, first, about 0.5 day; Track B starts on B1-B3 meanwhile)

**Files:** Create `src/nlc/nlc.jl`, `test/nlc_tests.jl` (testmodule `NLCReference`: grids G3 and a random-cluster generator, `exact_discrete_energy(term, ...)` placeholder interface), modify `src/PureXC.jl`.

**Interfaces (the contract the two tracks code against):**
- `abstract type NonlocalCorrelation{T} end`; `nlc_workspace(term, N)`, `nlc_prepare!(ws, term, k, r, w, rho, sigma)`, `nlc_accumulate!(out, ws, term, k, points)`, `nlc_evaluate!(out, ws, term, k, r, w, rho, sigma)`; `nonlocal_term(f) = nothing` default.
- Kernel hooks: `_nlc_nparams(term)` (2 for VV10, 1 for vdW-DF); `_nlc_point(term, ::Val{k}, n, gamma)` returns p (tuple) and, for k = 1, the derivatives of p with respect to n and gamma; `_nlc_pair(term, ::Val{k}, R2, pi, pj)` returns the kernel and, for k = 1, its partials with respect to the outer p; `_nlc_beta(term)`.
- Workspace: plain `Vector`s of the kept points (x, y, z, q = w n, p components), filled by prepare so the pair loop runs over plain vectors.
- Nuclear-gradient shape (spec section 6a): the pair hook is selected by `Val(0)`, `Val(1)` and a reserved `Val(:force)` that throws "not implemented" for both kernels now; outputs are NamedTuples so a `force` field (3 x N) can be added later; the inner loop is structured so that a per-outer-point accumulator triple can join A and B in the same pass. Test: `Val(:force)` throws the stated message; the order-0 and order-1 outputs are unchanged by its existence.

- [ ] **Step 1: Failing tests** with a toy kernel type defined in the test module (Phi = 1/(1 + R2 (p_i + p_j)), one parameter): ranges (two disjoint ranges bit-identical to the union), sub-threshold point invariance, polarized equalities, input errors, axes errors, OffsetArray/view inputs, discrete gradient identity against PureTaylor over BigFloat on 12 points.
- [ ] **Step 2: Implement** `nlc.jl` with the pair loop and the formulas of spec section 1 ("shared kernel contract"); `:noalloc` on the `!` functions.
- [ ] **Step 3: Checkpoint.** Run the new test file and StrictModeTest `test_signatures` for the new methods. Commit `Add the grid layer for nonlocal correlation`. Tracks branch from here.

---

## Track A: VV10

### Task A1: Parameters and point functions

Re-use Task 1 of the 5 Dec plan verbatim for `VV10Correlation{T}`, `vv10`, `_vv10_point` (kappa, omega0 and first derivatives by PureTaylor), `beta`, K_kappa, the section 11 rows, error cases, Float32 finiteness, `test/scans/vv10_reference.jl`; adapted to the Task 0 hooks. The defaults of `vv10()` are `gga_xc_vv10`'s (5.9, 0.0093).

- [ ] Failing tests (rows as in the 5 Dec plan Task 1 Step 1); implement; run `vv10_reference.jl`, compare digit for digit; mutations for K_kappa, the 1/6, 4 pi/3, the square on gamma/n^2, beta's 3/4 power and 1/32. Commit `Add the VV10 parameters and point functions`.
- [ ] Check that PureTaylor over BigFloat works for `_vv10_point` (needed by the oracles); if not, stop and report.

### Task A2: Pair sum at order 0

Files: `src/nlc/vv10.jl` (pair), `test/vv10_energy_tests.jl`, `test/scans/nlc_grid_reference.jl` (writes committed reference arrays: BigFloat E and e on the G3 grid and a 300-point cluster for b = 6, C = 0.01 and b = 5.9, C = 0.0093).

- [ ] **Step 0 (written evaluation form):** one division per pair (spec section 2), vectorized across j, no branch. Compare, in a throwaway plain-kernel script (no gate, nothing committed except the decision line in the commit body), the row form against the symmetric half sum; keep the row form unless the half sum is more than 1.6x faster, then add it to the whole-grid call only.
- [ ] Failing tests: G3 rows within 1e-6 (a) and 4N eps (b); the committed 300-point reference; uniform-gas limit; R^-6 asymptote; sub-threshold invariance; ranges; OffsetArray. Implement. Commit `Add the VV10 pair sum at order 0`.

### Task A3: Potential (order 1)

- [ ] Pair derivative by first-order PureTaylor in (kappa_i, omega0_i) (5 Dec D4). Tests: vrho, vsigma against PureTaylor over BigFloat of the discrete energy on 60 points, the closed-form BigFloat gradient, and the identity w_i vrho_i = dE/dn_i; a mutant dropping or halving the diagonal is killed by the one- and three-point items. If the AD form costs more than 1.5x the hand bracket in a throwaway comparison, record both numbers and the hand form is admitted per the 5 Dec D4 (final decision after Task G timing). Commit `Add the VV10 potential`.

### Task A4: Polarized, Float32, domain

- [ ] Polarized equalities with `==` (vrho rows equal, vsigma (F, 2F, F)); restricted-vs-polarized agreement; Float32: accumulation form measured against the eps-counted bound (Float32 lanes flushed to Float64 block sums, or Float64 accumulation); domain scan `test/scans/nlc_domain.jl` for overflow of g g'(g+g') at extreme gamma/n^2 (Q-V9: fix by a form, else a measured limit raised as `ArgumentError`). Commit `Cover polarized and Float32 VV10`.

### Task A5: Wiring and parameter parity

- [ ] `nlc_parameters(::WB97MV) == (6.0, 0.01)`; `nonlocal_term(wb97m_v())` is `VV10Correlation` with density threshold 1e-13; `XC(...; nlc)` keyword; `nonlocal_term(::XC)`; docs line stating `xc_evaluate!` ignores `nlc`. Test: `xc_evaluate!` outputs of existing composites unchanged bit for bit. `test/libxc/runtests.jl` rows (local only): `nlc_b`, `nlc_C`, `density_threshold` for ids 531, 255, 469. Commit `Wire the nonlocal term into the functionals`.

### Task A6: StrictMode, trim, coverage, mutations

- [ ] Add to `test/strict/workload.jl`, `test/trim_tests.jl`, `juliac/entry.jl`, `test/coverage/thresholds.toml`, `test/mutation/mutations.toml` (new-math mutants only); run StrictModeTest and TrimCheck for the new methods only. Commit `Add the nonlocal terms to the quality workloads`.

### Task A7: Bench harness and operation counts (written, not run)

Files: `bench/nlc_speed.jl`, `bench/nlc_limit.jl` (operation counts and per-core limits), `bench/remote_speed.sh` (selects the bench script).

- [ ] Deterministic molecular-like grid generator (atoms on a lattice, radial shells, angular sets, exponential densities with analytic gradients so n spans > 16 decades), sizes N about 5 000 and 20 000, written to a file in a plain text format that Task E can feed to ERKALE.
- [ ] Hardware-limit module (`bench/nlc_limit.jl`): from the final loop of each kernel, a table of operations per pair by type (FMA, other multiply/add, division, square root, gathers), checked against the generated code (LLVM IR or assembly count of the inner loop, reported); per-core limit for each machine from documented throughputs (Apple M6, Zen 5 at 2000 MHz; each number carries its source or is labeled measured by a microbenchmark); achieved share = measured pairs per second / limit. No required share is coded: the report prints the share and the user sets the gate after seeing it.
- [ ] Fast checks: the grid file round-trips; the op-count table matches the inner loop on a small case. Commit `Add the nonlocal bench and hardware-limit report`. **Not run until Task G.**

### Task E: ERKALE build and comparison harness (local only; after A2, can start with A1)

Files: `bench/erkale/README` is not created; the build script `bench/erkale/build.sh`, the harness `bench/erkale_compare.jl`, and a record `bench/erkale/LICENSE_AND_DEPENDENCIES.md` (the one place the license and dependency closure are written).

- [ ] **Step 1: Record** ERKALE's license (the repository page shows GPL-2.0; confirm from the LICENSE file of the version built) and its dependency list (the page lists libxc, libcint, HDF5, Armadillo, libwignernj, nlohmann/json, CMake; confirm from its INSTALL file; confirm no Python in the build). A Python requirement in the build is a stop (flag, do not proceed). The code is built and run locally only; its source is a GPL work and is never copied into the repository; the build script fetches nothing into tracked files.
- [ ] **Step 2: Build** from source with `-O3 -march=native`, no fast-math flags in any component it builds (check the resulting flags), on each timing machine. Libxc here is a dependency of ERKALE only, used by it for semilocal terms; the VV10 evaluation in ERKALE is a black box and its source is not studied for the comparison (clean room: PureXC's VV10 is from the paper). Record versions and commit ids.
- [ ] **Step 3: Interface.** Settle whether ERKALE takes a caller-supplied grid (the Task A7 grid file) or the grids must be matched by point count and radial/angular rule; whether the VV10 term can be timed in isolation (its own timer or an input with and without the term, the whole-run difference); and the b, C and density-threshold settings equal to PureXC's. If any cannot be matched, report which and the closest match; the comparison is then labeled with the mismatch.
- [ ] **Step 4: Harness.** Same molecule, same grid, same b = 6, C = 0.01 (also 5.9, 0.0093), one thread each, interleaved children, medians, clock capped; first check that ERKALE's E_c^nl agrees with PureXC's on the same density and grid within a stated bound (the check that both compute the same thing; a disagreement larger than the grid mismatch is reported before any timing). Written and checked on a tiny case locally; the timed run is in Task G. Commit the scripts only (never ERKALE source or binaries): `Add the ERKALE comparison harness`.

---

## Track B: vdW-DF

### Task B1: Building-block spec and reference rows

Files: `specs/nlc/vdw_df.md` (same form as `nlc/vv10.md`: identifiers, references read and not read, variables, equations (D04 Eqs. (11)-(17) and the kernel integral, q0, derivatives of q0), constants (Z_ab = -0.8491, C = 12 (4 pi/9)^3, gamma_D = 4 pi/9), domain and thresholds, known ambiguities (PW92 constants, spin), Libxc parameter table (none: no Libxc kernel)), `test/scans/vdw_kernel_reference.jl`.

- [ ] Read [D04] (arXiv:cond-mat/0402105), [T07] (arXiv:cond-mat/0703442), [K10] (arXiv:0910.0438) for the spec; Roman-Perez and Soler 2009 and Vydrov-Van Voorhis 2010 (J. Chem. Phys. 132, 164113) if retrievable, else say not read. A statement not checked is marked.
- [ ] Scan: 256-bit BigFloat phi(d, d') at a committed set of at least 300 points (small, medium, large d; equal and unequal d, d'; the d -> 0 corner; the d^-6 region), by two independent quadratures (Gauss-Legendre of two orders, and tanh-sinh) that agree to 1e-30; check the uniform-gas sum rule and [D04] Eq. (17) asymptote, report both. Commit `Record the vdW-DF building-block spec and kernel rows`.

### Task B2: Kernel table, interpolant, asymptote

Files: `test/scans/vdw_kernel_generator.jl` (module, same policy), `src/nlc/vdw_kernel.jl`, `src/nlc/data/*`, `test/vdw_kernel_tests.jl`.

**Interfaces:** `vdw_kernel(tab, d1, d2) -> (phi, dphi_dd1)`; the table type carries axes variables, node arrays and the asymptote constants; loader reads the committed file at precompile into a typed constant.

- [ ] **Step 0 (measured, written down):** choose the table variables (e.g. sum and ratio of d with log-spaced sum) and node count by the interpolation error against the B1 rows and a dense random sample, target 1e-9 relative to the local scale of phi including the corner d -> 0, the crossover and the edge where the asymptote takes over; record the chosen spacing and the error table in the commit body.
- [ ] Failing tests: BigFloat rows within the Step 0 bound; exact symmetry of the interpolant (`==`); C1 continuity across cell boundaries and at the asymptote switch; derivative equal to the PureTaylor-differentiated quadrature at 20 points within the interpolation bound; regeneration of 50 random nodes by the generator equals the committed data within 1e-13 (D5). Implement generator and interpolant. Commit `Add the vdW-DF kernel table`.

### Task B3: q0 point function

Files: `src/nlc/vdw_q0.jl`, `test/vdw_q0_tests.jl`.

- [ ] `_vdw_point(term, Val(k), n, gamma) -> (q0, dq0/dn, dq0/dgamma)`: q0 = k_F - (4 pi/3) eps_c^LDA(n) - (Z_ab/9) s^2 k_F with eps_c from `lda_c_pw` at zeta = 0 (the same object as the local part), derivatives by PureTaylor first-order in (n, gamma); form s^2 k_F as gamma/(4 k_F n^2) (no gamma^2, no division by a small k_F factor).
- [ ] Tests: BigFloat rows (committed from B1) at 10 points over n in [1e-12, 1e3], gamma from 0 to far tail, within 1e-6 (a) and 16 eps (b); q0 > 0 everywhere; gamma = 0 limit; Float32 finiteness at n = 1e-13 with gamma/n^2 in {4, 1e6}; mutation entries for Z_ab and the 4 pi/3. Commit `Add the vdW-DF q0 function`.

### Task B4: Pair sum, orders 0 and 1

Depends on Task 0 and, for the range loop, only on Task 0 (not on A2).

Files: `src/nlc/vdw_df.jl`, `test/vdw_df_energy_tests.jl`, `test/scans/vdw_grid_reference.jl` (committed reference arrays: BigFloat discrete energy with exact-kernel rows).

- [ ] **Step 0 (written evaluation form, measured in a throwaway script, no gate):** per pair R2, d1 = R q_i, d2 = R q_j, the table index, 16 coefficients; compare the table layouts (array of structures vs structure of arrays across j) for vectorization; record ns/pair of order 0 and 1 relative to the VV10 kernel from Task A2 on the same grid (to size the risk in spec section 3); a result worse than 6x VV10 starts Task B7 early.
- [ ] Failing tests: committed 300-point reference within 1e-6 (a) with the table error counted (b); vrho, vsigma against the gradient of the discrete interpolated energy (PureTaylor over BigFloat of the interpolant, 40 points) and against the exact-kernel BigFloat gradient within the table bound; the diagonal term (phi(0,0)); ranges; sub-threshold invariance; OffsetArray. Implement. Commit `Add the vdW-DF pair sum`.

### Task B5: Polarized, Float32, domain

- [ ] Polarized equalities; Float32 (table in Float32 vs Float64 inside): measure against the eps-counted bound; q0 range scan `test/scans/vdw_q0_domain.jl` over a molecular-like grid (where does d exceed the table range; asymptote error); limits stated or errors. Commit `Cover polarized and Float32 vdW-DF`.

### Task B6: Wiring

- [ ] `vdw_df1(T)`; `XC` carries it for `pbe_vdw()` and `b88_vdw()` (their semilocal outputs bit-identical to before); `nonlocal_term` for both; exports and docs; test that `nlc_evaluate!` with `nonlocal_term(pbe_vdw())` equals the direct call. Commit `Attach vdW-DF1 to pbe_vdw and b88_vdw`.

### Task B7 (conditional): Roman-Perez and Soler real-space factorization

Only if Task B4 Step 0 or Task G shows a table pair cost that gives a share of the hardware limit the user rejects, or (VV10 only) loses to ERKALE.

- [ ] Prototype module (same policy; `test_signatures` before timing): M helper splines in q0 and M(M+1)/2 radial functions phi_ab(R) built from the Task B2 generator; measure M for 1e-6 on the B4 references; compare ns/pair with the table kernel on both machines (interleaved) before adopting. Adopt only if both faster and within the accuracy rules; else record and close.

### Task B8: Quality, bench

- [ ] As A6 for the vdW-DF methods; bench cells `vdw_df1` in `bench/nlc_speed.jl` and its operation count in `bench/nlc_limit.jl` (gathers counted separately; written, not run). Commit `Add the vdW-DF quality workloads and bench cells`.

---

## Task G: One batched heavy run, then one push (after A and B land on one branch)

- [ ] **G1 Merge** both branches; resolve `src/PureXC.jl` and `composite.jl`; run the filtered new test files.
- [ ] **G2 Code shape.** Hashes of the 348 recorded semilocal cells unchanged (the `nlc` field must not alter their code); a changed hash is a stop.
- [ ] **G3 Libxc parity (local only):** VV10 parameter and threshold rows for 531, 255, 469.
- [ ] **G4 Timing:** per machine, one run of the nonlocal cells (VV10 and vdW-DF1, orders 0 and 1, Float64 and Float32, N about 5 000 and 20 000) with the hardware-limit report (achieved share per cell; the user sets the required share afterwards) and the ERKALE comparison for VV10 (PureXC must be faster), interleaved children, one thread, medians, clock capped, record raw samples; merge. VV10 slower than ERKALE, or a share the user rejects: fix it (Task B7 for vdW-DF, the A3 hand-bracket decision for VV10), re-time only that cell.
- [ ] **G5 Test run:** the new test files under `--check-bounds=yes` with peak RSS and per-file time (each at most 5 min and 2 GB); report growth beyond 10 percent for existing files.
- [ ] **G6 Docs:** `nlc` page, accuracy and speed tables, the amendment of `specs/nlc/vv10.md` (Q-V10) and of the design document's Non-goals; QuantumEngine step B12 note. Methods 13-15 are counted only when G3-G5 pass.
- [ ] **G7 One push** to main, watch every workflow including Documentation.

## Parallelism

| Agent | Tasks | Needs |
|---|---|---|
| Track A | 0, A1, A2, A3, A4, A5, A6, A7 | none |
| Track E (either agent or a third) | E | A1 (grid file from A7) |

| Track B | B1, B2, B3 (no dependency on Task 0), then B4-B6, B8 (need Task 0) | Task 0 for B4 |
| Either, after both | B7 (conditional), G | both tracks |

## Effort estimate (an estimate, not measured)

- Task 0: about 0.5 day.
- Task E (ERKALE build and harness): about 1 day, dominated by the dependency build and by matching grids; larger if ERKALE cannot take a supplied grid.
- Track A (VV10, mostly specified already in the 5 Dec plan): about 1.5-2 days, without the timing and push cycles that dominated method 11.
- Track B (vdW-DF, new spec, kernel generator, table, pair sum): about 3-4 days; B2 (accuracy of the table, corner behavior) is the main uncertainty.
- Task G: about 0.5-1 day, dominated by the timing windows; B7 adds about 1.5 days if needed.
- Tracks in parallel: about 4 days wall clock to Task G, 5-6 with G.
