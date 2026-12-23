# QuantumEngine step 10b (the double-hybrid gradient) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** The analytic nuclear gradient of the double hybrids B2PLYP, mPW2PLYP and DSD-PBEP86, restricted and unrestricted, on every J/K path, through the evaluator and from input files (gradient and geometry optimization), with their D3(BJ) dispersion once step 06b has it; every timed cell faster than the Rust oracle at 1 and 4 threads.

**Architecture:**
- Step 09's MP2 gradient, run on Kohn–Sham orbitals. Its density code already takes the two spin-scaling factors and calls the response operator of the Fock builder, so the exchange-correlation kernel enters the Lagrangian, the orbital response and the energy-weighted density without a new equation there.
- One new kernel: `tr(D V_xc^x)`, the derivative of the exchange-correlation potential contracted with a second density, in one pass over the grid, from the loops `xc_gradient!` has.
- The rest is wiring: a workspace argument, a keyword and the input branch.

**Tech Stack:** Julia 1.13 and the present `[deps]`; no new dependency.

**Spec:** `09-post-hf.md` ("MP2 gradient", "Double hybrids"), `10-tddft-spectroscopy.md` and `PLAN.md` (row 10b), outside the repository; the coordinator hands them out with this plan. The plan of step 09 ("What step 10b needs from this step") and Evidence E1 bind.

## Spec amendments

1. **10b does not wait for step 10.** The roadmap lists 06, 08 and 09; the kernel spec 10 was to provide, `xc_kernel_contract!`, came with step 08. Everything needed is on `main`: steps 08 Tasks 8–10 and 09 Tasks 6–8.
2. **The oracle's double-hybrid gradient is wrong** (E1): it takes the Hartree–Fock response with full exchange on Kohn–Sham orbitals, has no exchange-correlation kernel anywhere, and inherits the defects of its MP2 gradient. It is no reference; the reference is a finite difference of QE's own energy. Its time counts, because it does less work than is needed.
3. The published correlation weights are used (Q-DH: `1 − c` on the semilocal part, spin-resolved fractions for DSD-PBEP86), as in the energy since step 05.
4. **The Hessian of a double hybrid is not in this step.** Today's error names "10b double-hybrid Hessian"; the MP2 Hessian has no step either. Both go to step 21 (ruled, 2026-12-22; "Moved out" below), and both errors name it.
5. **Changed 2026-12-23, coordinator: the input path keeps the word.** Task 3 has it resolve the word to its functional with `resolve_functional(f, word)`, one call per method. That compiles the whole evaluator once per functional; the path takes the `KohnShamWord` of the other input runs instead, `MP2Evaluator` accepts it, and the arrays of the response and of the MP2 density stand in structs without the builder, so that their algebra is compiled once per element type and number of spins. The first call of an optimization from an input file may grow by at most 20 s on the Linux hosts.

## Task order and parallelism

| Task | Needs | Can start | Runs in parallel with |
|---|---|---|---|
| 0 record and cell | Step 2: user's approval (O6b-10b) | Step 1 **now** | all |
| 1 `tr(D V_xc^x)` | — | **now** | 0, 2 Step 1 |
| 2 relaxed density and gradient | Step 1: nothing; Step 2: 1 | Step 1 **now** | 0, 1 |
| 3 evaluator and input paths | 2; the dispersion part: 06b Task 3 | after 2 | 0 |
| 4 speed table and step gate | all | last | — |

Critical path: 1 → 2 → 3 → 4.

Beside other steps: Task 1 edits `dft/xc_gradient.jl` and `dft/xc_second.jl`, as step 10 Task 10 will. That task plans `xc_gradient_field!`, whose first-order form is this kernel: whichever starts first builds `xc_potential_gradient!` with this plan's interface and tests, and step 10 Task 10 calls it as its first-order form (noted in that plan too). Task 3 edits `gradients/evaluator.jl` and `geometry/input.jl` after 06b Task 3. Task 0 edits `bench/correlation_gate.jl` only, not `oracle_gate.jl` or the harness, which 06b Task 0 and step 14 Task 0 share. Step 08 Task 11 is open and edits `src/vibrations/{scf,input}.jl`: no task here touches them. Steps 11 to 14 share no file with Tasks 0 to 2.

Progress measure (PLAN.md): 5 tasks, counted with step 09's ten.

## The equations

`E = E_KS + E_PT2`, `E_PT2 = c_os E_os + c_ss E_ss` on the Kohn–Sham orbitals and orbital energies. The Kohn–Sham orbitals make the Kohn–Sham energy stationary, not `E`, so the gradient needs the response of the orbitals, as in MP2. The orbital energies are eigenvalues of `F = h + J[P] − c_x K[P] + V_xc[P]`, so wherever step 09 has the derivative of the Hartree–Fock matrix, the derivative of this `F` stands:

- along a density `D`: `G_σ[D] = J[D_α + D_β] − c_x K[D_σ] + ∫ f_xc D`, which is `response_apply!` of a `KSBuilder` with its kernel workspace. It occurs in three places of `mp2_relaxed_density!`: the right-hand side `X_ai`, the response equation, and `W_ij`.
- along a nuclear coordinate at fixed density: `h^x + J^x[P] − c_x K^x[P] + V_xc^x[P]`. The first three are step 09's terms with `c_x` in the cross term (`two_electron_cross_gradient!` takes it). New is

      E_PT2^x ∋ Σ_σ tr(P²_σ V_xc,σ^x[P⁰]),

  with the motion of the grid points and the Becke weights included, as in `xc_gradient!`.

At fixed densities `∂E_xc[P]/∂x` is what `xc_gradient!` returns, and `V_xc = ∂E_xc/∂P`. The order of the two derivatives can be exchanged, so `tr(D V_xc^x[P])` is the derivative of `xc_gradient!(P + εD)` at `ε = 0`. With `X^P = Pφ`, `X^D = Dφ` and `ρ¹, ∇ρ¹, τ¹` the density of `D`, the product rule gives per batch:

- the basis term of `xc_gradient!` with its own coefficients (first derivatives of the functional) and `X^D`;
- the same term with the changed coefficients `δv_ρ`, `2(δv_σ ∇ρ + v_σ ∇ρ¹)`, `δv_τ` (second derivatives, the numbers `xc_kernel_contract!` forms) and `X^P`;
- the weight term with `w (v_ρ ρ¹ + v_σ σ¹ + v_τ τ¹)`, `σ¹ = 2∇ρ·∇ρ¹`, in the place of `w e`.

Derived for this plan from the two docstrings; the review of 2026-12-22 derived them independently and agrees. The published derivation, Neese, Schwabe and Grimme 2007, could not be opened (paper check open). The tests of Tasks 1 and 2 check each term without it.

## Decisions

| # | Question | Decision | Tasks |
|---|---|---|---|
| D1 | How to get `tr(P² V_xc^x)` | `xc_potential_derivative!` exists and gives the `3N` matrices `V^x`; a trace with each is correct today, but costs a grid pass with matrix assembly per `nmax` coordinates and `3N nao²` numbers in all: for the 98 atoms of C32H66 (`nao` 420) 294 matrices. The contracted form is one pass of about twice the cost of `xc_gradient!`, and no matrix. The contracted form is built; the existing function is its independent test | 1 |
| D2 | Where it lives | A fourth mode of `XCSecondWorkspace`, which already holds the order-2 outputs, `Pφ`, `P∂φ`, the second AO derivatives, the coefficient array and the Becke scratch, and which the response needs anyway: one workspace for both. `_xc_basis_term!` and `_xc_tau_term!` get plain array arguments so that both workspaces call the same loops; since `xc_gradient!` then changes, its cells `g_total` and `g_xc_rks` get the base-against-head comparison of step 08 | 1 |
| D3 | By hand or by AD | The bilinear form needs the functional's second derivatives, which PureXC gives by AD; the rest is a product rule over loops that exist. First-order Taylor densities through the functional would give the same numbers at the cost of a second set of output arrays | 1 |
| D4 | Refusals | `GradientWorkspace` keeps refusing a functional with a PT2 term, so that nobody gets the gradient of half an energy; the correlation code asks for the Kohn–Sham part with the keyword `pt2_elsewhere = true` | 2 |
| D5 | Scope | The three double hybrids of the registry (all GGA). The new kernel takes LDA, GGA and meta-GGA and is tested with TPSS, so a later meta-GGA double hybrid needs nothing. Smearing, restricted open shells, solvents, fields and Hubbard terms throw, as MP2 does | 1–3 |
| D6 | Workers | The response and the kernel workspace share the evaluator's threads by step 08's rule (`_hessian_workers`' split for two pools); every pool is closed before the next opens | 2 |
| D7 | Speed cells | See below | 0, 4 |

**What a fair cell is.** `g_dh` is the PT2 part alone, B2PLYP orbitals at grid level 1, on H2/6-31G and water/STO-3G. Its oracle arm is the **stored** `g_mp2`: the oracle calls the same function for both methods and it uses nothing of the functional, so the operation count is that of the stored cell (water 64 to 66 s per call, H2 38 to 48 ms); running it again would measure the same loops. QE does more work (the kernel, the grid). Gated on total time for water. **Changed 2026-12-22, user:** `g_dh` of H2 is shown with its number and the reason and does not decide; the oracle's gradient has no functional and no grid and is wrong for a double hybrid, and the part both compute takes QE 0.9 ms. `opt_dh`, H2/6-31G from 1.40 bohr, B2PLYP: the run a user gets; gated on time per energy-and-gradient evaluation, and on the total if QE's final energy is not above the oracle's by more than 1e-6 Ha plus the stated fitting and grid differences.

**Stops.** (1) A timed cell at or below 1. (2) A new dependency. (3) A gradient outside its finite-difference bound. (4) A StrictMode finding only an exemption would clear. (5) Clean room. (6) A finite difference in `src`.

## Global Constraints

- **Speed.** Every timed cell above 1x against the oracle on the Linux timing host, clock locked through `~/bin/pureblas-cpufreq`, 1 and 4 threads, median of per-call times, raw samples kept, one warm process per thread count, 7 rounds (one call per round above 2 s), oracle arm from the cache. `--check-bounds=auto` when timing. Peak resident memory on both cells by step 09's rule.
- **Oracle.** No task runs or builds it. Its own source at 8871d5f1 may be read; never rustxc or Libxc source.
- **Molecules.** Every gradient claim is tested on at least one molecule without any element of symmetry (step 09's distorted H3O+ and NH3+), frozen and all-electron.
- **Tests.** Seconds each. Per-push items of the whole step: at most 30 s of CI time, read from the CI per-item table: one item, `"dh gradient: no symmetry"`, budget 28 s. Its parts were measured in CI run 51057147117: `"mp2 gradient: no symmetry"` 17.2 s, `"double hybrid: b2plyp reference"` 12.6 s (water/6-31G, compilation of the Kohn–Sham path included). It runs every new line of the restricted path. If it exceeds 30 s, one coordinate is dropped, then H2 takes its place and the molecule without symmetry goes to `:checks`. Everything else `tags = [:checks]`, off `test/enabled.toml`. Filtered runs through `xcjob` with `--check-bounds=yes`; one full per-push suite before the step gate.
- **StrictMode.** `(:typestable, :noboxing)` everywhere, `:noalloc` only on `!` names, zero `@strict_exempt`. The scan is the judge: every new or changed `src` function runs in `test/strict/workload.jl` in Float64 and Float32 before each push. A StrictModeTest `test_signatures` or `@test_noalloc` proof is written only where a finding looks false or the scan cannot judge, and the item says which.
- **Derivatives.** Finite differences in tests only: `FDHessian.fd_reference` with its bound, SCF at step 09's `MP2FD.OPTIONS`, the grid rebuilt at each geometry.
- **Memory.** Checked against `memory_limit_bytes` before allocating. On top of step 09 (benzene 13 MB, C32H66 3.1 GB): the kernel workspace with `nmax = 1` (it keeps two accumulators): `2 (nworkers + 1) nao²` numbers, about 14 MB for C32H66 at 4 workers, and the batch buffers of `XCSecondWorkspace`'s docstring, whose parts of size `42 · batch · 3N` and `130 N²` are for the Hessian and not used here. Task 2 states the bytes at both sizes and leaves the unused buffers empty if they exceed step 09's own share at benzene.
- **Code.** Generic indexing, no fast-math, no `@inbounds` without a measured gain, no loosened tolerance, no Python of any kind, no host names or local paths in tracked files. Run options are runtime values. Errors start with the module's prefix, built with `@msg`.
- **Commits.** Author `el-oso <15278831+el-oso@users.noreply.github.com>`; body ends `Refs #6.` then the `Assisted-by:` trailer. Each reviewed task is pushed to `main`; mutation entries run and do not block.

## Review Focus

1. **Each new term must be able to fail a test.** Three places take the kernel and one the new trace; leaving out any one must break an item by more than its bound. Task 2, `"dh gradient: every term load-bearing"`.
2. **Spin components.** DSD-PBEP86 has `c_os ≠ c_ss`; B2PLYP does not and hides a mix-up. Task 2.
3. **`c_x` counted once** in the cross term and in the response, on fitted and exact paths. Task 2, `"dh gradient: paths"`.
4. **The Hartree–Fock limit.** A functional with zero semilocal weight, `c_x = 1` and `(1, 1)` is MP2. Task 2.
5. **No energy without its parts.** The evaluator's energy is Kohn–Sham plus PT2 (plus dispersion), equal to `double_hybrid_energy`'s. Task 3.

## File structure

```
QuantumEngine/
  src/dft/xc_second.jl            xc_potential_gradient!, both spin forms            ~150 new lines
  src/dft/xc_gradient.jl          _xc_basis_term!, _xc_tau_term! on plain arguments  ~20 changed
  src/correlation/mp2_density.jl  the kernel workspace handed to the response        ~25
  src/correlation/mp2_gradient.jl the XC trace, the keyword c, the Kohn–Sham evaluator ~70
  src/gradients/assemble.jl       pt2_elsewhere                                      ~5
  src/gradients/evaluator.jl, src/geometry/input.jl   input branches                 ~50
  test/dft_xc_potential_gradient_tests.jl, test/correlation_dh_gradient_tests.jl     ~300
  docs/src/{correlation,dft,parity,api}.md
```

---

### Task 0: Record and cell

- [x] **Step 1 (now): the record** from E1 in `docs/src/{correlation,parity}.md`; the QE arms `g_dh` and `opt_dh` in `bench/correlation_gate.jl`, `g_dh` reading the stored `g_mp2` cells. The harness needs no change: `opt_total` takes `--method b2plyp`. Commit `Record the oracle's double-hybrid gradient`.
- [x] **Step 2 (coordinator, one run, after the user approves):** `opt_total` H2/6-31G `b2plyp`, part of O6b-10b in the plan of step 06b (about 2 of its 3 minutes; no capture).

Task 0: complete (2026-12-23, CI run 51203216682 at `9dc3371e2`): `f16ab477a` the record, `ab1b0739c` and `c072d5bb2` the cells, `daf4976bb` the oracle run.

### Task 1: The exchange-correlation potential's gradient against a density

**Interfaces.** `xc_potential_gradient!(G, ws::XCSecondWorkspace, P, D) -> G` and `xc_potential_gradient!(G, ws, Pα, Pβ, Dα, Dβ)`: add `tr(D V_xc^x[P])`, `Σ_σ tr(D_σ V_xc,σ^x)`, to `G` (`natom × 3`, as `xc_gradient!`). Allocates nothing. `D` is any symmetric matrix; its density is not clipped.

- [x] **Step 0: Evaluation form.** Operations per point against `xc_gradient!` and against `xc_potential_derivative!` for water, benzene and C32H66; bytes.
- [x] **Step 1: Failing tests,** all `:checks` (budget above). `"xc potential gradient: matrices"` (distorted water, 6-31G, level 0, a random symmetric `D`: equals the traces with `xc_potential_derivative!`'s matrices, class (b); LDA, PBE, B2PLYP's semilocal part, TPSS). `"xc potential gradient: spin"` (OH, the unrestricted form against the matrices; and `Pα = Pβ = P/2`, `Dα = Dβ = D/2` against the restricted form). `"xc potential gradient: along the density"` (`fd_reference` of `xc_gradient!(P + εD)` in `ε`: an oracle that shares no second derivative). `"xc potential gradient: weight term load-bearing"`. `"xc potential gradient: sum over atoms"` is zero to rounding. Float32; `OffsetArray` inputs; `==` at a fixed worker count.
- [x] **Step 2: Implement; strict workload; base-against-head timing** of `g_total` and `g_xc_rks` (D2); time the new kernel beside `xc_gradient!`. Commit `Add the gradient of the XC potential against a density`.

Task 1: complete (2026-12-22; 00990fe83).
- Step 0, matrix products per grid point with `m` AOs in reach: `10 m²` for `xc_gradient!`, `18 m²` for the new kernel, `(10 + 12 N) m²` for the matrices of `xc_potential_derivative!` (GGA, `N` atoms), so 2.6, 8.6 and 66 times fewer for water, benzene and C32H66. The matrices of all coordinates would take 12 kB, 1.3 MB and 415 MB in 6-31G; the kernel keeps `6 N` numbers per worker.
- Step 1: `"weight term load-bearing"` is an assertion of `"along the density"` (above 1e4 bounds; measured 2e6), `"sum over atoms"` one of `"matrices"` and `"spin"`. Repeats compare within `8 eps` (AGENTS.md, Tolerance policy), not with `==`. The largest difference is 7.6e-3 of the bound against the matrices and 3.9e-3 against the finite differences. DSD-PBEP86 is left out of the finite differences (see Task 2). The coverage gate needs the two methods on the push list: `"xc second: pbe sum rules"` compares both spin forms with the traces.
- Step 2: the scan of `DFT` has no finding in Float64 and Float32. Before against after on the Linux timing host, one thread, 6-31G, level 1, medians: `g_xc_rks` 0.94 to 0.98 and `g_total` 0.96 to 0.99 of the time before, over PBE, B3LYP and TPSS on water and benzene. The new kernel takes 1.32 to 1.83 times `xc_gradient!` (`bench/results/xc_potential_gradient_2026-12-22.jsonl`).

### Task 2: The relaxed density and the gradient on Kohn–Sham orbitals

**Interfaces.** `MP2GradientWorkspace(…; xc = nothing)` takes an `XCSecondWorkspace` for a `KSBuilder` and hands it to its `ResponseWorkspace`; none with a functional, or one without, is that constructor's error. `mp2_gradient!` adds the trace to `components.correlation` when the workspace has one. `Gradients.mp2_energy_gradient(…; c = (1, 1))` builds the kernel workspace in place, on the builder's own grid and functional: one `XCSecondWorkspace(…; nmax = 1)` from the fields of its `XCTerm`. `Vibrations` has the same two lines in `_xc_second`; they stay there, because step 08 Task 11 is editing that file.

- [x] **Step 1 (now): the density.** `"dh density: dipole"` (`:checks`; `−tr(P² D_k)` against central differences of the scaled PT2 energy in an electric field, every orbital relaxed: water/STO-3G with B2PLYP, OH with DSD-PBEP86, a point charge beside the axis separating its two π orbitals; frozen 0 and 1). This tests the kernel in the right-hand side and in the response before a gradient exists. `"dh density: mp2 limit"` (Review Focus 4: `XC(((0.0, pbe_x()),); exx = 1, pt2 = (1, 1))` gives step 09's density to the response tolerance). Commit `Take Kohn-Sham orbitals in the MP2 density`.
**DSD-PBEP86 in finite differences (changed 2026-12-22, coordinator).** The Perdew–Zunger energy inside P86 jumps at `r_s = 1` with its published constants (3.2e-5 Ha per electron), so the energy of a grid jumps when a point passes that density. On NH3+ the gradient of the published functional is 2.3e-5 Ha/bohr (270 bounds) from its own finite difference. With two constants of the branch `r_s < 1` changed, for the unpolarized and the polarized gas, so that value and slope are continuous, the same code agrees over all 12 coordinates to 4.7e-10 (0.013 bounds). The finite-difference items and the dipole item of the density use this variant; one assertion ties the published functional to it (measured difference 2.7e-7).

- [x] **Step 2: Failing tests of the gradient**, each against `fd_reference` of the evaluator's energy: `"dh gradient: no symmetry"` (distorted H3O+/STO-3G, B2PLYP, level 0, default frozen core, two coordinates; all coordinates and all-electron; `:checks`: changed 2026-12-22, coordinator, the per-push job has no room for its 94 s under coverage). `"dh gradient: dsd"` (`:checks`; distorted NH3+, unrestricted, DSD-PBEP86). `"dh gradient: mpw2plyp"` (`:checks`; H2/6-31G). `"dh gradient: paths"` (`:checks`; water, the five J/K paths, one coordinate each). `"dh gradient: every term load-bearing"` (`:checks`; Review Focus 1: the workspace is edited between density and gradient, as step 09's `change` hook does). `"dh gradient: mp2 limit"` (equals `MP2Evaluator`'s gradient on a Hartree–Fock method to 1e-8). `"dh gradient: rhf equals uhf"`. `"dh gradient: sum rules"` (net force; the net torque only within the grid's rotational error, measured). `"dh gradient: refused"`.
- [x] **Step 3: Implement; strict workload; time** `g_dh`. Commit `Add the double-hybrid nuclear gradient`.

If a finite-difference item misses its bound at level 0, the cause is found before the level is raised: with moving points and weights the derivative is that of the discrete sum, so the bound does not depend on the grid.

Task 2: complete (2026-12-23, CI run 51203216682 at `9dc3371e2`): `4d1439e85`, `53bbdf514`, `252001b55`. In Float32 `v2sigma2` of B88 overflows below |∇ρ| ≈ 2e-14; the second derivatives of such a point are 0. The right-hand side, the response, the energy-weighted density and the traced gradient read one kernel per grid point, which took `g_dh` of H2 from 138 to 74 ms at one thread. `g_dh` of water is 305 and 823 times the oracle's speed; that of H2, which does not decide, 0.61 and 1.38.

### Task 3: Evaluator and input paths

Task 3: complete (2026-12-23, CI run 51262390769 and Documentation run 51262390736 at `d693654e1`): `60822a703`, `0f883fc0e`, `b43debdb0`, `d693654e1`. The input path keeps the word (amendment 5). First `optimize_from_input` of a fresh process on a Linux host with locked clock, precompile workload off, one run each: 174.8 s before the two commits, 167.1 s after. Median time before over after, 1 and 4 threads: `g_dh` 1.005 to 1.011, `g_mp2` 0.993 to 1.003, `mp2_density` 0.993 to 1.055, `opt_dh` 1.002 and 1.016, `opt_mp2` 1.017 and 1.013, `polarizability` 0.995 to 1.003, `tddft` of water 0.992 to 1.004; `hessian_total` of water at 4 threads, four processes per arm, 17.66 to 17.88 ms and 31.13 to 31.32 ms. The Raman cells and `tddft` of benzene were not compared. The timed cells use a `KohnSham` method, not the word. Double hybrids stay refused as ONIOM layers.

**Interfaces.** `MP2Evaluator(ev; …)` accepts an evaluator with a `KohnSham` method whose functional has PT2 fractions and takes `c` from them; a functional without them is an `ArgumentError`. `mev.ev`'s dispersion (06b Task 3) is added to energy and gradient.

- [x] **Step 1: Failing tests.** `"dh evaluator: energy"` (equals `double_hybrid_energy` plus, with 06b, the dispersion). `"dh evaluator: input gradient"` and `"dh evaluator: optimization"` (`:checks`; H2 B2PLYP from an input file: a stationary point of the energy; written files read back). `"dh evaluator: refusals"` (solvent, smearing, restricted open shell, and band, transition-state, frequency and dynamics jobs, which refuse MP2 today and refuse double hybrids with the same message). TrimCheck item per entry.
- [x] **Step 2: Implement.** The input path resolves the word to its functional with `resolve_functional(f, word)`, one call per method, so that no local holds one of several types; `_check_gradient_input` and `_with_mp2_evaluator` take double hybrids. Without 06b, `dispersion true` keeps throwing. Commit `Run double-hybrid gradients from input files`.

### Task 4: Speed table and step gate

Task 4: complete (2026-12-23). CI run 51273417777 and Documentation run 51273417753 are green at `b23a4e001`, which contains the last source commit of this step, `ab693ffbe`; runic clean. The cells that decide are above 1, the smallest `opt_dh` of H2 at 4 threads, 2.15; `g_dh` of water is 305 and 823. They were timed before `b43debdb0`, which changed the time of these kernels by less than 2 % (Task 3). No finite-difference step in the new source. The review against the plan found no wrong result; its findings are corrected in `ab693ffbe`. The row of `parity.md` on the gradient of a double-hybrid run stays, for `Gradients.gradient` alone, which refuses the functionals with a PT2 term. Handed over to step 21: excited-state gradients use `xc_potential_gradient!` with their difference density, and the Hessian of MP2 and of the double hybrids. Mutation run (2026-12-23, control passed): 11 entries, the nine `dh-` and `xc-potential-gradient-` ones, `response-xc-kernel-dropped` and `xc-kernel-overflow-kept`, are killed by the items they name.

- [x] **Step 1:** Time both cells; tables in `docs/src/correlation.md`, raw samples in `bench/results/`. A cell at or below 1 is decomposed: kernel in the response per iteration, iterations, new trace, step 09's parts.
- [x] **Step 2:** One full per-push suite; CI, Documentation and runic green on a commit that holds the last source commit, run id recorded; no finite-difference step in the new source; mutation run once (entries: the kernel left out of the response, `c_os` and `c_ss` exchanged, the weight term left out). Commit `Complete QuantumEngine step 10b`; one review against the specs and this plan.
- [x] **Step 3:** Report residuals, `parity.md` rows (the row "gradient of a double-hybrid run" goes), and the handover to step 21: excited-state gradients use `xc_potential_gradient!` with their difference density.

## Moved out of this step

| Item | Goes to | Until then |
|---|---|---|
| Hessian (frequencies) of MP2 and of double hybrids | step 21, gradient extensions (ruled, 2026-12-22); the coordinator adds it to PLAN.md's row 21 | the error of `Vibrations` stays and names step 21; the line changes with step 08 Task 11 or after it |

## Questions for the user

None open.

Paper that would clear a mark and blocks nothing: Neese, Schwabe, Grimme, J. Chem. Phys. 126, 124115 (2007), doi:10.1063/1.2712433.

## Evidence

**E1. The oracle at 8871d5f1.** `optimization/optimizer.rs:112-136`: energy and gradient of a double hybrid are the Kohn–Sham ones plus `c_mp2` times those of MP2, one factor for both spin parts (0.27, 0.25, 0.46), taken from the run's functional; a missing auxiliary set silently drops the correlation. `gradients/mp2.rs:193-214`: the response matrix is `Δε + 4(ia|jb) − (ib|ja) − (ij|ab)`, the Hartree–Fock one with full exchange, whatever the functional; no kernel; a failed solve becomes zeros. `:323-518`: one-electron, overlap and two-electron terms, the exchange part of the cross term with the factor of Hartree–Fock; no exchange-correlation term. So on Kohn–Sham orbitals its PT2 gradient lacks both kernel terms and `tr(P² V_xc^x)` and has the wrong exchange fraction, besides the defects of step 09's E1. `runners/single_point.rs:232`: the energy of a single point uses the same factors. The plain gradient of a double hybrid outside the optimizer has no PT2 term.

**E2. QE code read for this plan** (`main` at 60bb13fb3). `mp2_relaxed_density!(ws, scf; c, response_tol)` calls `response_apply!(ws.V, ws.rws, ws.D)` for the right-hand side and for `W_ij`, and `solve_response!`; its `ResponseWorkspace` is built without `xc`, which with a `KSBuilder` throws. `_apply_block!` adds `xc_kernel_contract!` to `J − c_x K`, restricted and unrestricted. `mp2_gradient!` calls `gradient!` for the reference part, then `two_electron_cross_gradient!(…, gws.a_x)`, `one_electron_gradient!`, `pulay_gradient!` and the fitted terms: no exchange-correlation trace. `GradientWorkspace` refuses PT2 functionals (`_refuse_pt2`), `MP2Evaluator` refuses every method but Hartree–Fock. `XCSecondWorkspace` has modes 1 (kernel), 2 (potential derivative), 3 (Hessian); its worker holds `AOBatch` with second derivatives, `X`, `Xj`, `Xβ`, `Xjβ`, `coef` and a `BeckeWorkspace`. `_xc_basis_term!` reads `X`, `Xj`, `coef`, the batch and the AO-to-atom list only. Every functional of the three double hybrids has order-2 outputs in PureXC, which the Hessian tests of step 08 use for the same families.

**E3. Stored oracle cells**, median per call, release / native build: `g_mp2` water/STO-3G 66.4 / 64.3 s at 1 thread, 65.5 / 65.3 s at 4; H2/6-31G 47.9 / 45.3 ms and 40.4 / 38.4 ms. `opt_total` H2/6-31G MP2 123 / 116 ms and 95 / 90 ms; water PBE/6-31G level 1 40.1 / 24.5 s at 1 thread. QE's MP2 on the same: `g_mp2` H2 0.93 ms, water 13.3 ms; `opt_mp2` 44.8 ms at 1 thread (`docs/src/correlation.md`).

**Sources.** The equations rest on step 09's, tested there by finite differences and field derivatives, and on step 08's definitions of `xc_gradient!` and `xc_kernel_contract!`. Not opened: Neese et al. 2007 (no open copy found on 2026-12-22; citation checked against Crossref).
