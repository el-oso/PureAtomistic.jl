# QuantumEngine step 13 (real-space analysis) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add the module `QuantumEngine.Analysis`: density, gradient, Hessian and kinetic-energy density on regular grids, Gaussian cube files, the topology of the density (critical points, bond paths, grid-based Bader basins, localization and delocalization indices), ELF, NCI, IGMH, the dual descriptor and HOMA, with the oracle's `.ext`, `.int`, `.sum` and `.sumviz` reports; every timed cell faster than the oracle at 1 and 4 threads.

**Architecture:**
- One module, `src/analysis/Analysis.jl`: `Analysis → (SCF, DFT, Integrals, Basis, Input, IO, System, Units, Errors)`. All fields come from one evaluator, `evaluate_density`, which runs step 05's `evaluate_aos!` on blocks of at most 256 grid points with their shell lists. Every derivative is analytic, from the AO derivatives; the only finite differences are in tests.
- Critical points are found by Newton's method on a function returning value, gradient and Hessian for a batch of points, so all seeds advance together.
- One partition routine serves the density (atomic basins) and ELF (its basins). Its default is the near-grid method of Tang, Sanville and Henkelman (S1); the oracle's plain grid ascent stays selectable (user, 2026-12-21).
- Results are plain structs; report writers turn them into the oracle's files.

**Tech Stack:** Julia 1.13; LinearAlgebra, StaticArrays, StrictMode (all in `[deps]`). No new dependency.

**Spec:** `13-analysis.md` of the QuantumEngine rewrite specs, with `PLAN.md` ("Progress measure", gates) and `99-open-questions.md` (Q-STUBS, Q-PLOT). They live outside the repository; the coordinator hands them to each implementer and reviewer with this plan. ESP charges are part of step 06b. IQA and DMFT-IQA are step 25.

## Spec 13 amendments

1. **Oracle facts at 8871d5f1** (E1): the basin "atomic energy" is now `−∫G` with the exact orbital `G`, not Thomas–Fermi; CPU mode no longer switches to the GPU for the density.
2. **The kinetic energy density at a critical point is the exact orbital one**, `G = ½ Σ n_i |∇ψ_i|²` (step 05's τ). The oracle uses Abramov's approximation, which is negative at the nuclear maxima of its own H2 report (`G = −0.509`). The approximation is kept as the field `G_abramov` with its `V_abramov = ¼∇²ρ − 2 G_abramov`, compared with the oracle at bond critical points. `E_HB = ½V` uses `V_abramov`: the relation was fitted to measured densities, which have no orbitals and so no exact `G` (for H2 the exact `G` at the bond point is 0, the approximate one 0.156). `parity.md` row.
3. **The bond order `exp(1.8(ρ − 0.25))` is not ported:** its constants have no source, and `δ(A, B)` is the bond order the partition itself defines. The report prints `δ(A, B)` in its place. `parity.md` row.
4. **`δ` and `λ` per spin:** `δ(A, B) = 2 Σ_σ tr(P_σ S_A P_σ S_B)`, `λ(A) = Σ_σ tr(P_σ S_A P_σ S_A)`; the oracle uses the total density also for open shells, which is wrong there, and samples every n-th point above 500,000 points. QE uses every point.
5. **The default partition is the near-grid method, not the oracle's** (user, 2026-12-21; spec 13 had put better partitions out of scope). The oracle moves to the neighbor of highest density, without dividing by its distance, and so along the 26 grid directions only; the surfaces it finds follow the grid. For H3O⁺ its three equivalent hydrogens differ by 0.05 to 0.19 electrons, depending on the orientation; the near-grid method leaves 0.005 to 0.011 (E5). `method = :grid_bader` selects the oracle's rule. The spec's H2 test (`1.0 ± 0.01`) runs at the spacing `10.4/103`: at 0.1 bohr a grid plane is the mirror plane itself, and its points all go to one atom (0.038 electrons).
6. **ELF basins come from the grid partition**, not from `critical_points` on `−ELF`: ELF maxima are often circles or spheres (lone pairs of linear molecules, core shells), where Newton's method is singular, and its Hessian needs third AO derivatives.
7. **ELF is 0 where `ρ < 1e-10`**, as in the oracle: below it `D/D_h` is a ratio of rounding errors, so the spec's "1 at every point of H2" holds above that density.
8. **The IGMH free-atom densities are the spherical atomic SCF densities of step 04's SAD guess.** The oracle's single exponentials integrate to one electron for every element, so a carbon atom weighs as much as a hydrogen.
9. **The `−0.429 V` energy** is kept only as the source decides (Q2).
10. **HOMA** gains CS and NO from the same table as the spec's four bond types, and its benzene test uses the fixture geometry (C–C 1.40 Å), whose value is a closed form, instead of an RHF/6-31G optimization.

**Precondition.** Steps 02, 04 and 05 on `main` with their gates passed.

## Task order and parallelism

| Task | Needs | Can start | Runs in parallel with |
|---|---|---|---|
| 0 oracle record, harness, captures and cells | Step 3: user's approval of the oracle run | Steps 1–2 now | all |
| 1 module, grids, density evaluator, cube files | — | now | 0, 7 Step 1 |
| 2 critical points and bond paths | 1 Step 2 (evaluator) | after 1 | 3, 4, 5, 6, 7 |
| 3 basins, basin properties, `λ` and `δ` | 1 | after 1 | 2, 4 Step 1, 5, 6, 7 |
| 4 ELF | 1; Step 2 needs 3 (partition) | after 1 | 2, 3, 5, 6, 7 |
| 5 NCI | 1 (with `SCF.atomic_densities`) | after 1 | 2, 3, 4, 6, 7 |
| 6 IGMH | 1; the preprint (Q1) for Step 2 | Step 1 after 1 | 2–5, 7 |
| 7 HOMA, Fukui indices, dual descriptor | Step 1 nothing; Step 2 Task 1 | Step 1 now | 0–6 |
| 8 reports and input path | 2, 3; each further section its task | after 2 and 3 | 4–7 |
| 9 oracle parity and speed table | 0 Step 3; 2–8 | after 8 | — |
| 10 step gate | all | last | — |

After Task 1, five tasks run at once; each is self-contained and suits a separate agent. Task 1 Step 1 pushes the skeleton with one `include` per file.

Progress measure (PLAN.md): this plan has 11 tasks (0–10). The ESP charges of step 06b count with step 13, so the parent's total is 11 plus the ESP tasks of the 06b plan, which does not exist yet; until it does, the fraction uses 11.

## Decisions

| # | Question | Decision | Tasks |
|---|---|---|---|
| D1 | Grid convention | The oracle's: origin at the minimum minus the margin, `n = ceil(extent/h)` points per axis (E1); margin 4.5 bohr (topology), 4.0 (ELF, NCI, IGMH, dual descriptor), 5.0 with 40³ points (`export_cube`, spacing `extent/(n − 1)`). Storage order x slowest, z fastest, as in cube files | 1 |
| D2 | Screening | Step 05's `shell_extents` (values below 1e-15) per block. The blocks are evaluated by the worker pool, each writing its own points, so results are `==` at any worker count | 1 |
| D3 | Seeds of the critical-point search | Every nucleus (not ghosts), every pair midpoint within 12 bohr, and every grid point where `|∇ρ|²` is not larger than at its 26 neighbors and `ρ ≥ 1e-4`. Interior points only. When the Poincaré–Hopf sum is not 1, the search is repeated once with the oracle's seeds, every point with `|∇ρ|² < 0.05` (84,000 of 326,000 for water, E3), because two critical points closer than a spacing can share one minimum | 2 |
| D4 | Newton iteration | Step length at most 0.3 bohr, at most 50 iterations, `|∇ρ| < tol = 1e-6` (spec) for acceptance and one more step after it; `ρ ≥ 1e-5`; duplicates within 0.01 bohr merged; `kind` from the eigenvalue signs. A nuclear maximum at Z ≥ 3 is accepted at the nucleus: its curvature is about 1e6 (E3) | 2 |
| D5 | A Poincaré–Hopf sum still unsatisfied after D3's second search | Returned as `complete = false` and printed in the report as the oracle does; never hidden | 2, 8 |
| D6 | Basin assignment | `method = :near_grid` (default; S1, section 2.3): from each point, `∇ρ` by central differences on the grid (eq. (4)); the step `r_grad = c ∇ρ`, `c = min(h/|∇ρ_k|)` (eqs. (5), (6)), rounded to the nearest grid point; the difference accumulates in a correction vector (eq. (7)), and a component beyond half a spacing gives a correction step. Three departures from S1: the correction step is taken together with the grid step, so one move covers up to two spacings; a move that does not go uphill is replaced by one step to the neighbor of largest `Δρ/|Δr|` (eq. (1)), with the correction reset (measured in 0.02% to 2.1% of the moves); and **every** point follows its own trajectory to a maximum, instead of stopping at assigned points and refining the boundary afterwards (S1, steps (v) to (vii)): the result does not depend on the order or the number of workers. `method = :grid_bader`: the oracle's ascent, its loop order included. Both: points with `ρ < 1e-6` unassigned, a maximum belongs to the nearest atom; `:near_grid` counts a point as a maximum when no neighbor is higher by more than 1e-10 relative, `:grid_bader` compares strictly, as the oracle does, because its purpose is parity (coordinator, 2026-12-22). Reports name the method and say "grid-based Bader partition" (spec) | 3 |
| D12 | One partition for every result | `basins` returns a `BasinPartition` that carries its labels, grid and method; `basin_properties`, `delocalization_indices` and the `.int`, `.sum` and `.sumviz` writers take that object and nothing else, so charges, multipoles, `λ`, `δ` and the reports cannot come from different partitions | 3, 8 |
| D7 | Virial energy | `E(A) = −∫_A G`, labeled as such; no scaling by the virial ratio | 3 |
| D8 | Synaptic order of an ELF basin | The number of core basins it touches on the grid (26-neighborhood); a basin that holds a proton counts that hydrogen as a core | 4 |
| D9 | ELF of an open shell | Two fields, one per spin, from `D_σ = τ_σ − |∇ρ_σ|²/(8ρ_σ)` over `(3/10)(6π²)^{2/3} ρ_σ^{5/3}`, both half of the quantities in S4, eq. (1), so the ratio is the same; a closed shell returns one field, S4, eqs. (2)–(3), the oracle's | 4 |
| D10 | Bonds for HOMA and fragments | A pair closer than 1.3 times the sum of the covalent radii (`Units`), the rule of `Geometry.internals`; the oracle takes the GUI's bonds and, for fragments, 3.8 bohr | 6, 7 |
| D11 | A cell at or below 1 | Stop; decompose into AO evaluation, density products, partition, integration, output, and fix the largest | 9 |

**Stops.** (1) A timed cell at or below 1 against the oracle. (2) A new dependency. (3) A parity residual beyond tolerance. (4) A StrictMode finding only an exemption would clear. (5) Clean room. (6) A finite difference in `src`. (7) A formula or constant without an opened source. A missing capture or cell is not a stop.

## Global Constraints

- **Speed.** Every timed cell above 1x against the oracle on the Linux timing host, clock locked through `~/bin/pureblas-cpufreq`, 1 and 4 threads, median of per-call times, raw samples kept; one warm process per thread count, 3 rounds of 10 calls (one call per round above 2 s), the oracle arm from the cache, never re-run. A cell at or below 1 is a stop to fix, never to accept. Peak resident memory of both arms on every `*_total` row, with the bare Julia session's beside it (PLAN.md); on benzene the stop applies to QE's own growth above that session, against the oracle's peak. `--check-bounds=auto` when timing.
- **Oracle.** No task runs or builds it; the coordinator does, after the user approves (Task 0 Step 3). Its own source at 8871d5f1 may be read, citing file and line; never rustxc or Libxc source.
- **Tests.** Seconds each; heavier items `tags = [:checks]` and off `test/enabled.toml`; filtered runs through `xcjob` with `--check-bounds=yes`; one full per-push suite before the step gate. Step gate = per-push CI, Documentation and runic green.
- **StrictMode.** `(:typestable, :noboxing)` everywhere, `:noalloc` only on `!` names, zero `@strict_exempt`; the two `@strict_policy` lines end `Analysis`. Every new or changed `src` function is proved with StrictModeTest: concrete signatures (Float64, Float32) in `test/strict/workload.jl`, `test_signatures` items for constructors and non-`!` entry points, `@test_noalloc` behind `test_compiled` for each `!` function. Prototype code outside `src/` lives in a module with the same policy and passes `test_signatures` and the code-shape check before any timing.
- **Derivatives** analytic from the AO derivatives; finite differences only as a test oracle.
- **GPU-ready.** One block of points per item with a thin CPU loop; `evaluate_density` is the kernel step 16 ports. Options are runtime values.
- **Code.** Generic indexing, no fast-math, no `@inbounds` without a measured gain, no loosened tolerance, no Python of any kind, no host names or local paths in tracked files. Errors start with `analysis:`, built with `@msg`.
- **Commits.** Author `el-oso <15278831+el-oso@users.noreply.github.com>`; body ends `Refs #6.` then the `Assisted-by:` trailer. Each reviewed task is pushed to `main`; mutation entries run and do not block.

## Review Focus

1. **Memory of a fine grid on a large molecule.** The point count and bytes are checked against `memory_limit_bytes` before allocation; the error states both and the spacing that fits. Task 1, `"grid: memory limit"`.
2. **Ghost atoms, ions, open shells.** A ghost is no nucleus, attractor or basin; the net charge is `ΣZ − N`, with the molecule's own charge in the report (the oracle prints `ΣZ − N` as if neutral); spin densities enter `δ` and ELF. Tasks 2, 3, 4, `"basins: ion"`, `"cp: ghost"`.
3. **An atom whose density maximum is not at its nucleus** (H in STO-3G: 0.083 bohr inside the bond, E2). The attractor still maps to the right atom. Task 2, `"cp: h2"`.
4. **A single atom and a molecule with no bond critical point.** One attractor, sum 1, no path, no crash. Task 2, `"cp: atom"`.
5. **A cube file from another program** (negative atom count, a data-set line, different line breaks, units flagged by negative voxel counts). Read correctly or refused with the line number. Task 1, `"cube: foreign files"`.

## File structure

```
QuantumEngine/
  src/analysis/Analysis.jl     module file: includes, exports, policy last
  src/analysis/grid.jl         CubeGrid, cube_grid, blocks
  src/analysis/density.jl      evaluate_density, DensityAt (batched point evaluator)
  src/analysis/cube.jl         write_cube, read_cube
  src/analysis/topology.jl     critical_points, bond_paths, poincare_hopf, descriptors
  src/analysis/basins.jl       basins, basin_properties, delocalization_indices
  src/analysis/elf.jl          elf, elf_basins
  src/analysis/nci.jl          nci
  src/analysis/igmh.jl         atomic_densities, igmh
  src/analysis/reactivity.jl   dual_descriptor, condensed_fukui, homa
  src/analysis/report.jl       the four report files
  src/analysis/input.jl        analysis_from_input
  test/analysis_{grid,cube,topology,basins,elf,nci,igmh,reactivity,report,oracle}_tests.jl
  docs/src/analysis.md
```

Modified: `src/QuantumEngine.jl`, `src/dft/{DFT,density}.jl` (density Hessian; `_shell_list` made `public`), `src/scf/{SCF,sad}.jl` (public atomic densities), `test/fixtures.jl` (`water_dimer()`), the shared test, docs and bench files, `AGENTS.md` (module, layer graph, prefix; one-line notice to the PureAtomistic session before the push).

---

### Task 0: Oracle record, harness kernels, captures and cells

**Files:** `docs/src/{analysis,parity}.md`, `bench/oracle_harness/src/main.rs`, `bench/oracle_gate.jl`, `bench/oracle_cases/water_dimer.xyz`, `test/oracle/{capture.jl,harness.jl,references.toml}`, `bench/results/oracle_cache/`.

- [x] **Step 1 (any agent, now): the record** from E1 with file and line, each item "same", "differs" or "defect". Commit `Record the oracle's analysis code`.
- [x] **Step 2 (any agent, now): harness and gate code**, compiled by the coordinator, each kernel on the converged RHF density of the case, silent writer, a fresh temporary directory for the files a kernel writes: `cube_total` (`write_cube`, 40³, margin 5); `density_grid` (`eval_density` on the topology grid); `qtaim_total` (`run_qtaim_analysis`); `aimqb_total` (`run_aimqb`); `elf_total`, `nci_total`, `igmh_total`, `dual_total`, `homa` (benzene's 12 bonds). Extra fields: atom populations, `λ`, `δ`, critical points; per-class NCI volumes and populations; ELF at 50 fixed points; condensed Fukui indices. `--resolution` sets the spacing. `capture.jl` gains the commands `aimint` and `aimqb`; the cube export is stored as its header and every 97th value.
- [x] **Step 3 (coordinator, part of the one combined oracle run, after the user approves): O13.** RHF, `scf_convergence 1e-10`:

| Key | Input | Exercises (checked with QE's density, E3) |
|---|---|---|
| `water_rhf_631g_aimqb` | `aimqb`, `bench/oracle_cases/water.xyz`, 6-31G, spacing 0.15 | 3 attractors, 2 bond critical points; all four files |
| `benzene_rhf_sto3g_aimqb` | `aimqb`, benzene, STO-3G, spacing 0.30 | the ring critical point (`ρ` = 0.02367) |
| `water_dimer_rhf_sto3g_aimqb` | `aimqb`, the S22 water dimer (S7), STO-3G, spacing 0.30 | a closed-shell H···O critical point (`ρ` = 0.02275, `∇²ρ` = 0.106) |
| `water_rhf_631g_cube` | `export_cube true` | the density cube |

  Cells, 1 and 4 threads, both builds: `cube_total`, `density_grid`, `qtaim_total`, `aimqb_total`, `elf_total`, `nci_total`, `igmh_total`, `dual_total` for water (6-31G, 0.15) and benzene (STO-3G, 0.30); `nci_total` and `igmh_total` also for the water dimer; `homa` at 1 thread. Output values of the dimer's NCI and IGMH runs are the captures of Tasks 5 and 6.

Task 0: complete (2026-12-22; 7285b1852, 8b30cc9cd, 760c94d25): the record, the harness kernels, the captures and the cells of O13. `dual_total` has the oracle's fixed spacing of 0.20 bohr. The dimer is one fragment for the oracle, so its `δg_inter` is 0, and every IGMH pair integral is the last pair's: neither tests Task 6. Three hydrogens of the dimer hold no grid point at 0.30 bohr, so its basins do not test Task 9. The density cube holds every 97th value.

### Task 1: Grids, the density evaluator, cube files

**Files:** `src/analysis/{Analysis,grid,density,cube}.jl`, `src/dft/{DFT,density}.jl`, `test/analysis_{grid,cube}_tests.jl`, `test/layers_tests.jl`, `test/fixtures.jl`, `AGENTS.md`.

**Interfaces:**
- Consumes: `DFT.AOBatch`, `evaluate_aos!`, `density!`, `kinetic_energy_density!`, `ao_gradient`, `ao_hessian`, `shell_extents`; `Integrals.ChunkWorkers`.
- Produces:
  - `CubeGrid{T}(origin, step, n)`; `cube_grid(mol; resolution, margin = 4.5)`, `cube_grid(mol, n::NTuple{3, Int}; margin = 5.0)`; `gridpoint(g, i)` with `i` linear, z fastest.
  - `DFT.density_hessian!(H, batch, P)`: `H[k, j]`, `k = 1:6` in the order of `ao_hessian`, `= 2 Σ (Pφ)_μ ∂²φ_μ + 2 (∂φᵀ P ∂φ)`.
  - `DensityFields{T}`: `rho`, `grad` (`3 × n`), `hess` (`6 × n`), `tau`, each empty unless requested; two sets for an open shell. `evaluate_density(scf, bs, grid; derivatives = 0, tau = false, nworkers = 1, memory_limit_bytes = 2^31) -> DensityFields`, also on a `3 × n` matrix of points.
  - `DensityAt(scf, bs)`: callable on a `3 × m` matrix (`m ≤ 256`), returning value, gradient, Hessian and `τ` in its own buffers.
  - `SCF.atomic_densities(mol, bs)` (`public`): per atom the spherical density matrix the SAD guess prepares (`_prepare_sad`, `src/scf/sad.jl`).
  - `write_cube(path, mol, grid, data; title, subtitle)`, `read_cube(path) -> (; atoms, grid, data, title, subtitle)`.

- [x] **Step 1:** Skeleton, layer rows; push.
- [x] **Step 2: Failing tests:** `"density: overlap"` (`∫ρ` of H2/STO-3G, margin 8 bohr, spacing 0.10, equals `tr(PS)` within 5e-4; measured 1e-4); `"density: hessian fd"` (spec: random points of water/6-31G* at least 0.5 bohr from every nucleus against fourth-order central differences of the analytic gradient, step 1e-3: 1e-8 relative to `max(|H|, 1)`); `"density: molecular grid"` (step 05's `batch_rho` on the same points, `16 eps` relative); `"density: threads"` (`==` at 1 to 4 workers); `"density: open shell"` (O2: the two spin fields sum to the total); `"grid: oracle convention"` (water at 0.15: `(80, 60, 68)`); `"grid: memory limit"`; `"cube: round trip"`; `"cube: format"` (header and first lines byte for byte against the oracle's format strings, E1); `"cube: foreign files"`; Float32; `OffsetArray` data.
- [x] **Step 3:** Implement; `write_cube` formats through `IO.fmt_exp` into a buffer. StrictModeTest, mutations; arms `cube_total`, `density_grid`; review; push `Add density grids and cube files`.

Task 1: complete (2026-12-22; 05c62b1f6, e45a4a2ca and "Write cube values into one reused buffer"): `CubeGrid`, `evaluate_density`, `DensityAt`, `write_cube` and `read_cube`, `DFT.density_fields!` and `density_hessian!`, `SCF.atomic_densities`. The second derivatives agree with differences of the gradient to 1.5e-9. Against the oracle at 1 and 4 threads: `density_grid` 7.3 and 7.1 (water), 10.8 and 10.1 (benzene); `cube_total` 5.0 and 10.3, 6.8 and 18.8. A cube value is written by Printf into one buffer per plane, not through `IO.fmt_exp`, whose strings raised the peak memory above the oracle's; the text is the same.

### Task 2: Critical points and bond paths

**Files:** `src/analysis/topology.jl`, `test/analysis_topology_tests.jl`.

**Interfaces:**
- Produces: `CriticalPoint{T}` with `position`, `rho`, `gradient_norm`, `eigenvalues` (ascending), `kind` (`:nacp`, `:bcp`, `:rcp`, `:ccp`), `ellipticity`, `G`, `V`, `H`, `G_abramov`; `critical_points(f, mol; seeds, tol = 1e-6)` for any `f` with `DensityAt`'s contract (a field without a kinetic energy returns `τ = NaN`), `critical_points(scf, bs, mol; resolution = 0.15)` with D3's seeds; `bond_paths(cps, f, mol; step = 0.07, max_steps = 120)` giving points, `bonded_atoms`, `path_length`, `distance`; `poincare_hopf(cps) -> Int`.
- Formulas: `V = ¼∇²ρ − 2G`, `H = G + V`, `E_HB = ½V` (S5; the oracle prints its negative), ellipticity `λ₁/λ₂ − 1`, `G_abramov = (3/10)(3π²)^{2/3} ρ^{5/3} + ∇²ρ/6` at a critical point.

- [x] **Step 1: Failing tests:** `"cp: model"` (sum of Gaussians with known critical points: positions to 1e-8); `"cp: h2"` (RHF/STO-3G at ±0.7: attractors at ±0.61717 to 1e-4, one bond critical point at the midpoint to 1e-8 with `ρ` 0.255927 and `∇²ρ` −0.840816 to 1e-5, sum 1); `"cp: water"` (spec: 3 and 2, sum 1); `"cp: benzene ring"` (`:checks`: one `:rcp`, 12 `:bcp`, sum 1); `"cp: dimer"` (the H···O point); `"cp: atom"`; `"cp: ghost"`; `"path: h2"` (length 1.4 to 1e-3, ends on the two atoms); `"path: dimer"`; `"cp: identical runs"` (`==`).
- [x] **Step 2:** Implement: seeds in batches of 256, converged ones leave the batch. The path integrates `∇ρ/|∇ρ|` with the midpoint rule at the oracle's step and capture radius (0.35 bohr). StrictModeTest, mutations; review; push `Add critical points of the density`.

Task 2: complete (2026-12-22; "Add critical points of the density"; timed with Task 3).

### Task 3: Basins, basin properties, localization and delocalization

**Files:** `src/analysis/basins.jl`, `test/analysis_basins_tests.jl`.

**Interfaces:**
- Produces: `grid_partition(field, grid, method::Symbol; mask) -> (labels::Vector{Int32}, maxima::Vector{Int})`, with `mask` the points to assign (for the density `ρ ≥ 1e-6`; differences use the field on every point); `BasinPartition{T}` (labels: atom per point, 0 unassigned; grid; method); `basins(rho, grid, mol; method = :near_grid) -> BasinPartition`; `BasinProperties{T}` with `population`, `charge`, `volume`, `volume_001`, `volume_002`, `dipole`, `quadrupole` (traceless), `kinetic`, `energy`, `entropy`, `lagrangian` (`−¼∫∇²ρ`); `basin_properties(fields, partition, mol)`; `delocalization_indices(scf, bs, partition) -> (; lambda, delta)`.

- [x] **Step 1: Failing tests:** `"basins: h2"` (amendment 5: 2 basins, each 1.0 ± 0.001; `δ` = 1.0 ± 0.001); `"basins: orientation"` (**the acceptance test of the default**: H3O⁺/6-31G, 0.10 bohr, the z axis along C3 and one rotated orientation, `:checks` for two more: spread of the three H charges below 0.015 with `:near_grid`, measured 0.0091, 0.0054, 0.0074, 0.0114; above 0.04 with `:grid_bader`, measured 0.109, 0.192, 0.081, 0.053); `"basins: plane"` (a model field with a known dividing plane at a small angle to the grid, S1's Fig. 4: misassigned points only next to the plane); `"basins: brute force"` (`:grid_bader` on a random smooth field on 20³ points against an ascent from every point written in the test); `"basins: sums"` (water: populations sum to the grid integral of the assigned points to 1e-12 relative; `λ(A) + ½ Σ_{B ≠ A} δ(A, B) = Σ_σ tr(P_σ S_A P_σ S)`, with `S` the sum of the basin overlaps, to 1e-12; for the H atoms also equal to `N(A)` to 1e-4, for O to 0.03, its core integration error); `"basins: water charges"` (6-31G, O charge: near-grid −1.059 and −1.036 at 0.10 and 0.15 bohr and −1.036 at 0.10 in a rotated orientation, each within 0.01; oracle's method −0.925 at 0.10); `"basins: uhf"` (O2 against an RHF-style formula on spin densities; a closed shell run as UHF gives the RHF `δ`); `"basins: ion"` (H3O⁺ 6-31G, 0.10 bohr: total charge 1 within 0.03); identical runs and worker counts `==`.
- [x] **Step 2:** Implement. Near-grid: the maxima first, then one independent trajectory per point, blocks of points on the worker pool (measured 13 to 23 steps per point, 0.3 s for 10⁶ points at 1 thread in an untuned probe). `:grid_bader`: each point's best neighbor, then the labels by following and compressing the chain. If the acceptance test does not reproduce the reduction, stop and report before `:near_grid` becomes the default. Basin overlaps by one symmetric matrix product per block and basin. StrictModeTest, mutations; two `qtaim_total` arms (with Task 2), one per method; review; push `Add grid-based Bader basins`.

Task 3: complete (2026-12-22; "Add grid-based Bader basins"). `qtaim_total` against the oracle at 1 and 4 threads: default partition 17.4 and 16.0 (water), 37.2 and 31.0 (benzene); the oracle's partition 38.5 and 33.9, 48.1 and 40.4.

**Task 3b (coordinator, 2026-12-22): the basin Lagrangian as a surface flux.** `basin_lagrangian(scf, bs, partition)`: −¼ of the flux of the analytic `∇ρ` through the faces between cells of different basins and of the box. The grid sum of the analytic Laplacian gives −4.65 for O in water at 0.15 bohr, the flux −0.0150.

Task 3b: complete (2026-12-22; "Add the basin Lagrangian as a surface flux").

**Task 3c (coordinator, 2026-12-22): exact core densities in the populations.** From the density at the grid points of `:near_grid` and of the ELF basins the term `ρ_atom(r) exp(−(r/1.5 bohr)⁴)` of the spherical free atoms is subtracted, and its exact integral added. HCl/6-31G at 0.10 bohr: 20.08 electrons of 18 before, 17.9994 after (margin 10 bohr). `:grid_bader` stays raw. `λ` and `δ` are not corrected.

Task 3c: complete (2026-12-22; "Integrate core densities exactly in basin populations").

**Task 3d (coordinator, 2026-12-22): `λ` from the corrected population.** For `:near_grid`, `λ(A) = N(A) − ½ Σ_{B≠A} δ(A, B)` with the corrected `N(A)`; a density that is not one determinant is refused. `:grid_bader` keeps the raw `λ`, for parity. Cl in HCl/6-31G at 0.15 bohr: 71.52 raw, 16.63 from the population.

Task 3d: complete (2026-12-22; "Take the localization index from the corrected population").

### Task 4: ELF

**Files:** `src/analysis/elf.jl`, `test/analysis_elf_tests.jl`.

**Interfaces:**
- Consumes: Task 3's `grid_partition(elf, grid, :near_grid; mask = ρ ≥ rho_floor)`.
- Produces: `elf(fields; damping = nothing) -> Vector{T}` (`damping = 0.002` is the oracle's factor `1 − exp(−(ρ/0.002)²)`); `elf_basins(field, fields, grid, mol; rho_floor = 1e-3) -> Vector{ELFBasin{T}}` (points below the density floor are unassigned, so no maximum lies on the box edge) with `kind` (`:core` or `:valence`), `synaptic::Vector{Int}`, `population`, `volume`, `attractor`, `maximum`.

- [x] **Step 1: field.** Tests: `"elf: one orbital"` (H2: 1 to 1e-10 where `ρ ≥ 1e-10`, spec); `"elf: bounds"` (water: in [0, 1]); `"elf: uniform gas"` (fields built with `τ` of the uniform gas: ½ to `8 eps`); `"elf: spin"` (closed shell through the spin form gives the same field).
- [x] **Step 2 (after Task 3's partition): basins.** Tests: `"elf: water basins"` (6-31G, 0.10 bohr: exactly five: one core on O with 2.17 electrons, two `V(O, H)` with 1.46 and 1.45, each within 0.05, two `V(O)` with 4.89 ± 0.05 together, 2.52 and 2.37 apart because the molecular plane is a grid plane; sum 9.96 ± 0.02); `"elf: n2 basins"` (6-31G, 0.10 bohr: two cores, two `V(N)` with 3.49 and 3.47, one `V(N, N)` with 2.76, each within 0.05). `elf_total` arm; StrictModeTest, mutations; review; push `Add the electron localization function`.

Task 4: complete (2026-12-22; "Add the electron localization function"). `elf_total`, with its cube file, against the oracle at 1 and 4 threads: 3.4 and 2.2 (water), 6.6 and 4.2 (benzene).

### Task 5: NCI

**Files:** `src/analysis/nci.jl`, `test/analysis_nci_tests.jl`.

**Interfaces:**
- Produces: `nci(fields, grid; rho_range = (5e-4, 0.05), s_max = 0.8, classes = 0.01) -> NCIResult` with the fields `s` and `sign(λ₂)ρ`, the selected points, and per class volume, population, mean, extremes and center; `promolecular_density(mol, bs) -> SCF-like density` from Task 1's `atomic_densities`, accepted by `evaluate_density`; `write_nci_files(dir, result, mol)` (`nci_rdg.cube`, `nci_sign_rho.cube`, `nci_scatter.dat`).
- Formulas (S6): `s = |∇ρ| / (2 (3π²)^{1/3} ρ^{4/3})`; `λ₂` the middle eigenvalue of the density Hessian.

- [x] **Step 1: Failing tests:** `"nci: bcp"` (spec: at the H2 bond critical point `s < 1e-6`, `λ₂ < 0`); `"nci: dimer"` (the attractive class holds the grid point nearest the H···O point); `"nci: exponential"` (a density `e^{−2ζr}` has the closed-form `s`); `"nci: promolecular"` (integrates to `N` on step 05's molecular grid within the tolerance of that step's electron-count test; no SCF of the molecule runs).
- [x] **Step 2:** Implement; the 3 × 3 eigenvalues by the QR iteration of StaticArrays' `eigen` with a test against `eigvals` in BigFloat, degenerate cases included (not in closed form: the arc-cosine formula loses up to 4e7 eps where two eigenvalues nearly coincide, as next to a bond axis). `nci_total` arm; StrictModeTest, mutations; review; push `Add the NCI index`.

Task 5: complete (2026-12-22; "Add the NCI index"). `nci_total` against the oracle at 1 and 4 threads: 28.3 and 9.9 (water), 56.7 and 25.3 (benzene), 30.0 and 11.2 (water dimer).

### Task 6: IGMH

**Files:** `src/analysis/igmh.jl`, `test/analysis_igmh_tests.jl`.

- [x] **Step 1 (after Task 1): Hirshfeld weights** from Task 1's `atomic_densities`: `hirshfeld_weights!(w, ∇w, …)` and `hirshfeld_charges(scf, bs, mol)` on step 05's molecular grid. Tests: weights sum to 1 and their gradients to 0; free-atom densities integrate to `Z`; charges of water sum to 0 to 1e-4 and of H2 vanish by symmetry; `∇w` against finite differences.
- [x] **Step 2 (when S3 is supplied, Q1): the descriptor.** `igmh(scf, bs, grid, fragments) -> (; delta_g, delta_g_intra, delta_g_inter, sign_rho, atom_pairs)` from the definitions of S3 with its erratum applied, each formula citing its equation; `fragments` defaults to the connected components of D10. Tests from the paper's stated properties: for a single fragment `δg_inter = 0`; for two atoms far apart `δg_inter → 0`; the dimer's largest `δg_inter` lies on the H···O line. Compare with the oracle's `Σ_A |∇ρ_A| − |∇ρ|` and record whether it equals the published definition. `igmh_total` arm; StrictModeTest, mutations; review; push `Add IGMH`.

Task 6: complete (2026-12-23; "Add IGMH"). The descriptor follows eq. (2) of the erratum (doi:10.26434/chemrxiv-2022-g1m34), `w ∇ρ − ρ ∇w`: the authors' program and all their results have this sign, and the erratum makes it the definition. The oracle takes the plus of its eq. (1) with one exponential per free atom, which is not the published method; `parity.md` names the difference. `igmh_total` against the oracle at 1 and 4 threads: 8.5 and 7.4 (water), 15.2 and 12.6 (benzene), 8.7 and 8.2 (water dimer).

### Task 7: HOMA, Fukui indices, dual descriptor

**Files:** `src/analysis/reactivity.jl`, `test/analysis_reactivity_tests.jl`.

- [x] **Step 1 (now): `homa(mol; bonds = nothing) -> Vector{RingHOMA}`** with `ring`, `homa`, `en`, `geo`, `parameterized`. Smallest rings of 3 to 8 atoms by breadth-first search from each bond; parameters from S2, Table 3: CC (1.388 Å, 257.7), CN (1.334, 93.52), CO (1.265, 157.38), CS (1.677, 94.09), NN (1.309, 130.33), NO (1.248, 57.21). Mixed rings: `Δ_k = √α_k (R_opt,k − R_k)`, `EN` the squared mean, `GEO` the variance (the oracle's decomposition, equal to S2, eqs. (2)–(4), for one bond type). Tests: benzene at C–C 1.40 Å gives `1 − 257.7 × 0.012²` = 0.9629 to 1e-4; the ideal length gives 1; pyridine, one ring; naphthalene, two rings and not the ten-membered one; a C–B ring reported as not parameterized (spec).
- [x] **Step 2 (after Task 1): `condensed_fukui(scf, S, bs, mol; scheme = :mulliken | :lowdin)` and `dual_descriptor(scf, bs, grid)`** (`|φ_LUMO|² − |φ_HOMO|²`). A degenerate HOMO or LUMO is averaged over its set; the oracle takes one orbital of it, an arbitrary choice (`parity.md` row). Tests: indices sum to 1, the descriptor integrates to 0 within a bound measured once at margin 8 bohr; N2 cylindrical symmetry of the averaged descriptor. No virtual orbital throws. `dual_total` and `homa` arms; StrictModeTest, mutations; review; push `Add HOMA and the dual descriptor`.

Task 7: complete (2026-12-22; f1e4da017 and "Add the dual descriptor"). Against the oracle at 1 and 4 threads: `homa` 2.4 at 1; `dual_total` 3.3 and 2.8 (water), 4.1 and 3.3 (benzene).

### Task 8: Reports and input path

**Files:** `src/analysis/{report,input}.jl`, `src/scf/input.jl` (export hook), `test/analysis_report_tests.jl`, `docs/src/{analysis,input,parity}.md`.

- [x] **Step 1:** `write_ext`, `write_int`, `write_sum`, `write_sumviz` with the oracle's file names, section headers and column formats, so the harness's `ext_report` parser reads both; "grid-based Bader partition (near-grid)" or "(oracle's grid ascent)", from the `BasinPartition`, in place of "Zero-Flux Surface Integration" and of the AIMAll claims; `report(x; format = :markdown | :csv | :json)`. Tests: `"report: one partition"` (the `.int` charges, multipoles, `λ` and `δ` equal those of the `BasinPartition` passed, for both methods, and differ between them); `ext_report` on QE's H2 file gives the captured values within their rows; every section header of the four captures present; JSON parsed by `IO.parse_json_value`.
- [x] **Step 2:** `analysis_from_input(path; output, resolution = 0.15, what = (:qtaim,), partition = :near_grid)`, with the input keyword `bader_method near_grid|grid`, for `run_mode qtaim` and the library side of `aimext`, `aimint`, `aimqb` (the subcommands are step 17's); `export_cube true` writes `<output>.cube` with 40³ points after a single point. An input whose SCF is not built throws before the SCF. Tests on H2/STO-3G. TrimCheck item. Review; push `Write the analysis reports`.

**Task 8, details (coordinator, 2026-12-22).** `what` is a tuple with the values `:qtaim` (default; all four files, as `aimqb`), `:ext` (`aimext`), `:int` (`aimint`), `:sum` and `:sumviz`; another value is an `ArgumentError`. ELF, NCI, the dual descriptor and HOMA stay Julia calls, as in the oracle's command line (E1). `report(x)` has sections 1 to 3, those of the topology analysis. A density whose electron count differs from that of the molecule is refused, with both numbers in the message.

Task 8: complete (2026-12-22; "Write the analysis reports" and "Run the density analysis from an input file"). `aimqb_total` against the oracle at 1 and 4 threads: default partition 34.6 and 31.9 (water), 74.4 and 60.0 (benzene); the oracle's partition 76.2 and 67.9, 96.6 and 79.4.

### Task 9: Oracle parity and speed table

- [x] **Step 1:** `test/analysis_oracle_tests.jl`: critical points (position 1e-3 bohr, `ρ` and `∇²ρ` 1e-4, spec), path lengths (row measured once), populations, volumes, `λ`, `δ` and energies at the same grid with `method = :grid_bader` selected explicitly in every item on charges, basins, multipoles, `λ` and `δ` (measured once, class (c); for molecules whose symmetry planes meet the grid, dimer and benzene, only the totals, since rounding decides the ties; `λ`, `δ` and the Lagrangian have their own rows, because the oracle drops points with `ρ ≤ 1e-5` there and differentiates numerically), `G_abramov`, the cube (header byte for byte, values 1e-5 relative where `ρ > 1e-10`, spec), NCI volumes, ELF with the oracle's damping (1e-6), Fukui indices (1e-6).
- [x] `parity.md` gains the row "default partition": the default differs from the oracle on purpose, with the H3O⁺ spreads and the water charges of E5.
- [x] **Step 2:** Time every cell of O13 through `xcjob submit --timing`; every cell above 1 (D11). `qtaim_total` and `aimqb_total` have two gated QE arms against the oracle's one cell, the rule of step 07b's D9: `:grid_bader`, like for like, and the default `:near_grid`, because it is what users run. Either at or below 1 is a stop. `qtaim_total` compares the whole analysis, seeds included: both arms must report the same critical points on that call. Memory rows; bytes at benzene and at 100 atoms (a 0.15 bohr grid of a 40 × 40 × 40 bohr box has 1.9·10⁷ points: 152 MB for `ρ`, 76 MB for labels).
- [x] **Step 3:** Commit `Add the analysis speed gate results`.

Task 9: complete (2026-12-23; "Compare the analysis with the oracle", "Add the analysis speed gate results" and, for `igmh_total`, "Add IGMH"). Every cell is above 1; the smallest is `elf_total` of water at 4 threads, 2.2.

### Task 10: Step completion gate

- [ ] One full per-push suite; CI, Documentation and runic green on `main`; mutation entries once (not blocking); one review against spec 13 and this plan; commit `Complete QuantumEngine step 13`; report parity residuals, speed table, amendments, shared files changed. Task 6 Step 2 waiting for the paper keeps the step open.

Status (2026-12-22): open are only Task 6 Step 2 (IGMH with the `igmh_total` cells of Task 9), which waits for its paper (Q1), and the commit `Complete QuantumEngine step 13`. Done for the gate: the review of the step against spec 13 and this plan, its findings closed by "Close the findings of the analysis review"; the 25 mutation entries of `src/analysis`, all killed; the StrictMode scan of `Analysis`, 0 failures. The parity residuals are in `docs/src/parity.md`, the speed and memory tables in `docs/src/analysis.md`.

## Questions for the user

- **Q1. The IGMH paper** (Task 6 Step 2): T. Lu, Q. Chen, J. Comput. Chem. 43, 539–555 (2022), doi:10.1002/jcc.26812, and its erratum. The preprint is free in a browser (`chemrxiv.org/engage/chemrxiv/article-details/61aa3e9763557cde10956907`) but refuses automated download.
- **Q2. The hydrogen-bond factor 0.429** (one report line): I. Mata, I. Alkorta, E. Espinosa, E. Molins, Chem. Phys. Lett. 507, 185–189 (2011), doi:10.1016/j.cplett.2011.03.055, and erratum 508, 332 (2011), doi:10.1016/j.cplett.2011.04.053. Without it the line is left out.
- **Q3 (answered 2026-12-21).** The near-grid method is built and is the default; the oracle's stays selectable.
- **O13. The oracle run** (Task 0 Step 3).

## Evidence

**E1. The oracle at 8871d5f1.** `src/analysis/qtaim.rs`: `CriticalPoint` descriptors `:32-160`; grid `:205-250`; ascent `:277-334`; basin integrals `:336-420` with the exact `G`; `λ`, `δ` from `:422` on (stride above 500,000 points `:427`); finite-difference Hessian `:646-669`; seeds and Newton `:671-805` (50 iterations, step limit 0.5, `|∇ρ| < 1e-6`, `ρ ≥ 1e-5`, merge at 0.01 bohr); paths `:808-908`. `aim.rs`: `.ext` `:133-362`, `.int` `:366-525`, `.sum` and `.sumviz` `:527-728`. `elf.rs`: field `:166-198`, basins by fixed radii and distances from `:207` on (not ported). `nci.rs`: defaults `:73-83`, evaluation `:305-327` with 1e-4 finite differences, classes from `:329` on. `igmh.rs`: free atoms `:130-153` (norm `ζ³/π`, one electron for every element); diagonal Hessian `:157-181`; fragments `:183-221`; field from `:378` on. `dual_descriptor.rs`: `:101-300`. `homa.rs`: parameters `:66-70`, decomposition `:114-123`. `io/cube.rs`: formats `:45-57` (`{:5} {:12.6}`), values `{:13.5e} ` six per line with a line break after each z run `:60-80`. `dft/density_eval.rs:22-27`: GPU only when asked for. Called from the CLI: `run_mode qtaim` (spacing 0.20, `runners/properties.rs:54-83`), the three `aim*` programs (0.15), `export_cube` (`runners/context.rs:113-115`); ELF, NCI, IGMH, the dual descriptor and HOMA from the GUI only.

**E2. Stored oracle data.** `h2_qtaim` (`captured/h2_qtaim.ext`, RHF/STO-3G, `aimext`): attractors at z = ±0.61717 bohr with the nuclei at ±0.7, bond critical point `ρ` 0.255927, `∇²ρ` −0.840816, `G` 0.156070, `V` −0.522345. No analysis cell is in the cache.

**E3. Probe with QE's own density** (Newton from the listed starts, Mac, not a timing). Water/6-31G: attractors at O (`∇²ρ` = −1.9e6) and near H, bond critical points `ρ` 0.348857, `∇²ρ` −1.6729; from the H–H midpoint Newton runs to 8.5 bohr with `ρ` ≈ 0, which D4's floor rejects. Water dimer (S7)/STO-3G: H···O point at (0.2856, 0.1117, 0), `ρ` 0.022754, `∇²ρ` 0.1060. Benzene/STO-3G: ring point at the center, `ρ` 0.023667, `∇²ρ` 0.1555; C–C 0.290310, C–H 0.260762. Grids and the oracle's seed counts, sampled: water 326,400 points at 0.15 and about 84,000 seeds; dimer 80,560 at 0.30 and 16,600; benzene 107,880 at 0.30 and 41,500.

**E4. Run-time estimate of O13.** The stored `vxc_rks` cell (AO values, gradients and one matrix product per point) costs the oracle 213 ms for 67,516 points of water/6-31G, 3.2 µs per point; scaled by `nao²` and the shells, about 8 µs for benzene/STO-3G. `qtaim_total`: seeds × about 8 iterations × 7 gradients: 15 s (water), 19 s (benzene). `aimqb_total` runs the analysis twice: 30 s and 38 s. `nci_total`, 12 gradients per point: 12 s, 10 s, dimer 4 s. `igmh_total`, 7 per point: 8 s, 8 s, dimer 2 s. ELF, dual descriptor, cube and density under 2 s each, sampled 12 times: about 60 s. Sum about 3.5 minutes at 1 thread, 1 at 4, both builds: 9 minutes; the benzene SCF adds about a minute per process and the captures 2 minutes. The iteration count is an assumption, so the job gets a 40-minute limit.

**E5. Probe of the partition** (RHF, margin 4.5, D6 as written). H3O⁺/6-31G (O–H 0.98 Å, H–O–H 111°), the three H charges at 0.10 bohr, oracle's rule against near-grid: along z 0.750, 0.642, 0.651 against 0.690, 0.693, 0.699; rotation 1 0.672, 0.572, 0.763 against 0.694, 0.690, 0.689; rotation 2 0.632, 0.713, 0.659 against 0.698, 0.691, 0.699; rotation 3 0.620, 0.624, 0.672 against 0.702, 0.699, 0.690. Spreads, oracle's rule against near-grid: at 0.15 bohr 0.108 against 0.012 (z) and 0.161 against 0.025 (rotation 1); at 0.07 bohr 0.124 against 0.007 (z) and 0.211 against 0.006 (rotation 1). The bound of the acceptance test, 0.015, is for 0.10 bohr; so the oracle's error does not shrink with the spacing. Water/6-31G, O charge: at 0.10 −0.925 (−0.958 in rotation 1) against −1.059 (−1.036); at 0.15 −0.935 against −1.036. H2/STO-3G at 0.10: ±0.136 against ±0.038; at `10.4/103`: ±0.027 against 0.0001. Rotations: 0.7 about (1, 2, 3), 1.9 about (−2, 1, 0.5), 2.6 about (0.3, −1, 2), radians. With the oracle's rule: Water/6-31G: total 10.019, 10.022, 10.003 electrons at 0.15, 0.10, 0.08 bohr (the uniform grid does not resolve the O 1s density); O charge −0.935, −0.925, −0.925; `δ(O, H)` 0.80 to 0.81; `λ + ½Σδ − N` below 2e-5 for H and equal to the integration error for O. H3O⁺/6-31G (O–H 0.98 Å, 111°): total 10.19 at 0.15 and 10.017 at 0.10. N2/6-31G at 0.10: total 14.08, `δ` 3.04. ELF basins by the near-grid method (a second probe, 0.10 bohr, density floor 1e-3): water/6-31G five basins, 2.516 and 2.374 (`V(O)`), 2.165 (core), 1.457 and 1.452 (`V(O, H)`), sum 9.963; at 0.15 2.544, 2.344, 2.148, 1.472, 1.453. N2/6-31G five, 3.485 and 3.466 (`V(N)`), 2.761 (`V(N, N)`), 2.163 and 2.125 (cores), sum 14.00.

**E6. Existing code** (searched 2026-12-21: this monorepo, the other Pure* repositories, the General registry by name). Reused: step 05's AO batches, densities and shell screening, the SAD atomic densities, the worker pool, `Geometry`'s bond rule, `IO`'s formats and JSON reader. No registered package was found that computes QTAIM, ELF or NCI for Gaussian orbitals; MolecularGraph.jl finds rings but brings binary libraries. New code by the spec's estimate: about 2,200 lines with tests.

**Sources, opened 2026-12-21 unless stated.** S1: W. Tang, E. Sanville, G. Henkelman, "A grid-based Bader analysis algorithm without lattice bias", J. Phys.: Condens. Matter 21, 084204 (2009), doi:10.1088/0953-8984/21/8/084204, on the authors' site (`theory.cm.utexas.edu/henkelman/pubs/tang09_084204.pdf`): section 2.3, eqs. (1), (4)–(7), steps (i)–(vii); the on-grid method it corrects is G. Henkelman et al., Comput. Mater. Sci. 36, 354 (2006), same site. S2: PMC6313370, Table 3 and eqs. (1)–(4), citing Krygowski 1993. S3, **not opened**: Lu and Chen 2022 (Q1). S4: arXiv:2405.15530, eqs. (1)–(3), stating the Becke–Edgecombe and Savin forms. S5: PMC8303970, eq. (4), `E_HB ≈ ½V`. S6: E. R. Johnson et al., J. Am. Chem. Soc. 132, 6498 (2010), PMC2864795. S7: the S22 water dimer as tabulated in Psi4's `S22.py`, Å: O (−1.551007, −0.114520, 0), H (−1.934259, 0.762503, 0), H (−0.599677, 0.040712, 0), O (1.350625, 0.111469, 0), H (1.680398, −0.373741, ∓0.758561).
