# QuantumEngine step 11 (implicit solvation: C-PCM and SMD) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add conductor-like polarizable-continuum solvation (C-PCM) to every SCF reference and functional, its nuclear gradient, a smooth cavity as an option, vibrational frequencies in solvent, the published SMD model in place of the oracle's invented one, and the `solvation` input path; energies match the oracle's C-PCM to its HF tolerance and every timed cell is faster than the oracle at 1 and 4 threads.

**Architecture:**
- A new module `Solvation` below `SCF`: `Solvation → (Integrals, Integrals.Special, DFT, Basis, System, Units, Errors)`; solvent descriptors reach it as plain numbers, converted from `Input.Solvent` in `src/scf/input.jl`. It holds the cavity, the surface-charge equations, the potential of a density at many points, the gradient of the solvation energy at a fixed density, and the SMD surface term. `SCF → (Solvation, …)` gains the decorator `WithSolvation`, built like `WithField`; `Gradients → (Solvation, …)` gains one component.
- The energy is `G = ½ q·V` with `q = −f A⁻¹ V`, `f = (ε − 1)/ε`; `A` is symmetric. One factorization per geometry serves every SCF iteration and the gradient: Cholesky for the smooth cavity, Bunch–Kaufman for the hard one, whose `A` is indefinite when points of two spheres come close (E3: water at the default 110 points is such a case). Being variational in `q` at fixed `V`, the gradient is `qᵀ dV + (1/2f) qᵀ dA q` and needs no response equations.
- The per-point integrals live in one packed matrix when it fits `memory_limit_bytes`, and are recomputed in blocks of points when it does not.
- Kernels are per shell pair or per point pair with a thin CPU loop on `Integrals`' worker pool.

**Tech Stack:** Julia 1.13; LinearAlgebra, StaticArrays, PureTaylor, StrictMode, TypeContracts (all in `[deps]`). No new dependency; the Lebedev rules are step 05's `DFT.lebedev_rule`.

**Spec:** `11-solvation.md` of the QuantumEngine rewrite specs, with `PLAN.md` ("Code the specs call placeholder", "Derivatives by automatic differentiation", gates) and `99-open-questions.md` (Q-SMD, Q-STUBS). They live outside the repository; the coordinator hands them to each implementer and reviewer with this plan.

## Spec 11 amendments

1. **Parity is exact, not "within the table defect".** The oracle's Lebedev tables are correct from 8871d5f1 (`parity.md`), so with the same radii, `1.07` diagonal and hard cut the energies agree to the HF tolerance, 1e-9 Ha.
2. **The Gauss-law test at 1e-6 cannot pass with the `1.07` diagonal.** Measured (E3): `Σq + fQ` is 2.0e-3 `fQ` at 302 points for a charge inside one sphere. The hard cavity is tested against that discretization error; the 1e-6 bound is asserted for the smooth cavity, where the error at 302 points is 6e-9.
3. **The smooth option is `:iswig`** (S1, eqs. (3.1)–(3.10), (3.20)), not `:fixpva`: the source that compares them finds that FIXPVA's point charges need a different switching function and give spurious oscillations in the gradient. Spec 11 names FIXPVA as an example only.
4. **SMD is built with the published parameters** (Q-STUBS and PLAN.md "Code the specs call placeholder" name SMD), so spec 11's `NotImplemented` for `solvation smd` disappears once Task 7 lands. The oracle's surface tensions are invented and its solvent table is wrong in the surface tension of every solvent (E1).
5. **Solvent values from the Minnesota Solvent Descriptor Database** (S2), not the oracle's table: water ε 78.355 and n 1.3328, not 78.36 and 1.333. Parity runs give `epsilon` explicitly.
6. **Per-point integral matrices are kept when they fit `memory_limit_bytes`** (spec: never). At benzene/6-31G (nao 66, about 600 points) the packed matrix is 11 MB and turns each SCF iteration's solvation work into two matrix–vector products; the oracle caches full matrices, so recomputing every iteration would lose to it. At 100 atoms (nao 600, 4000 points) it would be 5.8 GB, and the block path runs.
7. **Radii:** Bondi (`Units.bondi_radius`), completed for Be, B, Al, Ca and the other main-group elements Bondi does not list by Mantina et al. (S3). An element in neither throws and asks for `radii`; the oracle uses 1.50 Å silently, also for Zn and Cu, which Bondi lists (1.39 and 1.40 Å). `parity.md` row.
8. **The surface keywords** `sas` and `smd` are kept; the SAS radius is `(r + 1.4 Å) × scale`, as in the oracle.
9. **Frequencies in solvent are part of this step** (user, 2026-12-21; Task 8). The oracle computes them by finite differences of solvated SCFs; QE adds the solvent terms to step 08's analytic Hessian and response equations. Until Task 8 lands, a solvated Hessian throws `NotImplemented` naming it.

**Precondition.** Steps 04, 05 and 06 on `main` with their gates passed.

## Task order and parallelism

| Task | Needs | Can start | Runs in parallel with |
|---|---|---|---|
| 0 oracle record, harness, captures and cells | Step 3: user's approval of the oracle run | Steps 1–2 now | all |
| 1 module, radii, cavity, `A` and its solve | — | now | 0, 2, 6 |
| 2 potential and field of a density at points (`Integrals`) | — | now | 0, 1, 6 |
| 3 SCF decorator | 1, 2 | after both | 4, 6 |
| 4 gradient | 1, 2; Step 3 needs Task 3 | after both | 3, 6 |
| 5 input path | 3; Step 2 needs 4 | after 3 | 4, 6, 7 |
| 6 solvent descriptors, surface areas and their gradient | 1 for the switching function | Step 1 now | 1–5 |
| 7 SMD | 6; the paper (Q1) | when the paper is supplied | 5 |
| 8 Hessian and frequencies in solvent | 3, 4, 6; step 08 complete; its SMD part 7 | after them | 5, 6, 7, 9 |
| 9 oracle parity and speed table | 0 Step 3; 3, 4, 6; its frequency rows 8 | after 4 | 7, 8 |
| 10 step gate | all | last | — |

Task 1 Step 1 pushes the module skeleton with one `include` per file. Tasks 1, 2 and 6 are self-contained and suit separate agents. `SCF.jl`, `Gradients.jl` and the shared test, docs and bench files are merged by rebasing before each push.

Progress measure (PLAN.md): this plan has 11 tasks (0–10).

## Decisions

| # | Question | Decision | Tasks |
|---|---|---|---|
| D1 | Hard cavity (default) | Point on atom `i`'s sphere kept unless it lies inside another sphere by more than 1e-8 bohr² in `r²`; area `4π w r_i²`; `A_ii = 1.07 √(4π/a_i)`, `A_ij = 1/r_ij` (E1). Ghost atoms have no sphere (`parity.md` row: the oracle gives them one) | 1 |
| D2 | Smooth cavity (`switching = :iswig`) | S1: Gaussian charges of exponent `ζ_i = ζ/(r_i √(4π w_i))`; `A_ij = erf(ζ_ij r_ij)/r_ij`; `A_ii = ζ_i √(2/π)/F_i`; `F_i = Π_J (1 − ½[erf(ζ_i(R_J − r_iJ)) + erf(ζ_i(R_J + r_iJ))])`; points with `F_i < 1e-8` dropped. `erf(ζr)/r = 2ζ/√π F_0(ζ²r²)` through the Boys function, smooth at `r = 0` | 1, 4 |
| D3 | Width `ζ` per Lebedev order | Computed, not transcribed: the root in `ζ` of "total charge 1 at unit potential on the unit sphere" (the Born condition S1 states), by bisection in a script under `test/scans/`, stored to 14 digits. E3 lists the values; the original table (York and Karplus 1999) is not open and not needed | 1 |
| D4 | Lebedev orders | Every order of `DFT.lebedev_orders()` plus 14, which the oracle accepts and step 05 does not have: weights 1/15 (6 points) and 3/40 (8 points). An unknown order throws; the oracle takes 110 silently | 1 |
| D5 | Solute potential with Gaussian charges | The potential at the point `s_i` (S1 evaluates `v` at the points), so both cavities share Task 2's kernel | 2, 3 |
| D6 | The density that polarizes | The total density of the iteration, once per iteration, as in the oracle (`scf_cycle.rs:459-482`, `uhf.rs:183-210`); the same matrix is added to each spin's Fock matrix | 3 |
| D7 | Energy report | `EnergyComponents.solvation = ½ q·V`; for SMD plus the surface term. `total` already sums it | 3, 7 |
| D8 | Derivatives | `dA`, `dF` and `dF_0` by PureTaylor on the per-pair functions of D1 and D2 (3 variables, the distance vector); the field at the points from the Hermite relation of step 03. The only finite differences are test oracles. The hard cavity's gradient holds the point set fixed, as the oracle's does | 4, 6 |
| D11 | Factorization | `potrf!` for `:iswig`, where a failure throws `solvation:`; `sytrf!`/`sytrs!` for the hard cavity, which throws only when `A` is singular (two coincident points, named with their atoms). The oracle inverts by LU and returns an answer for an indefinite `A`, and so must QE for parity | 1 |
| D12 | The solvated response | The solvent potential is linear in the density, so it enters step 08's equations as one more term of the response operator and one more fixed-density derivative (Task 8), with no new solver | 8 |
| D9 | `ε` and special cases | `ε > 1` finite, or `Inf` for a conductor (`f = 1`); an empty cavity (all atoms ghosts) adds nothing | 1, 3 |
| D10 | A cell at or below 1 | Stop; decompose into the point integrals, the factorization, the per-iteration products and the gradient kernels, and fix the largest | 9 |

**Stops.** (1) A timed cell at or below 1 against the oracle, or the gas-phase SCF slower than its base (Task 3). (2) A new dependency. (3) A parity residual beyond tolerance, or a gradient outside its finite-difference bound. (4) A StrictMode finding only an exemption would clear. (5) Clean room. (6) An SMD parameter without an opened source. A missing capture or cell is not a stop.

## Global Constraints

- **Speed.** Every timed cell above 1x against the oracle on the Linux timing host, clock locked through `~/bin/pureblas-cpufreq`, 1 and 4 threads, median of per-call times, raw samples kept; one warm process per thread count, 7 rounds, the oracle arm from the cache, never re-run. A cell at or below 1 is a stop to fix, never to accept. Peak resident memory of both arms on `scf_pcm`; a QE arm above the oracle's on a benzene row is a stop. `--check-bounds=auto` when timing.
- **Oracle.** No task runs or builds it; the coordinator does, after the user approves (Task 0 Step 3). Its own source at 8871d5f1 may be read, citing file and line; never rustxc or Libxc source.
- **Tests.** Seconds each; heavier items `tags = [:checks]` and off `test/enabled.toml`; filtered runs through `xcjob` with `--check-bounds=yes`; one full per-push suite before the step gate. Step gate = per-push CI, Documentation and runic green.
- **StrictMode.** `(:typestable, :noboxing)` everywhere, `:noalloc` only on `!` names, zero `@strict_exempt`; the two `@strict_policy` lines end `Solvation`. Every new or changed `src` function is proved with StrictModeTest: concrete signatures (Float64, Float32) in `test/strict/workload.jl`, `test_signatures` items for constructors and non-`!` entry points, `@test_noalloc` behind `test_compiled` for each `!` function. Prototype code outside `src/` lives in a module with the same policy and passes `test_signatures` and the code-shape check before any timing.
- **Derivatives by AD where possible; finite differences only as a test oracle** (`h`, `2h`, `4h` Richardson with a stated bound, as `fd_reference` of the test module `FDHessian`, `test/fd_hessian.jl`, does).
- **GPU-ready.** Per-item kernels with a thin CPU loop; no KernelAbstractions (step 16). Solvation options are runtime values: one concrete `CPCM{T}` and one `WithSolvation` layer, never a type per option.
- **Code.** Generic indexing, no fast-math, no `@inbounds` without a measured gain, no loosened tolerance, no Python of any kind, no host names or local paths in tracked files. Errors start with `solvation:`, built with `@msg`.
- **Commits.** Author `el-oso <15278831+el-oso@users.noreply.github.com>`; body ends `Refs #6.` then the `Assisted-by:` trailer. Each reviewed task is pushed to `main`; mutation entries run and do not block.

## Review Focus

1. **A metal or other element without a tabulated radius.** Error naming the element and the `radii` keyword before any SCF. Task 1, `"cavity: radii"`.
2. **A geometry step that uncovers or covers points.** With `:iswig` the energy is continuous along a bond scan; with the hard cavity `optimize` still ends or throws, never loops. Tasks 4 and 5, `"pcm: smooth scan"`, `"pcm: optimize"`.
3. **An anion or cation, and an open shell.** Total charge from Gauss's law, both spin Fock matrices changed equally. Task 3, `"pcm: ions"`, `"pcm: uhf"`.
4. **Coincident points** (two equal spheres that touch a Lebedev point exactly, as in H2 along z). A coincident pair throws and names the two atoms; a close pair gives an answer. Task 1, `"cavity: coincident points"`.
5. **`epsilon 1`, `epsilon 0.5`, `epsilon 1e12`.** The first two throw at input; the last equals `Inf` to 1e-10 relative. Task 3, `"pcm: epsilon limits"`.

## File structure

```
QuantumEngine/
  src/solvation/Solvation.jl    module file: includes, exports, policy last
  src/solvation/cavity.jl       radii, Cavity, build_cavity, switching, GAUSSIAN_WIDTHS
  src/solvation/cpcm.jl         CPCM, surface matrix and its factorization, solve_charges!
  src/solvation/fock.jl         solvation_fock!, the in-core and blocked integral paths
  src/solvation/gradient.jl     solvation_gradient!
  src/solvation/hessian.jl      solvation_response!, solvation_fock_derivative!, solvation_hessian!
  src/solvation/smd.jl          surface areas, SMD parameters and surface term
  src/integrals/potential.jl    PotentialWorkspace, potential!, potential_fock!, field!, potential_gradient!
  src/scf/solvation.jl          WithSolvation, SolvationBuilder
  data/solvents/solvents.txt    gains the descriptor columns
  test/solvation_{cavity,cpcm,fock,gradient,hessian,smd,input,oracle}_tests.jl
  test/integrals_potential_tests.jl
  test/scans/gaussian_widths.jl
  docs/src/solvation.md
```

Modified: `src/QuantumEngine.jl`, `src/dft/data/lebedev_orbits.jl` (order 14), `src/scf/{SCF,input}.jl`, `src/gradients/{Gradients,assemble,evaluator,result}.jl`, `src/input/{types,solvents,inp,structured}.jl`, `src/units/elements.jl` (Mantina radii as their own field), `src/vibrations/{scf,input}.jl` and the builder response of `src/scf/solvation.jl` (Task 8), the shared test, docs and bench files, `AGENTS.md` (module, layer graph, prefix; one-line notice to the PureAtomistic session before the push).

---

### Task 0: Oracle record, harness kernels, captures and cells

**Files:** `docs/src/{solvation,parity}.md`, `bench/oracle_harness/src/main.rs`, `bench/oracle_gate.jl`, `test/oracle/{references.toml,capture_gradients.jl}`, `bench/results/oracle_cache/`.

- [x] **Step 1 (any agent, now): the record** from E1 with file and line, each item "same", "differs" or "defect". Commit `Record the oracle's solvation code`.
- [x] **Step 2 (any agent, now): harness and gate code**, compiled by the coordinator. `scf_pcm` (one `scf_dispatch` with `SolvationModel::PCM(PcmOptions::default())`); `pcm_setup` (`PcmState::new`); `pcm_first` (`update_charges` on a fresh state, which computes the integrals) and `pcm_iter` (`update_charges` and `fock_contribution` on a warm state), both on the harness's guess density; `g_pcm` (`compute_pcm_gradient` on the same state, `gradient` in the line); `sasa` and `cds_gradient` (`compute_sasa`, `compute_smd_cds_gradient`, water, probe 0.4 Å). `hessian_total` takes the solvation options. `oracle_gate.jl` gains the group `solvation`; `capture_gradients.jl` gains the key `solvation = "pcm"` and the component `solvation`.
- [x] **Step 3 (coordinator, part of the one combined oracle run, after the user approves): O11.** Captures, 6-31G unless the row says otherwise, `scf_convergence 1e-10`, grid 110, `epsilon 78.39` given explicitly:

| Key | Input | Exercises |
|---|---|---|
| `water_rhf_631g_pcm_1e10` | `solvation pcm`, `bench/oracle_cases/water.xyz` | the default path |
| `water_rhf_631g_pcm302_1e10` | the same, `pcm_grid 302`, `pcm_radii 1.1` | order and scale |
| `oh_uhf_631g_pcm_1e10` | OH radical of `gradient.oh_uhf_631g` | the unrestricted path |
| `water_pbe_631g_pcm_1e10` | `method pbe`, grid level 1 | Kohn–Sham |
| `water_rhf_631g_smd_1e10` | `solvation smd`, `solvent water` | the SMD cavity, surface areas and report |
| `water_rhf_sto3g_pcm_freq` | `run_mode freq`, `solvation pcm`, RHF/STO-3G at `bench/oracle_cases/water_min.xyz`, `symmetry_number 2` | frequencies in solvent; the oracle's 0.001 bohr displacements leave the set of cavity points unchanged there (E3), so its finite differences cross no jump |
| `gradient.water_rhf_631g_pcm`, `gradient.oh_uhf_631g_pcm` | harness `g_total` with PCM | the gradient |

  Cells, 1 and 4 threads, both builds: `scf_pcm` water; `hessian_total` with PCM, `water_min` RHF/STO-3G; `pcm_setup`, `pcm_first`, `pcm_iter`, `g_pcm` water and benzene; `sasa`, `cds_gradient` water and benzene at 1 thread.

Task 0: complete (2026-12-22; a413d4279, 8b30cc9cd, 760c94d25): the record, the harness kernels, the captures and the cells of O11. In `[gradient.*_pcm]` the solvent's part is `solvation_gradient`; `solvation` names the model.

### Task 1: Cavity and surface-charge equations

**Files:** `src/solvation/{Solvation,cavity,cpcm}.jl`, `src/dft/data/lebedev_orbits.jl`, `src/units/elements.jl`, `test/scans/gaussian_widths.jl`, `test/solvation_{cavity,cpcm}_tests.jl`, `test/layers_tests.jl`, `AGENTS.md`.

**Interfaces:**
- Consumes: `DFT.lebedev_rule(order, T) -> (points, weights)` (weights sum to 1), `Units.bondi_radius(Units.element(Z))`, `Integrals.boys!`.
- Produces:
  - `CavityOptions(; radii = :bondi, scale = 1.2, order = 110, switching = :none)`; `radii` is `:bondi`, `:sas`, `:smd` or a vector in bohr, one per atom, used unscaled.
  - `Cavity{T}`: `points::Matrix{T}` (`3 × n`), `areas`, `normals`, `atom::Vector{Int}`, `radii::Vector{T}`, `zeta::Vector{T}` and `F::Vector{T}` (empty for the hard cavity).
  - `build_cavity(mol, options::CavityOptions) -> Cavity{T}`.
  - `CPCM{T}(cavity, epsilon)`: `f`, the factor of `A` with its pivots (D11), `q`, `V`; `solve_charges!(pcm, V) -> G` writes `q = −f A⁻¹ V` and returns `½ q·V`.
  - `GAUSSIAN_WIDTHS` (order → `ζ`).

- [x] **Step 1:** Skeleton, layer rows, Lebedev order 14 with step 05's rule tests extended to it; push.
- [x] **Step 2: Failing tests:**
  - `"cavity: sphere"`: one atom: `Σ a == 4π r²` to 1e-12 relative at every order (spec).
  - `"cavity: two spheres"`: exposed area of two overlapping unit spheres against `4π (1 + d/2)` at `d` = 0.5, 1.0, 1.5, order 302: within 2% (hard) and 0.3% (smooth); measured 1.8, 0.2, 0.7% and 0.01, 0.2, 0.1% (E3).
  - `"cavity: widths"`: `GAUSSIAN_WIDTHS` satisfy the Born condition to 1e-12; the values at 26, 110 and 302 equal 4.8547822622, 4.9010106099 and 4.9049808817 to 1e-9 (E3).
  - `"cpcm: gauss law"`: a unit charge at `(0, 0, 0.3)` in a unit sphere, order 302: `|Σq/(−f) − 1| < 1e-6` for `:iswig` (spec); for the hard cavity it equals +1.98e-3 to 1% (E3).
  - `"cpcm: born"`: a charge `Q` at the center: `G = −½ f Q²/r` to 1e-10 relative for `:iswig`.
  - `"cpcm: indefinite"`: water, order 110, hard cavity: the closest pair of points on different spheres is 0.138 bohr apart, `A` has a negative eigenvalue, and `q` solves the equations to `1e-10` relative.
  - `"cavity: radii"`, `"cavity: coincident points"` (Review Focus 1, 4); rejection of `ε ≤ 1`, bad order, bad scale; Float32; `OffsetArray` atoms.
- [x] **Step 3:** Implement. `A` by columns over the worker pool, factorized per D11.
- [x] **Step 4:** StrictModeTest, mutations (`1.07`, `f`, the switching product), `pcm_setup` arm; review; push `Add the solvation cavity`.

Task 1: complete (2026-12-22; 3afdd0e9c). `pcm_setup`: water 3.4 and 3.7, benzene 4.0 and 3.0 at 1 and 4 threads.

### Task 2: Potential and field of a density at many points

**Files:** `src/integrals/potential.jl`, `src/integrals/Integrals.jl`, `test/integrals_potential_tests.jl`.

**Interfaces:**
- Produces (`V_i = Σ_μν P_μν ⟨μ|1/|r − s_i||ν⟩`, positive; the electrons' potential is `−V`):
  - `PotentialWorkspace(bs, npoints; nworkers = 1, memory_limit_bytes = 512_000_000)` with `in_core::Bool`.
  - `potential!(v, bs, P, points, ws)`; `potential_fock!(F, bs, q, points, ws)` adds `Σ_i q_i ⟨μ|1/|r − s_i||ν⟩`.
  - `field!(E, bs, P, points, ws)`: `E[k, i] = ∂V_i/∂s_{i,k}` at fixed basis functions.
  - `potential_gradient!(G, bs, P, q, points, ws)`: adds `Σ_i q_i ∂V_i/∂R_a` over the basis-function centers, points fixed (`G` is `natom × 3`, the convention of step 06's workspaces).
- Method: per primitive pair the density is contracted once with the Hermite coefficients into `D_tuv`; `V_i = Σ_tuv D_tuv R_tuv(P − s_i)`, the field reads `R` one order up. In core, the packed lower triangle of every point's matrix (`nao(nao + 1)/2 × npoints`) is formed once and `potential!` and `potential_fock!` are matrix–vector products.
- Other users: step 06b's ESP charges and step 13's electrostatic-potential cubes evaluate the same `potential!`.

- [x] **Step 1: Failing tests:** `"potential: matches esp_matrix"` (water/6-31G*, 20 points, random symmetric `P`: against `tr(P E)` of `Integrals.esp_matrix`, `64 eps` relative to `Σ|P E|`); `"potential: fock transpose"` (`q·V(P) == tr(P F(q))` to the same bound); `"potential: paths agree"` (in core against blocks of 1, 7 and all points); `"potential: field"` and `"potential: gradient"` (finite differences on H2O/STO-3G within the Richardson bound); `"potential: translation"` (field summed with the center gradients is zero to `1e-12`); `"potential: threads"` (`==` at 1 to 4 workers across runs); Float32; f shells; axes.
- [x] **Step 2:** Implement, StrictModeTest, mutations; `pcm_first` arm; review; push `Add the potential of a density at points`.

Task 2: complete (2026-12-22; 2f6deb9ef). `pcm_first`: water 29 and 77, benzene 35 and 131.

### Task 3: The SCF decorator

**Files:** `src/solvation/fock.jl`, `src/scf/{solvation,SCF}.jl`, `test/solvation_fock_tests.jl`.

**Interfaces:**
- Consumes: Tasks 1, 2; `AbstractFockBuilder` and the forwarding methods of `FieldBuilder` (`src/scf/decorators.jl`).
- Produces: `solvation_fock!(F, pcm::CPCM, bs, P, mol, ws) -> G` (adds `−Σ_i q_i ⟨μ|1/|r − s_i||ν⟩` to `F`, with `V_i = Σ_A Z_A/|R_A − s_i| − Σ P ⟨1/|r − s_i|⟩`; external point charges of `mol` count as nuclei); `WithSolvation(method, options::SolvationOptions)` with `SolvationOptions(; model = :none, epsilon = 78.39, cavity = CavityOptions())`; `SolvationBuilder{T, B}`, which forwards `close`, `park!`, `unpark!`, `exact_exchange`, `on_iteration!`, `_densities`, `_check_builder` and `_state_builder`, and holds nothing for `model = :none`.

- [x] **Step 1: Failing tests:**
  - `"pcm: water"`: RHF/6-31G, ε 78.39, both cavities: `solvation < 0` (at the gas-phase density −7.75 kcal/mol hard and −7.66 smooth at 110 points, E3), total energy below the gas phase (spec); `F` equals the derivative of the total energy with respect to `P` (random symmetric direction, finite difference within its bound).
  - `"pcm: published"` (`:checks`): water HF/6-31G**, ε 78.304, `:iswig`, order 770, radii O 1.52 Å, H 1.10 Å scaled 1.2, at QE's gas-phase minimum: total solvated energy minus gas-phase energy, −6.93 kcal/mol within 0.02 (S1, Table V, which used 1202 points; its Table S1 puts the 770-point error for much larger solutes at 0.04).
  - `"pcm: ions"`: H3O⁺ and OH⁻ at ε = 2, where `f` = ½: `|Σq + fQ|` below a bound measured once and written into the test (the density outside the cavity and the discretization make it nonzero). `"pcm: uhf"`: OH; the same matrix on both spins, checked by `==` of the two increments.
  - `"pcm: epsilon limits"` (Review Focus 5); `"pcm: conductor off"`: `model = :none` gives `==` energies, densities and iteration counts to the undecorated run.
  - `"pcm: decorators"`: solvation with a field and with a Hubbard U in either order of nesting; ROHF; RI-J.
- [x] **Step 2:** Implement. The field on a solvated molecule acts on the electrons only, as in the oracle.
- [x] **Step 3:** StrictModeTest (`@test_noalloc` for `fock!`); A/B of base against head on `scf_rhf`, `scf_dft` and `scf_uhf` (Stop 1); `scf_pcm` and `pcm_iter` arms; review; push `Add C-PCM solvation to the SCF`.


Task 3: complete (2026-12-22; 18dcf3ed8). `scf_pcm` water 150 and 116, `pcm_iter` water 2.0 and 2.0, benzene 9.8 and 21. Beyond the plan: Newton steps for open shells in a solvent, since DIIS converges slowly on OH. Gas phase, head against base: `scf_rhf` and `g_total` of water within 2 %; `scf_dft` of water, two runs, at most 0.6 % slower in the second (one row 2.3 % in the first); `scf_uhf` of O2 at 4 threads, two more runs each, medians 11.02 and 11.02 ms after one run that was 3.2 % slower.

### Task 4: The solvation gradient

**Files:** `src/solvation/gradient.jl`, `src/gradients/{assemble,result,evaluator}.jl`, `test/solvation_gradient_tests.jl`.

**Interfaces:**
- Produces: `solvation_gradient!(G, pcm, bs, P, mol, ws)` at the converged `q`: nuclei, points (each moves with its atom), basis centers, and `(1/2f) qᵀ dA q`, with `dF` for `:iswig`; `GRADIENT_COMPONENTS` gains `:solvation`; `Evaluator` accepts `WithSolvation` methods, warm start included.

- [x] **Step 1: Failing tests** (H2 and water, STO-3G):
  - `"solvation gradient: smooth"`: `:iswig`, every coordinate of water against finite differences of the total energy, within the Richardson bound and 1e-6 Ha/bohr (spec).
  - `"solvation gradient: fixed points"`: hard cavity: the test first asserts that the kept points (atom and offset from it) are the same at `±h`, `±2h`, `±4h`, then differences the ordinary runs: 1e-6 (spec).
  - `"solvation gradient: translation"`: rows sum to zero to 1e-10; `"solvation gradient: uhf"` (OH); `"solvation gradient: ks"` (LDA, grid level 1, `:checks`).
  - `"pcm: smooth scan"`: H2 with unequal radii (1.2 and 1.3 Å, unscaled, through `radii`, so that no point coincides with its mirror image) stretched over 0.05 bohr in 50 steps centered on a distance at which one Lebedev point is uncovered (the test computes it), SCF converged to 1e-12: with `:iswig` `|Δ²E|` stays below a bound measured once; the hard cavity exceeds it at the event, which proves that the scan crosses one.
- [x] **Step 2:** Implement; pairs by columns on the pool; `dA`'s per-pair derivative by PureTaylor on the function of D1 or D2.
- [x] **Step 3:** `"pcm: optimize"`: H2O/STO-3G `:iswig` optimization converges; the gas-phase gradient cells against base (Stop 1); `Vibrations.hessian` refuses a solvated evaluator until Task 8. StrictModeTest, mutations, `g_pcm` arm; review; push `Add the solvation gradient`.

Task 4: complete (2026-12-22; 2ea93cd6a). `g_pcm` water 193 and 124, benzene 359 and 311; gas-phase `g_total` within 2 % of the base. The surface-pair term is 1.3 % (hard) and 3.0 % (smooth) of the benzene gradient at 4 threads and runs on the calling thread.

### Task 5: Input path

**Files:** `src/scf/input.jl`, `src/gradients/evaluator.jl`, `src/geometry/input.jl`, `src/input/{types,inp,structured}.jl`, `test/solvation_input_tests.jl`, `docs/src/{input,parity}.md`.

- [x] **Step 1:** `_InputPlan` gains the `SolvationOptions`; `_stage_leaf` wraps every method in `WithSolvation` (empty by default, so no new method types per option); the refusal in `_check_input_built` stays for `smd` until Task 7. `SolvationSpec` gains `switching` (keyword `pcm_switching none|iswig`, new). The log prints `Solv Energy:` in the oracle's format (`runners/context.rs:49`). Tests: `"solvation input: pcm"` (`==` to the library call), errors, the oracle's defaults.
- [x] **Step 2 (after Task 4):** `gradient_from_input`, `optimize_from_input` and `neb_from_input` pass the solvation through; frequency inputs refuse until Task 8. Test on H2/STO-3G each. Push `Read solvation input`.

Task 5: complete (2026-12-22; adb3b0321). MP2 and the double hybrids run in a solvent by the PTE scheme, as the oracle does; they have no gradient. The scan, the input items (checks included) and the review are done; the task has no cells.

### Task 6: Solvent descriptors, surface areas and their gradient

**Files:** `data/solvents/solvents.txt`, `src/input/solvents.jl`, `src/solvation/smd.jl`, `test/solvation_smd_tests.jl`.

- [x] **Step 1 (now): descriptors.** `Solvent` gains `n`, `alpha`, `beta`, `gamma`, `phi`, `psi`; the table's 19 rows take all seven values from S2, with the version date and URL in the header (γ is in cal mol⁻¹ Å⁻², as tabulated). `solvent_table()` as in the spec. Tests: water `ε 78.355, n 1.3328, α 0.82, β 0.35, γ 103.62`; every row read back; the three rows S2 and the oracle disagree on beyond rounding (methanol α, β; DMF β; pyridine φ) named in the test. `parity.md`: a "Known oracle defects" row for the surface tensions, with both sources (`smd.rs:40-42` and the 19 rows; S2), the unit check of E1 and the four rows that differ in other values.
- [x] **Step 2 (after Task 1): areas.** `surface_areas(mol, radii, order; switching) -> Vector{T}` (Å²) and `surface_area_gradient!(G, σ, …)`, the derivative of `Σ_k σ_k A_k` at fixed `σ`, by PureTaylor through `F`; the hard cut is for parity only and has no gradient. Tests: two-sphere closed form; gradient against finite differences; the oracle's areas from the SMD capture with its radii passed as a vector. Arms `sasa` and `cds_gradient`; the second compares the oracle's finite differences on the hard cut with QE's analytic gradient on the smooth surface and is labeled "different surface, values not compared".
- [x] **Step 3:** StrictModeTest; review; push `Add solvent descriptors and surface areas`.

Task 6: complete (2026-12-22; 3afdd0e9c). `sasa` water 1.29, benzene 1.80; `cds_gradient` water 1.24, benzene 4.8.

### Task 7: SMD

**Files:** `src/solvation/smd.jl`, `src/scf/input.jl`, `test/solvation_smd_tests.jl`, `docs/src/{solvation,parity}.md`. **Waits for S4 (Q1).**

**Interfaces:**
- Also, moved from Task 8 (coordinator, 2026-12-22), since only the SMD surface term uses it: `surface_area_hessian!` by second-order PureTaylor numbers, tested against finite differences of `surface_area_gradient!`.
- Produces: `smd_radii(mol, solvent)`, `smd_surface_tensions(mol, solvent)` (with their geometry dependence), `smd_surface_term(mol, solvent) -> (G_CDS, σ, areas)` and its gradient; `SolvationOptions(model = :smd, solvent = …)`.

- [x] **Step 1: Transcribe** the Coulomb radii (including the dependence of O on the solvent's acidity), the surface-tension parameters for water and for other solvents, the pair functions and their cutoffs, each block citing page, table and equation of S4. Two people or agents transcribe separately; the files must be identical.
- [x] **Step 2: Failing tests:** the paper's own published numbers for at least three solutes in water and one in a nonaqueous solvent, at a level of theory QE has (HF/6-31G* or B3LYP/6-31G*), chosen when the paper is open and written into the test with their table; if the paper lists no per-solute values, that is Stop 6; the gradient (surface tensions included, by PureTaylor over the pair distances) against finite differences; ~~an element without parameters throws and names it~~ (ruling of 2026-12-23: the paper defines every element, Bondi's radius or 2.0 Å where Bondi lists none, p. 6384, and the surface tension 0 for every element but H, C, N, O, F, Si, S, Cl and Br, part III p. S3; a run from an input file names in one warning the elements that have the 2.0 Å).
- [x] **Step 3:** Implement; electrostatics by C-PCM on the SMD radii without scaling (the abstract of S4 allows a conductor-like algorithm; the difference to IEF-PCM is a documented limitation, largest in solvents of low ε, S1 Table V). Remove the `smd` refusal; the report in the oracle's layout (`runners/context.rs:31-45`). StrictModeTest; review; push `Add the SMD solvation model`.

Amendments (2026-12-23). `smd_surface_term` returns an `SMDSurface`, which holds the energy, the tensions and the areas, and `smd_surface_gradient!` and `smd_surface_hessian!` differentiate it. Published numbers: M prints no single solutes; for the classes of one member the reference value (supporting information, part I) plus the mean signed error (part II) is the computed value of that solute. Tolerance 0.3 kcal/mol, fixed before the run. With geometries in B3LYP/6-31G* 3-bromopropene, dimethyl sulfoxide with today's refractive index and the class H2, NH3, H2O, (H2O)2 missed, and the user asked for the reason. The authors' sources name the geometries (mPW1PW/MIDI!, clusters with water B97-1/MG3S) and the refractive index (database version of 1999, 1.4170; that M used it is inferred); with both, all five solutes pass, and so do bromoalkanes, bromoarenes and nitriles; hydrazines pass in HF and miss by 0.06 in B3LYP. The class with the water dimer misses by 0.76 to 0.78 in HF and B3LYP with the reference value M prints for the dimer (−11.68) and passes with the older one (−14.06); no source says that M used the older one, so this stays not proven (docs/src/solvation.md). The user's decision of 2026-12-23: the task closes with the class of the water dimer and the refractive index of dimethyl sulfoxide marked "inferred" in the manual, the hydrazines in B3LYP listed there as an open miss, and the limit of 0.3 kcal/mol unchanged.

Open: repeat the comparison with the geometries of the Minnesota Solvation Database (version 2012) if the database arrives.

Task 7: complete (2026-12-23).

### Task 8: Hessian and frequencies in solvent

**Files:** `src/solvation/hessian.jl`, `src/integrals/potential.jl`, `src/vibrations/{scf,input}.jl`, `src/scf/{solvation,response}.jl`, `src/solvation/smd.jl`, `test/solvation_hessian_tests.jl`, `docs/src/{solvation,vibrations,parity}.md`. **Needs step 08 complete** (its Tasks 7–12: `ResponseWorkspace`, `solve_response!`, `response_rhs!`, `fock_derivative!`, the SCF `hessian`, `freq_from_input`).

**Interfaces:**
- Consumes: step 08's equations (its Evidence E5): the response operator `G_σ[D]`, the fixed-density Fock derivative `F^x_σ`, the Hessian and polar-tensor assembly; `CPCM`, `potential!`, `potential_fock!`, `field!`.
- Produces: `solvation_response!(G, pcm, D, ws)`, `solvation_fock_derivative!(Fx, pcm, P, x, ws)`, `solvation_hessian!(H, pcm, bs, P, mol, ws)`, each for a block of densities or coordinates; the `SolvationBuilder` method of the builder response that `ResponseWorkspace` calls (the inner builder's `G[D]`, then `solvation_response!` on `D_α + D_β`); `hessian(ev::Evaluator, mol)` for `WithSolvation` methods, where step 08's refusal of decorated methods stays for `WithField` and `WithHubbard`; `freq` and `optfreq` inputs with solvation.
- Equations, with `E_i = ⟨μ|1/|r − s_i||ν⟩`, `V_i` the solute potential, `A q = −f V`, `G = ½ q·V`, and the superscript `x` a derivative at fixed density `P`, points moving with their atoms:
  - response operator: `G_σ[D] += −Σ_i q̃_i E_i`, `A q̃ = f Σ_μν D_μν E_i,μν`, the same for both spins, `D` the total density response;
  - induced-charge derivative: `A q^x = −(f V^x + A^x q)`;
  - fixed-density Fock derivative: `F^x_σ += −Σ_i (q^x_i E_i + q_i E^x_i)`;
  - fixed-density second derivative: `G^{xy} = q·V^{xy} + (1/2f) qᵀ A^{xy} q − (1/f) (f V^x + A^x q)ᵀ A⁻¹ (f V^y + A^y q)`.

  The rest of step 08's assembly holds unchanged with the solvated `F`, `F^x` and `G`; the dipole derivative gains no term of its own. `A^x`, `A^{xy}` and, for `:iswig`, the derivatives of `F_i` by second-order PureTaylor numbers on the per-pair functions; `V^{xy}` and `E^x` by the same generic Hermite kernels step 03's `nuclear_attraction_hessian!` uses, with the points as centers carried by their atoms.

**Design note (2026-12-22, before the code).** Notation of the equations above; point `i` sits on the sphere of atom `b(i)` and moves with it, `x`, `y` are nuclear coordinates, `∂` acts at a fixed density matrix `P` with moving basis functions.

1. *Fixed-density Hessian.* `G(P)` is the value at its stationary point of `L(q) = q·V + qᵀA q/(2f)`. With `w^x = V^x + A^x q/f` (`n` points × `3N`) and `A q^x = −f w^x`:
   `G^{xy} = q·V^{xy} + qᵀA^{xy} q/(2f) + w^x·q^y`.
   This is the form above, since `q^y = −f A⁻¹ w^y`. It asks nothing of the sign of `A`, so it holds for the indefinite hard matrix.
   - `V^x`: nuclei and external charges in closed form (a nucleus and a point of its own atom keep their distance; external charges stay). Electrons: `potential_derivative!(dV, bs, P, points, ws)`, `−tr(P ∂E_i)` along the center of each basis function for each point, by the Hermite pair densities of `potential_gradient!` with the point index kept; the derivative along `s_i` is minus their sum, and goes to atom `b(i)`.
   - `A^x q`: the pair function of `_pair_derivative`, accumulated per point and atom. `A^{xy}`: its second-order PureTaylor series, a `3 × 3` block per pair of points of different atoms. `:iswig` adds the diagonal `A_ii = ζ_i √(2/π)/F_i`, with `1/F_i = exp(−Σ_J ln f_J)`: its derivatives need `(ln f_J)'` and `(ln f_J)''` alone.
   - `q·V^{xy}`, electrons: `−Σ_i q_i tr(P ∂²E_i)`. The points of one atom `c` are summed first, in plain floats: `W^c_t = Σ_{i on c} q_i R_t(P_c − s_i)` up to order `L + 2`. The contraction then runs once per pair and atom `c` over second-order Taylor numbers in the two basis centers, and the rows of `c` follow from translation (`_add_translated!`). The cost is that of one `potential!` with two more Hermite orders plus `natom` small contractions per pair, not `natom²` passes over the points.
2. *First-order Fock matrix at a fixed density.* `F^x += −Σ_i (q^x_i E_i + q_i ∂E_i)`, the same for each spin. The first part is `potential_fock!` with the charges `q^x`, all right-hand sides solved in one block with the stored factor. The second is the matrix form of the same `W^c_t` sums (order `L + 1`, first-order Taylor numbers). Both are added in `_perturbed!` to the coordinate block step 08 asks for, so `tr(F^x P^y)` and the derivative of the energy-weighted density need no change. The overlap terms and the polar tensor gain nothing.
3. *Response operator.* For a first-order density `D`: `V_i[D] = −tr(D E_i)`, `A q̃ = −f V[D]`, `G[D] = −Σ_i q̃_i E_i`. This is `solvation_response!`, which exists and is tested. It is added to the Coulomb part of each spin's slice in the block application of `ResponseWorkspace`, whose constructor learns `SolvationBuilder` and passes everything else to the inner builder, so HF, KS and the RI paths share one method. With the integrals in core a slice costs two matrix–vector products and one solve.
4. *Hard cavity.* The Hessian is that of a fixed set of points, as the gradient is. The points that appear or vanish are not in it; the manual says so and names `:iswig` for frequencies.
5. *Tests.* Finite differences of functions already in main, each at a frozen density matrix: `G^{xy}` against `solvation_gradient!`, the first-order Fock matrix against `solvation_fock!`; the total against the solvated gradient of the evaluator, for both cavities (the hard one with its set of points asserted constant), RHF, UHF and LDA. Also: rows sum to zero under translation, symmetry, the gas limit, and the captured frequencies of `water_rhf_sto3g_pcm_freq` within 1 cm⁻¹.
6. *Files.* `src/integrals/potential_derivatives.jl` (the three contractions), `src/solvation/hessian.jl` (items 1 and 2), two methods in `src/scf/response.jl` and one in `src/vibrations/scf.jl` in place of the refusal.
7. *Change of scope.* `surface_area_hessian!` moves to Task 7: only the SMD surface term uses it.

- [x] **Step 1: Failing tests** (H2 and water, STO-3G, both cavities; the hard one with its point set asserted constant over the displacements):
  - `"solvation hessian: response operator"`: `G[D]` equals the change of the solvent Fock matrix from `P` to `P + D`, exact to rounding, since the term is linear.
  - `"solvation hessian: fock derivative"` and `"solvation hessian: fixed density"`: each against finite differences at a frozen density matrix, within the Richardson bound.
  - `"solvation hessian: total"`: against `FDHessian.fd_reference` of the solvated gradient, within its bound; symmetric; `"solvation hessian: uhf"` (OH), `"solvation hessian: ks"` (water LDA, grid level 1, `:checks`).
  - `"solvation hessian: gas limit"`: `ε → 1` (`f` = 1e-12) gives the gas-phase Hessian to 1e-10; `model = :none` gives it `==`.
  - `"solvation freq: input"`: the `freq` path prints step 08's tables; an SMD input adds `surface_area_hessian!` with the derivatives of the surface tensions, or throws until Task 7 lands. `"solvation hessian: surface areas"`: `surface_area_hessian!` against finite differences of `surface_area_gradient!`.
- [x] **Step 2:** Implement. The factor of `A` is reused; the right-hand sides of all coordinates are solved in one block. In-core integrals serve the response operator as two matrix products per block.
- [x] **Step 3:** A/B of base against head on step 08's `hessian_total` cells (gas phase not slower). StrictModeTest, mutations (each term of `G^{xy}` dropped once); the solvated `hessian_total` arm; review; push `Add vibrational frequencies in solvent`.
- [x] **Step 4: Density fitting in a solvent** (added 2026-12-22, coordinator): `hessian` refuses `RIJ`, `RIJK` and `RIK` in a solvent. The solvent term of the Hessian does not depend on the J/K path: check whether opening it is only a test and the wiring, against `FDHessian.fd_reference` of the solvated fitted gradient. This step is not complete before it works or the user drops it.

Step 4 done (2026-12-23): only the refusal stood in the way; RIJ, RIJK and RIK agree with central differences of the solvated gradient (item "scf hessian: fitted in a solvent fd").

Task 8: complete (2026-12-23). Solvated `hessian_total` of water: 846 and 300 at 1 and 4 threads.

### Task 9: Oracle parity and speed table

- [x] **Step 1:** `test/solvation_oracle_tests.jl`: energies of the five single-point captures (`hf.energy`, `uhf.energy`, the DFT row; the SMD capture with the oracle's radii passed as a vector and its surface term subtracted, since its total is a listed defect) and the two gradients (`solvation` component, tolerance measured once, at most the gas-phase gradient rows); the solvated frequencies within 1 cm⁻¹ (`frequency.cm1`).
- [x] **Step 2:** Time every cell of O11 through `xcjob submit --timing`; every cell above 1 (D10). `hessian_total` with PCM: QE's arm includes its own SCF and gradient, the oracle's starts from the reference SCF, as in step 08. Memory rows; bytes at benzene and at 100 atoms (`A` at 4000 points is 128 MB; in-core integrals per amendment 6).
- [x] **Step 3:** Commit `Add the solvation speed gate results`.

Task 9: complete (2026-12-23, CI run 51229493339 at `af37a169c`, which contains the last source commit, `3bcc7a826`). Every cell is above 1; the smallest are `sasa` and `cds_gradient` of water, 1.30 and 1.31.

Amendments (2026-12-23, found by the review of the step):

- Rounds: the cells have 3 rounds of 10 calls in one warm process, the fixed setting of `oracle_gate.jl`, and not the 7 rounds of the global constraints.
- Memory: `scf_pcm` of water peaks at 1.43 and 1.87 GB (1 and 4 threads) against 15 MB for the oracle, the whole process in both. There is no benzene `scf_pcm` row (the oracle's gas-phase SCF alone takes 438 s), so the memory stop on a benzene row was not tested.
- Descriptors: `Solvation` takes the solvent as `Input.Solvent`, not as plain numbers.
- Gas-phase A/B of Task 8, Step 3: `hessian_total` of `water_min` took 21.6 ms before and 21.9 ms after at 1 thread, and 18.2 and 16.5 ms at 4 threads, in separate runs.

### Task 10: Step completion gate

- [x] One full per-push suite; CI, Documentation and runic green on `main`; mutation entries once (not blocking; run 2026-12-23, all 31 killed); one review against spec 11 and this plan; commit `Complete QuantumEngine step 11`; report parity residuals, speed table, amendments, shared files changed. If Task 7 still waits for the paper, the step stays open with that task named.

Task 10: complete (2026-12-23). Step gate: CI run 51294437474 and Documentation run 51294437492 are green at `97540992a`. The last source commit of the step, `3bcc7a826`, was green before in CI run 51244239275 at `2f2691412`. Largest residuals against the oracle: 1.3e-7 Ha in the solvation energy (OH), 1.3e-8 and 1.6e-7 Ha/bohr in the solvation part of the gradient (water, OH). The speed and memory tables are in `docs/src/solvation.md`, the defects of the oracle in `docs/src/parity.md`.

## Questions for the user

- **Q1. The SMD paper.** Task 7 needs a PDF of: A. V. Marenich, C. J. Cramer, D. G. Truhlar, "Universal Solvation Model Based on Solute Electron Density and on a Continuum Model of the Solvent Defined by the Bulk Dielectric Constant and Atomic Surface Tensions", J. Phys. Chem. B 113, 6378–6396 (2009), doi:10.1021/jp810292n, with its supporting information. It is not in the articles folder and no open copy was found. Every other task runs without it.
- **O11. The oracle run** (Task 0 Step 3).

## Evidence

**E1. The oracle at 8871d5f1.** `src/solvation/grid.rs`: orders `:22-30` (unknown → 110); radii `:33-39`; hard cut `:55-70`; area `weight r²` `:75`; Bondi table with 1.50 Å for `Z > 20` `:88-114`. `pcm.rs`: `B = −f A⁻¹` by inversion, panic when singular (`:347-376`); full `nao × nao` matrices cached per point, no symmetry used (`:62-95`); potential `:97-122`; Fock `:183-193`; gradient `:202-341`, nuclear, point–point and electronic terms, no term for appearing or disappearing points. SCF coupling `scf/scf_cycle.rs:459-482`, `scf/uhf.rs:183-210`. `smd.rs`: 19 solvents `:84-278`; surface tensions stored as `x × 14.3932` with x in mN/m, under a field documented as "cal/(mol·Å²)" with "1 mN/m = 14.3932 cal/(mol·Å²)" (`:39-41`). This is an error and not another unit: 1 mN/m = 10⁻³ J/m² = 10⁻²³ J/Å², times N_A = 6.02214 J mol⁻¹ Å⁻², divided by 4.184 J/cal = 1.4393 cal mol⁻¹ Å⁻², which is also the factor S2 prints. Water is stored as 1036.17 where S2 lists 103.62; the report prints the wrong number with that unit (`runners/context.rs:34`), and the surface term divides it by an unexplained 100; four rows differ from S2 beyond rounding (methanol α 0.93, β 0.60 against 0.43, 0.47; DMF β 0.69 against 0.74; pyridine φ 1.0 against 0.833; nitrobenzene β 0.39 against 0.28); surface tensions per element from an unreferenced linear table without the pair terms the model's abstract describes (`:473-534`), `σ_M` `:548`; CDS gradient by finite differences of hard-cut areas (`:600-628`). Rust tests: `tests/scf/solvation_tests.rs` (H2 energy; gradient to 1e-4).

**E2. Stored oracle data.** No solvation cell or capture exists. Gas-phase water RHF/6-31G: `scf_rhf` 0.95 s and 0.32 s, `g_total` 1.55 s; `nuclear_sweep` 1.25 ms (water) and 107 ms (benzene) at 1 thread.

**E3. Probe** (step 05's Lebedev rules, Float64). Total charge at unit potential on the unit sphere minus 1, `1.07` diagonal: 3.2e-3 at 110 points, 2.0e-3 at 302. Gaussian charges with the width solved for: `ζ` = 4.8457084067 (6), 4.8547822622 (26), 4.8925067330 (50), 4.9010106099 (110), 4.9033764425 (194), 4.9049808817 (302), 4.9056734908 (434); for a charge at 0.3 of the radius the error is 5.1e-7 at 110 points and 6.5e-9 at 302. The hard error for that charge is +1.98e-3 at 302. On one sphere the smallest eigenvalue of `A` is positive (6.7 at 110 points for `1.07`). For water with Bondi radii scaled by 1.2 it is 1.2, −3.9 and 2.6 at 50, 110 and 302 points, where the closest points of different spheres are 1.03, 0.138 and 0.369 bohr apart; in a scan of 903 diatomic cavities at 110 points 149 were indefinite. The energies are still regular: `½q·V` at the gas-phase RHF/6-31G density of water is −7.73, −7.75, −7.72 kcal/mol (hard) and −7.59, −7.66, −7.68 (smooth, smallest eigenvalue 1.4 to 3.4). Area of two unit spheres at `d` = 0.5, 1.0, 1.5, order 302: errors −1.8e-2, 2.3e-3, 7.4e-3 (hard), 9.4e-5, −2.3e-3, 1.1e-3 (smooth); at order 110 up to 4.3e-2 and 8.8e-3.

For `water_min` (110 and 302 points, Bondi radii scaled by 1.2) none of the 18 displacements of ±0.001 bohr changes the set of kept points (159 and 451).

**E4. Run-time estimate of O11** from E2 and the harness rule: the integrals of one point cost the oracle about twice a center of `nuclear_sweep` (no symmetry), 0.8 ms (water, about 200 points) and 18 ms (benzene, about 600). Water: `scf_pcm` 1.2 s × 12 calls, `pcm_first` 0.2 s × 12, `g_pcm` about 1.5 s × 12: 35 s at 1 thread. Benzene: `pcm_first` 11 s, `g_pcm` about 100 s, one sample each. With 4 threads and both builds about 6 minutes; the captures under 30 s. The solvated `hessian_total` is 18 SCFs and gradients at about 1.4 s (0.8 s gas phase, E2 of step 12, plus the point integrals and the solvation gradient): 25 s at 1 thread, 7 s at 4, 1 minute for both builds; its capture another 25 s. Total about 7.5 minutes.

**Sources, opened 2026-12-21.** S1: A. W. Lange, J. M. Herbert, J. Chem. Phys. 133, 244111 (2010), reprint and supporting information on the authors' site (`asc.ohio-state.edu/herbert.44/reprints/JCP_133_244111.pdf`): eqs. (3.1)–(3.20), Tables III–V, S1. S2: Minnesota Solvent Descriptor Database (`comp.chem.umn.edu/solvation/mnsddb.pdf`, version updated 2026-01-06): all 19 solvents present with n, α, β, γ, ε, φ, ψ; "The SMD model is defined as using these parameters". S3: M. Mantina et al., J. Phys. Chem. A 113, 5806 (2009), PMC3658832, Table 12: Be 1.53, B 1.92, Al 1.84, Ca 2.31 Å and the heavier main group. S4, **not open**: the SMD paper (Q1); only its abstract was read (`comp.chem.umn.edu/solvation/smxref.htm`).
