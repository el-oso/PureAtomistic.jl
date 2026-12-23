# QuantumEngine step 06b (D3(BJ) dispersion, ESP charges, the Blöchl fit) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add the D3(BJ) dispersion energy, gradient and Hessian for the functionals of the registry, included in the total energy and gradient of every run that asks for them; atomic charges fitted to the electrostatic potential (CHELPG and RESP); and close step 04's Task 13b, whose Blöchl fit is already on `main`.

**Architecture:**
- A new module `QuantumEngine.Dispersion` above `System` and `Units` holds the reference data and three functions of a molecule. `SCF`, `Gradients` and `Vibrations` call it; it knows nothing of them.
- ESP charges are one new file in `SCF`: a point set, one call of step 11's `potential!`, one linear system with constraints.
- Nothing here needs an SCF kernel, an integral kernel or a grid that does not exist.

**Tech Stack:** Julia 1.13 and the present `[deps]` (PureTaylor for derivatives). No new dependency.

**Spec:** `06b-dispersion-charges.md`, with `14-embedding-dispersion.md` "Dispersion", `04-scf.md` "Population" and `PLAN.md`. They live outside the repository; the coordinator hands them to each implementer and reviewer with this plan. Evidence E1 records the oracle at 8871d5f1 and binds.

## Spec amendments

1. **The Blöchl/DDAPC fit exists.** `population(::Bloechl, …)` and its alias `DDAPC` landed on 2026-12-18 (b8ca54357, ab84bcb31): Blöchl's Gaussian fit in reciprocal space, tested on CP2K's own density. Specs 04 and 06b still plan it on step 05's Lebedev grid; that is not Blöchl's method, whose fit is a sum over the reciprocal lattice of a box (`docs/src/scf.md`, "Blöchl's charges"). Task 5 checks what is missing and closes 13b.
2. **Source of the D3 data (Q1, asked).** The specs say "transcribed from the papers' supplementary material". Except for one, the papers are not openly readable. The Grimme group's own Apache-2.0 release, `tad-dftd3`, holds the table; ETH Zurich's SCINE (BSD-3-Clause) holds an independent copy that agrees in all 56,169 entries up to Z = 86 (E2). The plan takes the first and checks it against the second. The table ends at Z = 86: above it the two differ, because the first has newer values.
3. **Reference energies (asked).** No openly readable benzene-dimer value with its geometry was found, nor any D3(BJ) energy of a Zn or Cu cluster. In their place stand the thirteen energies of E3, among them the ethene–ethyne dimer with gradients, two clusters of heavy or mixed main-group elements, and La₃N@C₈₀ as the system with metals. The Zn and Cu entries of the table are checked value by value. **Added 2026-12-22:** one black-box run of the released program `s-dftd3` 1.6.0 on a benzene dimer and on Zn3CuO(OH)6 (`"d3 gradient: s-dftd3"`; energies, gradients, coordination numbers); its source was not opened.
4. `D3BJ` lives in `Dispersion`, not in step 14's `Embedding`, because `Gradients` calls it and `Embedding` sits above `Gradients`. `Input` exports an enumeration value of the same name, so other modules write `Dispersion.D3BJ`.
5. **CHELPG charges change when the molecule rotates (asked)**, because the cubic grid keeps its axes; the spec asks for invariance under rigid motion. Translation, and a rotation that permutes the axes, are exact. For any other rotation the change has a bound that can be computed (Task 4), and its size is documented, not hidden by a rotation into a standard orientation.
6. The dispersion Hessian is added: a frequency job at a dispersion-corrected minimum without it has the wrong Hessian.
7. `dispersion true` means D3(BJ) with the parameters of the functional in use. The oracle takes B3LYP's for an unknown method in the energy and PBE's always in the optimizer (E1).
8. Written otherwise than planned: the check `"d3 gradient: coordination term load-bearing"` is an assertion of `"d3 gradient: fd"` (more than 10 bounds). The speed cells of D3 and of `populations` have 3 rounds of 10 calls, not 7 rounds, and CHELPG on benzene at one thread, which takes 2.9 s, is one call.

## Task order and parallelism

| Task | Needs | Can start | Runs in parallel with |
|---|---|---|---|
| 0 record, data file, harness, cells | data: Q1; Step 4: user's approval (O6b-10b) | Steps 1 and 3 **now** | 4 |
| 1 D3 data and energy | 0 Step 2 | after Q1 | 4, 5 |
| 2 D3 gradient and Hessian | 1 | after 1 | 4, 5 |
| 3 total energy, evaluator, input | 2; step 08 Task 11 | after both | 4, 5 |
| 4 ESP charges | — | **now** | all |
| 5 close step 04 Task 13b | Step 2: Task 4's accumulation kernel | Steps 1 and 3 **now** | 0–3 |
| 6 speed table and step gate | all | last | — |

Files shared with other steps:
- **Step 08 Task 11** is open and edits `src/vibrations/{scf,input}.jl`; Task 3 edits both and comes after it.
- **Step 14 Task 0** edits `bench/oracle_gate.jl` and `bench/oracle_harness/src/main.rs`, as Task 0 Step 3 does. Each adds its own kernels and its own group; the second to land rebases, and the coordinator compiles the harness once for both.
- **10b Task 3 and step 14** also edit `gradients/evaluator.jl`, `geometry/input.jl` and `scf/input.jl`: Task 3 lands before them. Step 14's ONIOM layers call `dispersion_energy` and need nothing else.
- Tasks 1, 2 and 4 touch no file that steps 08 to 14 change.

Progress measure (PLAN.md): 7 tasks. Tasks 0–3 and 6 count with step 14, Task 4 with step 13, Task 5 is step 04's Task 13b and counts there.

## Decisions

| # | Question | Decision | Tasks |
|---|---|---|---|
| D1 | Form of the C6 table | The 86 elements have 237 reference atoms in all, each with one coordination number whatever its partner is, and the table is symmetric (checked over all entries, E2). Stored: 237 coordination numbers and the 28,203 values of one triangle, as a generated Julia file, `src/dispersion/d3_table.jl`, with the license header, written by `gen/d3_table.jl` as `gen/boys_table.jl` writes the Boys table. One row per reference, each its own vector, so that no literal has more than 237 elements. A trimmed program needs no data file | 0, 1 |
| D2 | Weights | `L_ij = exp(−4[(CN_A − CN_i)² + (CN_B − CN_j)²])` is a product, so each atom's normalized weights are formed once and a pair needs at most 25 multiplications and no exponential. The smallest squared distance is subtracted in the exponent before normalizing. The ratio is the same, and an atom far from every reference cannot give 0/0. That happens in practice, in Float64 too: a coordination number in La₃N@C₈₀ is 17.4 with references up to 2.9, and the plain formula divides by zero there | 1 |
| D3 | Which elements | Z = 1 to 86 (amendment 2). A heavier element throws `dispersion:` naming it. Ghost atoms contribute nothing | 0, 1 |
| D4 | Three-body term, zero damping | Not built (ruled, 2026-12-22): spec 14 asks for neither, D3(BJ) of the 2011 paper is the two-body energy, and the reference values of E3 are two-body. The words `d2`, `d3`, `b97x-d`, `vv10` of `vdw_kernel` keep throwing `NotImplemented`; `d3bj` is the same as `dispersion true` | 1, 3 |
| D5 | Cutoffs | None. The sums run over all pairs, so the energy is smooth. 100 atoms are 4,950 pairs | 1 |
| D6 | Derivatives | Pair energy and coordination number as functions of the distance, and the weights as functions of the coordination number, are PureTaylor numbers of one variable; the chain through `∂E/∂CN` is one backward sweep. The gradient function is generic in the number type; the Hessian is the same code on Taylor positions, one direction per coordinate | 2 |
| D7 | Parameters | Table of E4: `hf`, `pbe`, `pbe0`, `blyp`, `b3lyp`, `tpss`, `b2plyp`, `dsd_pbep86`. For DSD-PBEP86 the set must be that of 2011 (`s6 = 0.418`, `a2 = 5.65`), which belongs to PureXC's parameter set B; the more common 2013 values belong to a refitted functional. `mpw2plyp` has `s6 = 0.66` and the other three from Table S3 of the supporting information of Goerigk et al. 2017 (read 2026-12-23); the source of E4 with `s6 = 1.0` is wrong. The other functionals of our table except `hf`, which is not in Table S3, equal it. `lda`, `rpa`, MP2 and coupled cluster have none and throw. A user may pass a `D3BJ` | 1 |
| D8 | ESP at the points | `PotentialWorkspace` and `potential!` of step 11 with `memory_limit_bytes = 0`: the density is used once, so the integrals are not stored | 4 |
| D9 | Point sets | `CHELPG`: grid from `min − 2.8 Å` in steps of 0.3 Å, a point kept when it is outside every exclusion sphere and within 2.8 Å of some atom, the rule of Breneman's program (E5). `MerzKollman`: spheres of 1.4, 1.6, 1.8 and 2.0 radii with about one point per Å² on the published circles of latitude, points inside another atom's sphere of the same scale dropped (changed 2026-12-22, coordinator, from Lebedev points and "no new sphere generator": the restraint of RESP is weighed against the sum over the points, so the method is defined with them. On acetic acid the published points give the published charges to 4e-6; Lebedev points at 1, 2, 4 and 6 per Å² are 0.045, 0.111, 0.122 and 0.148 off, and 0.024, 0.029, 0.014 and 0.012 with area weights). Radii: the methods' own where they exist (H, C, N, O for CHELPG; H to Cl for Merz–Kollman). Any other element, Zn and Cu among them, throws naming it (ruled, 2026-12-22: no default); the caller may give `radii = :bondi` (`Units`' Bondi and Mantina table, which has Cu 1.40 and Zn 1.39 Å but not Fe) or a vector | 4 |
| D10 | The fit | Normal equations solved in Float64, with a Lagrange multiplier for the total charge and direct substitution for the other constraints: each group of equal charges is one unknown, a fixed charge is a known number (changed 2026-12-22, coordinator). Reasons: the minimizer is the same and equal charges are exactly equal; contradictions are found exactly and redundant constraints leave the system regular; the reduced system is the one whose condition number D11 reports. RESP adds `a/√(q² + b²)` to the diagonal and iterates to 1e-8; not converged is a `NumericalError`. Two-stage RESP is two calls: the second takes the first's charges as `fixed`, no guess of chemical equivalence from bonds | 4 |
| D11 | What the fit returns | `ESPFit`: charges, number of points, root-mean-square error absolute and relative, and the condition number of the reduced system. A metal inside a cluster has no nearby point and its charge is poorly determined; the caller must be able to see it | 4 |
| D12 | Existing ESP code | `OracleDDAPC` evaluates the potential with its own `_electronic_potential` and sums its own normal equations in `_ddapc_system`. It takes `potential!` and Task 4's accumulation kernel, keeping its own points, radii and `1e-8` on the diagonal; both old loops are deleted, if the `populations` cell does not get slower. `_hermite_density` stays: the Blöchl fit needs the Fourier transform of the density, not its potential, so it shares no kernel with the ESP fit | 5 |

**Stops.** (1) A timed cell at or below 1. (2) A new dependency. (3) A residual beyond its tolerance against E3 or E5. (4) A StrictMode finding only an exemption would clear. (5) A finite difference in `src`. (6) The two sources of the C6 table disagree.

## Global Constraints

- **Speed.** Every timed cell above 1x against the oracle on the Linux timing host, clock locked through `~/bin/pureblas-cpufreq`, 1 and 4 threads, median of per-call times, raw samples kept, one warm process per thread count, 7 rounds, the oracle arm from the cache. `--check-bounds=auto` when timing. The oracle has no CHELPG or RESP: those times are reported alone.
- **Oracle.** No task runs or builds it; the coordinator does, once, after the user approves. Its own source at 8871d5f1 may be read; never rustxc or Libxc source. The GPL program `dftd3` and the LGPL library `s-dftd3` are not opened, nor is `parameters.toml` of `tad-dftd3`, which is a copy of the latter's file.
- **Tests.** Seconds each. Heavier items `tags = [:checks]` and off `test/enabled.toml`. Filtered runs through `xcjob` with `--check-bounds=yes`; one full per-push suite before the step gate. **Per-push items of the whole step, at most 30 s of CI time together:**

| Item | Budget (s) | Compared with |
|---|---|---|
| `"d3: published energies"`, `"d3: parameters"`, `"d3 gradient: published"` | 2, 1, 3 | no SCF |
| `"dispersion: evaluator"` (Hartree–Fock) | 6 | `"population: oracle ddapc"`, one water SCF: below 12.6 |
| `"dispersion: input"` (energy of H2, Hartree–Fock) | 5 | as above |
| `"esp: chelpg water"` | 6 | as above |
| `"esp: constraints"` (synthetic potentials) | 2 | no SCF |

  The budgets are estimates; the CI log prints the 20 slowest items only (run 51057147117: 54 down to 12.58 s), so an item that appears there is over budget and is cut or moved to `:checks`.
- **Molecules.** Energy and gradient tests include one molecule without any element of symmetry.
- **StrictMode.** `(:typestable, :noboxing)` everywhere, `:noalloc` only on `!` names, zero `@strict_exempt`. The scan is the judge: every new `src` function runs in `test/strict/workload.jl` in Float64 and Float32 before each push. A StrictModeTest `test_signatures` or `@test_noalloc` proof is written only where a finding looks false or the scan cannot judge, and the item says which. Floats in `@msg` are written `$(Float64(x))`.
- **Derivatives.** Finite differences in tests only, by `FDHessian.fd_reference` with its bound.
- **Memory.** D3: 230 kB of constants, a few arrays of length `natom`. ESP: `3 × npoints` and `nworkers` scratch blocks; the points of water are 3,953.
- **Code.** Generic indexing, no fast-math, no `@inbounds` without a measured gain, no loosened tolerance, no Python of any kind, no host names or local paths in tracked files. Run options are runtime values. Errors start with `dispersion:` (new, added to the AGENTS.md line) or `scf:`, built with `@msg`.
- **Commits.** Author `el-oso <15278831+el-oso@users.noreply.github.com>`; body ends `Refs #6.` then the `Assisted-by:` trailer. Each reviewed task is pushed to `main`; mutation entries run and do not block.

## Review Focus

1. **Units and the factor 4/3.** The coordination-number radii are Pyykkö's times 4/3, in bohr. With unscaled radii every bonded pair still gives a finite, plausible energy; the oracle has this defect. Task 1, `"d3: coordination numbers"`.
2. **An element with one reference, and a coordination number far outside the references.** Finite weights, no 0/0 (D2). Task 1, `"d3: metals in a cage"`.
3. **Dispersion counted once.** Energy, gradient, Hessian, evaluator, input and restart each add it exactly once; `SCFResult.energy` never holds it. Task 3.
4. **A double hybrid** has `s6 < 1`. Task 1.
5. **Constraints that contradict each other** (two fixed charges in one equality group, all atoms fixed to a wrong sum): an error, not a least-squares compromise. Task 4.

## File structure

```
QuantumEngine/
  gen/d3_table.jl                    writes and checks src/dispersion/d3_table.jl             ~100 lines
  src/dispersion/Dispersion.jl       module, exports, policy                                  ~40
  src/dispersion/d3_table.jl         generated: 237 coordination numbers, 28,203 values; NOTICE beside it
  src/dispersion/parameters.jl       D3BJ, d3_parameters, radii, sqrt(Q)                      ~90
  src/dispersion/d3.jl               workspace, energy, gradient, Hessian                     ~230
  src/scf/esp.jl                     CHELPG, MerzKollman, esp_charges, ESPFit                 ~260
  test/dispersion_{data,energy,gradient,input}_tests.jl, test/scf_esp_tests.jl
  test/reference/d3/values.toml      E3 with sources, versions and licenses
  docs/src/dispersion.md             equations, data source, tables; docs/src/scf.md for ESP
```

About 620 lines of source and 450 of tests (estimates). Modified: `src/QuantumEngine.jl`, `src/gradients/{result,evaluator}.jl`, `src/scf/{SCF,input,results,population}.jl`, `src/geometry/input.jl`, `src/correlation/mp2_gradient.jl`, `src/vibrations/{scf,input}.jl`, `test/{layers_tests,trim_tests,enabled.toml,strict/workload}`, `test/mutation/mutations.toml`, `docs/src/{api,parity,index}.md`, AGENTS.md (module list, prefix).

---

### Task 0: Record, data file, harness and cells

- [x] **Step 1 (now): the record** from E1 in `docs/src/{dispersion,parity}.md`, each item with file and line. Commit `Record the oracle's dispersion code`.
- [x] **Step 2 (after Q1): the table.** `gen/d3_table.jl` takes the downloaded files of E2 by path and checks their SHA-256. Values: `reference-c6.pt`, a zip archive whose entry `archive/data/0` is a plain array of 104 × 104 × 7 × 7 little-endian Float64; the generator unpacks it with `unzip -p` and reads it with `read!`. Coordination numbers, raw `⟨r⁴⟩/⟨r²⟩` and radii: number tables in the text of three files. Each of these checks stops it: 237 references; symmetry; equality with SCINE for all 56,169 entries with Z ≤ 86 (`==` on the printed digits); `sqrt(½ √Z ⟨r⁴⟩/⟨r²⟩)` and `4/3 r` against SCINE's numbers to 3e-7. `NOTICE` holds both license texts and states the origin plainly: the numbers are those of Grimme's D3 program, which is distributed under the GPL; SCINE's header says that its parameters were taken from that program; `tad-dftd3` publishes the same numbers under Apache-2.0 and does not state where its array came from. The downloads are not committed. An item `"d3: generator"` (`:checks`, skipped without the files) compares the output byte for byte. Commit `Add the D3 reference data`.
- [x] **Step 3 (now): harness and gate code.** (Written; the Rust part is not compiled before the oracle run is approved.) Kernels `d3_energy` (`calculate_dispersion_energy`) and `d3_gradient` (`calculate_dispersion_grad`) in `bench/oracle_harness/src/main.rs`, functional `pbe`, no SCF, output of the value; the cell list in `bench/oracle_gate.jl`. QE's arms follow with Task 2, workspace construction inside the timed call because the oracle builds its arrays per call.
- [x] **Step 4 (coordinator, one run, after the user approves): O6b-10b**, below.

Task 0: complete (2026-12-23, CI run 51203216682 at `9dc3371e2`): `b6a80d741` the record, `ab1b0739c` harness and cells, `289b82015` the table and its generator, `daf4976bb` the oracle run.

### Task 1: D3(BJ) data and energy

**Interfaces.** `struct D3BJ{T}; s6; s8; a1; a2; end`; `d3_parameters(word::Symbol, T = Float64) -> D3BJ{T}`; `D3Workspace{T}(mol)`; `dispersion_energy!(ws, d3, mol)` and the allocating `dispersion_energy(d3, mol) -> T`.

    CN_A = Σ_{B≠A} 1/(1 + exp(−16 (R^cov_AB/r_AB − 1)))         R^cov = 4/3 (r_A + r_B)
    C6_AB = Σ_ij w_i^A w_j^B C6_ij                               w normalized Gaussians, factor 4
    C8_AB = 3 C6_AB √Q_A √Q_B,   R0_AB = √(C8/C6),   f = a1 R0 + a2
    E = −Σ_{A<B} [ s6 C6/(r⁶ + f⁶) + s8 C8/(r⁸ + f⁸) ]

- [x] **Step 1: Failing tests.** `"d3: table"` (237 references; H–H, C–C, Cu–Cu, Zn–Zn values as in E2; symmetric access). `"d3: coordination numbers"` (SiH₄, PbH₄–BiH₃ and MB16_43_01 against `samples.py`, every atom, 1e-8; an unscaled radius fails by more than 0.1). `"d3: c6"` (the same three, every pair, relative 1e-8). `"d3: published energies"` (E3: the dimer and both monomers with PBE and B3LYP at 1e-8, the printed digits; CO₂ with TPSS at 1e-8; SiH₄, PbH₄–BiH₃ and MB16_43_01 with TPSS0, printed to 15 digits, total and per atom at 1e-9, half of each pair to each atom). `"d3: larger systems"` (`:checks`; the 148-atom PBE0 case at its source's 1e-7; C₆H₅I–CH₃SH at 1e-9). `"d3: metals in a cage"` (`:checks`; La₃N@C₈₀ with `D3BJ(1, 2.4, 0.63, 5.0)`, per atom at the source's own tolerance, relative 1e-6). `"d3: parameters"` (E4 literally; `lda`, `rpa` and an unknown word throw). `"d3: limits"` (with `:b2plyp`, whose `s6` is not 1: two atoms at 200 bohr against `−s6 C6/r⁶ − s8 C8/r⁸`, relative `max(f⁶/r⁶, 64 eps)`; the energy is linear in `s6` and in `s8`; one atom gives 0; ghost atoms; Z = 87 throws). `"d3: float32 and axes"`.
- [x] **Step 2: Implement; strict workload.** Commit `Add the D3(BJ) dispersion energy`.

Task 1: complete (2026-12-23, CI run 51203216682 at `9dc3371e2`): `289b82015`. Published energies within 1e-10, `s-dftd3` within 1.6e-14 Ha. The weights use `exp`: the exponents reach −373 for La₃N@C₈₀, below the domain of `fast_exp`.
- `mpw2plyp` added 2026-12-23 (`62ab9b205`, CI run 51208046805) from Table S3 of the supporting information of Goerigk et al. 2017; the other functionals of our table that Table S3 lists equal it.

### Task 2: Gradient and Hessian

**Interfaces.** `dispersion_gradient!(G, ws, d3, mol) -> E`, adding to `G` (`3 × natom`), allocation-free; `dispersion_hessian!(H, ws, d3, mol)`, adding to `H` (`3N × 3N`; the workspace argument added 2026-12-22: a name with `!` allocates nothing).

- [x] **Step 1: Failing tests.** `"d3 gradient: published"` (E3: PBE dimer and monomers, every component, 1e-9). `"d3 gradient: fd"` (distorted formamide, no symmetry, every coordinate, `fd_reference` bound; `:checks` for the B2PLYP and Hartree–Fock parameters). `"d3 gradient: coordination term load-bearing"` (without the `∂CN` sweep the same item fails by more than its bound). `"d3 gradient: sum rules"` (net force and torque within `64 eps` times the summed magnitudes). `"d3 hessian: fd"` (central differences of the gradient, same bound; symmetric; translations are null vectors).
- [x] **Step 2: Implement; strict workload; time** `d3_energy` and `d3_gradient`. Commit `Add the D3(BJ) gradient and Hessian`.

Task 2: complete (2026-12-23, CI run 51203216682 at `9dc3371e2`): `289b82015`, `258e8349c`. The gradient of `s-dftd3` within 1.7e-15. The first timing had `d3_gradient` of tetraglycine at 4 threads at 0.85; contracting the `C6` table once per atom and element, keeping the slope of the coordination term of each pair, and making the Hessian's buffers on request only gave 1.31. All eight cells are above 1 (`docs/src/dispersion.md`, "Speed").

### Task 3: Total energy, evaluator and input

**Coming form (step 17 Task 1, after this task is on `main`):** `g(path; kw...)` calls a new method `g(inp::InputFile, path; echo = false, kw...)`, which holds the body; this concerns `gradient_from_input`, `optimize_from_input` and `neb_from_input`.

**Interfaces.** `GRADIENT_COMPONENTS` gains `:dispersion`. `gradient(…; dispersion = false)` and `Evaluator(…; dispersion = false)` take `true` (the functional's parameters), `false` or a `D3BJ`; the evaluator returns energies and gradients that include it. `SCFSummary` gains `dispersion_energy`, included in its `energy`; `SCFResult` is unchanged. The oracle's line `  Disp Energy:` is printed in its format, the SCF energy line stays the SCF energy.

- [x] **Step 1: Failing tests.** `"dispersion: evaluator"` (water Hartree–Fock/STO-3G: evaluator with minus evaluator without equals `dispersion_energy` and its gradient, within the rounding of the sums; `:checks`: changed 2026-12-22, coordinator, the per-push job has no room). `"dispersion: total gradient fd"` (`:checks`; a distorted water dimer, PBE, three coordinates). `"dispersion: component"` (`:checks`; components add to the total; a typed Kohn–Sham method and an input word give the same parameters). `"dispersion: refused"` (`:checks`; LDA, MP2 and coupled-cluster inputs name the missing parameters before the SCF runs; `d3`, `d2`, `vv10` throw). `"dispersion: input"` (`:checks`, same reason: the energy of H2 from an input file and its report line; `:checks`: gradient, optimization and frequency jobs, written files read back). The existing items that expect the old throw are changed. `"dispersion: hessian job"` (`:checks`; the frequency job's Hessian with minus without equals `dispersion_hessian!`).
- [x] **Step 2: Implement.** Commit `Include dispersion in energies and gradients`.

Task 3: complete (2026-12-23, CI run 51203216682 at `9dc3371e2`): `0f883fc0e`, `ec1799c27`. The energy of the SCF and of a `.sum` report stays without dispersion, and the report names it on a line of its own. An excited-state job with dispersion is refused. The trim check of both input functions and of the double-hybrid evaluator passes with a repaired `Base.throw_eachindex_mismatch_indices`, without which 60 calls of the package fail on Julia 1.13.5.

### Task 4: ESP charges

**Interfaces.** `CHELPG(; spacing, margin, radii)`, `MerzKollman(; density, scales, radii)`, lengths in Å as the methods state them; `esp_points(kind, mol) -> Matrix{T}` (bohr); `esp_charges(kind, r::SCFResult, bs, mol; restraint = nothing, equal = Vector{Int}[], fixed = Pair{Int, Float64}[], nworkers = 1) -> ESPFit{T}`, `restraint = (a, b, hydrogens::Bool)`, with a method on a `3 × npoints` matrix in the place of `kind`. The per-point accumulation into the normal equations is one kernel of plain arguments, `_esp_accumulate!(K, b, w, point, v, centers)`, under a loop, ready for step 16; Task 5 gives it to `OracleDDAPC`.

The Hamiltonian's external point charges are not part of the molecule's potential and are left out; the docstring says so.

- [x] **Step 1: Failing tests.** `"esp: chelpg grid"` (`:checks`; water of E5: 8,280 grid cells and 3,953 selected points, exact). `"esp: chelpg water"` (per push; the same counts, then E5: RHF/STO-3G, O −0.6182, H 0.3091, tolerance 2e-4: the printed hydrogens differ by 1e-4). `"esp: recovers point charges"` (the potential of known charges at the same points returns them, class (b) from the condition number; with a restraint it does not). `"esp: resp acetic acid"` (`:checks`; E5: RHF/6-31G*, both stages, the source's 5e-4). The points are those of the reference (D9 as changed 2026-12-22). `"esp: constraints"` (per push; total charge, equality and fixed groups on the potential of given charges; Review Focus 5: both kinds of contradiction throw and name the atoms). `"esp: multipliers"` (added 2026-12-22, coordinator; one molecule with a group and a fixed charge: the same charges as the bordered system with a multiplier for every constraint, built in the test). `"esp: unrestricted"` (OH: the total density). `"esp: radii"` (Zn and Cu without radii throw and name `:bondi`; with it the fit runs on a Zn(OH)₂ density; `:checks`). `"esp: float32 and axes"`.
- [x] **Step 1b: `"esp: rigid motion"`** (`:checks`; distorted H₃O⁺, STO-3G, the SCF run at each orientation), three parts, each able to fail:
  - *Exact cases.* Translation by any vector, and the rotation that sends x to y, y to z and z to x, which maps the cubic grid's corner onto itself (CHELPG only: the circles of `MerzKollman` have the z axis as their pole, changed 2026-12-22): the same charges to `64 κ eps` times the largest charge, plus the SCF's own convergence error (measured by a second run at a tighter threshold), `κ` the condition number of the fit.
  - *Points that turn with the molecule*: an arbitrary rotation with the rotated points given as a matrix, same bound. This tests potential and fit together.
  - *A fixed grid under an arbitrary rotation.* With `J` the `1/r` matrix at the new points, `V` the potential there, `q` the old and `q′` the new charges: `q′ − q = C Jᵀ (V − J q)`, `C` the inverse of the normal matrix on the space of charges that sum to zero. By the Cauchy–Schwarz inequality `|q′_a − q_a| ≤ √C_aa ‖V − J q‖₂`. The test forms the right side from `J`, `V` and `q` by a separate dense route. A fit that does not reach the minimum, or grid points left unrotated with respect to the atoms, breaks it. The measured change is written into the docs.
- [x] **Step 2: Implement; strict workload; time** CHELPG on water and benzene/6-31G at 1 and 4 threads, reported beside the SCF time. Commit `Add charges fitted to the electrostatic potential`.

Task 4: complete (2026-12-23, CI run 51203216682 at `9dc3371e2`): `e0f9bd639`. CHELPG on water has the published 8280 cells and 3953 points. At one thread CHELPG takes 58 ms on water and 2.9 s on benzene beside SCF runs of 3.9 ms and 1.1 s, Merz–Kollman 4.4 and 222 ms (`docs/src/scf.md`, "Charges fitted to the electrostatic potential").

### Task 5: Close step 04 Task 13b

- [x] **Step 1: Check what is there** against the task's text. In place: the fit, its CP2K reference, `NumericalError` on a failed fit, the strict workload in both precisions, two per-push items. Missing: `Bloechl` in `trim_tests.jl` (only `OracleDDAPC` is there) and a mutation entry (the weight `(G² − G_c²)²` without its square). Add both.
- [x] **Step 2 (after Task 4): one ESP kernel (D12).** `"population: oracle ddapc"` must keep its tolerance of 5e-7. Re-time `populations` (water, benzene) against the stored cells. Commit `Fit the DDAPC charges with the shared kernel`.
- [x] **Step 3:** Correct the row "06b" of `docs/src/index.md` and mark 13b complete in the step 04 plan.

Task 5: complete (2026-12-23, CI run 51203216682 at `9dc3371e2`): `e0f9bd639`. `populations` with the shared kernel: 19.7 and 19.8 times the oracle's speed on water, 23.1 and 23.8 on benzene (1 and 4 threads), before it 19.5, 19.7, 20.6 and 21.2.

### Task 6: Speed table and step gate

Task 6: complete (2026-12-23). CI run 51217625554 is green at `4e8ebb205`, which contains the last source commit of this step, `bc89256df`; Documentation run 51219200371 is green at `67550061b`, which contains it too (in the run at `4e8ebb205` only the download of a PureMLIP checkpoint failed, HTTP 504); runic clean. Eight D3 cells and the four of `populations` are above 1, the smallest `d3_gradient` of tetraglycine at 4 threads, 1.31. No finite-difference step in the new source. The review against the specs and this plan found no wrong formula and no loosened tolerance; its ten findings are corrected in `bc89256df`. Mutation run (2026-12-23, control passed): the 13 entries of this step are killed by the items they name. In the first run `esp-known-charge-not-substituted` survived, because `"esp: constraints"` fixed the oxygen of water, whose potential shifts the equations of both hydrogens alike; it fixes a hydrogen since `37cb80e93`, and the entry is killed.

- [x] **Step 1:** Cells not timed since their code last changed; tables in `docs/src/{dispersion,scf}.md`, raw samples in `bench/results/`. A cell at or below 1 is decomposed: coordination numbers, weights, pair loop, chain.
- [x] **Step 2:** One full per-push suite; CI, Documentation and runic green on a commit that holds the last source commit, run id recorded; no finite-difference step in the new source; mutation run once. Commit `Complete QuantumEngine step 06b`; one review against the specs and this plan.
- [x] **Step 3:** Report residuals, amendments and `parity.md` rows; hand over to 10b (`Evaluator`'s dispersion for double hybrids) and to step 14 (`dispersion_energy` on a layer).

## Questions for the user

- **Q1 (asked). The source of the D3 table.** You decided to transcribe the published tables. The papers and their supplements are behind a paywall, and the authors' own program is under the GPL. The Grimme group has published the same numbers in a second program, `tad-dftd3`, under the Apache-2.0 license, which allows use here if its notice is kept. Is that acceptable as the source, for the elements up to radon, with ETH Zurich's SCINE library as the second check? Recommended: yes. Otherwise the supplement of the 2010 paper is needed from you, and Tasks 1 to 3 wait.
- **Q2 (asked). Reference cases.** Is it acceptable that the published benzene dimer and an energy of a Zn or Cu cluster are replaced by the cases of E3 (amendment 3)?
- **Q3 (asked). Rotation.** Is it acceptable that CHELPG charges depend slightly on the orientation of the molecule, as the published method has it (amendment 5)?

Ruled from the standing rules (2026-12-22): no default radius for Zn and Cu; amendments 6 and 7 and D4 stand.

Papers that would replace a secondary source and block no task: Grimme et al. 2010, doi:10.1063/1.3382344 (with supplement); Grimme, Ehrlich, Goerigk 2011, doi:10.1002/jcc.21759; Goerigk, Grimme 2011, doi:10.1039/c0cp02984j; Kozuch, Martin 2011, doi:10.1039/c1cp22592h; Breneman, Wiberg 1990, doi:10.1002/jcc.540110311; Bayly et al. 1993, doi:10.1021/j100142a004; Singh, Kollman 1984, doi:10.1002/jcc.540050204.

## O6b-10b: the combined oracle request for steps 06b and 10b

No capture is needed. Cells, 1 and 4 threads, both builds:

| Kernel | Cases | Estimate |
|---|---|---|
| `d3_energy`, `d3_gradient` | benzene (12 atoms), tetraglycine (31 atoms), `pbe` | 66 and 465 pairs: far below 1 ms per call, no SCF; about 1 minute for all processes |
| `opt_total` | H2 (`h2_140`)/6-31G, `b2plyp`, grid level 1 (10b) | the stored Hartree–Fock-plus-MP2 one takes 0.12 s; the grid makes it at most a few seconds; at most 2 minutes for all four |

**About 3 minutes; job limit 20 minutes.** Everything else is stored: `populations` (water, benzene), and `g_mp2` and `mp2_density` (H2, water/STO-3G) for 10b.

## Evidence

**E1. The oracle at 8871d5f1** (`src/dispersion/` is the code spec 14 describes). Defects: `d3.rs:25` counts neighbors with `1/(1 + exp(16(r/R − 1)))` instead of `1/(1 + exp(−16(R/r − 1)))`; `parameters.rs:34` uses radii without the factor 4/3 (C 1.32 bohr where D3 has 1.89), so bonded atoms count as a fraction of a neighbor; `parameters.rs:6` holds 18 pair values, not the published ones; `d3.rs:100` returns `C6 = 10` for every other pair; `parameters.rs:70` puts invented numbers where `√Q` belongs (C 1.6, published 3.10); `parameters.rs:63` gives B3LYP `s8 = 1.7030`, the zero-damping value, and `a2 = 4.4859` (published 1.9889, 4.4211), SCAN invented values and unknown functionals `s8 = 0, a1 = 0.4, a2 = 3`. `runners/context.rs:51`: energy printed, not added; B3LYP's parameters for any method but four. `optimizer.rs:139`: energy and gradient added with PBE's, whatever the functional. No oracle value is a reference. There is no CHELPG or RESP code; `population.rs` has the DDAPC fit that `OracleDDAPC` ports.

**E2. The data, opened 2026-12-22.** *Source:* `github.com/dftd3/tad-dftd3` at d74ed354, Apache-2.0: `reference.py` (coordination numbers), `reference-c6.pt` (104 × 104 × 7 × 7 Float64, SHA-256 `81cf0f16…493de5f`), `data/r4r2.py`; radii in `github.com/tad-mctc/tad-mctc` at 58aae4a2, Apache-2.0, `data/radii.py`. *Check:* `github.com/qcscine/utilities` at 0919d27f, BSD-3-Clause, `src/Utils/Utils/Dftd3/Dftd3ReferencePairs.h` (SHA-256 `74ee39c9…6ea2bc2`) and `Dftd3Parameters.h` (`f891f777…b9959f`), whose line 146 says the parameters "have been taken from Grimme's D3 implementation": 94 × 94 × 25 slots, 64,516 filled, radii and `√Q` in bohr. Compared for this plan with text tools: all 56,169 entries with both Z ≤ 86 have the same coordination numbers and the same C6 to every printed digit; for Z = 87 to 94 the first has other references and values. `√Q` agrees to 2.2e-7. No missing mirror entry, no asymmetry. Cu: references 0, 0.9576; Cu–Cu 337.1808, 238.1207, 174.9969. Zn: 0, 1.9419; Zn–Zn 340.5213, 223.6622, 153.4528.

**E3. Reference energies, opened 2026-12-22**, and the equations of Task 1 evaluated on SCINE's copy of the data for this plan:

| System, parameters | Source | Published (Ha) | Equations and data here |
|---|---|---|---|
| ethene–ethyne, PBE / B3LYP | QCEngine at 7e8427d0, BSD-3, `test_dftd3_mp2d.py`, values of `dftd3` | −0.00475937 / −0.00784595 | −0.0047593665 / −0.0078459505 |
| ethene | same | −0.00235265 / −0.00394347 | −0.0023526498 / −0.0039434718 |
| ethyne | same | −0.00131239 / −0.00226683 | −0.0013123900 / −0.0022668302 |
| linear CO₂ at 1 Å, TPSS | SCINE `Dftd3Test.cpp`, "Grimme's implementation" | −0.00116406 | −0.0011640574 |
| C₁₂₀H₂₈, PBE0 | same | −0.39503998 | −0.3950400099 |
| SiH₄, TPSS0 | tad-dftd3 `test/test_disp/samples.py`, sums of the per-atom two-body energies | −0.0023846137 | −0.0023846138 |
| PbH₄–BiH₃, TPSS0 | same | −0.0068857687 | −0.0068857687 |
| MB16_43_01 (Na, Al, B, N, O, F, Cl, H), TPSS0 | same | −0.0250115191 | −0.0250115191 |
| C₆H₅I–CH₃SH, TPSS0 | same | −0.0263665231 | −0.0263665236 |
| La₃N@C₈₀, GFN1-xTB's parameters | same, with `test_special.py` | −0.1551003502 | −0.1551003649 |

The first file also has the PBE and B3LYP gradients to 14 digits; the fifth row's source gives six gradient components; `samples.py` has coordination numbers and C6 matrices of SiH₄, PbH₄–BiH₃ and MB16_43_01, geometries in bohr in tad-mctc's `data/structures`. TPSS0: `(1, 1.2576, 0.3768, 4.5865)`; GFN1-xTB: `(1, 2.4, 0.63, 5.0)`. The source tests La₃N@C₈₀ with a relative tolerance of 1e-6. Not covered by a published energy: `s6 ≠ 1`, which `"d3: limits"` tests.

**E4. Parameters** `(s6, s8, a1, a2)`, from `qcengine/programs/empirical_dispersion_resources.py` of QCEngine at 7e8427d0 (BSD-3-Clause), which names the papers: `hf` (1, 0.9171, 0.3385, 2.8830), `pbe` (1, 0.7875, 0.4289, 4.4407), `pbe0` (1, 1.2177, 0.4145, 4.8593), `blyp` (1, 2.6996, 0.4298, 4.2359), `b3lyp` (1, 1.9889, 0.3981, 4.4211), `tpss` (1, 1.9435, 0.4535, 4.4752): doi:10.1002/jcc.21759. `b2plyp` (0.64, 0.9147, 0.3065, 5.0570): doi:10.1039/c0cp02984j. `dsd_pbep86` (0.418, 0, 0, 5.65): doi:10.1039/c1cp22592h, page 20106, read by the writer of PureXC's specification of the functional and not a second time by its reviewer. `mpw2plyp`: QCEngine has (1.0, 0.6223, 0.4105, 5.0136) with doi:10.1039/c7cp04913g, but 0.66 for the zero-damping `s6` of the same functional and paper; the other list seen has 0.66 for both. **Superseded 2026-12-23:** Table S3 of the paper's supporting information has `s6` 0.66, and `s8` 0.6223, `a1` 0.4105, `a2` 5.0136 as listed here. The list in `tad-dftd3` (`parameters.toml`) was opened while this plan was written and is not a source: it is copied from the LGPL library `s-dftd3`.

**E5. ESP references, opened 2026-12-22.** *CHELPG:* Breneman's own program and manual in the CCL archive (`server.ccl.net/cca/software/SOURCES/FORTRAN/chelpg/`, `chelpg.man`, `chelpgunix.f`; no license is stated, so the rule is described and no code is copied). Water, 0.956 Å, 104.5°, RHF/STO-3G, radii O 1.7, H 1.45, 2.8 and 0.3 Å: 8,280 points considered, 3,953 selected, O −0.6182, H 0.3091 and 0.3092. The rule of D9 evaluated for this plan gives exactly 8,280 and 3,953 (the program multiplies the three interval counts but loops over one more point each). Short radii C 1.5, N 1.7, O 1.7, H 1.45; long 2.0, 2.0, 2.0, 1.5. *RESP:* `github.com/cdsgroup/resp` at e0da367e, BSD-3-Clause: `espfit.py` states Bayly's equations 10 and 12–14; `test_resp.py` has acetic acid at RHF/6-31G* with charges of both stages from R.E.D. III.5 and GAMESS, `a` 0.0005 then 0.001, `b` 0.1, hydrogens unrestrained, tolerance 5e-4. Its radii (from GAMESS) are H 1.20, C 1.50, N 1.50, O 1.40, and so on to Cl 1.70 Å. QE's `6-31g_star` has the Cartesian d functions the reference uses.

**E6. QE code reused.** `Integrals.potential!(v, bs, P, points, ws)` returns `Σ P_μν ⟨μ|1/|r − s||ν⟩`, positive, so the potential is the nuclear sum minus `v`. `Units` has the Bondi and Mantina radii; step 08's `FDHessian`; `SCF.population.jl` has the constrained solve of the Blöchl fit as a model. `Evaluator` is what `Geometry`, `Vibrations` and `Dynamics` call, so Task 3 reaches all their jobs through it.
