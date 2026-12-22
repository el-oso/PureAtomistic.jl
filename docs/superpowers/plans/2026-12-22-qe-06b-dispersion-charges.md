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
2. **Source of the D3 data (Q1).** The specs say "transcribed from the papers' supplementary material". None of the papers is openly readable. A complete transcription under the BSD-3-Clause license is, and a second one under Apache-2.0 agrees with it (E2). The plan takes the first and checks it against the second.
3. **Reference energies.** No openly readable benzene-dimer value with its geometry was found, nor any D3(BJ) energy of a Zn or Cu cluster. In their place: the ethene–ethyne dimer and its monomers with PBE and B3LYP (energies and gradients), a 148-atom hydrocarbon with PBE0, iodobenzene–methanethiol, and La₃N@C₈₀ as the system with metals (E3). The Zn and Cu entries of the table are checked value by value.
4. `D3BJ` lives in `Dispersion`, not in step 14's `Embedding`, because `Gradients` calls it and `Embedding` sits above `Gradients`. `Input` exports an enumeration value of the same name, so other modules write `Dispersion.D3BJ`.
5. **CHELPG charges change when the molecule rotates**, because the cubic grid keeps its axes; the spec asks for invariance under rigid motion. Translation is exact. The change under rotation is measured and documented, not hidden by a rotation into a standard orientation.
6. The dispersion Hessian is added: a frequency job at a dispersion-corrected minimum without it has the wrong Hessian.
7. `dispersion true` means D3(BJ) with the parameters of the functional in use. The oracle takes B3LYP's for an unknown method in the energy and PBE's always in the optimizer (E1).

## Task order and parallelism

| Task | Needs | Can start | Runs in parallel with |
|---|---|---|---|
| 0 record, data file, harness, cells | data: Q1; Step 4: user's approval (O6b-10b) | Steps 1 and 3 **now** | 4, 5 |
| 1 D3 data and energy | 0 Step 2 | after Q1 | 4, 5 |
| 2 D3 gradient and Hessian | 1 | after 1 | 4, 5 |
| 3 total energy, evaluator, input | 2 | after 2 | 4, 5 |
| 4 ESP charges | — | **now** | all |
| 5 close step 04 Task 13b | — | **now** | all |
| 6 speed table and step gate | all | last | — |

Beside other steps: 0, 1, 2, 4 and 5 touch no file that steps 08 to 14 change. Task 3 edits `gradients/evaluator.jl`, `geometry/input.jl` and `scf/input.jl`, which 10b Task 3 and step 14 also edit: it lands before them. Step 14's ONIOM layers call `dispersion_energy` and need nothing else.

Progress measure (PLAN.md): 7 tasks. Tasks 0–3 and 6 count with step 14, Task 4 with step 13, Task 5 is step 04's Task 13b and counts there.

## Decisions

| # | Question | Decision | Tasks |
|---|---|---|---|
| D1 | Form of the C6 table | The 94 elements have 254 reference atoms in all, each with one coordination number whatever its partner is, and the table is symmetric (checked over all 64,516 entries, E2). Stored: 254 coordination numbers and the 32,385 values of one triangle, 260 kB, a text file in `src/dispersion/data/` read at precompile time into constants (`include_dependency`). A trimmed program then needs no file | 0, 1 |
| D2 | Weights | `L_ij = exp(−4[(CN_A − CN_i)² + (CN_B − CN_j)²])` is a product, so each atom's normalized weights are formed once and a pair needs at most 25 multiplications and no exponential. The smallest squared distance is subtracted in the exponent before normalizing; the ratio is the same and an atom far from every reference cannot give 0/0, also in Float32 | 1 |
| D3 | Which elements | Z = 1 to 94, the values of 2010. For Z ≥ 87 the Apache-2.0 set has other, newer numbers (E2); they are not mixed in. Z > 94 throws `dispersion:` naming the element. Ghost atoms contribute nothing | 0, 1 |
| D4 | Three-body term, zero damping | Not built: spec 14 asks for neither, D3(BJ) of the 2011 paper is the two-body energy, and the reference values of E3 are two-body. The words `d2`, `d3`, `b97x-d`, `vv10` of `vdw_kernel` keep throwing `NotImplemented`; `d3bj` is the same as `dispersion true` | 1, 3 |
| D5 | Cutoffs | None. The sums run over all pairs, so the energy is smooth. 100 atoms are 4,950 pairs | 1 |
| D6 | Derivatives | Pair energy and coordination number as functions of the distance, and the weights as functions of the coordination number, are PureTaylor numbers of one variable; the chain through `∂E/∂CN` is one backward sweep. The gradient function is generic in the number type; the Hessian is the same code on Taylor positions, one direction per coordinate | 2 |
| D7 | Parameters | Table of E4: `hf`, `pbe`, `pbe0`, `blyp`, `b3lyp`, `tpss`, `b2plyp`, `mpw2plyp`, `dsd_pbep86`. For DSD-PBEP86 the set must be that of 2011 (`s6 = 0.418`, `a2 = 5.65`), which belongs to PureXC's parameter set B; the more common 2013 values belong to a refitted functional. `lda`, `rpa`, MP2 and coupled cluster have none and throw. A user may pass a `D3BJ` | 1 |
| D8 | ESP at the points | `PotentialWorkspace` and `potential!` of step 11 with `memory_limit_bytes = 0`: the density is used once, so the integrals are not stored | 4 |
| D9 | Point sets | `CHELPG`: grid from `min − 2.8 Å` in steps of 0.3 Å, a point kept when it is outside every exclusion sphere and within 2.8 Å of some atom, the rule of Breneman's program (E5). `MerzKollman`: rows of points of equal latitude on spheres of 1.4, 1.6, 1.8 and 2.0 radii, about one per Å². Radii: the methods' own where they exist (H, C, N, O for CHELPG; H to Cl for Merz–Kollman); for any other element the caller gives `radii = :bondi` (`Units`' Bondi and Mantina table, which has Cu 1.40 and Zn 1.39 Å but not Fe) or a vector; otherwise an error names the element (Q2) | 4 |
| D10 | The fit | Normal equations with Lagrange multipliers for the total charge, equal charges and fixed charges, solved in Float64. RESP adds `a/√(q² + b²)` to the diagonal and iterates to 1e-8; not converged is a `NumericalError`. Two-stage RESP is two calls: the second takes the first's charges as `fixed`, no guess of chemical equivalence from bonds | 4 |
| D11 | What the fit returns | `ESPFit`: charges, number of points, root-mean-square error absolute and relative, and the condition number of the reduced system. A metal inside a cluster has no nearby point and its charge is poorly determined; the caller must be able to see it | 4 |
| D12 | Existing ESP code | `OracleDDAPC` evaluates the potential with its own `_electronic_potential`. It moves to `potential!` and the old function is deleted, if the `populations` cell does not get slower. `_hermite_density` stays: the Blöchl fit needs the Fourier transform of the density, not its potential, so it shares no kernel with the ESP fit | 5 |

**Stops.** (1) A timed cell at or below 1. (2) A new dependency. (3) A residual beyond its tolerance against E3 or E5. (4) A StrictMode finding only an exemption would clear. (5) A finite difference in `src`. (6) The two sources of the C6 table disagree for Z ≤ 86.

## Global Constraints

- **Speed.** Every timed cell above 1x against the oracle on the Linux timing host, clock locked through `~/bin/pureblas-cpufreq`, 1 and 4 threads, median of per-call times, raw samples kept, one warm process per thread count, 7 rounds, the oracle arm from the cache. `--check-bounds=auto` when timing. The oracle has no CHELPG or RESP: those times are reported alone.
- **Oracle.** No task runs or builds it; the coordinator does, once, after the user approves. Its own source at 8871d5f1 may be read; never rustxc or Libxc source. The GPL program `dftd3` and the LGPL library `s-dftd3` are not opened.
- **Tests.** Seconds each. Per-push items of the whole step: at most 30 s of CI time, read from the CI per-item table. Heavier items `tags = [:checks]` and off `test/enabled.toml`. Filtered runs through `xcjob` with `--check-bounds=yes`; one full per-push suite before the step gate.
- **Molecules.** Energy and gradient tests include one molecule without any element of symmetry.
- **StrictMode.** `(:typestable, :noboxing)` everywhere, `:noalloc` only on `!` names, zero `@strict_exempt`. The scan is the judge: every new `src` function runs in `test/strict/workload.jl` in Float64 and Float32 before each push. A StrictModeTest `test_signatures` or `@test_noalloc` proof is written only where a finding looks false or the scan cannot judge, and the item says which. Floats in `@msg` are written `$(Float64(x))`.
- **Derivatives.** Finite differences in tests only, by `FDHessian.fd_reference` with its bound.
- **Memory.** D3: 260 kB of constants, a few arrays of length `natom`. ESP: `3 × npoints` and `nworkers` scratch blocks; the points of water are 3,953.
- **Code.** Generic indexing, no fast-math, no `@inbounds` without a measured gain, no loosened tolerance, no Python of any kind, no host names or local paths in tracked files. Run options are runtime values. Errors start with `dispersion:` (new, added to the AGENTS.md line) or `scf:`, built with `@msg`.
- **Commits.** Author `el-oso <15278831+el-oso@users.noreply.github.com>`; body ends `Refs #6.` then the `Assisted-by:` trailer. Each reviewed task is pushed to `main`; mutation entries run and do not block.

## Review Focus

1. **Units and the factor 4/3.** The coordination-number radii are Pyykkö's times 4/3, in bohr. With unscaled radii every bonded pair still gives a finite, plausible energy; the oracle has this defect. Task 1, `"d3: coordination numbers"`.
2. **An element with one reference, and a coordination number far outside the references.** Finite weights, no 0/0. Task 1.
3. **Dispersion counted once.** Energy, gradient, Hessian, evaluator, input and restart each add it exactly once; `SCFResult.energy` never holds it. Task 3.
4. **A double hybrid** has `s6 < 1`. Task 1.
5. **Constraints that contradict each other** (two fixed charges in one equality group, all atoms fixed to a wrong sum): an error, not a least-squares compromise. Task 4.

## File structure

```
QuantumEngine/
  gen/d3_table.jl                    builds and checks the data file from the two sources     ~90 lines
  src/dispersion/Dispersion.jl       module, exports, policy                                  ~40
  src/dispersion/data/d3_c6.txt      254 coordination numbers, 32,385 values; NOTICE beside it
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

- [ ] **Step 1 (now): the record** from E1 in `docs/src/{dispersion,parity}.md`, each item with file and line. Commit `Record the oracle's dispersion code`.
- [ ] **Step 2 (after Q1): the data file.** `gen/d3_table.jl` takes the two downloaded files by path, checks the SHA-256 of the first (E2), and writes `d3_c6.txt` after these checks, each of which stops it: 94 × 94 × 25 slots; 254 references; one coordination number per reference over all partners; symmetry; equality with the second source for Z ≤ 86 over all 56,169 entries. `sqrt(Q)` and radii: the first source's numbers equal `sqrt(½ √Z ⟨r⁴⟩/⟨r²⟩)` and `4/3 r` from the second source's raw numbers. The second source's binary file is little-endian Float64 inside a zip archive; it is unpacked with `unzip`, not a package. The license text and the names of both sources go into `src/dispersion/data/NOTICE`. The downloads are not committed. Commit `Add the D3 reference data`.
- [ ] **Step 3 (now): harness and gate code.** Kernels `d3_energy` (`calculate_dispersion_energy`) and `d3_gradient` (`calculate_dispersion_grad`) in `bench/oracle_harness/src/main.rs`, functional `pbe`, no SCF, output of the value; QE's arms in `bench/oracle_gate.jl`, workspace construction inside the timed call because the oracle builds its arrays per call.
- [ ] **Step 4 (coordinator, one run, after the user approves): O6b-10b**, below.

### Task 1: D3(BJ) data and energy

**Interfaces.** `struct D3BJ{T}; s6; s8; a1; a2; end`; `d3_parameters(word::Symbol, T = Float64) -> D3BJ{T}`; `D3Workspace{T}(mol)`; `dispersion_energy!(ws, d3, mol)` and the allocating `dispersion_energy(d3, mol) -> T`.

    CN_A = Σ_{B≠A} 1/(1 + exp(−16 (R^cov_AB/r_AB − 1)))         R^cov = 4/3 (r_A + r_B)
    C6_AB = Σ_ij w_i^A w_j^B C6_ij                               w normalized Gaussians, factor 4
    C8_AB = 3 C6_AB √Q_A √Q_B,   R0_AB = √(C8/C6),   f = a1 R0 + a2
    E = −Σ_{A<B} [ s6 C6/(r⁶ + f⁶) + s8 C8/(r⁸ + f⁸) ]

- [ ] **Step 1: Failing tests.** `"d3: table"` (254 references; H–H, C–C, Cu–Cu, Zn–Zn values as in E2; symmetric access). `"d3: coordination numbers"` (SiH₄, E3, 1e-8; methane near 4). `"d3: published energies"` (E3: the dimer and both monomers with PBE and B3LYP at 1e-8, the printed digits; CO₂ with TPSS at 1e-8). `"d3: larger systems"` (`:checks`; the 148-atom PBE0 case at the source's 1e-7; C₆H₅I–CH₃SH and La₃N@C₈₀ with TPSS0 at 1e-8). `"d3: parameters"` (E4 literally; `lda`, `rpa` and an unknown word throw). `"d3: limits"` (one atom gives 0; two atoms at 200 bohr against `−s6 C6/r⁶ − s8 C8/r⁸`, relative `max(f⁶/r⁶, 64 eps)`; ghost atoms; Z = 95 throws; Review Focus 2). `"d3: float32 and axes"`.
- [ ] **Step 2: Implement; strict workload.** Commit `Add the D3(BJ) dispersion energy`.

### Task 2: Gradient and Hessian

**Interfaces.** `dispersion_gradient!(G, ws, d3, mol) -> E`, adding to `G` (`3 × natom`), allocation-free; `dispersion_hessian!(H, d3, mol)`, adding to `H` (`3N × 3N`).

- [ ] **Step 1: Failing tests.** `"d3 gradient: published"` (E3: PBE dimer and monomers, every component, 1e-9). `"d3 gradient: fd"` (distorted formamide, no symmetry, every coordinate, `fd_reference` bound; `:checks` for the B2PLYP and Hartree–Fock parameters). `"d3 gradient: coordination term load-bearing"` (without the `∂CN` sweep the same item fails by more than its bound). `"d3 gradient: sum rules"` (net force and torque within `64 eps` times the summed magnitudes). `"d3 hessian: fd"` (central differences of the gradient, same bound; symmetric; translations are null vectors).
- [ ] **Step 2: Implement; strict workload; time** `d3_energy` and `d3_gradient`. Commit `Add the D3(BJ) gradient and Hessian`.

### Task 3: Total energy, evaluator and input

**Interfaces.** `GRADIENT_COMPONENTS` gains `:dispersion`. `gradient(…; dispersion = false)` and `Evaluator(…; dispersion = false)` take `true` (the functional's parameters), `false` or a `D3BJ`; the evaluator returns energies and gradients that include it. `SCFSummary` gains `dispersion_energy`, included in its `energy`; `SCFResult` is unchanged. The oracle's line `  Disp Energy:` is printed in its format, the SCF energy line stays the SCF energy.

- [ ] **Step 1: Failing tests.** `"dispersion: evaluator"` (water PBE/STO-3G: evaluator with minus evaluator without equals `dispersion_energy` and its gradient, within the rounding of the sums; per push). `"dispersion: total gradient fd"` (`:checks`; a distorted water dimer, PBE, three coordinates). `"dispersion: component"` (components add to the total). `"dispersion: refused"` (LDA, MP2 and coupled-cluster inputs name the missing parameters before the SCF runs; `d3`, `d2`, `vv10` throw). `"dispersion: input"` (energy, gradient, optimization and frequency jobs from an input file; written files read back; the existing items that expect the old throw are changed). `"dispersion: hessian job"` (`:checks`; the frequency job's Hessian with minus without equals `dispersion_hessian!`).
- [ ] **Step 2: Implement.** Commit `Include dispersion in energies and gradients`.

### Task 4: ESP charges

**Interfaces.** `CHELPG(; spacing, margin, radii)`, `MerzKollman(; density, scales, radii)`, lengths in Å as the methods state them; `esp_points(kind, mol) -> Matrix{T}` (bohr); `esp_charges(kind, r::SCFResult, bs, mol; restraint = nothing, equal = Vector{Int}[], fixed = Pair{Int, Float64}[], nworkers = 1) -> ESPFit{T}`, `restraint = (a, b, hydrogens::Bool)`. The per-point accumulation into the normal equations is one kernel of plain arguments under a loop, ready for step 16.

The Hamiltonian's external point charges are not part of the molecule's potential and are left out; the docstring says so.

- [ ] **Step 1: Failing tests.** `"esp: chelpg grid"` (water of E5: 8,280 grid cells and 3,953 selected points, exact). `"esp: chelpg water"` (E5: RHF/STO-3G, O −0.6182, H 0.3091, tolerance 2e-4: the printed hydrogens differ by 1e-4; per push). `"esp: recovers point charges"` (the potential of known charges at the same points returns them, class (b) from the condition number; with a restraint it does not). `"esp: resp acetic acid"` (`:checks`; E5: RHF/6-31G*, both stages, the source's 5e-4). `"esp: constraints"` (total charge of NH₄⁺; equality and fixed groups; Review Focus 5). `"esp: rigid motion"` (translation by any vector to 1e-10; rotation: the change is measured for both kinds, written into the item and the docs, and gated at that value). `"esp: unrestricted"` (OH: the total density). `"esp: radii"` (Zn without radii throws and names `:bondi`; with it the fit runs on a Zn(OH)₂ density; `:checks`). `"esp: float32 and axes"`.
- [ ] **Step 2: Implement; strict workload; time** CHELPG on water and benzene/6-31G at 1 and 4 threads, reported beside the SCF time. Commit `Add charges fitted to the electrostatic potential`.

### Task 5: Close step 04 Task 13b

- [ ] **Step 1: Check what is there** against the task's text. In place: the fit, its CP2K reference, `NumericalError` on a failed fit, the strict workload in both precisions, two per-push items. Missing: `Bloechl` in `trim_tests.jl` (only `OracleDDAPC` is there) and a mutation entry (the weight `(G² − G_c²)²` without its square). Add both.
- [ ] **Step 2: One potential evaluator (D12).** `"population: oracle ddapc"` must keep its tolerance of 5e-7. Re-time `populations` (water, benzene) against the stored cells. Commit `Evaluate the DDAPC potential with potential!`.
- [ ] **Step 3:** Correct the row "06b" of `docs/src/index.md` and mark 13b complete in the step 04 plan.

### Task 6: Speed table and step gate

- [ ] **Step 1:** Cells not timed since their code last changed; tables in `docs/src/{dispersion,scf}.md`, raw samples in `bench/results/`. A cell at or below 1 is decomposed: coordination numbers, weights, pair loop, chain.
- [ ] **Step 2:** One full per-push suite; CI, Documentation and runic green on a commit that holds the last source commit, run id recorded; no finite-difference step in the new source; mutation run once. Commit `Complete QuantumEngine step 06b`; one review against the specs and this plan.
- [ ] **Step 3:** Report residuals, amendments and `parity.md` rows; hand over to 10b (`Evaluator`'s dispersion for double hybrids) and to step 14 (`dispersion_energy` on a layer).

## Questions for the user

- **Q1. The source of the D3 table.** You decided to transcribe the published tables. The papers and their supplements are behind a paywall, and the authors' own program is under the GPL. ETH Zurich's SCINE library contains the whole table under the BSD-3-Clause license, which allows use here if its notice is kept; the Grimme group's own `tad-dftd3` (Apache-2.0) has the same numbers for all elements up to radon. Is taking the table from SCINE, with its notice, acceptable? Recommended: yes. Otherwise I need the supplement of the 2010 paper from you, and Tasks 1 to 3 wait.
- **Q2. Radii for Zn and Cu in the charge fits.** The published CHELPG and Merz–Kollman radii stop before the transition metals. The plan makes the caller choose, and offers Bondi's (Zn 1.39 Å, Cu 1.40 Å). Would you rather have these as the default for elements without a published radius? Recommended: no default, since the metal's charge depends on it.

Papers that would replace a secondary source, none of which blocks a task: Grimme et al. 2010, doi:10.1063/1.3382344 (with supplement); Grimme, Ehrlich, Goerigk 2011, doi:10.1002/jcc.21759; Goerigk, Grimme 2011, doi:10.1039/c0cp02984j; Kozuch, Martin 2011, doi:10.1039/c1cp22592h; Breneman, Wiberg 1990, doi:10.1002/jcc.540110311; Bayly et al. 1993, doi:10.1021/j100142a004; Singh, Kollman 1984, doi:10.1002/jcc.540050204.

## O6b-10b: the combined oracle request for steps 06b and 10b

No capture is needed. Cells, 1 and 4 threads, both builds:

| Kernel | Cases | Estimate |
|---|---|---|
| `d3_energy`, `d3_gradient` | benzene (12 atoms), tetraglycine (31 atoms), `pbe` | 66 and 465 pairs: far below 1 ms per call, no SCF; about 1 minute for all processes |
| `opt_total` | H2 (`h2_140`)/6-31G, `b2plyp`, grid level 1 (10b) | the stored Hartree–Fock-plus-MP2 one takes 0.12 s; the grid makes it at most a few seconds; at most 2 minutes for all four |

**About 3 minutes; job limit 20 minutes.** Everything else is stored: `populations` (water, benzene), and `g_mp2` and `mp2_density` (H2, water/STO-3G) for 10b.

## Evidence

**E1. The oracle at 8871d5f1** (`src/dispersion/` is the code spec 14 describes). Defects: `d3.rs:25` counts neighbors with `1/(1 + exp(16(r/R − 1)))` instead of `1/(1 + exp(−16(R/r − 1)))`; `parameters.rs:34` uses radii without the factor 4/3 (C 1.32 bohr where D3 has 1.89), so bonded atoms count as a fraction of a neighbor; `parameters.rs:6` holds 18 pair values, not the published ones; `d3.rs:100` returns `C6 = 10` for every other pair; `parameters.rs:70` puts invented numbers where `√Q` belongs (C 1.6, published 3.10); `parameters.rs:63` gives B3LYP `s8 = 1.7030`, the zero-damping value, and `a2 = 4.4859` (published 1.9889, 4.4211), SCAN invented values and unknown functionals `s8 = 0, a1 = 0.4, a2 = 3`. `runners/context.rs:51`: energy printed, not added; B3LYP's parameters for any method but four. `optimizer.rs:139`: energy and gradient added with PBE's, whatever the functional. No oracle value is a reference. There is no CHELPG or RESP code; `population.rs` has the DDAPC fit that `OracleDDAPC` ports.

**E2. The data, opened 2026-12-22.** *First source:* `github.com/qcscine/utilities` at 0919d27f, BSD-3-Clause, `src/Utils/Utils/Dftd3/Dftd3ReferencePairs.h` (SHA-256 `74ee39c9…6ea2bc2`) and `Dftd3Parameters.h` (`f891f777…b9959f`): 94 × 94 × 25 slots, 64,516 filled, radii and `√Q` in bohr. *Second source:* `github.com/dftd3/tad-dftd3` at d74ed354, Apache-2.0: `reference.py`, `reference-c6.pt` (104 × 104 × 7 × 7 Float64), `data/r4r2.py`; radii in `github.com/tad-mctc/tad-mctc` at 58aae4a2, Apache-2.0. Compared for this plan with text tools: all 56,169 entries with both Z ≤ 86 have the same coordination numbers and the same C6 to every printed digit; for Z = 87 to 94 the second source has other references and values. `√Q` agrees to 2.2e-7 for all 94. Within the first source: 254 distinct references (254² = 64,516), no missing mirror entry, no asymmetry. Cu: references 0, 0.9576; Cu–Cu 337.1808, 238.1207, 174.9969. Zn: 0, 1.9419; Zn–Zn 340.5213, 223.6622, 153.4528.

**E3. Reference energies, opened 2026-12-22**, and the equations of Task 1 evaluated on the first source's data for this plan:

| System, parameters | Source | Published (Ha) | Equations and data here |
|---|---|---|---|
| ethene–ethyne, PBE / B3LYP | QCEngine at 7e8427d0, BSD-3, `test_dftd3_mp2d.py`, values of `dftd3` | −0.00475937 / −0.00784595 | −0.0047593665 / −0.0078459505 |
| ethene | same | −0.00235265 / −0.00394347 | −0.0023526498 / −0.0039434718 |
| ethyne | same | −0.00131239 / −0.00226683 | −0.0013123900 / −0.0022668302 |
| linear CO₂ at 1 Å, TPSS | SCINE `Dftd3Test.cpp`, "Grimme's implementation" | −0.00116406 | −0.0011640574 |
| C₁₂₀H₂₈, PBE0 | same | −0.39503998 | −0.3950400099 |
| C₆H₅I–CH₃SH, TPSS0 | tad-dftd3 `test/test_disp/samples.py`, two-body sums | −0.0263665231 | Task 1 |
| La₃N@C₈₀, TPSS0 | same | −0.1551003502 | Task 1 |

The first file also has the PBE and B3LYP gradients to 14 digits; the fifth row's source gives six gradient components. TPSS0: `(1, 1.2576, 0.3768, 4.5865)`.

**E4. Parameters** `(s6, s8, a1, a2)`, from `parameters.toml` of tad-dftd3, which names the paper of each: `hf` (1, 0.9171, 0.3385, 2.8830), `pbe` (1, 0.7875, 0.4289, 4.4407), `pbe0` (1, 1.2177, 0.4145, 4.8593), `blyp` (1, 2.6996, 0.4298, 4.2359), `b3lyp` (1, 1.9889, 0.3981, 4.4211), `tpss` (1, 1.9435, 0.4535, 4.4752): doi:10.1002/jcc.21759. `b2plyp` (0.64, 0.9147, 0.3065, 5.0570): doi:10.1039/c0cp02984j. `mpw2plyp` (0.66, 0.6223, 0.4105, 5.0136): doi:10.1039/c7cp04913g. `dsd_pbep86` (0.418, 0, 0, 5.65): doi:10.1039/c1cp22592h, listed there as `dsdpbep86_2011`; PureXC's documentation gives the same two numbers for its parameter set B, read from the paper by the writer of its specification. The entry `dsdpbep86` (0.48, 0, 0, 5.6) belongs to doi:10.1002/jcc.23391.

**E5. ESP references, opened 2026-12-22.** *CHELPG:* Breneman's own program and manual in the CCL archive (`server.ccl.net/cca/software/SOURCES/FORTRAN/chelpg/`, `chelpg.man`, `chelpgunix.f`; no license is stated, so the rule is described and no code is copied). Water, 0.956 Å, 104.5°, RHF/STO-3G, radii O 1.7, H 1.45, 2.8 and 0.3 Å: 8,280 points considered, 3,953 selected, O −0.6182, H 0.3091 and 0.3092. The rule of D9 evaluated for this plan gives exactly 8,280 and 3,953 (the program multiplies the three interval counts but loops over one more point each). Short radii C 1.5, N 1.7, O 1.7, H 1.45; long 2.0, 2.0, 2.0, 1.5. *RESP:* `github.com/cdsgroup/resp` at e0da367e, BSD-3-Clause: `espfit.py` states Bayly's equations 10 and 12–14; `test_resp.py` has acetic acid at RHF/6-31G* with charges of both stages from R.E.D. III.5 and GAMESS, `a` 0.0005 then 0.001, `b` 0.1, hydrogens unrestrained, tolerance 5e-4. Its radii (from GAMESS) are H 1.20, C 1.50, N 1.50, O 1.40, and so on to Cl 1.70 Å. QE's `6-31g_star` has the Cartesian d functions the reference uses.

**E6. QE code reused.** `Integrals.potential!(v, bs, P, points, ws)` returns `Σ P_μν ⟨μ|1/|r − s||ν⟩`, positive, so the potential is the nuclear sum minus `v`. `Units` has the Bondi and Mantina radii; step 08's `FDHessian`; `SCF.population.jl` has the constrained solve of the Blöchl fit as a model. `Evaluator` is what `Geometry`, `Vibrations` and `Dynamics` call, so Task 3 reaches all their jobs through it.
