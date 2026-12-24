# QuantumEngine step 14 (ONIOM, fields and point charges, counterpoise, DFT+U) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Two-layer ONIOM energies, gradients and geometry optimizations, counterpoise-corrected interaction energies, the complete energy of a molecule in a uniform field, and a checked DFT+U, reachable from input files; every timed cell faster than the Rust oracle at 1 and 4 threads.

**Architecture:**
- Fields, point charges and DFT+U exist since step 04 (F1). This step corrects the field energy, checks the rest against opened sources and adds no integral.
- A new module `Embedding` holds the two drivers. Both only combine existing runs: ONIOM over three evaluators `(mol) -> (E, G)`, counterpoise over `2n + 1` calls of `scf_from_input`.
- The one new kernel is the chain rule of the link atoms.

**Tech Stack:** Julia 1.13 and the present `[deps]`. No new dependency.

**Spec:** `14-embedding-dispersion.md` of the QuantumEngine rewrite specs, with `PLAN.md` ("Roadmap order", "Gates between steps", "Code the specs call placeholder"). They live outside the repository; the coordinator hands them to each implementer and reviewer with this plan. Spec 14 describes the oracle at 4a78a1d; Evidence E1 records 8871d5f1, the commit of every stored value, and binds.

## Facts checked before the tasks (2026-12-22, main at 9bc23dfe9; read, not run)

- **F1. What exists.** `SCF.WithField` and `SCF.WithHubbard` (`scf/decorators.jl`) on every J/K path, for Hartree–Fock and Kohn–Sham, all references, reached from input. Point charges are in `core_hamiltonian`, `nuclear_repulsion` and both gradients. Oracle captures exist for a field, for two charges (1e-9 Ha) and for U (restricted and unrestricted). Ghost atoms have basis functions, fitting functions and grid points (`basis_element` in `basis/build.jl`, `dft/grid.jl`, `dft/becke.jl`), no U, no core orbitals and no cavity sphere.
- **F2. The energy in a field is incomplete, in QE as in the oracle.** S2, eqs. (4), (5), (7): `H = H₀ − μ̂·F`, `μ̂ = Σ_A Z_A R_A − r̂`. The code adds `+F·r` for the electrons and leaves out `−F·Σ_A Z_A R_A`. The density is right; `E(F)` and `−dE/dF` are not those of the molecule.
- **F3. The input is parsed.** `oniom` blocks, `fragments`, `charges`, `field`, `hubbard` and the run mode `bsse` are read and range-checked, fragments are disjoint in strict mode. Nothing consumes `fragments`; `oniom` throws `NotImplemented` in `_check_input_built`.
- **F4. A counterpoise reference is already stored:** `test/oracle/captured/fixtures/h2o_dimer_bsse.stdout`, five RHF/STO-3G energies with 12 decimals, converged to 1e-6 Ha: −149.922432159468, −74.963209715002 (ghosts), −74.962946674381 (isolated), the last two twice.
- **F5. `Units.covalent_radius`** holds the radii of Cordero et al. to Cm; H, C, N, O, F, P, S, Cl equal the oracle's.
- **F6. Not verified:** the compile time of an ONIOM optimization over layers of different method types (Task 5 Step 1 measures it); the magnitude of the s-type part of U (Task 2 Step 1).

## Spec 14 amendments

1. **Field and U gradients are step 21's** (PLAN.md, "Roadmap order"). Runs that need them keep throwing `NotImplemented`.
2. **Point charges, field and U in the Hamiltonian are done** (step 04). Left: the nuclear field term (F2), and a gradient sum rule with charges.
3. **"H2 next to a +1 charge against the oracle"** is covered by `"rhf: oracle parity with point charges"` (water, two charges, 1e-9 Ha).
4. **Unknown layer methods** are parse errors already. A layer method QE does not build throws as it does in a plain run.
5. **Links are fixed for a run.** The oracle searches the cut bonds again at every geometry, so the energy jumps when a distance crosses the threshold. `parity.md` row.
6. **Counterpoise for charged or open-shell fragments** needs their charges and multiplicities: two new keywords (D5).
7. **Local vdW cube:** not built here. Proposed for step 18, with the other nonlocal density terms (question 2). Dispersion is step 06b, ECP step 20.
8. **"Negative interaction" of the water dimer** cannot hold at the oracle's own geometry: the stored fixture gives +0.00346119 Ha raw and +0.00398727 Ha corrected. Its second water is the first moved by 2.9 Å at right angles to the dipole, so the two dipoles are parallel side by side and repel. The sign is asserted at the hydrogen-bonded S22 geometry (`bench/oracle_cases/water_dimer.xyz`): Task 3 measures both energies there first, then asserts that both are negative; if RHF/STO-3G gives another sign, the measured value goes to the coordinator before the item is written.

**Named, not planned:** field and U gradients (21); ECP in counterpoise (20); range-separated and nonlocal functionals in a layer (18); coupled cluster of open shells (22). Not in the spec, so not planned: electrostatic embedding, three layers, an ONIOM Hessian, forces on the external charges, counterpoise gradients.

**Precondition.** Steps 04, 05, 06, 07a and 09 Task 7 are on `main` (they are).

## Task order and parallelism

| Task | Needs | Can start | Runs in parallel with |
|---|---|---|---|
| 0 oracle record, harness kernels, capture and cells | Step 3: user's approval of the oracle run | Steps 1–2 **now** | all |
| 1 the field energy and a charge sum rule | — | **now** | all |
| 2 DFT+U against the literature | — | **now** | all |
| 3 counterpoise | — | **now** | 0, 1, 2, 4 |
| 4 ONIOM evaluator | — | **now** | 0, 1, 2, 3 |
| 5 input paths | 3, 4 | after both | 0, 1, 2 |
| 6 parity, speed table, step gate | all; 0 Step 3 | last | — |

Tasks 3 and 4 both need the module file `Embedding.jl`; whichever lands first creates it, with its layer row and docs page.

**Beside steps 08 to 13:** no task waits for an open task of 07b, 08, 10, 11 or 13. Tasks 1 and 2 both edit `src/scf/decorators.jl`, in separate builders; Tasks 2 and 5 both add input keywords. Files shared with those steps: `src/scf/decorators.jl` (Tasks 1 and 2; step 10 reads dipoles under `WithField`, not energies), `src/input/*.jl` and `scf/input.jl` (Tasks 2 and 5), `bench/oracle_gate.jl` and `bench/oracle_harness/src/main.rs` (Task 0), `test/{enabled,oracle/tolerances}.toml`, `test/strict/workload.jl`, `docs/src/parity.md`, `AGENTS.md`: append-only edits, rebased before each push.

Progress measure (PLAN.md): this plan has 7 tasks (0–6); step 06b counts with step 14 and adds its own.

## Decisions

| # | Question | Decision | Tasks |
|---|---|---|---|
| D1 | Where the drivers live | A module `Embedding`, as spec 14 names it, above `Geometry` and `Correlation`, because ONIOM optimizes and may take an MP2 layer. Counterpoise sits there too: it is a driver over runs, and `SCF` would otherwise call itself through input files | 3, 4 |
| D2 | ONIOM on evaluators | `ONIOMEvaluator` calls three evaluators and is one itself, so `optimize`, `neb` and `run_md` take it unchanged. Two separate low-level evaluators: each restarts its SCF from its own last density, and one evaluator alternating between two molecules would discard it every time | 4 |
| D3 | Links | A bond is cut when a model atom and a real, non-ghost atom outside are closer than `1.2 (r_M + r_R)`, the oracle's rule, with `Units.covalent_radius`. Position by S1, eq. (19), `g = (r_M + r_H)/(r_M + r_R)`, constant. The oracle takes 1.00 Å for every element outside its table of eight (Si 1.11, Fe 1.32): `parity.md` row. S1 advises against cutting two bonds of one atom: a warning naming the atoms, not an error. The rule cannot see bond orders; the docs say, after S1 section 2.1.5, that ideally an sp³ C–C bond is cut, that polar bonds such as C–O and Si–O and conjugated bonds should be avoided, and that the cut should be three bonds away from a reaction. Methanol, the test and timing case, cuts a C–O bond: it checks the arithmetic and is no example of a good partition | 4 |
| D4 | What acts on all three layers | The same basis, grid, field, U and point charges, as in the oracle: the external terms are part of each Hamiltonian. The charges also act on the link atoms, which the subtraction cancels only to the extent that both methods agree there; stated in the docs. A solvent throws `NotImplemented("14-embedding §ONIOM", …)`: the oracle gives each layer a cavity of its own, link atoms included, and no opened source supports that | 4, 5 |
| D5 | Fragment charges | `fragment_charges` and `fragment_multiplicities`, one integer per fragment, additions to the input. Without them every fragment is a neutral singlet, and only when the whole system is one: otherwise an error asks for them. The charges must sum to the total charge. The oracle gives the total charge and multiplicity to every fragment (E1) | 3, 5 |
| D6 | External charges in a counterpoise energy | Each run holds the constant repulsion `V_qq` among the external charges, so `E_AB − Σ_i E_i` contains `−(n − 1) V_qq`. The driver removes it with `nuclear_repulsion` of a molecule without atoms. The oracle does not | 3 |
| D7 | Energies of correlated methods | The drivers read `SCFSummary.energy`, the total with the correlation energy, so MP2, double hybrids, CCSD(T) work in counterpoise and in a single-point ONIOM. An ONIOM optimization takes the methods that have an evaluator: HF, the built functionals, MP2 | 3, 5 |
| D8 | Sign and place of the nuclear field term | `−F·Σ_A Z_A R_A` about the origin, in the component `field`. The external charges' own energy in the field is left out, as `dipole_moment` leaves them out. An ion's energy depends on the origin: a logged note | 1 |
| D9 | Several evaluator types in one optimization | One concrete struct with a tuple of vectors, one slot per method type, the selected one filled, as `XCSumTerm` and `XCSumGradient` do. Nested continuations (`_with_input_evaluator` three deep) would infer every combination of layer types | 5 |
| D10 | What U acts on | True d and f orbitals by default, the oracle's Cartesian functions on request; one block per atom and `l` (Task 2) | 2 |
| D11 | AD | The only new derivative is that of eq. (19), linear in the positions, written out. No finite difference in `src` | 4 |

**Stops.** (1) A timed cell at or below 1. (2) A new dependency. (3) A parity residual beyond its tolerance. (4) A StrictMode finding only an exemption would clear. (5) Clean room. (6) A first call of `oniom_from_input` that compiles for more than 60 s. A missing capture or cell is not a stop: the item skips and names its key.

## Global Constraints

- **Speed.** Every timed cell above 1x against the oracle on the Linux timing host, clock locked, 1 and 4 threads, median of per-call times, raw samples kept; one warm process per thread count, 7 rounds, the oracle arm from the cache, never re-run. A cell at or below 1 is fixed, never accepted. Peak resident memory of both arms on `oniom_total` and `bsse_total`. `--check-bounds=auto` when timing.
- **Oracle.** No task runs or builds it; the coordinator does, after the user approves (Task 0 Step 3). Its own source at 8871d5f1 may be read, citing file and line; never rustxc or Libxc source.
- **Verify, then port.** The formula sources are S1 to S4 (Evidence). A task that needs a formula not quoted here opens its source first and cites equation numbers.
- **Tests.** Per-push items of the whole step: at most 40 s of CI time, compilation included (budget below). Heavier items carry `tags = [:checks]` and stay off `test/enabled.toml`. Filtered runs with `--check-bounds=yes`; one full per-push suite before the step gate. Step gate = per-push CI, Documentation and runic green.
- **StrictMode.** `(:typestable, :noboxing)` everywhere, `:noalloc` only on `!` names, zero `@strict_exempt`. The scan is the judge: new and changed functions enter `test/strict/workload.jl` in Float64 and Float32 and the workload runs before each push. `test_signatures` or an AllocCheck proof only for a `!` function whose finding is doubtful. `Embedding` ends with the two policy lines.
- **Memory.** The drivers run one calculation at a time, so their peak is that of the largest run: the whole system. Beyond the three evaluators an ONIOM call holds three gradients: benzene (12 atoms, plus links) under 1 kB, 100 atoms 7 kB. Each run gets the whole `memory_limit_bytes`.
- **Code.** Generic indexing, no fast-math, no `@inbounds` without a measured gain, no loosened tolerance, no Python of any kind, no host names or local paths in tracked files. Errors start with `embedding:`, built with `@msg`.
- **Commits.** Author `el-oso <15278831+el-oso@users.noreply.github.com>`; body ends `Refs #6.` then the `Assisted-by:` trailer. Each reviewed task is pushed to `main`; mutation entries run once and do not block.

**Per-push budget** (estimates; the implementer replaces them with the CI item table):

| Items | Task | CI time |
|---|---|---|
| `"field: total dipole"`, `"charges: gradient sum rule"` | 1 | 6 s |
| `"hubbard: occupations"`, `"hubbard: spherical transform"`, `"hubbard: rotation"` | 2 | 6 s |
| `"counterpoise: h2 dimer"`, `"counterpoise: fragments"` | 3 | 10 s |
| `"oniom: links"`, `"oniom: chain rule"`, `"oniom: identities"`, `"oniom: errors"` | 4 | 9 s |
| `"embedding input: keywords"`, `"embedding input: refusals"` | 5 | 5 s |
| Sum | | 36 s |

## Review Focus

1. **A model atom with two cut bonds, and two model atoms bonded to one outside atom.** Two links each; every force lands on the right parents. Task 4, `"oniom: chain rule"`.
2. **Unsorted `model_atoms`.** `[2, 1]` gives the energy and gradient of `[1, 2]`. The local index of a link's host is a position in the list, not a sorted rank. Task 4, `"oniom: identities"`.
3. **An ion pair.** Na⁺ and Cl⁻ in a neutral system: without fragment charges the oracle computes two neutral radicals as closed shells. QE takes the charges, or throws before any SCF. Task 3, `"counterpoise: fragments"`.
4. **External charges in the counterpoise energy** (D6): the interaction energy of two far fragments beside two charges tends to zero, not to `−V_qq`. Task 3.
5. **A rotated molecule with a U.** Same energy at a generic angle. Task 2, `"hubbard: rotation"`.
6. **The caller's molecule.** No driver changes it or shares its atom vector with a run that writes into it. Tasks 3 and 4.

## Notes for the implementer

- `_draft(inp)` shares the vectors of `inp` (`input/types.jl:437`). `Input.modified` replaces a vector and never writes into it, or the caller's input changes.
- `scf_from_input` takes `mol` and `bs` apart from `inp` but still reads `inp.multiplicity` (`scf/input.jl:60`), and its reference from `inp.method`. A fragment's or layer's charge and multiplicity go into the derived `InputFile`, and `mol` is built from it by `Input.molecule`.
- A new field of `InputFile` (`fragment_charges`, `fragment_multiplicities`, `hubbard_projection`) fails `"input: every InputFile field is classified"` (`test/scf_input_tests.jl:449`) until it is listed: the first two under `driver_fields`, the third under `read_fields`.
- `symbol * "@"` turns the ghost `O@` into `O@@`. An atom that is a ghost already is kept as it is.
- D9 compiles about 15 evaluator types per layer (method type × J/K path). Task 5 Step 1 measures that before anything is built on it; do it early, as soon as Task 4 has the evaluator.
- `H`, `S` and the guess of a run do not depend on the position of the origin, so two runs of a shifted molecule take the same iterations.

## File structure

```
QuantumEngine/
  src/embedding/Embedding.jl      module file, policy lines
  src/embedding/counterpoise.jl   Fragment, counterpoise, CounterpoiseResult          ~110 lines
  src/embedding/oniom.jl          LinkAtom, ONIOMPartition, oniom_gradient!, ONIOMEvaluator  ~170
  src/embedding/input.jl          bsse_from_input, oniom_from_input, report lines     ~170
  test/embedding_{counterpoise,oniom,input,oracle}_tests.jl
  docs/src/embedding.md           equations, sources, oracle record, tables
```

About 450 lines of new source, 130 in `scf` and `input` for Tasks 1 and 2, and 400 of tests (estimates; the spec says 700 together).

**Reused as they are:** `Gradients.Evaluator`, `Correlation.MP2Evaluator`, `Geometry.optimize`, `Geometry._input_path`, `SCF.scf_from_input`, `System.{Atom, Molecule, nuclear_repulsion, nalpha}`, `Units.covalent_radius`, `Integrals.{dipole, field!}`, `SCF.dipole_moment`, `Input._draft` and `_input`, `IO.{Logger, fmt_fixed, log_path, check_outputs}`; in tests `FDHessian.fd_reference`, `geometry_models.jl`, `OracleHarness`.

Modified: `src/scf/decorators.jl`, `src/QuantumEngine.jl`, `src/input/{types,inp,structured,Input}.jl`, `src/geometry/Geometry.jl` (one `public` line), `test/{layers_tests,scf_input_tests,scf_population_tests}.jl`, `test/strict/{check,workload}.jl`, `test/enabled.toml`, `test/coverage/ratchet_src.toml`, `test/mutation/mutations.toml`, the oracle files of Task 0, `docs/src/{api,parity,input,scf}.md`, `docs/make.jl`, `AGENTS.md` (module list, layer graph, `embedding:` prefix).

---

### Task 0: Oracle record, harness kernels, capture and cells

Step 1 complete (2026-12-22): `df679225c`, reviewed against the oracle's source. Step 2: `6ff13802b`; the harness compiles in the release build. The QuantumEngine arms of `oniom_total` and `bsse_total`: `45f16cfd0`. Step 3: one run on 2026-12-22, `daf4976bb`, 40 cells and both captures.

**Files:** `docs/src/{embedding,parity}.md`, `bench/oracle_harness/src/main.rs`, `bench/oracle_gate.jl`, `bench/oracle_cases/methanol.xyz`, `test/oracle/{capture_gradients.jl,references.toml,tolerances.toml}`, `bench/results/oracle_cache/`.

- [x] **Step 1 (any agent, now): the record** of E1 in `docs/src/embedding.md`, each item with file and line and "same", "differs" or "defect"; the defects also under "Known oracle defects" of `parity.md`. Commit `Record the oracle's embedding code`.
- [x] **Step 2 (any agent, now): harness and gate code**, compiled by the coordinator, writers silent:
  - `oniom_total` with `--oniom-high`, `--oniom-low`, `--oniom-model i,j,…` (0-based): one `run_oniom` per call. The check is the energy; extra fields `gradient` and `peak_rss_bytes`.
  - `bsse_total` with `--fragments "0,1,2;3,4,5"`: one `run_bsse_correction`. The check is the corrected energy; extra field `peak_rss_bytes`.
  - `scf_field`, `scf_charges`, `scf_hubbard`: `scf_rhf` with `--field "x y z"`, `--point-charges "q,x,y,z;…"` (bohr), `--hubbard "O:4.0"` (eV). New kernel names, so that no stored key changes.
  - `oracle_gate.jl` gains the group `embedding`; `capture_gradients.jl` gains `[oniom.<case>]` tables read from `oniom_total`.
  - `methanol.xyz` (Å): C 0 0 0; O 1.42 0 0; H 1.7246 0.9104 0; H −0.3728 −1.0243 0; H −0.3728 0.5121 ±0.8871. Built from bond lengths 1.42, 0.96, 1.09 and angles 108.5° and 110°; not a minimum, so no force is zero. The model is O and its H (0-based atoms 1 and 2); the cut O–C bond has `g = 0.97/1.42`, and the model system is a water molecule.
- [x] **Step 3 (coordinator, one run, after the user approves): O14**, listed at the end.

### Task 1: The energy in a field, and a sum rule with charges

Task 1: complete (2026-12-22), `4ef960cf3`. `−dE/df` against the dipole moment: 2.4e-8 for water, 4.0e-9 for OH; the shift of OH⁻ gives `f·d` within 5.0e-14 Ha; the sum rule beside charges leaves 2.1e-15 (water), 4.1e-14 (PBE) and 2.8e-15 (OH). A/B on the timing host, one thread, three processes per arm: plain RHF of water 3.61 to 3.62 ms before and 3.60 to 3.62 ms after. The 14 mutations of the field are killed. The items other than "field: builder" and "field: input stage" run by name, not per push (coordinator, 2026-12-22: only what the coverage of new public methods needs).

**Files:** `src/scf/decorators.jl`, `test/{scf_input_tests,scf_population_tests}.jl`, `docs/src/{scf,parity}.md`.

**Interfaces:** `FieldBuilder` gains `nuclear::T`, `−Σ_k f_k Σ_A Z_A R_A,k` over atoms with `Z > 0`, set by one helper that both `fock_builder` and `_state_builder` call; `fock!` adds it to the `field` component, once and not per spin. The Fock matrix does not change.

- [x] **Step 1: Failing tests.**
  - `"field: total dipole"`: `(E(+f) − E(−f))/2f` against `−dipole_moment(r₀)`, `f = 1e-4`, along z for water RHF/6-31G within 4e-8 (the truncation, measured at 2.4e-8 by the present item, which this one replaces) and along a general direction for OH UHF/STO-3G within 1.2e-6: two energies within `energy_tol = 1e-10` divided by `2f` give 1e-6, and 2e-7 is ten times water's truncation. The spec asks for 1e-5.
  - `"field: translation"` (`:checks`): shifted by `d`, neutral water keeps its energy and OH⁻ gains `F·d`, which is `−Q F·d` for `Q = −1`, both within 2e-10 Ha: two runs, each within `energy_tol = 1e-10`.
  - `"field: oracle parity"` changes: run minus `−F·Σ Z R` against the stored capture, 1e-9 Ha.
  - `"charges: gradient sum rule"`: water RHF/STO-3G with two charges: `Σ_A G_A − Σ_c q_c 𝓔(r_c) = 0`, with `𝓔` the field of the nuclei and, by `Integrals.field!`, of the electrons at the charges, within 1e-10. Moving nuclei, basis functions and charges together changes no integral, so at fixed orbital coefficients every term sums to zero by itself, for any density, converged or not: the residual holds no SCF error, only rounding and integral screening. A larger residual is a finding, not a reason for a larger tolerance. Read the sign convention of `field!` first. Repeated for PBE, whose grid moves with the atoms, and for OH UHF (`:checks`).
- [x] **Step 2: Implement**; mutations (the sign, the factor `Z`, once per spin); A/B of `scf_rhf` base against head. `parity.md`: the row "a uniform electric field" states the term, S2 and the oracle's omission; the oracle's energy is QE's plus `F·Σ Z R`. Docs state the origin, the sign of `F` (S2; ORCA's manual uses the same) and that a polarizable molecule in a strong field is not bound in a large basis.
- [x] **Step 3:** Review; push `Add the nuclear term of the field energy`.

### Task 2: DFT+U against the literature

Task 2: complete (2026-12-22), `1bcd1235b`, Steps 1 and 3 in one push. Turning O2 by 0.7 rad changes its energy by 4.0e-13 Ha, with the Cartesian form by 9.1e-5 Ha. [CuCl4]²⁻: `tr n` 5.083 and 4.160 (Cartesian 6.770 and 5.850), `E_U` 0.0197 Ha (0.1723); the turned density gives the same numbers within 8.9e-16. The scan of `Input` and `SCF` finds nothing after one finding, which is in `docs/strictmode-log.md`. The mutation entries run at the step gate.

**Files:** `src/scf/{decorators,input,SCF}.jl`, `src/input/{types,inp,vocabulary,structured,Input}.jl`, `docs/src/{scf,input,parity}.md`, `test/{scf_input_tests,dft_ks_tests}.jl`.

The energy is S3, eq. (9), and the potential `U(½ − n)` its derivative with respect to `n` (derived here; S3 does not print it). `docs/src/scf.md` says that the 1998 paper was not re-read; it now cites S3, which writes the energy out and attributes it to that paper. The projection differs from S3 in QE and in the oracle. S3 projects on the `2l + 1` orbitals of a localized shell; here a Cartesian d shell brings six functions, one of them `r² e^{−αr²}`, an s orbital, and an f shell ten, three of them p orbitals. Two consequences:

- U acts on s and p electrons of the metal.
- The energy depends on the orientation of the molecule. Löwdin's `S^{1/2}` follows a change of basis only when that change is orthogonal, and a rotation mixes normalized Cartesian d functions by a matrix that is not: 45° about z sends `xx` to `½ xx + ½ yy + xy/√3`, whose squared coefficients sum to 5/6.

**Decision (standing rule: a form found incorrect is built correctly):** `WithHubbard(method, U; projection = :spherical)` is the default; `:cartesian` is the oracle's form, for parity. The projection is a runtime value.

**The spherical form.** `T` is block diagonal over **all** shells of the basis, not only the correlated ones, and square: it takes each Cartesian shell of angular momentum `l` to its pure-`l` functions followed by the contaminants, sorted by their own angular momentum (`l − 2`, `l − 4`, …), all functions of one angular momentum with one common norm. A rotation then acts on the new basis by an orthogonal matrix. s and p shells keep the identity. With `S' = Tᵀ S T`, the Löwdin orbitals of the new basis give `n = Scᵀ P Sc`, `Sc = S T (Tᵀ S T)^{−1/2}[:, pure]`, where `pure` selects the pure columns of the d and f shells. Applying a matrix `B` to the columns of the Cartesian `S^{1/2}` is not enough: the orientation is already in `S^{1/2}`. `Sc` replaces the builder's columns; `fock!` does not change. One block per atom and `l`: all radial d shells of an atom together, because in a split basis the 3d orbital is a combination of them, an occupied one has eigenvalue 1 only in the joint block, and separate blocks would penalize it as fractional. `:cartesian` keeps the oracle's single block of all d and f functions.

- [x] **Step 1: Measure and record (now).** `"hubbard: occupations"` (O2 UHF/6-31G*, U = 4 eV on O, both projections once Step 2 exists): the eigenvalues of every `n_σ` lie in `[0, 1]` within 1e-12. A `:checks` item prints, for [CuCl4]²⁻ (the input of the gate case `cucl4`), `tr n_σ` and `E_U` of the Cartesian form at two orientations 45° apart. `parity.md`: a row for the s and p content and one for the orientation dependence, with these numbers. Push `Check the +U projection against its source`.
- [x] **Step 2: Failing tests.**
  - `"hubbard: spherical transform"`: the self-overlap of each transformed d, f and g shell is diagonal with one value per angular momentum (`16 eps`); 5 and 7 pure columns; the contaminant of a d shell is `x² + y² + z²`.
  - `"hubbard: rotation"`: O2 UHF/6-31G*, bond along z, and the same rotated by 0.7 rad about (1, 2, 3): the total energies agree within 2e-10 Ha, two converged runs each within `energy_tol = 1e-10`. The Cartesian form must fail the same check, which shows that the angle is generic: 90° about an axis only permutes the Cartesian functions and proves nothing.
  - `"hubbard: Fock is the energy derivative"` on both projections; `"ks word: equals the typed method"` on the default.
  - The parity items (`"hubbard: parity"`, `"hubbard: restricted parity"`) select `:cartesian`; their tolerances do not change.
- [x] **Step 3: Implement.** `T` from one table for `l = 2 … 5` (changed 2026-12-22, coordinator: no basis set here holds `l = 6`, which throws) in QE's component order and normalization, checked by the first item; `(TᵀST)^{−1/2}` by `lowdin_orthogonalizer!`, whose `NumericalError` for a nearly dependent basis stays. Input keyword `hubbard_projection` (`spherical`, `cartesian`). Mutations: the contaminant kept, `T` applied to correlated shells only, one radial shell per block. Review; push `Project the Hubbard U on true d and f orbitals`.

### Task 3: Counterpoise

Task 3: complete (2026-12-22), `93934aab8`. Water dimer (S22), RHF/STO-3G: raw −0.008814, corrected −0.002233 Ha, both negative as amendment 8 asks; at 500 bohr beside two charges 7.7e-13 Ha. Additions after the review: multiplicities that cannot couple to that of the system and an ONIOM block throw, and the isolated fragments run first. Floats are compared within 8 eps where this plan writes `==` (`AGENTS.md`). Per push: "counterpoise: fragments" alone, 1.7 s after the items before it. The mutation entries run at the step gate.

**Files:** `src/embedding/{Embedding,counterpoise}.jl`, `src/input/{types,Input}.jl`, `test/embedding_counterpoise_tests.jl`, `docs/src/embedding.md`.

**Interfaces:**
- `Input.modified(f, inp::InputFile) -> InputFile`: `f` changes a draft copy (`_draft`, `_input`; the ONIOM block dropped). Public; the drivers derive every run with it.
- `Fragment(atoms::Vector{Int}, charge::Int, multiplicity::Int)`.
- `counterpoise(inp::InputFile, fragments; logger, nworkers = 1, memory_limit_bytes = 512_000_000) -> CounterpoiseResult{T}` with `complex`, `ghosted`, `isolated` (one energy per fragment), `raw`, `correction` and `corrected`, in Ha.
- Equations (S4): `raw = E_AB(AB) − Σ_i E_i(i)`, eq. (1); `corrected = E_AB(AB) − Σ_i E_i(AB)`, eq. (3); `correction = Σ_i [E_i(i) − E_i(AB)]`, the negative of eq. (2). Fragments keep their geometry in the complex; the energy to deform them is not included (S4, eqs. (5)–(9)). For `n > 2` all fragments use the basis of the whole system. Both energies are corrected by D6.
- A ghost is `Atom(symbol * "@", position)`, or the atom itself when it is one already, so that no code that compares symbols takes it for the element. Per-atom `guess_charges` and `guess_spins` are cut to the fragment and zero on ghosts; `load_checkpoint` throws.

- [x] **Step 1: Failing tests.**
  - `"counterpoise: h2 dimer"` (RHF/STO-3G, 4 bohr apart, four hydrogens): `raw + correction == corrected` to `8 eps`; `ghosted ≤ isolated + 2e-10` for each fragment (a larger basis cannot raise a variational energy; each run is converged to 1e-10) and `correction ≥ −4e-10`; the same through a direct `run_scf` with ghosts, `==`; at 500 bohr with `scf_convergence = 1e-10`, `|raw|` and `|correction|` below 1e-9 Ha, without and with two external charges (size consistency, D6; at most five runs of 1e-10 enter, and the interaction of two H2 quadrupoles falls as `R⁻⁵`, to 1e-13).
  - `"counterpoise: fragments"`: overlapping, incomplete, out-of-range, one fragment only, charges that do not sum, a charged system without fragment charges, an impossible multiplicity: each throws before any SCF. The caller's input is unchanged.
  - `:checks`: `"counterpoise: water dimer"` (S22 geometry, RHF/STO-3G and PBE/6-31G with ghost grid points: correction positive; raw and corrected energy negative, after the measurement of amendment 8; basis count of a ghosted fragment equal to that of the dimer); `"counterpoise: ions"` (LiF, charges `1, −1`: the fragments are Li⁺ and F⁻); `"counterpoise: mp2"` (each energy `==` its `scf_from_input` run, ghosts without core orbitals); `"counterpoise: three fragments"` (invariant under a permutation of the fragments to 1e-9).
- [x] **Step 2: Implement.** All runs use one named callback, so `scf_from_input` compiles once. Mutations (the sign of the correction, `n − 1` in D6, the ghost symbol).
- [x] **Step 3:** Workload; review; push `Add counterpoise-corrected interaction energies`.

### Task 4: ONIOM evaluator

Task 4: complete (2026-12-22), `db15fd642`. The chain rule agrees with finite differences within 5.0e-13 on model evaluators and within 2.8e-10 Ha/bohr for PBE0:RHF and MP2:RHF methanol; size consistency 8.0e-15 Ha; an optimization starts its low-level runs warm, 7 and 8 iterations against 14 and 17. Per push: "oniom: chain rule" and "oniom: errors", 2.0 s. The mutation entries run at the step gate.

**Files:** `src/embedding/oniom.jl`, `test/embedding_oniom_tests.jl`, `docs/src/embedding.md`.

**Interfaces:**
- `LinkAtom{T}(host, model, real, g)`: the position of the model atom in the list, both atom indices, `g`. `ONIOMPartition(mol, model_atoms; charge = mol.charge, multiplicity = mol.multiplicity)`, with the links found once (D3).
- `model_molecule(p, mol) -> Molecule`: the model atoms in list order, then the links as hydrogens at `R_M + g (R_R − R_M)` (S1, eq. (19)); the point charges are kept.
- `oniom_gradient!(G, p, Gh, Gl) -> G`: adds `(Gh − Gl) J` (S1, eqs. (22), (23)): a model atom's column to its atom, `1 − g` of a link's column to `model`, `g` to `real`. `3 × n` matrices of any axes; allocates nothing.
- `ONIOMEvaluator(high, low_model, low_real, p)`: `ev(mol) -> (E, G)`, `E = E_high,model + E_low,real − E_low,model` (S1, eq. (20)); `ev.energies` holds the three parts. It throws when `mol` has other symbols than at construction, and names the layer when an SCF does not converge.

- [x] **Step 1: Failing tests.**
  - `"oniom: links"`: methanol gives one link with `g = 0.97/1.42` and an O–H distance of 0.97 Å (`8 eps`); two cut bonds on one atom; a cut X–H bond (`g = 1`, the link on the outside hydrogen); no link to a ghost; none for a separate molecule; the partition built at one geometry keeps its links at another where the bond is 1.3 times longer (amendment 5).
  - `"oniom: chain rule"`: evaluators from `geometry_models.jl` (analytic, no SCF), a chain with two links on one model atom and one outside atom bonded to two: `G` against `fd_reference` of `E` at `h = 1e-3` within 1e-9 (the rounding `3δ/2h` is 2e-12 for energies rounded to 1e-15; the spec asks for 1e-6); `Σ_A G_A = 0` to `64 eps` of `Σ|G|`; Float32; offset axes; no allocation.
  - `"oniom: identities"` (model evaluators): high and low the same function gives `E_real` and `G_real` exactly up to `8 eps` of the parts (spec 1e-10); the model equal to the whole system gives `E_high`; `[2, 1]` gives the result of `[1, 2]`.
  - `"oniom: errors"`: an empty model, an index out of range or given twice, a model whose electron count and multiplicity do not fit.
  - `:checks`, real methods: `"oniom: size consistency"` (two H2 500 bohr apart, PBE:RHF/STO-3G: `E_PBE(A) + E_HF(B)` to 1e-9 Ha at `scf_convergence = 1e-10`, five runs); `"oniom: gradient"` (methanol, PBE0:RHF/STO-3G: three coordinates, one each on C, O and H, against finite differences within `fd_reference`'s bound and the spec's 1e-6); `"oniom: mp2 layer"` (MP2:RHF, the same coordinates); `"oniom: optimization"` (methanol converges from `methanol.xyz` with fewer SCF iterations per step than a cold start, both low-level evaluators warm).
- [x] **Step 2: Implement**; mutations (`g` and `1 − g` exchanged, the sign of the low model part, the host index); workload in both precisions.
- [x] **Step 3:** Review; push `Add a two-layer ONIOM evaluator`.

### Task 5: Input paths

Task 5: complete (2026-12-22, `7fa62e728`). First calls on the Mac: energy 41.9 s, optimization 50.1 s, counterpoise 37.5 s (before the changes of the review). 149 of 149 items, TrimCheck of the three functions, scan of `Embedding` 442 pass and 0 fail; `src/embedding/input.jl` at 0.82 in the per-push coverage with three listed items (`"embedding input: refusals"`, `"embedding input: bsse"`, `"embedding input: one method"`), so `"embedding input: bsse"` is not a `:checks` item. The comparisons with the library calls take a relative 8 eps, or the convergence of the runs, in place of `==`.

**Coming form (step 17 Task 1, after this task is on `main`):** `g(path; kw...)` calls a new method `g(inp::InputFile, path; echo = false, kw...)`, which holds the body; this concerns `bsse_from_input`, `oniom_from_input` and `oniom_optimize_from_input`.

**Files:** `src/embedding/input.jl`, `src/input/{types,inp,structured}.jl`, `src/geometry/Geometry.jl`, `src/scf/input.jl` (message only), `test/embedding_input_tests.jl`, `docs/src/{input,embedding,parity}.md`.

**Interfaces:** `bsse_from_input(path; output, nworkers, memory_limit_bytes) -> CounterpoiseResult`; `oniom_from_input(path; output, optimizer, options, nworkers, memory_limit_bytes)`: for the run mode `SinglePoint` the three energies by `scf_from_input` on derived inputs (D7), for `Optimization` an `OptimizationResult`; any other run mode throws, naming both. (Changed 2026-12-22, coordinator: two functions, `oniom_from_input` for `SinglePoint` with an `ONIOMResult` and `oniom_optimize_from_input` for `Optimization` with an `OptimizationResult`, each naming the other for the wrong run mode. One function compiled both branches in its first call: 59.2 s and 60.6 s, against the limit of 60 s; of these the evaluators take 43.1 s (Hartree–Fock on five paths 11.4, Kohn–Sham 18.8, MP2 12.9) and the runs of `scf_from_input` about 17 s.) The `oniom` refusal of `_check_input_built` stays, and its message names `oniom_from_input`. The log prints the oracle's summary lines, with 12 decimals.

- [x] **Step 1: Failing tests, and the compile time first.** Build the slot tuple of D9 (Hartree–Fock, `KohnShamWord` and MP2 on the packed, direct and fitted paths) and measure the first call of an H2 pair in a fresh process. Above 60 s stop and report the split by slot. Items: `"embedding input: keywords"` (`fragment_charges`, `fragment_multiplicities` in `.inp`, JSON and dictionaries; wrong counts; the multi-line `fragments` block of the oracle's manual gives two fragments, which the oracle's own parser loses, E1); `"embedding input: refusals"` (a solvent, `freq` with `oniom`, a field or U in an optimization, `bsse` without fragments: all before any SCF). `:checks`: `"embedding input: bsse"` and `"embedding input: oniom"` (`==` to the library calls; the caller's file untouched), one TrimCheck item for both entry points.
- [x] **Step 2: Implement**; review; push `Run ONIOM and counterpoise from an input file`. The CLI words are step 17's.

### Task 6: Parity, speed table and step gate

Task 6: complete (2026-12-22). Ten cells timed at `e58ffdc70`, no guard failure, the smallest speed-up 37 (`oniom_total` at 4 threads). Last source commit `e58ffdc70`: CI run 51157774403 and Documentation run 51157773828 green on it, runic clean on `QuantumEngine/`. All 15 mutation entries the step adds are killed. The review against spec 14 found stale numbers of the copper chloride ion and gaps in the text on solvents and a U in counterpoise, corrected in `920678e44`. Open: no item runs counterpoise in a field or with a U, or ONIOM with charges, a field or a U.

Decided (user, 2026-12-24): `test/strict/check.jl` skips the `:noalloc` findings (SM0002) of `step!`, `_step!`, `_evaluate!` and `_line_search!` of an optimizer that holds the layers of an ONIOM input (`Embedding._LayerEvaluator`), as it does over a `Gradients.Evaluator`: the evaluator allocates, about 1.93 MB per evaluation of water with HF:HF/STO-3G layers, and the four functions pass the AllocCheck proof over an evaluator that allocates nothing. No other function is skipped for these layers.

**Files:** `test/embedding_oracle_tests.jl`, `test/oracle/tolerances.toml`, `bench/oracle_gate.jl`, `docs/src/{embedding,parity}.md`.

- [x] **Step 1: Parity items** (`:checks`). (`daf4976bb`: the counterpoise energies within 5e-13 Ha of the capture. The ONIOM energy differs by 4.0e-5 Ha, above the sum of the rows; the oracle's screening of the AO gradients explains it, and the item compares the energy with the same screening, 3.5e-8 Ha, within 1.02e-7.)
  - `"counterpoise oracle: fixture"`, possible now: the five energies of F4 at the fixture's convergence, within the stopping error of the oracle, 1e-6 Ha each. After O14 the case `water_dimer_rhf_sto3g_bsse_1e10` replaces it at 1e-9 Ha.
  - `"oniom oracle: methanol"`: energy and gradient of `oniom_total`; tolerance the sum of the rows of its parts, two `hf.energy` and the closed-shell B3LYP row, and the closed-shell gradient rows.
- [x] **Step 2: Speed.** The cells of O14 with the default J/K choice of the gate:

| Cell | Same work? | Gated on |
|---|---|---|
| `oniom_total` methanol B3LYP:RHF/6-31G | yes: three SCFs and gradients, bases built per call | total |
| `bsse_total` water dimer RHF/6-31G | yes: five SCFs | total |
| `scf_field`, `scf_charges` water RHF/6-31G; `scf_hubbard` water RHF/6-31G* | yes; `scf_hubbard` runs QE's default projection, whose setup does one more transformation; its energy guard compares the `:cartesian` run | total |

  Expected from the stored cells, not measured: `scf_rhf` and `g_total` are far above 1 today, and the drivers add microseconds. Table, memory and rows into `docs/src/embedding.md`. Commit `Add the embedding speed gate results`.
- [x] **Step 3: Gate.** One full per-push suite; CI, Documentation and runic green on `main`; the mutation entries once; one review against spec 14 and this plan; commit `Complete QuantumEngine step 14`; report residuals, speed table, amendments, shared files changed.

## O14: the oracle run (one run, both builds, 1 and 4 threads, `scf_convergence 1e-10`)

| Key | Case | Per call, 1 / 4 threads |
|---|---|---|
| `oniom_total` | methanol, `b3lyp:rhf`/6-31G, model `1,2`, grid level 1; the energy and gradient are the capture `oniom.methanol_b3lyp_rhf_631g` | 37 s / 12 s |
| `bsse_total` | `water_dimer`, RHF/6-31G, `0,1,2;3,4,5` | 20 s / 7 s |
| `scf_field` | water RHF/6-31G, `0 0 0.01` | 0.4 s / 0.15 s |
| `scf_charges` | water RHF/6-31G, the two charges of `water_rhf_631g_charges_1e10` | 0.4 s / 0.15 s |
| `scf_hubbard` | water RHF/6-31G*, `O:4.0` | 1.8 s / 0.7 s |
| capture `water_dimer_rhf_sto3g_bsse_1e10` | the fixture's geometry, `run_mode bsse`, by `capture.jl` | a few seconds |

**Time from the harness's rule** (a first call above 2 s is the only sample; otherwise a warm-up, and one warm-up plus 10 samples by Criterion, 12 calls): `oniom_total` 97 s and `bsse_total` 54 s over the four configurations, the three SCF cells 85 s; about **4 minutes**, 5 with the untimed setup SCFs and the capture. Basis: stored `release` cells at 1 and 4 threads, `scf_rhf` water 388 and 146 ms, `g_total` water RHF 1550 and 411 ms, B3LYP 3138 and 1781 ms, `scf_dft` B3LYP 874 and 293 ms, scaled by the fourth power of the basis size (methanol and the dimer have 26 functions, water 13, in 6-31G* 19).

## Questions for the user

1. **O14, the oracle run**, about 5 minutes. Without it the speed cells and the ONIOM comparison stay open; no other task waits.
2. **The cube file of the local dispersion potential** (a picture of where dispersion attracts) has no step. Proposed: step 18, beside the nonlocal functionals.

Ruled on 2026-12-22 under the standing rule on incorrect oracle code: U acts on true d and f orbitals by default, the oracle's form stays selectable (Task 2).

**Papers only the user can get** (nothing waits for them; each formula is quoted from an open source): S. L. Dudarev et al., Phys. Rev. B 57, 1505 (1998), doi:10.1103/PhysRevB.57.1505, to replace S3's quotation by the original; S. Dapprich et al., J. Mol. Struct. THEOCHEM 461–462, 1 (1999), doi:10.1016/S0166-1280(98)00475-8, for the published values of `g`; S. F. Boys and F. Bernardi, Mol. Phys. 19, 553 (1970), doi:10.1080/00268977000101561.

## Evidence

**E1. The oracle at 8871d5f1** (read, not run).

*Counterpoise,* `scf/bsse.rs`: complex, ghosted and isolated runs by `run_scf_standard` `:43-76`; the summary `:78-99` is S4, eqs. (1) to (3): same. Defects:
- Every run takes the total charge and multiplicity (`input.clone()`, `:57`, `:70`).
- Correlated methods other than double hybrids are computed as Hartree–Fock without a message: `run_scf_standard` (`scf_cycle.rs:750-820`) adds PT2 only for a functional with `c_mp2`, and `from_input` maps the other methods to no functional.
- With external charges the result holds `−(n − 1) V_qq` (D6; `scf/utils.rs:304-314` is in every run).
- A ghost keeps its element's symbol (`:57-63`), and `scf/hubbard.rs:56` selects by symbol only: a U also acts on the ghost's d functions.
- Overlapping or missing atoms are accepted; 1-based indices are guessed when no index is 0 and the largest equals the atom count (`:23-32`). QE's indices are 0-based in files.
- `fragments` as a block with one fragment per line, the form of `MANUAL.md` section E, overwrites the list at each line (`input/parser.rs:568-575`), so one fragment is left and the run stops.

*ONIOM,* `oniom/mod.rs`: energy `:77` and gradient `:84-104` agree with S1, eqs. (20), (23); link position and `g` `:183-191` with eq. (19). Differences and defects:
- `method_to_xc` `:225-248` returns none, that is Hartree–Fock, without a message for TPSS, MP2, coupled cluster and every method not listed; double hybrids run without their PT2 term, because `scf_dispatch` has none.
- Radii: eight elements, 1.00 Å for all others `:140-153`. Bonds searched at every call `:155-202` (amendment 5).
- An index out of range is skipped when the model is built `:162-166` but used by the gradient loop `:86-90`, which shifts or overruns the arrays.
- The optimization ignores constraints, reports `converged: true` and 0 steps whatever happened (`runners/geom_opt.rs:30-60`), then runs a final SCF with the input's own method, not ONIOM.

*Field,* `scf_cycle.rs:347-358`: `+F·r` in the core Hamiltonian; no nuclear term anywhere (F2): defect. `scf/uhf.rs` and `scf/udft.rs` do not read the field: defect, recorded in `parity.md`.

*DFT+U,* `scf/hubbard.rs`: equation as S3; Cartesian components and all d and f shells of an atom `:19-33` (Task 2). *Point charges:* same as QE, captured.

**E2. Sources, each opened on 2026-12-22 and the cited equations read.**
- **S1:** L. W. Chung et al., "The ONIOM Method and Its Applications", Chem. Rev. 115, 5678 (2015), doi:10.1021/cr5004419, an open ACS AuthorChoice article; read from a course copy at `math.berkeley.edu/~linlin/2017Fall_290/CSR15.pdf`. Eq. (19) link position with constant `g`, (20) energy, (21)–(23) gradient with the Jacobian; section 2.1.5: hydrogen links on cut σ bonds, not more than one cut bond per atom, no polar (C–O, Si–O) or conjugated bonds. It gives no numbers for `g`; D3 takes the oracle's ratio of covalent radii.
- **S2:** D. A. Lai and D. A. Matthews, "Analytic nuclear gradients including oriented external electric fields in a molecule-fixed frame", arXiv:2604.01189: eqs. (4), (5), (7), and for step 21 (6), (8), (9). The sign of the field agrees with the ORCA 6.1 manual, "Finite Electric Fields".
- **S3:** M. Cococcioni and S. de Gironcoli, Phys. Rev. B 71, 035105 (2005), arXiv:cond-mat/0405160: eq. (9) `E_U = (U/2) Σ_{I,σ} Tr[n(1 − n)]`, with `U_eff = U − J`; eqs. (10) and (11) are its eigenvalue form, `(U/2) Σ λ(1 − λ)` with `0 ≤ λ ≤ 1`. The potential is not printed there; the occupations are projections on one shell of localized orbitals. For step 21: I. Timrov et al., Phys. Rev. B 102, 235159 (2020), arXiv:2010.13485, eqs. (19)–(22) define the Löwdin-orthogonalized orbitals, over all states of all atoms; their derivatives start at eq. (23), and the derivative of `O^{−1/2}`, eq. (24), is solved in the section after it.
- **S4:** C. D. Sherrill, "Counterpoise Correction and Basis Set Superposition Error" (2018), `vergil.chemistry.gatech.edu/static/content/cp.pdf`: eqs. (1)–(3), (5)–(9). Its `E_BSSE` is negative; the oracle and QE print the opposite sign.
- Not opened: the three papers listed for the user. Their bibliographic data are from Crossref.

**E3. Stored oracle data used.** The cells named under O14 from `bench/results/oracle_cache/` at 8871d5f1; no ONIOM or counterpoise cell exists. Captures: F4, `water_rhf_631g_field_1e10`, `water_rhf_631g_charges_1e10`, `water_rhf_631gs_hubbard_1e10`, `o2_uhf_631gs_hubbard_1e10`.
