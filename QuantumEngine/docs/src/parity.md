# Parity with the oracle

QuantumEngine is compared with the Rust `quantum_engine` on its reading of input files, its
converged SCF energies (J/K paths, smearing, field, Hubbard U, populations) and the DFT grid and
functional resolution. Where the oracle has no value, a case is checked against an independent
reference or against QuantumEngine's own exact run. The cases below are known to differ. Each is listed with the input that shows it and what each program
gives.

## Input words

| input | QuantumEngine | oracle | cause |
|---|---|---|---|
| a word holding the Kelvin sign U+212A, such as `bacK` for `back` | not recognized (`nothing`) | recognized: Rust's `to_lowercase` maps U+212A to `k` | the word lookups lowercase ASCII bytes only |
| the exact-exchange fraction of `libxc_hgga` or `libxc_hmgga` beyond the `Float64` range, such as `1e400` | not a number (`method_word` returns `nothing`) | `inf` (`-1e400` gives `-inf`) | the fraction is read with Parsers.jl's `tryparse(Float64, ·)`, which rejects an out-of-range decimal as Julia's `tryparse` does; Rust's `f64` parser rounds it to an infinity |
| a keyword and its value separated by a Unicode white space other than space or tab, such as `charge` U+00A0 `1` | one unknown word `charge` U+00A0 `1`: an error in strict mode, an `:unknown_keyword` warning in lenient mode, and the charge stays 0 | two words: the charge is 1 | the input lines are split on spaces and tabs only; the oracle's `split_whitespace` splits on every Unicode white space |

## Defaults

| input | QuantumEngine | oracle | cause |
|---|---|---|---|
| an SMD solvation block without a probe radius | `probe_radius` = 0.40 Å = `0.7558904498503081` bohr | `0.7558903954315693` bohr, relative difference 7.2e-8 | QuantumEngine converts with `Units.ANGSTROM_TO_BOHR` (CODATA 2018, 0.529177210903 Å per bohr); the oracle's SMD module divides by its own constant, 0.529177249 Å per bohr (`smd.rs`), which it also uses for a YAML `probe_radius` and for the solvent-accessible surface's 1.4 Å probe |

## Methods

| input | QuantumEngine | oracle | cause |
|---|---|---|---|
| `compute_mode hybrid`, and what `gpu` moves | `hybrid`: the exchange-correlation potential on the device, J and K on the CPU; `gpu`: the density-fitted J and K on the device as well ([Graphics processors](@ref)) | in a build with the feature `gpu` the two words are the same: the fitted J and K and the density on point grids are moved | the two parts pay off at different sizes, so each word names one choice |
| the numbers of a run on a device | in the element type of the basis set, `Float64` where the device has it; a `Float64` basis set on Metal is an error | `Float32` for everything on the GPU (`gpu/dft_grid.rs`) | an energy in `Float64` agrees with the CPU's to the thresholds of the run |
| `compute_mode gpu` without a GPU | an error, which names the keyword `backend` | a message, and the run goes on on the CPU (`scf/ri_j.rs:63-94`) | a run does what the input says or stops |
| density-fitted exchange without density-fitted Coulomb (`ri_k` set, `ri_j` not), `HartreeFock(RIK(aux))` | exact J (`coulomb!`) and RI-K (`ri_exchange!`) on `aux` | exact J and K: `ri_k` is read only when `ri_j` is set (`scf/scf_cycle.rs:672-694`) | `RIK` is beyond the oracle, which runs exact J/K when only `ri_k` is set; it is tested against QuantumEngine's exact run ("ri: rik") |
| Gaussian smearing: beyond the oracle (Fermi–Dirac only, no smearing-type keyword); Julia API only, `SCFOptions(smearing = :gaussian, smearing_width = σ)` | occupations `½ erfc((ε − μ)/σ)` with the order-0 Methfessel–Paxton entropy term (`docs/src/scf.md`, "Smearing") | none: `scf/occupations.rs` has Fermi–Dirac functions only, Gaussian smearing is named only in its module comment (`:4`), and the keyword `smearing`/`smear <T>` takes a temperature, with no smearing-type keyword (`input/parser.rs:165-166`; the structured input's `scf.smearing` likewise, `input/parser.rs:766`) | the step-04 decision to build Gaussian smearing; an input keyword for it would be a change to the input format |
| molecular-dynamics input: beyond the oracle | `run md` or `run bomd` with `time_step`, `max_steps`, `thermostat`, `thermostat_chain_length`, `thermostat_tau`, `remove_drift` and `trajectory_file`, or the structured map `bomd`; `md_seed` is QuantumEngine's own. The defaults are those of `MDOptions` | none: `MANUAL.md:592-596` and `:806-833` describe the keywords, and the parser reads none of them; the manual's default thermostat is `nve` | the keywords follow the manual; its `compute_vacf` and `compute_vdos` do not exist here |
| molecular dynamics at constant energy (`:nve`) with a positive temperature | starts from Maxwell–Boltzmann velocities at that temperature; at 0 K from rest | starts every NVE run at rest (`dynamics/bomd.rs:110-140`) | a temperature that is given is used |
| molecular dynamics with stochastic velocity rescaling (`:csvr`) | `BussiThermostat`: half a rescaling before and half after the step | one rescaling after the step, from another random sequence (`dynamics/thermostat.rs:148-197`) | both sample the same distribution; only averages can be compared |
| the Nosé–Hoover chain of a run (`:nhc`) | one substep with the three weights of Martyna et al. (1996) | three equal substeps without weights (`dynamics/thermostat.rs:67-141`) | the weights raise the order of the chain's own splitting; the parity items take the oracle's |
| a thermostat's relaxation time below 5 fs | the value given | raised to 5 fs without a message (`dynamics/bomd.rs:180`) | the input means what it says |
| an unknown thermostat word | an error | the chain of length 3 (`dynamics/thermostat.rs:20-34`) | the same |
| a chain of one thermostat (`nose_hoover`) | `NotImplemented`, which names `:nhc` | a chain of 2 (`dynamics/thermostat.rs:50-63`) | a run with one thermostat would silently become one with two |
| degrees of freedom of a molecule whose start geometry is linear, three atoms or more | `3n − 6` | `3n − 5` (`dynamics/bomd.rs:84-108`) | the molecule bends during the run, and then its angular momentum has three independent components |
| removal of drift | once, from the start velocities; velocity Verlet and the thermostats conserve both momenta | in every step (`dynamics/bomd.rs:203-292`) | nothing is left to remove: the angular momentum of water stays at 6.5e-11 atomic units over 20 steps |
| negative values of the velocity spectrum | returned as computed | set to 0 (`dynamics/analysis.rs:203-245`) | they show the side lobes of the finite length |
| the SCF of a `freq` or `optfreq` run (`freq_from_input`) | converged to the energy threshold `1e-10` whatever `scf_convergence` says; the Hessian is analytic, from that SCF | the reference SCF takes the input's `scf_convergence`; the displaced SCFs of its numerical Hessian take `1e-10` (`vibrations/hessian.rs:134`) | the oracle has no displaced SCFs to tighten here; one SCF must be tight enough for the second derivatives |
| the log of a `freq` or `optfreq` run | the `[OPT]` step lines of `optfreq`, then the frequency table, the thermochemistry section, the infrared table and the final results | the calculation summary, the SCF iterations and the banners of the runner as well (`runners/vibrations.rs:11-136`); its infrared table is printed by the spectroscopy run, not by `freq` | the tables are the part the parity items compare; the summary and iteration lines belong to the run log of the SCF |
| the infrared table of a `freq` run | one row for each mode at 50 cm⁻¹ or above, numbered as in the frequency table, with the intensity from the atomic polar tensor | the same rows (`spectroscopy/ir.rs:113-131`), with intensities from two SCFs per mode at a displacement of 0.01 (`:30-76`) | intensities by automatic differentiation replace the finite differences, as for the Hessian |
| the superposition-of-atomic-densities guess: beyond the oracle; `guess sad` (with `guess_charges`, `guess_spins`) or `SADGuess()` | the block-diagonal sum of spherically averaged atomic RHF densities, spin-split per atom for an unrestricted reference (`docs/src/scf.md`, "Starting guesses") | none: the oracle's guesses are the core Hamiltonian (`scf/guess.rs:11`) and GWH (`scf/guess.rs:23`); its initial density (`scf/scf_cycle.rs:310-315`, called at `:415`) is GWH, and the restart fallback logged as "Falling back to SAD guess" (`scf/scf_cycle.rs:499-500`) also takes that GWH density; the module header of `scf/guess.rs` calls its guesses "SAD-like" | `SADGuess` is beyond the oracle; converged energies equal the GWH start's (item "sad: same state as gwh") |
| an explicit `uhf` method on a singlet (`scf_from_input` and every other job of an input file) | the unrestricted reference runs; the closed-shell energy equals the restricted one within 1e-8 Ha | the oracle runs RHF on a singlet whatever the method word | QuantumEngine takes the reference from the input's method (`restricted`, `unrestricted` or the automatic one by multiplicity); the oracle chooses by multiplicity alone (`parser.rs:1127`) |
| restricted open-shell Hartree–Fock (ROHF): beyond the oracle | `RestrictedOpenReference` and its effective Fock operator `rohf_fock!` (Roothaan's blocks, Guest–Saunders canonicalization by default; `docs/src/scf.md`, "The restricted open-shell Fock operator"); its SCF run (`scf_step!`, one Roothaan solve of the effective Fock matrix per iteration, DIIS on its off-diagonal blocks) and the input method `rohf` (`docs/src/scf.md`, "The restricted open-shell run") | none: ROHF appears only in the GUI (`src/gui/app.rs:291`, `src/gui/panels/sidebar.rs:593`, `src/gui/file_io.rs:91` writes `method rohf`); the parser maps `rhf`, `hf` and `uhf` to RHF (`src/input/parser.rs:1127`) and rejects any other name, `rohf` included, as "Unknown method" (`:1165`); nothing under `src/scf` names ROHF | no oracle value exists; the off-diagonal blocks are checked against central differences of the energy along each rotation type (item "rohf: blocks are the energy gradient"), the canonicalization and the closed-shell limit exactly (items "rohf: canonicalization", "rohf: closed shell"); the run is checked against the independent direct minimization of `test/reference/fermi/rohf.jl` (OH/6-31G within 1e-9 Ha, and O2/6-31G at the stationary point that minimization's first start also reaches, with the lowest one reached from rotated orbitals; item "rohf: independent reference"), against RHF on a closed shell and against UHF from above |
| restricted open-shell Kohn–Sham (ROKS): beyond the oracle | `run_scf(RestrictedOpenReference(), mol, bs, KohnSham(spec, jk))`: the Kohn–Sham `F_α`, `F_β` of `KSBuilder` in `rohf_fock!` (`docs/src/scf.md`, "The restricted open-shell Kohn–Sham run"); Julia API only, the input file converts Hartree–Fock methods only | none: the oracle has no restricted open-shell method of any kind (the ROHF facts above), and its Kohn–Sham methods run through RHF or UHF | no oracle value exists; the blocks are checked against central differences of the ROKS energy for PBE and B3LYP (item "roks: blocks are the energy gradient"), the closed-shell limit against RKS and the one-electron limit against UKS (items "roks: closed shell equals rks", "roks: h atom"), the energy against UKS from above (item "roks: above uks"); a double hybrid, smearing and stability analysis are refused (item "roks: refused"); the energies of O2 and OH in 6-31G (PBE, B3LYP) are checked against the direct minimization of `test/reference/fermi/roks.jl`, which shares QuantumEngine's grid and PureXC for the exchange-correlation term (item "roks: independent reference") |
| a geometry line with an element above argon (`Cu`, `Zn`, …) | accepted: `Cu` and `Zn` parse and run in def2-svp | `Unknown element: Cu` and exit code 1 before any SCF (`src/system/periodic_table.rs:4-33` stops at `"AR"`, `src/input/parser.rs:591-592`) | the oracle's element table ends at Z = 18; the Zn and Cu open-shell cases have no oracle value and are checked against independent references and the convergence tests |
| a uniform electric field (`field`, `electric_field`) | the field enters F only: `F += Σ_k f_k D_k` with `D_k` the dipole matrices about the origin, the one-electron energy stays field-free, and `field = Σ_k f_k (tr(P D_k) − Σ_A Z_A R_A,k)`, the energy of the electrons and the nuclei, is its own energy term (Lai and Matthews, arXiv:2604.01189, eqs. (4), (5) and (7)); the core and GWH guesses and the iteration-0 mix `½F + ½H` do not see it | the oracle adds `Σ_k f_k D_k` to the core Hamiltonian before the cycle (`scf/scf_cycle.rs:347-358`), so its guesses and the iteration-0 mix see the field; it leaves out the energy `−Σ_k f_k Σ_A Z_A R_A,k` of the nuclei | the densities agree, and the oracle's energy is QuantumEngine's plus `Σ_k f_k Σ_A Z_A R_A,k`: water/6-31G at 0.01 au along z, where the nuclear term is zero, `energy_tol = 1e-10`, run minus capture −7.7e-13 Ha (item "field: oracle parity"). Without the nuclear term `−dE/df` is not the dipole moment and the energy of a neutral molecule depends on the origin (items "field: total dipole", "field: translation") |
| a uniform electric field under an unrestricted reference or density fitting | `WithField` applies the field to both spins and to every J/K path | the oracle reads `electric_field` in `scf/scf_cycle.rs` only (parsed at `input/parser.rs:194-200`, `:772-777`), the restricted cycle, so its unrestricted cycle (`scf/uhf.rs`) does not apply it; not confirmed by running the oracle | beyond the oracle; closed-shell water with the field, unrestricted minus restricted -4.3e-14 Ha (item "field: unrestricted") |
| the cut bonds of an ONIOM model | found once, at the first geometry, and held for the run (`Embedding.ONIOMPartition`); ghosts take no part | searched again at every geometry (`oniom/mod.rs:155-201`), ghosts included | the energy of the oracle jumps when a distance crosses the threshold during an optimization; at one geometry the links are the same |
| the covalent radii of the ONIOM link rule | those of Cordero et al. for every element to Cm (`Units.covalent_radius`) | eight elements, 1.00 Å for every other (`oniom/mod.rs:140-153`) | H, C, N, O, F, P, S and Cl have the same values, so the links and `g` agree for molecules of these; Si is 1.11 Å and Fe 1.32 Å |
| the interaction energy of a complex beside external charges | without the repulsion of the charges among themselves | contains it `−(n − 1)` times for `n` fragments (`scf/bsse.rs:78-89`) | a constant that is no interaction of the fragments: two hydrogen molecules 500 bohr apart beside two charges of repulsion −0.047 Ha interact by 7.7e-13 Ha (item "counterpoise: h2 dimer") |
| an ONIOM layer whose method is not listed in the oracle's layer table (TPSS, MP2, coupled cluster, the double hybrids) | an error for a word that is no method; every method `scf_from_input` runs is a layer of a single point, with its correlation energy, and Hartree–Fock, the functionals without a PT2 term and MP2 are layers of an optimization, which refuses the double hybrids | Hartree–Fock without a message, or a double hybrid without its PT2 term (`oniom/mod.rs:225-248`) | the oracle's layers are other methods than the input names |
| the optimization of an ONIOM energy | `oniom_optimize_from_input`: the optimizer of `optimize_from_input` with the constraints of the input, and the components of the final energy | Cartesian BFGS without constraints, `converged: true` and 0 steps whatever happened, then an SCF with the input's own method (`runners/geom_opt.rs:30-81`) | a result states whether it converged |
| fragment charges in a counterpoise run | each fragment has its charge and multiplicity; without them only a neutral singlet is accepted | every fragment takes the charge and multiplicity of the whole system (`scf/bsse.rs:57`, `:70`) | an ion pair in a neutral system is computed from its ions |
| what a Hubbard U acts on | the `2l + 1` functions of pure angular momentum of the d and of the f shells, one block per atom and `l` (`projection = :spherical`, the default; Cococcioni and de Gironcoli, Phys. Rev. B 71, 035105 (2005), project on the orbitals of a localized shell); the oracle's form is `hubbard_projection cartesian` | all Cartesian components of the d and f shells of an atom, 6 and 10 per shell (`scf/hubbard.rs:19-33`), so U also acts on an s function per d shell and three p functions per f shell | [CuCl4]²⁻ (UHF/def2-SVP, U = 4 eV on Cu): the oracle's form counts 12.62 electrons in the d and f shells of Cu, their pure functions hold 9.24, and `E_U` is 0.1723 Ha against 0.0198 Ha |
| the energy of a rotated molecule with a Hubbard U | unchanged with the default projection | depends on the orientation: `S^{1/2}` of the Cartesian basis does not follow a rotation, which mixes normalized Cartesian d functions by a matrix that is not orthogonal | turning [CuCl4]²⁻ by 45° changes `E_U` of the oracle's form by 4.5e-5 Ha at the same density, and turning O2 (UHF/6-31G*, U = 4 eV on O) by 0.7 rad about (1, 2, 3) its total energy by 9.1e-5 Ha; with the default projection the changes are below 1e-16 and 4.0e-13 Ha (items "hubbard: copper in four charges", on Cu²⁺ in the field of four charges, and "hubbard: rotation") |
| a Hubbard U on a nearly linearly dependent basis | the correlated orbitals are Löwdin orbitals under the run's `lenient`: an overlap eigenvalue below the orthogonalizer's threshold throws a `NumericalError`, or is raised to the threshold and logged under `lenient` | `S^{1/2}` with eigenvalues in `[−1e-12, 1e-12)` raised to 1e-12 and a panic below −1e-12, on every Fock build (`scf/hubbard.rs:15`, `math/linalg.rs:192-215`) | the orthogonalizer rules of `docs/src/scf.md`; the two `S^{1/2}` agree to rounding for a well-conditioned basis |
| `mpw2plyp` (`DFT.resolve_functional`) | PureXC's `mpw2plyp()`: mPW91 exchange (0.45), LYP correlation (0.75), exact exchange 0.55, PT2 fractions (0.25, 0.25), the published definition | B88 exchange (Libxc 106) and LYP (131), exact exchange 0.55, c_MP2 0.25 (`runners/mod.rs:250-280`) | the oracle's exchange is B88, not mPW91; QuantumEngine has no energy parity with the oracle for this method |
| `dsd-pbep86` (`DFT.resolve_functional`) | PureXC's `dsd_pbep86()`, parameter set B of Kozuch and Martin (2011): PBE exchange 0.30, P86 correlation 0.43, exact exchange 0.70, PT2 fractions opposite-spin 0.53 and same-spin 0.25 | PBE exchange (101) and P86 (132), exact exchange 0.68, correlation weight 1 − 0.46, one PT2 coefficient 0.46 on the whole MP2 energy (`runners/mod.rs:275`, `runners/single_point.rs:237`) | the oracle's parameters are neither published set; QuantumEngine has no energy parity with the oracle for this method |
| `pbe-vdw`, `b88-vdw` (`DFT.resolve_functional`) | vdW-DF: PBE or B88 exchange, PW92 correlation and the nonlocal correlation of Dion et al. (2004); `FunctionalUnavailable` (Track B B13) until PureXC has the nonlocal correlation | plain PBE (101, 130) and BLYP (106, 131), no van der Waals term (`runners/mod.rs:269-270`) | the method names denote vdW-DF (Klimeš et al. 2010); the oracle drops the nonlocal term |
| `scan`, `m06l`, `m062x`, `b97x-d`, `wb97m-v` (`DFT.resolve_functional`) | `FunctionalUnavailable` naming what QuantumEngine lacks: a registry entry (`scan`, `m06l`, `m062x`), range-separated exact exchange (`b97x-d`, `wb97m-v`, Track B steps B10–B12) and the VV10 nonlocal term (`wb97m-v`) | Libxc functionals through rustxc (`runners/mod.rs:250-280`) | QuantumEngine does not yet evaluate these methods; the oracle does |
| a grid level outside 0–4 (`DFT.grid_level_spec`, the input's `grid_level`) | `ArgumentError` with the prefix `dft:` | (75, L302), the grid of level 1, without a message (`dft/grid.rs` `get_grid_params`) | fail-fast: the run asked for a grid that does not exist |
| an MP2 frozen-core count at or above an occupied count (`FrozenCore(n)` or the default) | `ArgumentError` from `ri_mo_integrals` and `mp2` | a warning, and no orbital is frozen (`correlation/mp2.rs:37-40`) | fail-fast: the run asked for a frozen core it cannot have |
| the default MP2 frozen core of an atom with `Z > 54` | `ArgumentError` naming `Z`; `FrozenCore(n)` gives the count | 0 for the atom (`correlation/mp2.rs:206`) | the oracle's table ends at Z = 54 and freezes nothing beyond it |
| an MP2 pair term with `\|ε_i + ε_j − ε_a − ε_b\| ≤ 1e-14` | added | skipped (`correlation/mp2.rs:129`, `:158`, `:188`) | a gapped reference has no such term; the oracle's skip changes no energy it can converge |
| `ccsd` against `ccsd(t)` | `ccsd` stops after CCSD; `ccsd(t)` adds the triples | the (T) correction is computed and added for both | the words name two methods |
| `rpa` | the Kohn–Sham energy plus the correlation, and a second line with the Hartree–Fock energy of the PBE0 orbitals plus the correlation | the first total only | the second is the standard direct RPA total, without the functional's own correlation |
| `bws2` | the published equation, invariant to a rotation of degenerate orbitals; the oracle's pair equation is `bws2(...; variant = :pair)` | one shift per pair of orbitals | see the BWs2 defect below |
| the DIIS of an unrestricted run | one DIIS for both spin channels: one set of coefficients from the errors of both channels together, applied to both Fock matrices (`docs/src/scf.md`, "Unrestricted runs") | one DIIS per channel, each with its own coefficients (`src/scf/uhf.rs:354-392`) | separate coefficients combine each spin with a different mixture of the other spin's densities and can stall short of self-consistency: the O2 triplet with U = 4 eV on O held `‖FPS − SPF‖` at 1.7e-8 and did not converge in 50 iterations; the converged energy is unchanged |
| the DIIS coefficient limit, `Σ\|c_i\| ≤ 4` | raised to 1000 while the newest error norm is below 1e-2, in a run from a given density from its first iteration and in any other run from the 0-based iteration 24 on (`docs/src/scf.md`, "DIIS near convergence") | 4 in every iteration (`src/scf/diis.rs:68`) | an iteration that shrinks the error by `ρ` per step needs `Σ\|c_i\| = (1 + ρ)/(1 − ρ)`, above 4 for `ρ > 0.6`, so the oracle's rule turns DIIS off for slowly converging runs. Of 920 H3 geometries (UHF/STO-3G, 50 iterations) 438 do not converge under it and 27 with the raised limit; the 482 that converge under it keep their energies |
| the first iterations of a run from a given density with a first commutator norm below 1 | the mixing schedule starts at its iteration 3, without the core Hamiltonian (`docs/src/scf.md`, "The run") | `½F + ½H` at iteration 0 (`src/scf/scf_cycle.rs:554`) | the mixing discards the density the run starts from; the converged answer is the same |
| the atomic masses of the vibrational analysis and the thermochemistry (`analyze`, `thermochemistry`), in a solvent or not | the most abundant isotope; `average_masses = true` takes the standard atomic weights, and `freq_from_input` does so | the standard atomic weights (`vibrations/mod.rs:33-35`) | a molecule vibrates with the masses of its isotopes, not with an average; water in RHF/STO-3G and C-PCM moves by 0.19 to 0.39 cm⁻¹ between the two. Parity items pass `average_masses = true`; the solvated frequencies then agree with the capture to 0.003 cm⁻¹. The two tables of atomic weights differ in the last digits for 15 of the elements up to Zn (`docs/src/vibrations.md`) |
| the modes that `thermochemistry` counts | those above 1 cm⁻¹ (`min_frequency`), with no upper cut | those above 1 cm⁻¹ (`vibrations/thermo.rs:44`, `:86`), without the terms of modes with hν/kT ≥ 50 (`:90`) | the threshold is the oracle's, not the 50 cm⁻¹ of the specification of step 08; a dropped term is about 1e-20 R |
| the conversion to infrared intensities (`ir_intensities`) | 974.8801118 km/mol, from CODATA 2018 | the literal 974.8801 (`spectroscopy/ir.rs:72`) | 1.2e-8 relative |
| which modes get an infrared intensity (`ir_intensities`) | every vibration, an imaginary one included | none below 50 cm⁻¹ (`spectroscopy/ir.rs:45`) | the polar tensor gives them all at no cost; the table of a `freq` run lists the oracle's rows |
| the rigid motions of the vibrational analysis (`analyze`) | rotations about the principal axes, two for a linear molecule; the vibrations are the eigenpairs that overlap least with the rigid motions, the others are in `tr_eigenvalues` | rotations about x, y and z, vectors of norm below 1e-6 dropped (`vibrations/mod.rs:63-106`); all `3N` eigenpairs, those below 50 cm⁻¹ labeled T/R (`:155-179`) | a soft vibration below 50 cm⁻¹ is not mistaken for a rigid motion |
| the Hessian with density fitting (`hessian` on `RIJ`, `RIJK` or `RIK`) | the second derivative of the fitted energy, without the derivative of the discarded eigenvectors of the exchange metric: on water RHF/STO-3G, with the rounding of the fit, up to 1.1e-6 Ha/bohr² and 1.1e-3 cm⁻¹ at the default cutoff | central differences of its gradient with the input's SCF options (`vibrations/hessian.rs`, `get_gradient`); no density-fitted frequency capture is stored, so the two are not compared | the gradient leaves the same term out, so the Hessian is its derivative to that size |
| the van der Waals radii of a solvent cavity (`Solvation.build_cavity`) | Bondi's radii; for the main-group elements Bondi does not list, those of Mantina et al. (2009); an element in neither is an `ArgumentError` that asks for `radii` | the same up to Ca; 1.50 Å for every element above, without a message, also for Cu and Zn, which Bondi lists as 1.40 and 1.39 Å (`solvation/grid.rs:88-114`) | a silent default radius gives a solvation energy without a basis |
| the switching function of a solvent cavity: beyond the oracle; `pcm_switching iswig` (`switching` in the structured formats), `CavityOptions(switching = :iswig)` | Gaussian surface charges that are switched off smoothly where spheres overlap (Lange and Herbert 2010): the energy is continuous along a geometry change, and its gradient is that of the energy | point charges and a hard cut only (`solvation/grid.rs:55-70`): the energy jumps where a point is covered or uncovered, which the gradient does not know | `none`, the default, is the oracle's cavity |
| the points per sphere of a solvent cavity (`pcm_grid`) | every order of `DFT.lebedev_orders`; another number is an `ArgumentError` that lists them | 6, 14, 26, 50, 110 and 302; every other number, 194 among them, means 110, without a message (`solvation/grid.rs:22-30`) | a silent change of the input's grid |
| the OH radical in a solvent (`oh_uhf_631g_pcm_1e10`) | the minimum, −75.371620940995 Ha, with Newton steps (`newton_below`): the octahedral grids give the energy a fourfold dependence on the direction of the π hole about the bond | −75.371619965816 Ha, the extremum with the hole along x, 9.8e-7 Ha higher | a stationary point is not a minimum; with the hole turned to x QuantumEngine's energy agrees with the capture to 2e-10 Ha (item "solvation oracle: energies") |
| a ghost atom in a solvent cavity (`Solvation.build_cavity`) | no sphere | a sphere of 1.50 Å, the radius of an atomic number outside its table (`solvation/grid.rs:33-39`, `:88-114`) | a ghost has basis functions and no nucleus, so it is not part of the solute |
| the default guess of an unrestricted run (`DefaultGuess`) | the GWH guess in both channels; `CoreGuess()` gives the oracle's start (`docs/src/scf.md`, "Unrestricted runs") | the core guess in both channels, column 0 of the β orbitals scaled by 0.99 when `n_α ≠ n_β` (`src/scf/uhf.rs:56-61`) | aufbau from the core orbitals puts OH, NH2 and H2O+ (6-31G) in symmetry-constrained saddle points of the UHF energy, 0.067 to 0.155 Ha above the ground state that the GWH guess reaches; only rounding noise leads away from them, so the state a run ends in depends on the machine |
| the default guess of a restricted run (`DefaultGuess`) | the superposition of atomic densities, and no start-up iterations of the mixing schedule (`docs/src/scf.md`, "The default guess"); `guess gwh` or `GWHGuess()` gives the oracle's start and its iterations | the GWH guess, with `½F + ½H` at iteration 0 (`src/scf/scf_cycle.rs:537-563`) | from the GWH guess C32H66 (PBE, 6-31G) diverges and tetraglycine takes 71 iterations, against 15 and 22 |
| Newton steps on the orbitals of an unrestricted Hartree–Fock run (`newton_below`) | truncated Newton–CG steps with a backtracking line search on the orbital gradient and the Hessian products of `orbital_hessian_product!`, from the first iteration below the threshold (`docs/src/scf.md`, "Newton steps") | none: at 8871d5f1 `src/scf` has no second-order or Newton step | beyond the oracle; the step against the exact Newton step of the dense Hessian ("newton: step is the newton step of the dense hessian"), the gradient against the energy slope, and [CuCl4]2− converged from the SAD start where Roothaan–DIIS stalls (`bench/survey/open_shell_sad.jl`) |
| the stability analysis of a converged Hartree–Fock result (`stability`; `run_scf(…; stability = :check)` and `:follow`): RHF → RHF, RHF → UHF and UHF → UHF | the lowest eigenvalues of the real orbital Hessian by Davidson's method on Hessian–vector products from the run's J/K builder, and the rerun along an unstable mode (`docs/src/scf.md`, "Stability analysis") | none: at 8871d5f1 `src/scf` has no stability analysis, orbital Hessian or second-order SCF; its only "stability" strings are the messages of the UHF auto-stabilizer (`scf/uhf.rs:260-286`) | beyond the oracle; checked against second central differences of the energy on every J/K path ("stability: product is the second derivative"), Davidson against the full Hessian, and the RHF → UHF instability of H2/6-31G at 4 bohr, followed to the energy of a broken-symmetry UHF start ("stability: h2 stretched") |
| the stability analysis of a restricted open-shell result (`stability` with `kind = :rohf`, `ROHFStabilityWorkspace`): ROHF → ROHF | the lowest eigenvalues of the real orbital Hessian of the ROHF energy over the closed–open, closed–virtual and open–virtual rotations, by Davidson's method on Hessian–vector products from the run's J/K builder (`docs/src/scf.md`, "Stability analysis"); a result whose orbitals are not one shared set with leading occupations is an `ArgumentError` | none: the oracle has no ROHF and no stability analysis | beyond the oracle; the product is checked against second central differences of the ROHF energy on every J/K path, at a stationary and at a rotated, non-stationary point ("stability: rohf product is the second derivative"), Davidson against the full Hessian, the saddle point and the lowest point of O2/6-31G ("stability: rohf o2") and the RHF Hessian spectrum on a closed shell ("stability: rohf closed shell") |
| a nucleus on a point charge, or two point charges at one position, in the nuclear repulsion (`System.nuclear_repulsion`, which the SCF energy and its gradient use) | an `ArgumentError` naming the atom and the charge, or the two charges | an infinite `V_nn`: the term divides by a zero distance (`scf/utils.rs:293-313`) | fail-fast: a coinciding pair has no finite energy; at any other distance both hold the nuclei, the nucleus–point-charge and the point-charge pair terms (item "rhf: oracle parity with point charges") |
| the electron count of smeared occupations (`SCF.occupations!`) | after the bisection, one step `g f_i ← g f_i + g f_i (1 − f_i) δ` makes `Σ g f_i` equal the electron count within `2 γ_(n+1) N`, `γ_k = k eps/(1 − k eps)` (`docs/src/scf.md`, "Smearing") | the bisection stops at `|Σ f − n| < 1e-9` and the occupations are not renormalized (`scf/occupations.rs:9-46`) | `Gradients.energy_weighted_density!` checks the occupation sum against a rounding bound, which the bisection alone misses by up to one ulp of μ times `dN/dμ` |
| two nuclei, or a nucleus and a point charge, closer than 1e-12 bohr in the nuclear-repulsion gradient (`Gradients.nuclear_repulsion_gradient!`) | an `ArgumentError` only at exactly zero distance (two coinciding nuclei, or a nucleus on a point charge); any distance above zero, however small, is differentiated; two coinciding point charges do not throw, since their term does not depend on the nuclei | every pair within 1e-12 bohr is skipped, adding nothing (`gradients/nuclear.rs:38`, `:63`) | fail-fast: a coinciding pair has no finite energy; a pair closer than 1e-12 bohr but apart has a finite energy, which QuantumEngine differentiates |
| a Kohn–Sham run, `KohnSham(spec, jk)` at grid level 1, of `lda`, `pbe`, `blyp`, `b3lyp` or `pbe0` | the PureXC functional on QuantumEngine's grid (75 Mura–Knowles radial points, the 302-point Lebedev rule, Becke partition) | the Libxc-port functional on the oracle's grid (`dft/vxc.rs`) | energies agree to rounding for LDA (water/6-31G, 2e-13 Ha) and to 6e-7 to 1.5e-6 Ha for the gradient-corrected functionals on water, 1.5e-5 and 2.9e-5 Ha for the O2 triplet (pbe, b3lyp); the gradient-corrected residual is the oracle's AO screening (`dft/vxc.rs:221`, "Kohn–Sham residuals against the oracle" below); no test pins it, item "ks: oracle lda capture" covers LDA |
| the gradient of a double-hybrid run (`b2plyp`, `dsd_pbep86`, `mpw2plyp`), `Gradients.gradient` or `GradientWorkspace` | a `NotImplemented`; `Correlation.MP2Evaluator`, `gradient_from_input` and `optimize_from_input` give the gradient of the whole energy | the SCF-part gradient without the PT2 term: `compute_gradient_result` has no MP2 term, which the optimizer alone adds (`gradients/total.rs:13-96`; `optimization/optimizer.rs:112-135`) | fail-fast: the gradient of the SCF part alone is not the gradient of the double-hybrid energy; item "ks gradient: double hybrid" |
| a constrained optimization (`freeze_atom`, `freeze_bond`, `freeze_angle`, `freeze_dihedral`; `optimize(…; constraints)`) | the redundant-internal optimizer with a KKT step per iteration, six rigid motions added when an atom is frozen, each line-search trial restored onto the constraints, convergence on the projected gradient (`docs/src/geometry.md`, "Constraints") | Cartesian BFGS: the gradient projected onto the constraints, frozen atoms zeroed, the geometry restored before each evaluation (`optimization/constraints.rs`, `optimization/optimizer.rs`; `runners/geom_opt.rs` selects `OptimizationMethod::BFGS`) | the default optimizer is the redundant-internal one; the steps differ and the constrained minima agree: item "constraints: oracle" holds the final energies of the captures `h2_freeze_atom_opt`, `h2_freeze_bond_opt` and `water_freeze_angle_opt` within 5e-9 Ha (measured at most 3.24e-10) and the held values within 1e-6 |
| a constrained optimization with `CartesianBFGS` | the inverse Hessian, started at the inverse of the simplified Lindh model (the default; `initial_hessian = :lindh` starts from the true Lindh form), the step `min ½ dᵀ H d + gᵀ d` subject to `B_c d = −r` by the range-space solve `(B_c H⁻¹ B_cᵀ) λ = r − B_c H⁻¹ g`, `d = −H⁻¹ (g + B_cᵀ λ)`, capped at 0.10 bohr per atom, each line-search trial restored onto the constraints, the BFGS update of the inverse Hessian, convergence on the projected gradient | the inverse Hessian with the rows and columns of frozen atoms zeroed (`optimization/optimizer.rs:237-248`), the gradient projected onto the constraints (`:170`) and the geometry restored before each evaluation (`:85`) | the oracle's projection has no step that satisfies a bond, angle or dihedral to first order; item "constraints: cartesian bfgs" holds the same constrained minima as `RICOptimizer` within 1e-10 Ha on Morse models, and "constraints: oracle" the captures' final energies within 5e-9 Ha |
| a constrained optimization with `CartesianLBFGS` | an `ArgumentError` naming `CartesianBFGS()` and `RICOptimizer()` | the gradient projected onto the constraints and the geometry restored before each evaluation; its CLI never runs L-BFGS | an L-BFGS holds no Hessian to pose the constrained step with; item "constraints: lbfgs refuses" |
| the NEB of an input (`neb_from_input`, `neb`) | the oracle's 30 fixed steps of 0.1 from the same linear band, forces and tangent of the oracle (improved tangent, climbing image of highest interior energy), each interior image on its own evaluator that warm-starts from that image's previous density; an open-shell band runs the SCF with `newton_below = 1e-2` | `optimize_neb` (`optimization/neb.rs`), the SCF of each image warm-started from its previous density, rayon over images, each SCF stopped at |ΔE| < 1e-6 | the oracle's H3 band does not converge in 30 steps and QuantumEngine's SCF also holds the commutator and density thresholds, so the two unconverged bands differ by the SCF noise of 30 steps: item "neb: oracle" holds the image energies within 5e-5 Ha (measured 4.45e-5) and the geometries within 2.5e-4 Å (measured 2.14e-4) |
| the start Hessian of the TS search (`saddle_point`, `ts_from_input`) | the exact SCF Hessian at the start geometry; `hessian = :model` gives the oracle's | the simplified Lindh model (`optimization/optimizer.rs:375-377`) | on H3 UHF/STO-3G from the start of the capture `h3_ts_sto3g` the exact start converges in 9 steps to a first-order saddle 4.8e-7 Ha below the capture's last energy (the oracle stops after 19 steps at `‖g‖` = 4.85e-4). With `hessian = :model` the search reaches the same saddle in 9 steps and returns `:wrong_index`, because the updated model has no negative eigenvalue there; its step count is not the oracle's, so its time is not compared with the oracle's |
| the Hessian update of the TS search (`bofill_update!`) | Bofill's combination `φ` SR1 + `(1 − φ)` PSB, `φ = (ξᵀs)²/((ξᵀξ)(sᵀs))` | the same weights with `H + ξξᵀ/(ξᵀs) − (Hs)(Hs)ᵀ/(sᵀHs)` in the place of SR1 (`optimization/optimizer.rs:519-553`) | SR1 meets the secant condition `H s = y` and the oracle's first term does not, so neither does its update; item "bofill: secant and symmetry" |
| rigid motions in the TS search and the IRC (`saddle_point`, `irc`) | the Hessian reduced to the space orthogonal to the rigid motions, whose number follows from their rank | TS: `P H P` with six rigid motions projected out and eigenvalues within 1e-7 of zero dropped (`optimization/optimizer.rs:399-403`, `:555-613`); IRC: none removed (`optimization/irc.rs:136-170`) | a linear molecule has five rigid motions, and the reduction leaves no zero eigenvalue to tell from a small curvature |
| constraints in the TS search (`saddle_point(…; constraints)`, `ts_from_input`) | the `freeze_atom`, `freeze_bond`, `freeze_angle` and `freeze_dihedral` constraints of the input hold, by the reduction and a restore after each step; `irc_from_input` refuses them | not read by the TS and IRC runs (`runners/geom_opt.rs:95-99`, `:217-222`) | an input's constraint is not dropped in silence |
| the files of `ts_from_input` | the `[OPT] Step` lines and the final results in the log file and one xyz frame per step in `<name>.xyz` | the `[OPT]` lines in the log; no trajectory file; after a converged search a further SCF with the exports of the input (`runners/geom_opt.rs:88-130`) | the trajectory is QuantumEngine's own, as for `optimize_from_input`; the tables of the final results come from the last step of the search. The command line adds the further single point only for an input that asks for `export_molden` or `export_cube` |
| the IRC transition vector (`irc`, `irc_from_input`) | the eigenvector of the one negative eigenvalue of the exact mass-weighted Hessian with the rigid motions removed | the lowest eigenvector of the mass-weighted simplified Lindh model, unprojected (`optimization/irc.rs:136-170`) | on H3 UHF/STO-3G from the saddle (capture `h3_irc_sto3g`) the lowest eigenvalue of the mass-weighted model is sevenfold degenerate (0.049612: the 3 translations, 2 rotations and 2 bends of the collinear molecule, each at the model's 0.05 diagonal shift; the next are 0.649 and 1.048), and the oracle's first point displaces only the middle atom perpendicular to the molecular axis (by (−0.0511, −0.0129, 0) Å), so its overlap with the antisymmetric stretch is 0 to the 1e-8 Å of the printed coordinates; its energy rises on both sides (+0.150, +0.022, +0.483 kcal/mol at s = 0.1, 0.2, 0.3) and the energy-rise rule stops it at 7 points |
| the IRC step rule (`irc`, `irc_from_input`) | `rule = :quadratic`: the steepest-descent path of the local quadratic model over the step length, the exact Hessian at the transition state and every tenth point with Bofill updates between, a point above the one before rejected (`docs/src/geometry.md`, "Intrinsic reaction coordinate"); `rule = :euler` gives the oracle's rule; the same default length, 0.1 amu^½ bohr | Euler steps of the fixed length 0.1 (`optimization/irc.rs:43-52`, `:76-109`) | the quadratic rule adds Hessians, and an evaluation of the energy for each rejected point. From the H3 UHF/STO-3G saddle with the exact Hessian its energy falls at every point and both branches end at H2 + H by the gradient rule after 27 points, as those of HCN (RHF/STO-3G) end at HCN and HNC; the Euler energy zigzags at steps of 0.1 (first rise at point 15, stopped by the energy-rise rule at point 21), 0.05 (point 27) and 0.02 (point 91) and does not reach the gradient threshold. The oracle's own path does not show this on H3, because it is not a reaction path (row "the IRC transition vector") |
| TS index check (`saddle_point`) | the gradient converged and exactly one eigenvalue of the reduced Hessian below `−τ`; otherwise `reason = :wrong_index` and `converged = false` | the gradient only (`‖g‖ < grad_tol`) | The oracle tests the gradient only. QuantumEngine also requires exactly one negative eigenvalue of its Hessian model. With `hessian = :model` that model is the Bofill-updated Lindh model, so `negative_eigenvalues` does not establish a first-order saddle; an exact Hessian at the final geometry does. With `hessian = :model` no step is taken along a mode with zero gradient, as in the oracle. With `require_all = false` an energy-only stop at an index other than one is not a transition state, so the search keeps stepping until the gradient test holds or `max_steps` is reached. |
| the files of `optimize_from_input` | the `[OPT] Step` lines and the final results in the log file and one xyz frame per step in `<name>.xyz` | the `[OPT]` lines in the log; no trajectory file (`runners/geom_opt.rs`) | the trajectory is QuantumEngine's own; the log lines are written in the oracle's format and parsed back, not compared byte for byte (item "optimize from input: files") |
| the L-BFGS history length (`CartesianLBFGS(; m)`) | `m = 10` by default | no default: `OptimizationMethod::LBFGS { m }` names it at every call, and no caller does (`optimization/optimizer.rs:233`, `optimization/driver.rs:57`) | QuantumEngine's default; the two-loop recursion, `H₀ = I` and the absence of a curvature check and of a step cap are the oracle's (`optimization/lbfgs.rs`) |
| the net force of an evaluator's gradient in `optimize` | the gradient as the evaluator returns it | the mean gradient subtracted from every atom at each evaluation when no atom is frozen (`optimization/optimizer.rs:152-166`) | an analytic gradient has no net force, and H2 has none by symmetry: `CartesianBFGS` at the oracle's criteria reproduces `h2_opt` in its 5 evaluations, final r = 1.34601077 bohr against the oracle's 1.34601076 (item "cartesian: h2 rhf"); a grid gradient keeps its small net force |
| the primitives of the redundant internals (`internals`) | stretches, bends and the torsions of every bonded chain; `internals(mol; torsions = false)` gives the oracle's set | stretches and bends only: `generate_primitives` never adds a torsion (`optimization/redundant_internals.rs:147-212`) | the torsions hold the dihedral stiffness the bends alone leave out; item "internals: oracle set" checks the oracle's set, "internals: primitives" the torsions |
| the B-matrix rows of the primitives (`bmatrix!`) | forward-mode automatic differentiation of each primitive's value, torsions included | stretch and bend rows in closed form, the bend's cosine clamped to ±0.999999 and the row skipped when its sine is below 1e-8; torsion rows by central differences of step 1e-5 (`optimization/redundant_internals.rs:78-141`) | the rows agree away from the clamp; the torsion rows are exact rather than differenced: item "bmatrix: fd" holds the rows within 1e-8 of finite differences |
| a molecule whose primitives span fewer than its internal degrees of freedom (linear and near-linear, `RICOptimizer`) | an `ArgumentError` naming the rank and `CartesianBFGS()` | the pseudo-inverse of the rank-deficient `B` used without a test (`optimization/redundant_internals.rs:243-260`) | fail-fast: a step in the missing directions cannot be taken; item "internals: linear" |
| the inverse Hessian of `RICOptimizer` when the primitives change | restarted at the per-kind diagonal (2.0, 5.0, 8.0) whenever the primitive set changes, and also when their count equals `3N` | reset only when the primitive count changes, and left at 2.0 on every diagonal entry when the count equals `3N` (`optimization/ric_bfgs.rs:16-25`, `:40-50`) | a changed set of the same count carries a Hessian of other coordinates; item "ric: topology change" |
| the convergence test (`OptimizationOptions(; require_all)`) | all four criteria (maximum and RMS gradient, energy change, step) by default; `require_all = false` gives the oracle's rule | `(g_max < grad_tol && g_rms < grad_tol) \|\| (step > 1 && \|ΔE\| < energy_tol)`, tested at the top of each pass (`optimization/optimizer.rs:199-207`) | an energy change alone accepts a point whose gradient is still large; items "converged: both criteria", "ric: oracle criteria" and "cartesian: oracle criteria" |
| an evaluator that fails during `optimize` (an SCF that does not converge, an error) | an `OptimizationStepError` wrapping the cause, with the step | the penalty energy 1e12 and gradient 1e6 per component returned, so the line search backtracks (`optimization/optimizer.rs:101-110`, `:269-276`) | fail-fast; item "optimize: failures" |
| the restore of a constraint without a target, and its tolerance (`restore_constraints!`) | the target is the value at the starting geometry; the residual of each constraint within `100 eps (1 + \|held value\|)` | the target taken from the current geometry at every call, so the restore leaves it as it is (`optimization/constraints.rs:82-92`); an absolute tolerance of 1e-6 (`optimization/optimizer.rs:85-87`) | an untargeted constraint holds its starting value; items "constraints: restore" and "constraints: frozen atoms" |
| the `[OPT] Step` line | one line per accepted step | one line per evaluation, line-search trials included (`io/writer.rs:55-56`, called at `optimization/optimizer.rs:175`) | the log follows the steps; the line's bytes are the oracle's (item "opt line: oracle bytes") |
| the default partition into atomic basins (`Analysis.basins`) | `:near_grid`, the near-grid method: a path follows `∇ρ` and corrects for the rounding of its steps to grid points; `:grid_bader` is the oracle's rule | each point moves to its highest neighbor of 26, without dividing by the distance (`analysis/qtaim.rs:283-334`) | different on purpose: the oracle's paths run along the 26 directions of the grid only, so its charges depend on the orientation of the molecule. The charges of the three equal H of H3O⁺ (RHF/6-31G, 0.10 bohr) spread over 0.109, 0.192, 0.081 and 0.053 in four orientations with the oracle's rule, and over 0.0091, 0.0054, 0.0074 and 0.0114 with `:near_grid` (items "basins: orientation" and "basins: more orientations"). The charge of O in water is −0.925 with the oracle's rule at 0.10 bohr; with `:near_grid` it is −1.059 at 0.10 bohr, and −1.036 both at 0.15 bohr and in a rotated orientation at 0.10 (item "basins: water charges"). These charges are plain sums over the grid |
| the length of a bond path (`Analysis.bond_paths`) | the midpoint rule with steps of 0.07 bohr | Euler steps of 0.07 bohr (`analysis/qtaim.rs:808-908`) | two rules with different step errors. The lengths of QuantumEngine are 7.4e-6 bohr below the oracle's for water (RHF/6-31G), 1.5e-4 to 2.6e-4 below for the water dimer and 3.8e-5 above for the C–C bonds of benzene (RHF/STO-3G); with Euler steps on QuantumEngine's density they are the oracle's within 7.9e-7 (item "oracle: path lengths"). Against the midpoint rule with steps of 0.002 bohr, the errors of QuantumEngine and of the oracle are 1.5e-6 and 8.8e-6 for water, at most 8.4e-6 and 2.7e-4 for the dimer, and 5.1e-5 and at most 1.4e-5 for benzene. So the Euler steps explain the difference for water and the dimer. For benzene it is mostly QuantumEngine's own step error, and the oracle is closer; that error falls to 2.4e-6 with `step = 0.035` and 4.8e-8 with 0.0175 |
| the populations and charges of the atomic basins (`Analysis.basin_properties`), by default those of `:near_grid` | the sum over the grid plus, for the basin of each nucleus, the exact integral minus the grid sum of the free atom's density next to the nucleus; `raw = true` gives the sums, as `:grid_bader` does by default | the sums over the grid (`analysis/qtaim.rs:336-420`) | the grid does not resolve the density at a nucleus: the sums hold 2.08 electrons too many for HCl and 0.02 for water at 0.10 bohr (RHF/6-31G, margin 10 bohr), the corrected ones miss at most 0.0008 at 0.15 to 0.07 bohr (item "basins: corrected totals"). Not removed is the density outside the default box of both programs: up to 0.044 electrons of NaH, 0.015 of H2S and 0.011 of HCl, but 0.34 of Na2 (item "basins: missing electrons"); a larger `margin` of `cube_grid` includes it. The oracle's margin is fixed (`analysis/qtaim.rs:211`), so its box leaves out the same electrons; it prints the difference between the sum and the electrons of the molecule without a warning. Above 0.05 missing electrons, corrected or raw, QuantumEngine gives a warning. Nor is the error of the border between basins, which follows the grid: up to 0.021 electrons between these spacings for HCl, H2S, NaH and water in the default box (0.016 with a margin of 10 bohr), 0.26, 0.05 and 0.12 between the two equal atoms of N2 in the default box at 0.15, 0.10 and 0.07 bohr, and at most 1.04 electrons times the spacing in bohr for N2 (item "basins: lagrangian of n2"), so a charge is not known to more digits |
| the localization index `λ(A)` (`Analysis.delocalization_indices`), by default for the basins of `:near_grid` | the corrected population minus `½ Σ_{B≠A} δ(A, B)`, for a density of one determinant; `raw = true` gives the sum over the grid, as `:grid_bader` does by default | `½ δ(A, A)` from the sums over the grid (`analysis/qtaim.rs:422-473`) | the raw `λ` is quadratic in the overlap next to the nucleus and not usable for a third-row atom: 71.52, 22.97 and 16.56 for Cl in HCl at 0.15, 0.10 and 0.07 bohr (RHF/6-31G, default box), against 16.63, 16.64 and 16.65 (item "basins: localization index") |
| the Lagrangian of a basin, `−¼ ∫∇²ρ` (`Analysis.basin_lagrangian`) | −¼ of the flux of the analytic `∇ρ` through the faces between grid cells of different basins | the sum over the basin of second differences of ρ on the grid, without the outermost layer of grid points (`analysis/qtaim.rs:475-498`, the layer at `:488`) | a sum of differences is the same flux with the slope across a face taken from ρ at two points; over the basins of the oracle in water (RHF/6-31G, 0.15 bohr) the two differ by up to 8.5e-4 for values of 0.05 to 0.11 (item "basins: oracle") |
| the cores and basins of the electron localization function (`Analysis.elf_basins`, `core_radii`) | basins of the maxima of the field on the grid; the core of an atom is every maximum inside the outermost shell boundary of its free atom | no maxima are searched: the core is the sphere of 0.85 bohr around every nucleus with `Z ≥ 3` (`analysis/elf.rs:207-260`, the radius at `:226`), and bonds and lone pairs are regions given by distances and a lower bound of the field (`:262-430`) | one radius does not fit all atoms: that of the free atom in 6-31G is 1.66 bohr for Li, 0.40 for O and 2.44 for Na. The margin of the oracle's box is 4.0 bohr here (`analysis/elf.rs:121`), less than the 4.5 of `cube_grid` |
| the frontier orbitals of the condensed Fukui indices and the dual descriptor (`Analysis.condensed_fukui`, `dual_descriptor`) | the mean over the orbitals degenerate with the HOMO and with the LUMO, whose neighbors differ by at most 2% of the HOMO–LUMO gap; closed shells only | one orbital each, number `n_occ` and `n_occ + 1` (`analysis/dual_descriptor.rs:121-129`) | which orbitals of a degenerate set come first is arbitrary: the shares of the carbon atoms in the oracle's HOMO of benzene (RHF/STO-3G) are 1/3 and 1/12, those of the pair 1/6 each (item "fukui: benzene"), so `Σ_A (f⁺_A)² + (f⁻_A)²` is 1/2 there and 1/3 here, and the `dual_total` speed row of benzene does not compare it. The mean does not depend on the choice and has the symmetry of the molecule (item "dual: n2"). Without degeneracy the values are the oracle's (item "fukui: water") |
| the vector of each atom in the independent gradient model (`Analysis.igmh`) | `w ∇ρ − ρ ∇w` with the Hirshfeld weight `w`, the definition in the authors' erratum (eq. (2) of doi:10.26434/chemrxiv-2022-g1m34) | `w ∇ρ + ρ ∇w`, the gradient of the atom's density (eq. (1) there) | the authors' program and all their results have the minus, and the erratum makes it part of the method. The 50 stored values of `δg` in each `igmh_total` cell follow from the plus with one exponential per atom to 2e-7. The values of the two therefore differ, by up to 0.25 at those points of the water dimer, and the `igmh_total` speed rows compare the work, not the value |
| the energy densities in the reports of the analysis (`Analysis.write_ext`, `write_sum`, `report`) | `G`, `V`, `H`, `\|V\|/G`, `H/ρ` and the character of a bond from the exact `G` of the orbitals; `\|V\|/G` is `inf` where `G` vanishes. `E_HB = ½V`, negative for an attraction, with `V` from Abramov's approximation of `G`, for bond points only | all from Abramov's approximation, also at a nucleus, where it is negative (`analysis/qtaim.rs:49-58`); `E_HB = −½V`, positive where `V < 0`, printed for every point (`:66-73`) | `G` of H2 is exactly 0 at the bond point, and the approximation 0.156 |
| the bond order and the second interaction energy in those reports | the column `delta`, `δ(A, B)` of the two atoms, in the place of `BO_est`; no `E_NCI` line | `exp(1.8 (ρ − 0.25))` (`analysis/qtaim.rs:134-140`) and `E_NCI = −0.429 V` (`:76-83`) | the constants of the first have no source, and the source of the second is not available |
| the diagonal of the delocalization matrix in the reports | `-` in `.int` and `.sum`, empty or `null` in `report`; `λ` is in the table of the populations | `δ(A, A)` (`analysis/aim.rs:481`, `:632`) | it is twice the raw `λ`, which the grid does not resolve for heavy atoms |
| the charges and the electrons in the reports | the molecule's charge is the expected sum and its electrons the expected number; the electrons on the whole grid are printed too, with a warning when more than 0.05 are missing or 0.1 too many | the expected number is `ΣZ` and the expected charge 0, also for an ion (`analysis/aim.rs:395-396`, `:436`) | an ion is no error of the integration |
| the words of the reports | the headers name the partition: "grid-based Bader partition (near-grid)" or "(oracle's grid ascent)". `L(Ω)` is printed without a verdict. An incomplete search and a bond path that ends short of a nucleus are named | "Zero-Flux Surface Integration", "Keith AIMAll Equiv"; `L(Ω)` below 0.05 is "ACCURATE & CONVERGED" and `ΣL` below 0.1 "PASSED" (`analysis/aim.rs:211`, `:404`, `:500`, `:651-653`) | the surface of a grid basin is a staircase and not one of zero flux. The faces inside the grid cancel in `ΣL`, so it is small for any partition |
| the critical points in `.ext` and `.sumviz` | ordered by kind, then by x, y and z; eigenvalues ascending; the ellipticity for bond points only; the attractors counted are those found | ordered by falling density; eigenvalues in the order of the solver; every nucleus counts as an attractor (`analysis/qtaim.rs:785-802`, `analysis/aim.rs:161`) | a fixed order does not depend on rounding of equal densities. The section headers, columns and keys are the same; `.sumviz` has two more keys, `partition` and `grid_electrons`, and no line breaks |
| `run qtaim`, and the names of the report files (`Analysis.analysis_from_input`) | the files `<output>.ext`, `.int`, `.sum` and `.sumviz` beside the log, at 0.15 bohr; the log holds the calculation, the warnings and the names of the files. `export_cube`, `export_molden`, `checkpoint` and `population` are acted on; `export_wfx` is refused | the analysis in the log at 0.20 bohr and no report file (`runners/properties.rs:54-83`); the programs `aimext`, `aimint` and `aimqb` write `<input>.ext` and so on into the working directory at 0.15 bohr, the last from two runs of the analysis | one analysis gives every file |
| the final results in the log (`SCF.write_results`) | the charges that `population` names; an open shell has a table of the orbital energies of each spin, with occupation 1, and the dipole moment of its total density; the solvation and dispersion energies stand with the lines of the calculation, above the heading | the solvation and dispersion energies below the total energy; also the charges it calls Blöchl's (`io/writer.rs:113-188`); one table for an open shell, with occupation 2 for the first half of the electrons; the density of the β electrons is added to the total density for the dipole moment, which gives −7.99 au for O2, whose dipole moment is 0 by symmetry (`runners/context.rs:19-94`) | the oracle's table and dipole moment of an open shell are not those of its orbitals |
| settings that no run acts on (`SCF.check_unused`) | an error | ignored | a setting is never dropped without a message |
| the formats of `Analysis.report` | one set of columns for Markdown, CSV and JSON, the names of the oracle's CSV; notes with the partition and the electrons | other columns and names in each format (`analysis/report.rs`) | the same content in every format |

## The command line against the oracle

What the program `quantum_engine` does with its words, its exit code and its files ([Command line](cli.md)). The item "cli: oracle outputs" runs the inputs of four
captures, a single point, an optimization, frequencies and an `aimext` report, as commands and reads their standard output and report with the extractors of the harness.
The optimizer of the program goes on where the oracle stops (`h2_opt` at |grad| = 7.405e-5), so its final energy is lower by the part `g²/2k` that the remaining gradient `g`
along the bond is worth, 2.4e-9 Ha with the force constant `k` of the capture `h2_rhf_sto3g_freq`. The item takes that part off the stored energy and holds the difference to
the `hf.energy` row; the gradient norm may be smaller than the stored one, and the geometry has its row, unchanged.
The frequency of H₂ is 0.005 cm⁻¹ below the stored one. The thermochemistry computed from it equals the stored values in every printed digit, and so does the `aimext` report.

| command line | QuantumEngine | oracle | cause |
|---|---|---|---|
| the exit code of an error | 1 for the command line, the input or a file, 2 for a calculation that failed or an optimization that did not converge, 3 for what is not implemented | 1 for every error | a script can tell a wrong input from a failed calculation |
| no word at all | the usage on standard error, exit code 1 | a hint, exit code 0 | nothing was run |
| `--verbosity` and `--tddft-states` that are not given | the values of the input file | the defaults 1 and 10 of the options replace the values of the input file (`runners/mod.rs:199-202`) | an option acts only when it is given (item "cli: overrides") |
| an unknown word of `--method` or `--mode`, a bad part of `--field` or `--hubbard` | an error that names the accepted words or the form | ignored; the run takes the value of the input file (`runners/mod.rs:117-221`) | a word is never dropped without a message (item "cli: arguments") |
| `--method uhf`, `--method "ccsd(t)"` | the method that the word names | RHF and CCSD (`runners/mod.rs:117-221`) | the option and the keyword `method` take the same words |
| `--forward-hessian` | refused, exit code 3 | one-sided differences for the Hessian | the Hessian is analytic |
| `--kgrid`, `--kpath` | refused, exit code 3 | the settings of a plane-wave run | plane waves are not built |
| `aimext --no-rcp`, `aimext --no-ccp`, `aimint --no-deloc` | refused, exit code 3 | leave out the ring points, the cage points or the delocalization indices | without ring or cage points the Poincaré–Hopf sum of the report can be wrong |
| `aimext`, `aimint` and `aimqb` beside a file `<input>.chk` | the density comes from the input; a checkpoint is read only when the input has `load_checkpoint` | the checkpoint is read whatever method wrote it (`analysis/aim.rs:778-792`) | a file of the same name may hold another calculation |
| `aimext`, `aimint` and `aimqb` on a `.chk` or `.wfx` file | not supported: the file is read as an input and refused | the density of the file; for a `.wfx` file in STO-3G, whatever its basis set (`analysis/aim.rs:759-772`) | a checkpoint here restarts a self-consistent field and is no source of a density |
| `export_wfx` | refused, exit code 3 | writes `<input>.wfx` (`runners/context.rs`, from `:96`) | the Molden file holds the orbitals |
| `export_molden` and `export_cube` in `neb`, `irc`, `md`, `bsse` and with an `oniom` block | refused before the run, exit code 3 | not compared | these runs have no single final geometry or density |
| `plot`, `gui` | refused, exit code 3 | a plot of the bands, a desktop program | not part of the program |

The logs of five run modes against those of the captures `h2_opt`, `h3_ts_sto3g`, `h3_neb_sto3g`, `h3_irc_sto3g` and `water_dimer_rhf_sto3g_bsse_1e10`, and of
every run mode for the head of the log:

| run mode | table or lines of the oracle's log | the log here |
|---|---|---|
| every one | `CALCULATION SUMMARY`, `Initial Geometry (Bohr)` | the same lines (item "oracle output lines: atom table"); the method line names an unrestricted Hartree–Fock reference `UHF`, where the oracle prints `RHF`, and with an `oniom` block it is `ONIOM` |
| every one | the last line `Calculation completed successfully.` | missing |
| `opt`, `ts` | the SCF iterations of every step; the box `TRANSITION STATE SEARCH`; the line `Geometry optimization CONVERGED` | missing; one `[OPT]` line for each step |
| `opt`, `ts` | `Final Coordinates (Bohr/Angstrom)` | the same table; none in an `opt` with an `oniom` block |
| `opt`, `ts` | the final SCF; `ORBITAL ENERGIES`, `POPULATION ANALYSIS (Atomic Charges)`, `DIPOLE MOMENT`; for an open shell `ATOMIC SPIN POPULATION (UHF Mulliken)` | the same tables, from the SCF of the last step: no further one runs. An open shell has a table for each spin and another dipole moment (see "the final results in the log" above). None in an `opt` with an `oniom` block |
| `opt`, `ts`, `neb` | `BLOECHL LOCALIZED CHARGES` | missing, as after a single point |
| `neb` | every fifth step with the largest force and the energies of all images | other wording: every step with the highest energy and the largest force |
| `neb` | `Final NEB Energy Profile`, the box `Barrier` | the same |
| `neb` | `SADDLE POINT ANALYSIS`: `Final Coordinates (Bohr/Angstrom)` and the tables of a single point for the climbing image | the same tables, with the differences of an open shell above. When an end point is the highest image, its coordinates alone and a line that says so |
| `irc` | step size, number of points and direction; energy and gradient of the transition state | the same settings; the energy and the gradient are in the `[TS]` row of the profile, the energy in the `Total Energy` line as well |
| `irc` | one line per point with `s`, energy, relative energy and gradient norm, by branch, and why a branch ends | other wording: one line per point with the branch, `s` and the energy; a branch that ends at its last point is a warning on standard error |
| `irc` | `INTRINSIC REACTION COORDINATE PROFILE` | the same table |
| `neb` | the numbers of `SADDLE POINT ANALYSIS` in `h3_neb_sto3g` | at the geometry of that capture the α orbital energies differ by up to 2.3e-4 Ha, the charges by 2.1e-5 and the spin populations by 1.4e-3. The oracle's SCF, stopped at an energy change below 1e-6 Ha, is not converged there: its energy, −1.470987702877 Ha, is 4.3e-7 Ha above QuantumEngine's, −1.470988137554 Ha, which stays the same to 1e-12 Ha, and the orbital energies and populations to 1e-7, for energy thresholds from 1e-6 to 1e-12 Ha. At the geometry of `h3_ts_sto3g` the energies differ by 7.3e-10 Ha, the orbital energies by 6.0e-6 Ha, the charges by 1.1e-5 and the spin populations by 6.2e-5 (item "neb from input") |
| `bsse` | the headings of the runs, `Step 1: Calculating Dimer Energy`, `Fragment 1: Indices …` | other wording and order: the fragments first, the whole system last |
| `bsse` | `BSSE Summary` with five energies | the same labels, with 12 decimals in place of 8 |

## The independent DFT reference

The reference for DFT energies is NWChem 7.3.1 with its built-in functionals, each `xc` line
equal to PureXC's definition term by term (`test/reference/dft/README.md`, energies in
`test/reference/dft/energies.toml`). Its value is the converged-grid limit, so the grid of
either program drops out. The table gives the oracle's 8871d5f1 captures (grid level 1,
`test/oracle/references.toml`) against that limit; the oracle's difference contains its level-1
grid error, which for `pbe` is 3.7e-9 Ha (level 1 against level 4).

| method | NWChem limit (Ha) | oracle, level 1 (Ha) | oracle − NWChem (Ha) |
|---|---|---|---|
| water `lda` | −75.817930145789 | −75.817929950386 | +1.95e-7 |
| water `pbe` | −76.298105722971 | −76.298104171112 | +1.55e-6 |
| water `blyp` | −76.364700530545 | −76.364701419408 | −8.89e-7 |
| water `b3lyp` | −76.384950978063 | −76.384951576336 | −5.98e-7 |
| water `pbe0` | −76.301032421203 | −76.301030881787 | +1.54e-6 |
| water `tpss` | −76.388112791069 | −76.388113033788 | −2.43e-7 |
| water `b2plyp`, Kohn–Sham part | −76.250206028337 | −76.250206469097 | −4.41e-7 |
| water `b2plyp`, unscaled MP2 | −0.156091567119 | −0.1564151537 | −3.24e-4 |
| water `b2plyp`, total | −76.292350751459 | −76.2924385606 | −8.78e-5 |
| O2 triplet `pbe` | −150.128313754781 | −150.128298244558 | +1.55e-5 |
| O2 triplet `b3lyp` | −150.267545918285 | −150.267516113244 | +2.98e-5 |
| O2 triplet `tpss` | −150.293369422714 | no capture | none |
| water `dsd_pbep86`, Kohn–Sham part | −76.134188001779 | other parameters | none |
| water `dsd_pbep86`, total | −76.201156394095 | other parameters | none |
| water `mpw2plyp` | none (no NWChem line equals the definition) | | none |

Separation of grid and XC: the converged limit removes the grid of both programs, and the matched-grid
runs of `energies.toml` (`[matched.*]`) isolate the grid path. PureXC's functionals are checked per
entry against 256-bit BigFloat, so a residual against the limit belongs to the other program's XC
definition or code. Per method: `lda` has no gradient term, so its +1.95e-7 Ha is the oracle's level-1
grid error (its energy equals QuantumEngine's level-1 run to 2e-13 Ha); `pbe`, `blyp`, `b3lyp`,
`pbe0` and the Kohn–Sham part of `b2plyp` carry that grid error plus the oracle's AO screening of
∇ρ ("Kohn–Sham residuals against the oracle" below), which grows with the number of p functions
(water 1e-6, O2 1.5e-5 and 3e-5 Ha); `tpss` has no O2 capture; the `b2plyp` MP2 rows are the fitting
error of the oracle's RI set.

- B2PLYP's MP2: NWChem's is conventional MP2 with one frozen orbital; the oracle's is RI-MP2 with
  its def2-SVP-JKFIT placeholder on its own Kohn–Sham orbitals, so the MP2 and total rows hold the
  fitting error of that set as well as the Kohn–Sham difference.
- With the same fitting set on QuantumEngine's own orbitals, the oracle's full RI-MP2 lies 6.5e-7 Ha
  (B2PLYP), 9.5e-5 Ha (mPW2PLYP) and 1.1e-3 Ha (DSD-PBEP86) from QuantumEngine's; only B2PLYP is
  compared with the oracle (`test/correlation_double_hybrid_tests.jl`).
- `dsd-pbep86`: NWChem's limit is −76.134188001779 (Kohn–Sham part) and −76.201156394095 (total,
  SCS-MP2 −0.066968392317), for PureXC's set B; the oracle runs other parameters (the
  `dsd-pbep86` row of the Methods table above), so there is no oracle comparison.
- `mpw2plyp`: NWChem's mPW91 exchange uses the decimal 1.6455 for 25/(6π²)^(2/3), so no NWChem
  line equals PureXC's definition and there is no NWChem reference.

### Kohn–Sham residuals against the oracle

Water PBE/6-31G at level 1, QuantumEngine minus oracle capture: −1.53e-6 Ha. The cause is the oracle's
AO screening (`dft/vxc.rs:221` restricted, `:683` unrestricted), which keeps an AO at a point only
when `|φ| > 1e-15`. The gradient of the AO is dropped with its value. A p function vanishes on its
nodal plane while its gradient does not, so at the grid points on the planes through a nucleus
(Lebedev points with a zero coordinate) the oracle omits that p function's gradient from ∇ρ and
returns a wrong σ. Measured on water at the oracle's converged density, on its own 67516 grid points:

- AO values and gradients of the two programs agree to 1e-15 (relative) at six points, and at the
  point nearest the oxygen nucleus to the printed 1e-10; ρ agrees to 1.7e-13 everywhere.
- σ differs at 1220 points (relative difference above 1e-8), by up to a relative 6e-6 near the oxygen
  nucleus. Dropping every AO with `|φ| ≤ 1e-15` together with its gradient in QuantumEngine's σ
  reproduces the oracle's σ to 1.9e-8 absolute and its ρ to 1.7e-13.
- The functional on the oracle's (ρ, σ) gives E_xc = −9.269023703901 Ha, against −9.269023703912 from
  the oracle's `build_vxc` at the same density (1.1e-11). On QuantumEngine's σ at the same points it
  gives −9.269025227413 Ha, the value of QuantumEngine's own grid. The 1.5235e-6 Ha difference is the
  whole residual of the total energy: at the oracle's density tr(P h) and ½ tr(P J) agree to 1e-12
  and the total energies differ by the same 1.5e-6.
- Independently, the functional values at one (ρ, σ) agree to 1.1e-11, the residual is the same at
  grid levels 1 to 4, and v_σ differences in the ρ < 1e-7 tail change QuantumEngine's SCF energy by
  less than 1e-12 Ha.

The test item "ks: oracle screening" repeats this for water pbe, blyp, b3lyp and pbe0 and O2 pbe and b3lyp
(`test/dft_ks_oracle_tests.jl`): E_xc with the screening on QuantumEngine's converged density, added to
the run's energy, leaves residuals of +8.5e-9, −7.7e-8, −5.9e-8, −3.4e-8 (water) and −4.9e-8, −4.1e-8 Ha
(O2) against the captures, from gaps of −1.53e-6, +8.76e-7, +6.05e-7, −1.50e-6, −1.47e-5 and −2.92e-5 Ha.
The residuals are not explained. Skipping points with ρ below 1e-12 changes them by less than 1e-11;
skipping below 1e-8 gives +1.0e-8, +1.0e-8, −2.3e-9, −3.3e-8 and −4.8e-8 (water pbe, blyp, b3lyp, pbe0,
O2 pbe) and −2e-10 (O2 b3lyp), and below 1e-7 gives residuals up to 1e-6, so no threshold removes them
all. The oracle's angular tables at 8871d5f1 are exact to rounding (Task 0 Step 4), so they contribute none.

The oracle's energies for functionals with a gradient are therefore off by the screening on
molecules with p functions, and the residual grows with their number (water 1.5e-6, O2 1.5e-5 and
2.9e-5 Ha; only the water attribution was run to the numbers above). The hydrogen atom has no p
function; its 1.3e-9 Ha is not attributed. No test pins these residuals; the
gradient-corrected energies are judged against the independent reference energies.

## A published reference: the frequencies of ethylene

Table I of J. A. Pople, R. Krishnan, H. B. Schlegel and J. S. Binkley, Int. J. Quantum Chem. Symp. 13, 225 (1979),
doi:10.1002/qua.560160825, lists the harmonic frequencies of ethylene in HF/6-31G* at the HF/6-31G* geometry, computed with the
GAUSSIAN 78 program. It is a check of the whole path, from the optimized geometry to the frequencies, that does not
involve the oracle (`bench/acceptance/ethylene_frequencies.jl`, 2026-12-23). In ascending order, in cm⁻¹:

| Pople et al. 1979 | QuantumEngine | difference |
|---|---|---|
| 897.0 | 896.97 | −0.03 |
| 1095.0 | 1095.03 | +0.03 |
| 1099.4 | 1099.36 | −0.04 |
| 1154.9 | 1154.89 | −0.01 |
| 1352.5 | 1352.50 | 0.00 |
| 1496.9 | 1496.86 | −0.04 |
| 1610.2 | 1610.19 | −0.01 |
| 1856.2 | 1856.20 | 0.00 |
| 3320.9 | 3320.86 | −0.04 |
| 3344.2 | 3344.21 | +0.01 |
| 3394.6 | 3394.59 | −0.01 |
| 3420.7 | 3420.63 | −0.07 |

- Geometry: QuantumEngine's own optimum, r_CC 1.316935 Å, r_CH 1.075989 Å, H–C–H 116.3719° (largest gradient component
  4e-7 Ha/bohr), which rounds to the printed 1.317 Å, 1.076 Å and 116.4°.
- The tolerance set before the comparison was 2.1 to 10.5 cm⁻¹: half a printed digit, the spread of each frequency over the geometries that
  round to the printed one, and 1e-5 of the frequency for the physical constants of the time. The item "scf hessian: ethylene of 1979" holds
  0.1 cm⁻¹, one unit of the printed digit.
- The paper does not state the form of its d functions or its masses. QuantumEngine has six Cartesian d functions per shell and took the
  masses of ¹²C and ¹H.
- The comparison does not use the symmetry labels of the table. Its MP2 column is not compared: there is no MP2 Hessian.

## The parity harness

The test suite compares QuantumEngine with outputs of the oracle stored in the repository, so
continuous integration needs no oracle binary. The harness lives in `test/oracle/`:

- `harness.jl`, the test module `OracleHarness`: it locates and runs the oracle, reads its
  outputs, and reads the stored references and tolerances;
- `references.toml`: one `[case.<name>]` table per case, with the input text, the oracle file it
  is copied or derived from, the oracle command that runs it (`run`, `aimext` or `aimqb`, with its `args`), the extractors
  and exports, the map from each compared quantity to its tolerance row, the extracted values and
  the SHA-256 of each captured file; one `[gradient.<name>]` table per captured gradient and one `[md.<name>]`
  table per captured trajectory; and one `[fixture."<path>"]` table per vendored fixture file,
  with the settings the oracle echoes for it;
- `tolerances.toml`: one row per class and quantity, with its value and its justification;
- `captured/`: the oracle's standard output of each case, its log for a `run` case and the files
  it exports, and in `captured/fixtures/` the standard output of each fixture file.

### Capturing the oracle's outputs

The owner of a built oracle binary runs, from the repository root,

```
QUANTUM_ENGINE_ORACLE=<binary> QUANTUM_ENGINE_ORACLE_BASIS=<basis_sets dir> \
QUANTUM_ENGINE_ORACLE_COMMIT=<full hash> \
julia --project=QuantumEngine/test QuantumEngine/test/oracle/capture.jl [--fixtures] <case>...
```

with the names of the cases to capture. For each case, `capture.jl` writes the case input as
`<case>.inp` into a fresh temporary directory, links the basis directory there as `basis_sets`
(the oracle resolves basis files relative to its working directory) and runs the oracle command
that the case's `command` names in that directory: `quantum_engine run <case>.inp` for every case
but `h2_qtaim`, which runs `quantum_engine aimext h2_qtaim.inp` (see below), and the `*_aimqb` cases, which run
`quantum_engine aimqb <case>.inp --resolution <spacing>`. An exported cube file is stored as its header and every
97th value. It then writes
`captured/<case>.stdout`, `captured/<case>.log` for a `run`, and the exported files, rewriting the
`Reading input:` and `Logging to:` lines to name the case's files and dropping the lines that
report elapsed time; it stops if an output still names the temporary directory, the home
directory or the host name. Last it stores the extracted values, the files' SHA-256 and the commit
in `references.toml`. `--fixtures` also runs the six fixture files of the input tests unchanged
and stores their echoed settings. A capture at a commit other than the stored one must name every
case and `--fixtures`, so the file never mixes two oracle commits. The captured files are
committed.

The stored outputs are those of the oracle at commit 8871d5f15a937a6a950df38dfbbd979ca714d9a9
(`meta.oracle_commit`, on the upstream `main` branch), built from a clean checkout of that
commit on Linux x86-64 with `cargo build --release` and rustc 1.97.1, without extra `rustflags`
(not the oracle's `bench-native` alias, which adds `-C target-cpu=native`). At this commit the
oracle computes exchange-correlation with the Rust crate `rustxc` 0.1.2 from crates.io and links
no Libxc, and its default Cargo features are empty, so the build has no GUI. The captures were
taken with `RAYON_NUM_THREADS=4`.

The `water_mp2` `mp2_correlation` −0.035258403 is that of a Linux x86-64 build, and differs beyond
its tolerance from a macOS arm64 build of the earlier oracle commit 4a78a1d (−0.035258239 there).
Both the commit and the platform contribute: 4a78a1d built the same way on Linux x86-64 gives
−0.0352584149, so the commit moves it by 1.2e-8 and the platform by 1.8e-7 at 4a78a1d. Both
exceed the 1e-9 tolerance, so the live item for this case may fail against an oracle built on
another platform. The `water_optfreq` frequencies showed the same platform dependence (4.0 cm⁻¹
on the lowest frequency at 4a78a1d, against a 1 cm⁻¹ tolerance); it has not been measured at
8871d5f1.

The case `o2_uhf_631g` sets `scf_convergence 1e-8`, the convergence of the oracle's reference
value −149.545553663739; with the `1e-6` of its source file `examples/o2_triplet.inp` the oracle
stops at −149.545553540569, 1.2e-7 Ha away and beyond the `uhf.energy` tolerance.

The live items (tag `:oracle`) run only when `QUANTUM_ENGINE_ORACLE` names the binary. They re-run
every case and check that each compared quantity is still within its tolerance of
`references.toml`.

### Adding a case

1. Add a `[case.<name>]` table to `references.toml`, with its `input`, `source`, `command`
   (`run`, or `aimext` for a critical-point report), `extract`, `exports` and `tolerance` map.
2. Capture it with `capture.jl`.
3. If the quantity is new, add an extractor to `OracleHarness`, written against the format string
   in the oracle source and citing it, with a test item that parses the captured file.
4. Write the comparison item, `@testitem "<step>: <case> matches the oracle" setup =
   [OracleHarness]`, which computes the QuantumEngine value and asserts
   `abs(value - reference(case, key)) ≤ tolerance(case, key)`.
5. Add the `tolerances.toml` rows the step's specification fixes, with their justification.

`tolerance(case, key)` throws for a quantity that has no entry in the case's map, or whose entry
names a row that does not exist: a quantity without a row is never compared. It throws as well
for a quantity in the case's `defects` table (see below).

### Traps in the oracle's output

- For MP2 and CCSD runs the `Total Energy:` line is the SCF energy. The correlation energies are
  printed with `println!` by the post-SCF modules, so they appear only in the standard output, not
  in the log: `Total MP2 Correlation:` (`correlation/mp2.rs:69`) and `FINAL CCSD CORRELATION:`
  (`correlation/ccsd.rs:499`).
- The `SCF converged … E =` line includes the nuclear repulsion (`scf/scf_cycle.rs:600-601`), so
  it equals the `Total Energy:` line except in an SMD run, which adds its surface term to the latter only; the item "harness: nuclear repulsion and the converged line"
  checks this in every restricted capture. The harness reads the total energy only from the `Total
  Energy:` line. The oracle prints the nuclear repulsion nowhere, so it is not a captured quantity;
  the same item checks QuantumEngine's nuclear repulsion of the water capture against a BigFloat
  sum over the capture's geometry. (Up to be9ed6b the `SCF converged` line excluded the nuclear
  repulsion, and the harness read it as the difference of the two lines.)
- The restricted `SCF iter` lines include the nuclear repulsion (`scf/scf_cycle.rs:495-498`); the
  unrestricted `UHF iter` lines do not (`scf/uhf.rs:252`). An unrestricted run prints no `SCF
  converged … E =` line.
- The oracle reads `uhf` as its one Hartree-Fock method and chooses UHF by the multiplicity
  (`parser.rs:1127`).
- The command line overrides the input's `verbosity` and `num_tddft_states` on every run, with its
  defaults 1 and 10 when the options are not given (`runners/mod.rs:201-202`).
- `run qtaim` prints the QTAIM analysis to the log and writes no `.ext` report; the `.ext` report
  is written by the oracle's `aimext` command (`analysis/aim.rs:334-336`), so `h2_qtaim` is
  captured with `quantum_engine aimext h2_qtaim.inp`, run in the case's directory with
  `basis_sets` linked. Given an `.inp` file, `aimext` parses it, builds the basis, and loads
  `h2_qtaim.chk` from the input's directory if it exists; otherwise it runs the SCF itself and saves
  that checkpoint (`analysis/aim.rs:722-821`). It writes `h2_qtaim.ext` into the working directory
  and no log file (`main.rs:126-150`), so the case's captured files are `h2_qtaim.stdout` and
  `h2_qtaim.ext`. The input's `run qtaim` line has no effect on `aimext`.

### Known oracle defects

A captured quantity whose value is wrong is stored as captured and listed in its case's `defects`
table with what is wrong, and `tolerance` throws for it. Its stored value is compared only where the
defect is reproduced or re-captured, such as the live re-capture check (`==`). Two defects of the
`[case]` captures at 8871d5f1 are listed: the UHF stopping rule (first) and the AO screening (second).

Two response captures differ from ours by more than their tolerance. Neither difference is explained in full, so neither capture is listed as a defect:

- The spin-flip energies of `o2_sf_631g` lie 2.9e-4 to 3.3e-4 eV below ours (in the six decimals of its CSV file), all ten states alike. Cause not established. The oracle's
  orbital energies are not converged at the setting of that run: between its captures at 1e-10 and 1e-12 (`o2_uhf_631g_1e10`,
  `o2_uhf_631g_1e12`) the valence and virtual ones move by up to 1.2e-5 Ha, 3.3e-4 eV. Our own run under the oracle's stopping rule moves the excitation
  energies by 5e-6 eV only. The item "spin flip: oracle" is `@test_broken`.
- The PBE polarizability of `water_pbe_631g_spectroscopy` differs from ours by (−5.4e-3, −5.1e-4, −9.4e-4) a₀³ in x, y and z. The AO screening
  accounts for (−4.1e-3, −5.4e-4, −9.7e-4): the second difference, in fields of ±0.01, of the change it makes in E_xc on our converged
  densities, which is the shift to first order; no self-consistent run with the screening was made. With it y and z agree to 4e-5. In x 1.3e-3
  remain, cause not established (`@test_broken`). Ours agrees with finite fields in all three components
  ("polarizability: oracle, pbe").
- The PBE Raman activities of `water_pbe_631g_spectroscopy` are 14.4973, 83.169 and 43.0507 Å⁴/amu, ours 14.5034, 83.5594 and 39.0637: −4e-4, −5e-3 and +10 % relative. The
  third mode, the antisymmetric stretch, is the only one of its symmetry, so no rotation of modes explains it. Our derivatives of the polarizability agree with
  finite differences to 3e-9 of the largest for LDA and TPSS on water ("raman: ks gradient of alpha"). In Hartree–Fock the oracle and ours agree
  to 1e-5 in this mode ("raman: oracle"), so the difference lies in the oracle's Kohn–Sham part. It takes `∂α_xz/∂Q` from two geometries 0.02 bohr·√amu apart (`spectroscopy/raman.rs`,
  `calculate_raman_activities`), so the 5 % of that derivative, 0.24 a₀² per √amu, are 4.8e-3 a₀³ in the difference of two polarizabilities, the size
  of its known deviation in `α_xx` above. The capture holds the activities only, no derivatives per atom. Cause not established (`@test_broken`, "raman: ks oracle").

A `[gradient]` case whose captured gradient is wrong carries a `defect` string with what is wrong.

The oracle's gradient code at 8871d5f1 (`docs/src/gradients.md`) has four defects:

- Restricted `n_occ`. `compute_gradient_result` builds the restricted energy-weighted density of the
  Pulay term from `n_occ = (Σ Z) ÷ 2` occupied orbitals, ignoring the charge
  (`gradients/total.rs:25-27`, `gradients/pulay.rs:17-32`). The Pulay term and the gradient are
  wrong for a closed-shell anion or dication whose dropped orbital spans more than one atom; a
  closed-shell monocation such as H3O⁺ (Σ Z = 11, 5 occupied) is not affected. OH⁻ (Σ Z = 9, 5
  occupied, 4 used) shows no effect: the dropped orbital is an O-only π orbital, and with no p
  functions on H its Pulay term is zero (the central finite difference of the oracle energies at
  r = 0.9697 Å ± 1e-4 Å, -0.0093730, equals the captured -0.00937307). The case `cn_anion_rhf_631g`
  (CN⁻ at 1.17 Å, Σ Z = 13, 7 occupied, 6 used) captures it and carries a `defect`: the oracle's
  gradient of N along z is -0.0390969 Ha/bohr, the central finite difference of its own energies
  (steps 1e-4, 1e-3, 2e-3 Å, Richardson) is -0.0106684, a difference of 0.0284. Its reference is
  QuantumEngine's finite-difference gradient. `h3o_plus_rhf_631g` is compared with
  the oracle directly. The Hartree–Fock gradient of `Gradients.gradient!` agrees with the oracle's
  total within 3.8e-8 (`water_rhf_631g`), 2.0e-7 (`h3o_plus_rhf_631g`) and 1.95e-6 (`oh_uhf_631g`,
  whose oracle SCF energy lies 7.1e-9 Ha above QuantumEngine's) Ha/bohr; the central difference of
  QuantumEngine's energies confirms the CN⁻ gradient the oracle gets wrong.
- Unrestricted XC computed twice. With a β density, `compute_gradient_result` evaluates the XC
  gradient with the total density as α (`gradients/total.rs:30-34`), discards it when it returns
  `uhf::uhf_gradient` (`:73-76`), and `uhf_gradient` evaluates it again from the spin densities
  (`gradients/uhf.rs:40-44`). The returned gradient is right; the time of an unrestricted DFT
  gradient includes a second XC gradient. The gate times the oracle's `g_total` as it is, so the O2
  UKS row's oracle time includes both; the `g_xc_uks` rows time one XC gradient on each side. The
  Kohn–Sham gradient of `Gradients.gradient!` agrees with the oracle's total (grid level 1, 6-31G)
  within 4.0e-5 (`water_pbe_631g`), 6.1e-5 (`water_pbe0_631g`), 3.6e-5 (`water_b3lyp_631g`), 4.0e-5
  (`water_rij_pbe_631g_universal`), 3.6e-5 (`o2_uks_pbe_631g`) and 4.1e-5 (`o2_uks_b3lyp_631g`)
  Ha/bohr; the oracle's AO screening (`|φ| > 1e-15`) moves its Kohn–Sham energies from ours by 6e-7 to
  2.9e-5 Ha, and its exchange-correlation gradient with them. Ours agrees with the central differences
  of its own energies to 5.4e-11 Ha/bohr (water) and 2.7e-9 Ha/bohr (OH).
- Exact exchange missing with RI-J alone. With `use_ri_j` and not `use_ri_k`, the SCF builds the
  exact 4-center K for a functional with exchange (`scf/scf_cycle.rs:686-711`), but the gradient
  adds only the RI-J Coulomb term (`gradients/total.rs:41-55`); the exchange term is added only
  under `use_ri_k` (`:57-67`). The gradient of RI-J HF or of an RI-J hybrid is wrong; RI-J with a
  pure functional (RI-J PBE) is not affected. No capture or gate row uses RI-J with exchange; the
  tests take those references from QuantumEngine's finite-difference gradient.
- No PT2 or dispersion in `compute_gradient_result`. `optimize_geometry` adds the PT2 gradient of an
  MP2 or double-hybrid run (`optimization/optimizer.rs:112-135`) and a D3 gradient with the
  parameters of `pbe` whatever the functional (`:138-149`); `compute_gradient_result`
  (`gradients/total.rs:13-96`) adds neither, so its other callers (`optimize_saddle_point`, NEB,
  IRC, BOMD, the numerical Hessian, ONIOM) use the SCF gradient alone. The `[gradient]` captures are
  SCF gradients, and `water_pbe_631g_opt_1e10` (PBE, no dispersion) takes neither branch. PT2 gradients take their
  references from finite differences, dispersion gradients from the published values in `test/reference/d3/values.toml`.

The oracle's thermochemistry has one defect:

- Linear-rotor test (`water_rhf_sto3g_freq`, the `thermo` gate row of water). `vibrations/thermo.rs`
  treats a molecule as linear when its smallest principal moment is below 1e-45 kg m²; water's
  moments are 1.0e-47, 2.1e-47 and 3.1e-47 kg m², so the oracle gives water the linear-rotor entropy
  and energy (RT for 3RT/2) and the quantities that contain them (S_rot, S_total, U, H, G). `thermochemistry` uses the relative test
  `_islinear`. The captured rotational entropy is listed in the case's `defects`, and the `thermo`
  row of water is timed with its `count` compared and its `check` (G) not compared; QuantumEngine's
  thermochemistry is checked against the same formulas in BigFloat and against the oracle's other
  printed terms instead.

The oracle's numerical Hessian has one defect:

- Invariance of the gas-phase Hessian (`water_rhf_sto3g_freq`, and `water_rhf_sto3g_spectroscopy`, which holds the same
  table). Proven: the oracle's gas-phase water Hessian violates translational (1.47e-3 Ha/bohr²) and rotational (5.3e-3
  Ha/rad²) invariance by more than the frequency tolerance, and its capture is the spectrum of that matrix; QuantumEngine's
  Hessian satisfies both and equals the derivative of its gradient. Not proven: that the early energy stop is the cause,
  nor that the defect accounts for −6.14, −1.46 and −0.35 cm⁻¹.
  - The differences: `hessian` of water RHF/STO-3G at the case geometry gives 2169.851, 4139.638 and 4390.676 cm⁻¹ with
    the standard atomic weights, the oracle 2175.9902, 4141.0987 and 4391.0278. Central differences of
    QuantumEngine's own gradient at h = 1e-3 and 5e-4 and at SCF tolerances of 1e-10 and 1e-12 give the analytic
    frequencies to 0.002 cm⁻¹.
  - The translational residual is the largest entry of `Σ_b H[a i, b j]`, zero for the derivative of any gradient that depends
    on the geometry alone. The four stored records of the oracle (two builds, 1 and 4 threads) agree to 1e-12 in it. Water in
    PBE/6-31G leaves 1.48e-3 Ha/bohr², water RHF/STO-3G in the C-PCM 5.5e-7 and H2 3e-13.
  - The rotational residual is `RᵀHR` for the rotation `R` in the molecular plane about the center of mass. At a geometry
    that is not an exact minimum an exact Hessian leaves a term with the gradient, `Σ_a (y_a G_ya + z_a G_za)`, here −1.1e-6 Ha/rad²,
    which QuantumEngine's residual equals to 5e-11.
  - Entry by entry the two Hessians differ by up to 1.0e-3 Ha/bohr² (O yy) and 9.0e-4 (H zz), and agree within 5e-6 on O zz. For O
    displaced along z, the zz entries before the oracle's symmetrization follow from its diagonal, the zero sum of a row and the mirror
    plane; they agree with QuantumEngine's to 5e-7.
  - The early stop: the displaced SCFs restart from the reference density (`vibrations/hessian.rs:134-140`) and stop once
    |ΔE| < 1e-10, whatever the change of the density (`scf/scf_cycle.rs:516,598`). Energy-only stops from the reference density on
    QuantumEngine's gradient span the bend from 2170 to 2197 cm⁻¹, which contains the capture's 2175.99; no path is shown to
    give the capture's three values, and the oracle's iteration counts are not captured.
  - The tests: "water rhf: oracle hessian invariance" holds the residuals of the stored Hessians and of QuantumEngine's, "water
    rhf: frequencies" the analytic frequencies against finite differences at 1 cm⁻¹, and "water rhf: gradient against energies" the
    gradient behind both against differences of the SCF energy. The captured frequencies are a listed defect and not compared.
  - Other captures: `h2_rhf_sto3g_freq` agrees to 0.005 cm⁻¹, the C-PCM water capture to 0.003 cm⁻¹, and
    `water_pbe_631g_spectroscopy` (PBE, whose gradient has a recorded oracle defect) differs by −3.61, +1.65 and
    −3.63 cm⁻¹. The oracle's numerical frequencies already differ between platforms by 4 cm⁻¹ (above).

The oracle's UHF has one defect:

- UHF stopping rule (`o2_ump2_631g`, `mp2_correlation`; the BWs2 energies of `o2_bws2_631g`). The oracle's UHF stops when
  |ΔE| < `scf_convergence` (`scf/uhf.rs:291`) and tests nothing else: `conv_tol_density` is
  parsed (`input/parser.rs:179-180`) and stored (`scf/scf_cycle.rs:190`), but `uhf.rs` never reads
  it. The energy still moves late in the run: at `scf_convergence 1e-12` iterations 15, 16 and 19
  change it by 2.4e-12, 2.9e-9 and 4.6e-10 Ha before it stops at iteration 21 on 4.0e-13. The UHF
  energy is second order in the orbital error and the UMP2 energy first order, so the UHF energy
  agrees (9.4e-11 Ha above QuantumEngine's, converged to commutator 1e-10) while the correlation
  does not: −0.2387464364 at `1e-10` and −0.2387432628 at `1e-12`, against −0.238742629821 from
  NWChem's RI-UMP2 on the same basis, fitting set and metric (`test/reference/nwchem_rimp2`), 3.81e-6
  and 6.33e-7 Ha below it. The printed α 1s orbital energy moves the same way: −20.772479 at `1e-10`,
  −20.772451 at `1e-12`, −20.772445 in QuantumEngine. `1e-12` is already at the resolvable floor of
  |ΔE| for this energy (QuantumEngine's floor is 1.0e-12, 32 eps |E|), so no input converges the
  oracle further. The test item "mp2: o2 parity" compares QuantumEngine with NWChem
  (−2.8e-10 Ha) at the `mp2.energy` tolerance; the oracle value is not compared, since its distance
  from the converged value is not bounded by anything the oracle tests.

- AO screening. `dft/vxc.rs:221` (restricted) and `:683` (unrestricted) keep an AO at a grid point
  only when `|φ| > 1e-15` and drop its gradient with it. A p function is 0 on its nodal plane while
  its gradient is not, so σ is wrong at the grid points on the planes through a nucleus. The total
  energies of every case run with a gradient-dependent functional (pbe, blyp, b3lyp, pbe0, tpss and
  the double hybrids, on molecules with p functions) carry it, as do `dh_total_energy` and the
  optimized energy of `water_optfreq`; they are listed in `defects`. Water PBE/6-31G: QuantumEngine minus the oracle is −1.53e-6 Ha.
  Measurements: "Kohn–Sham residuals against the oracle". The
  hydrogen-atom captures have no p function and stay compared.

The oracle's dynamics code at 8871d5f1 (`docs/src/dynamics.md`) has three defects:

- Masses. `system/periodic_table.rs:36-50` ends at Ne, and `run_bomd` gives every heavier element 1 amu
  (`dynamics/bomd.rs:70-78`). The captures hold H and O only; the `[md]` tables store their masses, and
  the parity items use them.
- Rotation of a diatomic. A thermostatted diatomic is counted with `3N − 5 = 1` degree of freedom
  (`dynamics/bomd.rs:84-108`), but the drift removal leaves its angular momentum in place
  (`dynamics/analysis.rs:48`), so its temperature is wrong. The captured diatomic (`md.h2_nve`) starts at rest.
- CSVR from 31 degrees of freedom on. The sum of `N_f − 1` squared normal numbers comes from the Wilson–Hilferty
  approximation from 30 terms on (`dynamics/thermostat.rs:208-226`), not from its distribution. No capture uses CSVR.

The oracle's SMD model at 8871d5f1 (`docs/src/solvation.md`) has four:

- Solvent surface tensions. `solvation/smd.rs:37-39` and the 19 solvents of `:84-278` convert mN/m to
  cal mol⁻¹ Å⁻² with 14.3932; the factor is 1.43932, so every stored tension is ten times too large (water
  1036.17 against 103.62). The values in mN/m themselves differ from the database by more than 1% for nitrobenzene (+8.4%),
  dmf (+5.8%), thf (−3.7%), dcm (+2.2%) and acetone (−1.8%).
- Other solvent descriptors. These values of `:84-278` differ by 1% or more from the Minnesota Solvent Descriptor Database (its source
  is in `data/solvents/solvents.txt`), by whose values the model is defined: methanol α 0.93 and
  β 0.60 (database 0.43 and 0.47), acetone β 0.50 (0.49), dmf β 0.69 (0.74), diethylether β 0.45 (0.41), nitrobenzene
  β 0.39 (0.28) and pyridine φ 1.0 (0.833). QuantumEngine takes the database's values, whose dielectric constants
  have more digits (water 78.355, not 78.36), so a comparison of two runs gives `epsilon` in the input.
- Surface term. `:473-548` takes the tension of each element from a linear table without a source, without the pair
  terms of the published model, and divides the solvent's tension by 100. The total energy of
  `water_rhf_631g_smd_1e10` holds this term and is listed in its `defects`; its converged energy, which does not
  hold it, is a reference.
- Gradient of the surface term. `:600-628` differences areas that are constant except where a point crosses a surface: it is
  exactly 0 for every atom of water and benzene (the `cds_gradient` cells).

The oracle's analysis code at 8871d5f1 (`docs/src/analysis.md`) has six:

- Open-shell `δ(A, B)` and `λ(A)` from the total density (`analysis/qtaim.rs:422-473`). The captures are closed-shell.
- IGMH free atoms. `analysis/igmh.rs:130-153` gives every element one exponential of norm 1.
- IGMH `sign(λ₂)`. `:157-181` diagonalizes the three diagonal second differences without the off-diagonal ones.
- IGMH fragments. `:183-221` joins atoms closer than 3.8 bohr, so the S22 water dimer, whose H···O distance is
  1.95 Å (3.69 bohr), is one fragment and its integrated `δg_inter` is 1e-14.
- IGMH pairs. The loop that finds the atoms of a pair (`analysis/igmh.rs:293-313`) leaves only its inner level, so every pair gets the
  last one: all 15 integrals of the dimer are 1.345500 and all 66 of benzene 0.219358.
- Basins. The ascent of `analysis/qtaim.rs:283-334` gives equivalent atoms different charges, and on a coarse grid an atom may get
  no point: three hydrogens of the water dimer in STO-3G at 0.30 bohr have population 0.

Not counted as a defect: the densities of the oracle's analysis cells differ from QuantumEngine's at single points, over the
50 stored points of `density_grid` by up to 1.9e-6 (water, 6-31G) and 1.2e-7 (benzene, STO-3G) relative to the value.
When the SCF of QuantumEngine runs at tighter tolerances (energy 5e-12 Ha, commutator and density 1e-10, against 1e-10 Ha
for the energy alone), its density changes there by 1.3e-9 and 7e-11 and the difference stays, so the stopping point of
QuantumEngine's SCF does not explain it. The cause is not established; the oracle's SCF threshold and its AO screening
are candidates. The sums over the grid agree within 1.6e-10 relative.

The oracle's post-HF code at 8871d5f1 (`docs/src/correlation.md`) has four:

- CCSD. The residual of `correlation/ccsd.rs:145-428` differs from the closed-shell CCSD equations in seven places. Two-electron integrals are `(pq|rs)`, `m`, `n`, `i`, `j`
  occupied, `a`, `b`, `e`, `f` virtual:
  1. the ring intermediate `A_mbej` takes `(mb|je)`, `(ef|mb)` and `(mn|je)` for `(me|jb)`, `(bf|me)` and `(nj|me)`;
  2. `A_mbej` and `B_mbje` take `t_nj^bf` for `t_nj^fb` and the reverse;
  3. the term of `A_mbej` in `t_j^f t_n^b` takes `(mf|ne)` for `(me|nf)`;
  4. the contraction with `B_mbje` takes `t_im^ea` for `t_im^ae`;
  5. `F_ae` and `F_mi` contain `½ t F_me` with the dressed `F_me`, where the bare Fock element belongs (zero for canonical orbitals), so a term quadratic in
     the singles counts twice;
  6. the terms `−P t_i^e t_m^a (me|jb)` and `−P t_j^e t_m^a (mi|be)` are missing;
  7. `F_mi` takes the exchange integral `(mn|ie)` for `(me|ni)` in its term linear in the singles.

  `test/scans/oracle_ccsd.jl` holds the evidence: a copy of the update with these terms as written follows the 13 printed energies of `water_ccsd_1e10` within
  1.5e-9 Ha, and with all seven corrected it converges to QuantumEngine's −0.1340981435 Ha on the same integrals, 7e-12 Ha apart.
  The oracle's −0.1396486108 lies 5.55e-3 Ha below, fifteen times the fitting error of CCSD in this basis (3.7e-4 Ha). QuantumEngine's CCSD agrees with Fermi.jl to 3.4e-12 Ha on
  exact integrals. The (T) formula is right, its amplitudes are not. `ccsd_correlation`, `ccsd_iterations` and `ccsd_triples` of `water_ccsd` and `water_ccsd_1e10` are `defects`.

- MP2 gradient. `gradients/mp2.rs:41-320` correlates every orbital with conventional integrals, where the energy
  (`correlation/mp2.rs`) freezes the core and is fitted, and its one-particle density blocks are a factor 4 too small, so it is
  not the derivative of the energy the optimizer adds it to. The results of `h2_mp2_631g_opt` are `defects`, and the
  `check` of the `g_mp2` rows is no reference. It also breaks symmetry: on the oxygen of planar water in STO-3G it is
  (−0.0171, 0.0091, 0.0069) Ha/bohr, where the first two components must vanish.
- Double-hybrid gradient. `optimization/optimizer.rs:112-136` adds that MP2 gradient, scaled, on Kohn–Sham orbitals. Its response has the full
  exchange of Hartree–Fock and no exchange-correlation kernel (`gradients/mp2.rs:193-214`), and no term holds the derivative of the
  exchange-correlation potential, so it is not the derivative of a double-hybrid energy ([Correlation](correlation.md), "The oracle's double-hybrid
  gradient"). No capture has it. The speed of the double-hybrid gradient is judged by the optimization of H2 (`opt_dh`, in total and per evaluation) and by `g_dh` of water; `g_dh` of H2 is
  shown and does not decide, because its time is that of the grid terms the oracle leaves out.
- D3 dispersion. `dispersion/d3.rs` and `dispersion/parameters.rs` count neighbors with another function and unscaled radii, hold 18
  pair coefficients, not the published ones, and take `C6 = 10` for every other pair; `dispersion true` prints the energy without adding it
  ([Dispersion](dispersion.md), "The oracle's dispersion code"). No capture has a dispersion energy, and the `check` of the `d3_energy` and `d3_gradient` rows is no reference: QuantumEngine's values
  are checked against the published ones in `test/reference/d3/values.toml`.
- BWs2. The pair equation of `correlation/bws2.rs:189-290` changes under a rotation of degenerate occupied orbitals, so the
  energy is not size-consistent for identical fragments, against the module's header. `water_bws2_631g` is a reference for QuantumEngine's
  `variant = :pair` only; the energies of `o2_bws2_631g` stand on the unconverged UHF orbitals above.
- dRPA of an open shell. `correlation/rpa.rs:19-21` reads the α orbitals only and applies the closed-shell factor. No capture has it.

Its excited-state code (`docs/src/response.md`) has seven; the energies of TDA with LDA and of spin-flip TDA on Hartree–Fock are right:

- Hartree–Fock in `run_mode spectroscopy` takes the LDA kernel and no exchange (`runners/spectroscopy.rs:244`): the excitation
  energies and strengths of `water_rhf_sto3g_spectroscopy` are no CIS values and are listed in its `defects`.
- Gradient-dependent functionals keep the density part of the kernel only (`dft/kernel.rs`): `water_tda_pbe0_631g`. That matrix, rebuilt
  on our orbitals, gives energies 1.9e-4 to 6.5e-4 Ha below the oracle's, where the two grids explain 7e-6; the cause of the rest is not
  established (`tda: oracle`, a broken test). The same rebuild for LDA agrees to 4.3e-7 Ha.
- Full response sends the non-symmetric product `(A − B)(A + B)` to a symmetric eigensolver, and `B` holds the exchange
  integral of `A` (`scf/tddft.rs:318-372`): `water_rpa_lda_sto3g`.
- Open-shell TDA has no coupling of the spins, no exchange and no kernel, and reports 0.01 for every oscillator strength
  (`scf/tddft.rs:199-277`); only the `tddft` row of O2 with `td = "tda"` runs it.
- ⟨S²⟩ of a spin-flip state adds amplitudes of open α and β orbitals matched by index, without their overlap
  (`scf/tddft.rs:141-165`), so the arbitrary sign of an orbital changes it. In `o2_sf_631g` the lowest state, which the exchange
  coupling makes the `M_S = 0` triplet, has 0.0478 and the fourth, 2.896 eV above it, 1.9877; a second run with the same
  energies to 1e-6 eV (the `tddft` cell) gives the fourth state 0.0228 and the second 1.9838.
- Triplets have no kernel (`scf/tddft.rs:468-532`); only the `tddft` row with `td = "triplet"` runs them.
- The rotatory strength is in atomic units under a cgs heading (`scf/tddft.rs:396`, `spectroscopy/uv.rs:56-61`).

The oracle's embedding code at 8871d5f1 (`docs/src/embedding.md`) has these defects:

- Counterpoise charge and multiplicity. Every run takes the whole input's charge and multiplicity
  (`scf/bsse.rs:57`, `:70`), so a charged or open-shell fragment is computed as the complex is.
- Counterpoise method. A correlated method other than a double hybrid is computed as
  Hartree–Fock without a message (`scf/scf_cycle.rs:214-234`, `:790-806`).
- Counterpoise with external charges. The repulsion among the charges is in every run
  (`scf/utils.rs:304-313`), so `raw` and `corrected` hold `−(n − 1) V_qq` for `n` fragments.
- Counterpoise ghosts. A ghost keeps its element's symbol (`scf/bsse.rs:57-63`), and the Hubbard
  map is selected by symbol (`scf/hubbard.rs:56`), so a U also acts on the ghost's d and f
  functions.
- Counterpoise fragments. Overlapping or missing atoms are accepted (`scf/bsse.rs:32-41`); a
  `fragments` block with one fragment per line, the form of `MANUAL.md` section E, keeps only its
  last line (`input/parser.rs:568-575`) and the run stops for lack of a second fragment.
- ONIOM layer methods. `method_to_xc` maps TPSS, MP2, coupled cluster and every method it does
  not list to Hartree–Fock without a message (`oniom/mod.rs:225-248`), and a double hybrid runs
  without its second-order term because `scf_dispatch` has none (`oniom/mod.rs:239-241`).
- ONIOM model indices. An index out of range is skipped when the model atoms are built
  (`oniom/mod.rs:162-166`) but used by the gradient loop (`:86-90`).
- ONIOM energy with a gradient-corrected layer. It holds the AO screening of "Kohn–Sham residuals against the oracle": the capture of
  methanol (B3LYP:RHF/6-31G, `oniom.methanol_b3lyp_rhf_631g`) lies 4.0e-5 Ha above ours, and 3.5e-8 Ha when our E_xc is
  evaluated with the same screening (item "oniom oracle: methanol").
  The bound of that difference, 1.02e-7 Ha, is the 1e-7 of the item "ks: oracle screening", which rounds up the differences measured on
  its water and O2 cases, and 1e-9 for each of the two Hartree–Fock energies. It was chosen after the uncorrected gap was known and before the
  corrected one was measured. The gradient has no such correction: it differs from the capture by 4.8e-5 Ha/bohr, bounded at 7.02e-5, the pins of its
  parts. An error of ours below that would not show there; the central differences of the energy in "oniom: gradient" and "oniom: chain rule"
  check it.
- ONIOM optimization. It ignores the constraints, returns `converged: true` with 0 steps whatever
  happened, panics when an evaluation fails, and runs its final SCF with the input's own method
  (`runners/geom_opt.rs:30-81`).
- The energy in a field. The oracle adds `+F·r` to the core Hamiltonian (`scf/scf_cycle.rs:346-358`)
  and has no term `−F·Σ_A Z_A R_A`, so its energy is not that of the molecule in the field; the
  open-shell cycles do not read the field (`scf/scf_cycle.rs:327-331`).

The published configuration-interaction roots of methane (Crawford, `docs/src/response.md`) are not compared: they differ from ours by up to
1.4e-7 Ha, and the published kinetic-energy integrals of carbon by 2e-6 Ha; which data differ is not known.

The captures at be9ed6b carried four defects that 8871d5f1 no longer shows, so their quantities are
compared again at the parity tolerance of their case:

- Boys function. At be9ed6b `integrals/boys.rs` started its downward recurrence from zero at order
  `max(n + ⌊t⌋ + 45, 50)`, too low for 15 ≤ t ≤ 60 (relative error −2.8e-10 at t = 40, −7e-9 at
  t = 50; `test/reference/fermi/GAP.md`), and the error reached the energies through the
  nuclear-attraction and RI integrals. At 8871d5f1 the recurrence starts at
  `max(n + ⌈2t⌉ + 35, 40)` for t ≤ 25 and runs upward from `F_0` above it (`boys.rs:8`, `:48-59`).
  The water RHF captures equal the Fermi.jl values: 6-31G −75.983974465724 (−75.983974465725 at
  `1e-12`; −75.983974472322 at be9ed6b), STO-3G −74.963023162867 (−74.963023162178). The other
  captures moved by the same cause: water RI-J +6.68e-9 (def2-SVP-JKFIT) and +5.216e-8 Ha
  (def2-universal-jkfit), water with the field +6.65e-9, benzene −3.07e-7, O2 UHF −1.22e-9, O2 UHF
  +U −1.39e-9, the 6-31G* fallback self-check −8.8e-9 Ha. The emulation of the be9ed6b algorithm
  (`test/reference/oracle_boys.jl`) remains for the speed gate's SCF step kernels, whose oracle
  timings stand at be9ed6b (`bench/oracle_gate.jl`, `step_inputs`).
- RI-K. At be9ed6b RI-K built K from `C_occ` without the factor 2 of `P = 2 C_occ C_occᵀ`
  (`scf/ri_k.rs:78-140`), so the Fock matrix carried half the exchange (−71.572641242797 Ha, 4.41
  Ha above the exact RHF energy). At 8871d5f1 `scf/scf_cycle.rs:689-709` scales it by 2:
  `water_rijk_631g_universal_*` is −75.983958980264 Ha, 1.55e-5 Ha above the exact RHF energy.
- QTAIM. At be9ed6b `h2_qtaim` reported 4 nuclear attractors for the two nuclei, and its
  Poincaré–Hopf line read `N_NACP - N_BCP + N_RCP - N_CCP = 3 [INCOMPLETE / NON-CONVERGED]`. At
  8871d5f1 it reports 2 and a satisfied line; `bcp1.r_b` is 1.4 (0.76 at be9ed6b).
- Restricted Hubbard +U. At be9ed6b the restricted energy carried an extra `½ tr(P V)`
  (`docs/src/scf.md`, "Hubbard +U"). At 8871d5f1 `scf/scf_cycle.rs:477-479` subtracts it, so the
  restricted energy is the Dudarev energy: `water_rhf_631gs_hubbard_1e10` is −75.978873882782 Ha
  (−75.968510663143 at be9ed6b, −0.0103632 Ha = −½ tr(P V)).

The oracle's angular tables, run through QuantumEngine (water PBE/6-31G, grid level 1, which uses only L302; one-off measurement with `test/reference/oracle_lebedev.jl`, QuantumEngine's rule replaced by the transcribed one): on the 8871d5f1 table the total energy moves by −5.7e-14 Ha, so the table error is nil at this precision; on the be9ed6b table it moves by −1.165503e-3 Ha, against the oracle's own capture move of −1.165572e-3 Ha (−76.299269743150 to −76.298104171112), a difference of 6.9e-8 Ha.

The `water_pbe_631g` total energy is −76.298104171112 Ha at 8871d5f1, +1.166e-3 Ha from be9ed6b
(−76.299269743150). The shift is the oracle's fix of its Lebedev L110 and L302 tables
(`dft/lebedev.rs:251-332`): at be9ed6b L110 built three of its point sets with the wrong generator
(`(a, b, 0)` points instead of `(a, a, b)`, one of them with the parameter 0.4950341775791724 in
place of 0.3956894730559419), and L302 swapped those two generators and wrote one
parameter as 0.9618308522614784 instead of 0.09618308522614784, so be9ed6b's angular tables were
defective. Oracle builds of be9ed6b patched with single files of 8871d5f1, all run on the case's
input: with the 8871d5f1 `lebedev.rs` alone, −76.298104177444 Ha (+1.1655657e-3 of the shift);
with `basis/shell.rs` and `basis/primitive.rs` as well, the same energy (the shells are s and p);
8871d5f1 itself, −76.298104171111 Ha. The remaining +6.3e-9 Ha is close to the Boys fix's
+6.6e-9 Ha on the RHF water energy at this geometry, so the new exchange-correlation backend
(`rustxc`) moves this energy by a few times 1e-10 Ha at most; that bound was not measured
directly. Also at 8871d5f1: `water_optfreq` (PBE0 is now the single functional ID 406, `scf/scf_cycle.rs:223`)
optimized energy −75.2542820402 Ha (−6.59e-4) and frequencies 2038.4949, 3718.514, 3947.9974 cm⁻¹
(−30.15, +4.57, +1.80); `water_ccsd` `ccsd_correlation` −0.1396483927 (−0.1227819979; the CCSD
module was rewritten, `correlation/ccsd.rs`).

The speed gate (`bench/oracle_gate.jl`) also compares a `check` value per kernel between
the arms. Some oracle kernels are inaccurate there, so their `check` is listed in
`ORACLE_DEFECT_CHECKS` and not compared (the kernel is still timed):

| kernel | aux | case | why it is wrong |
|---|---|---|---|
| `ri_mo` (`scf::ri_mo::build_ri_mo_tensors`) | def2-universal-jkfit | water, benzene | Σ x² over the occupied-virtual block, against Σ r_iaᵀ V⁻¹ r_ia on the same Float64 three-center integrals with the metric step in 512-bit BigFloat, is off by 8.7e-6 (water/6-31G) and 1.4e-6 (benzene/6-31G) relative; QuantumEngine is off by 1.5e-12 and 1.1e-10. Rounding the metric's entries by ±½ ulp moves the reference by at most 1.3e-12 and 2.7e-11, so the loss is in the oracle's computation, not in the metric's condition number (4.6e11 and 6.2e14). The oracle's three-center integrals agree with QuantumEngine's through `ri_j` (8e-11), and with def2-SVP-JKFIT the two `ri_mo` values agree to 3.2e-9. Which oracle step loses the accuracy is not identified. QuantumEngine's value is tested by the item "mo: ri tensor against a BigFloat metric". |
| `ri_k`, `ri_k_direct` (`scf::ri_k::build_k_ri_mode`) | def2-universal-jkfit | benzene | ½ tr(P K) with K from the occupied orbitals (the oracle's convention), against Σ_ij r_ijᵀ V⁻¹ r_ij on QuantumEngine's Float64 three-center integrals and core-guess orbitals with the metric step in 512-bit BigFloat (38.3720332506): the oracle is off by 1.37e-8 relative, QuantumEngine by 2.2e-10. The orbitals of the two arms agree: their exact-exchange checks ½ tr(P K) differ by 1.6e-9. With water the two values agree within the gate's 1.26e-8 and the check stays compared. |
| `g_ri_j`, `g_ri_k` (`gradients::ri::grad_ri_j`, `grad_ri_k`) | def2-universal-jkfit (both kernels); def2-SVP-JKFIT (`g_ri_k`) | water, benzene; benzene | Σ g² over the atoms and axes (6-31G, the core-guess orbitals), against the same gradient with the fit coefficients solved in 512-bit BigFloat from the Float64 metric and three-center integrals. Water, def2-universal-jkfit: the oracle is off by 1.1e-7 (RI-J) and 1.6e-6 (RI-K) relative, the gate's gradient (pseudo-inverse metric) by 5e-15 and 4e-14. Benzene, def2-universal-jkfit (metric condition number 6.2e14): the oracle by 2.2e-8 and 2.3e-3, the gate's gradient by 5.1e-9 and 3.2e-6. Benzene, def2-SVP-JKFIT: the oracle by 7.0e-9 and 1.7e-8 (above the gate's 1.26e-8), the gate's gradient by 6e-15 and 2e-14. Water, def2-SVP-JKFIT: the oracle by 2.9e-9 and 6.9e-10; these checks stay compared. The gradients of the bench (the fit and the contraction of the RI-J and RI-K energies) match central differences of those energies to 1e-9. Which oracle step loses the accuracy is not identified. |
| `scf_rijk` (`scf::scf_cycle::scf_dispatch` with RI-J and RI-K) | def2-universal-jkfit, def2-SVP-JKFIT | water | The check is the total energy, and the oracle's RI-K holds half the exchange (the `water_rijk_631g_universal_*` row above). QuantumEngine's RI-J+RI-K energy of the timed run is instead checked against an untimed QuantumEngine exact-exchange run on the same case at `energy_tol = 1e-10`, within the RI fitting bound of the auxiliary set (`RIJK_EXCHANGE_BOUND`, each entry the bound the test item "ri: rijk against exact exchange" asserts; the gate throws for a row without an entry). |
| `vxc_rks` (`dft::vxc::build_vxc`) | none | water (lda, pbe, tpss), benzene (pbe) | The check is E_xc on the density of the arm's own converged SCF, which is first order in the density. The oracle's density carries the AO-screening defect above (through its SCF and, for the gradient-corrected functionals, in E_xc itself; TPSS's τ is built from the unscreened orbitals and its potential from the screened ∇φ) and the oracle's stopping point: its SCF stops on \|ΔE\| < `scf_convergence`, a DIIS error below min(100 tol, 1e-5) or a density change below min(10 tol, 1e-5) (`scf/scf_cycle.rs`), and returns the density of the next undamped diagonalization. QuantumEngine minus the oracle at 1 thread: water LDA −2.93e-7 Ha, PBE −6.88e-6, TPSS +8.27e-4, benzene PBE −1.44e-4. A replica of the oracle's restricted cycle on QuantumEngine's integrals (its GWH guess, Fock damping, DIIS with its pruning and coefficient bound, density mixing and stopping rule, `scf_convergence` 1e-10) with its screened E_xc and potential gives the oracle's E_xc within 1.6e-14 (LDA), 1.3e-11 (PBE), 4.5e-11 (TPSS) and 7.4e-11 Ha (benzene PBE), and its benzene `scf_dft` energy within 2.1e-10 Ha. The same screened functional converged to its own fixed point lies within 3e-7 Ha of QuantumEngine's E_xc for LDA and PBE: the LDA gap is the stopping point alone. QuantumEngine's Kohn–Sham energies with these functionals are checked against NWChem 7.3.1 by the items "ks: matched grid", "ks: water reference" and "ks: water tpss reference", and the benzene PBE energy against Libxc 7.2.0 by its `scf_dft` row of `oracle_overrides.toml`. |
| `vxc_uks` (`dft::vxc::build_vxc_uhf`) | none | o2 (pbe) | As `vxc_rks`, with the UHF stopping rule above in place of the restricted one. QuantumEngine minus the oracle: −3.06e-4 Ha. A replica of `uhf_cycle` (core guess with the first β orbital scaled by 0.99, DIIS per spin from the third iteration, stop on \|ΔE\| < 1e-10) with the screened functional gives the oracle's E_xc within 1.57e-6 Ha: the energy still jumps by 5.4e-7 Ha at its 18th iteration after a change of 6.4e-10 at the 15th, and the oracle's own values on the two gate hosts differ by 4.6e-7 Ha. QuantumEngine's O2 PBE energy is checked against NWChem 7.3.1 by "ks: o2 reference" and "ks: matched grid". |
| `g_xc_uks` (`gradients::dft_xc_spin::grad_xc_udft`) | none | o2 (pbe, b3lyp; grid levels 1 and 3) | The check is Σg² of the XC gradient at the fixed spin densities of the shared core-guess orbitals. The spin gradient keeps an AO at a point only when \|φ\| > 1e-15 and drops its gradient and Hessian with it (the restricted `grad_xc_rks` has no such screening, and its `g_xc_rks` checks agree), which loses ∇φ on the nodal planes of O2's p functions. QuantumEngine's Σg² minus the oracle's: +7.2e-4 to +7.3e-4 relative (PBE), +1.01e-3 to +1.02e-3 (B3LYP). QuantumEngine's gradient with that screening and the oracle's cutoff ρα + ρβ < 1e-15 gives the oracle's Σg² within 5.5e-8 and 5.8e-8 relative for B3LYP (components within 3.7e-9 Ha/bohr) and 2.3e-6 and 1.1e-5 for PBE (components within 8.6e-7), at levels 1 and 3. QuantumEngine's own gradient on these densities agrees with the 4th-order central difference (step 0.005 bohr, the grid rebuilt at each geometry) of its E_xc within 1.4e-9 Ha/bohr over all six components; the item "uxc gradient: fd" tests the same on O2 and OH at other densities. |
| `mp2` (`correlation::mp2::calculate_mp2_ri`, unrestricted) | def2-SVP-JKFIT | o2 | The UHF stopping rule above: the oracle's UMP2 correlation energy, −0.2387464364 Ha at `scf_convergence` 1e-10, lies 3.81e-6 Ha below NWChem's RI-UMP2 on the same basis, fitting set, metric and frozen core (−0.238742629821). QuantumEngine's value is checked against NWChem by the item "mp2: o2 parity". |

The other `h2_qtaim` quantities (the counts of bond, ring and cage critical points and the bond
critical point's ρ, Laplacian, `R_e`, `R_b`, `Delta_R` and ellipticity) are references.

### Tolerances

| row | value | justification |
|---|---|---|
| `hf.energy` | 1e-9 Ha | AGENTS.md parity tolerance for HF energies; measured closed-shell oracle noise ~1e-12 |
| `mp2.energy` | 1e-9 Ha | AGENTS.md parity tolerance for MP2 energies |
| `uhf.energy` | 1e-7 Ha | AGENTS.md parity tolerance for UHF energies |
| `geometry.angstrom` | 1e-4 Å | AGENTS.md parity tolerance for geometries |
| `frequency.cm1` | 1 cm⁻¹ | AGENTS.md parity tolerance for frequencies |
| `dft_closed.energy` | 1e-5 Ha | measured margin: the closed-shell PBE/6-31G energies of the oracle's water optimization differ by 1.5e-6 Ha at the shared first geometry and at most 5.2e-6 Ha over its four steps |
| `gradient.norm` | 5e-5 Ha/bohr | measured against the printed norms of the water PBE/6-31G optimization: at most 4.9e-5, at the shared first geometry (the DFT grid), rounded up to one digit |

`tolerances.toml` has no rows for `ccsd.energy` or `qtaim.*`; a comparison of one of these quantities throws
for its missing row.

The density analysis is compared with the captured reports and the records of the oracle's kernels (`bench/results/oracle_cache`),
in atomic units, on water (RHF/6-31G, 0.15 bohr), benzene and the water dimer (RHF/STO-3G, 0.30 bohr). Basins are those of
`method = :grid_bader`, with raw `λ`. For benzene and the dimer only the sums over all basins are compared, because grid points lie on their symmetry
planes and rounding decides to which atom these belong. Rows marked "measured" have a tolerance set from the largest difference, not in advance:

| quantity | largest difference | tolerance | item |
|---|---|---|---|
| critical points: position | 2.0e-6 | 1e-3 | "oracle: critical points" |
| critical points: ρ, ∇²ρ | 5.3e-8, 7.8e-7 | 1e-4 | "oracle: critical points" |
| Abramov's `G` at the bond and ring points | 1.4e-7 | 1e-6 | "oracle: critical points", "cp: water" |
| length of a bond path: water; benzene; dimer | 7.4e-6; 3.8e-5; 2.6e-4 | 1e-5; 4e-5; 3e-4, measured | "oracle: path lengths" |
| populations of water; their sum for the others | 4.4e-6; 3.5e-6 | 1e-5, measured; five decimals are printed | "basins: oracle", "oracle: basin totals" |
| volumes | none in the four decimals printed | 1e-4 | "basins: oracle", "oracle: basin totals" |
| energies of the atoms of water; their sum for the others | 1.1e-6; 1.4e-7 | 1e-5; 1e-6, measured | "basins: oracle", "oracle: basin totals" |
| dipoles, quadrupoles of water | 4.1e-7, 6.3e-7 | 2e-6, 5e-6, measured | "basins: oracle" |
| `λ`, `δ` of water without the points where ρ ≤ 1e-5, which the oracle leaves out | 3.7e-6, 2.6e-6 | 1e-5, measured | "basins: oracle" |
| `Σλ + ½Σδ` of the others, without the same points | 6.7e-6 | 1e-5, measured; five decimals are printed for the dimer | "oracle: basin totals" |
| Lagrangians by the oracle's second differences | 1.3e-7 | 1e-6, measured | "basins: oracle", "oracle: basin totals" |
| density cube of water: header; values where ρ > 1e-10 | none; 9.7e-6 relative, with six digits printed | equal bytes; 1e-5 relative | "oracle: density cube" |
| NCI: selected points and volumes of the classes | none | equal; 1e-10 | "oracle: nci" |
| NCI: population, mean, limits and center of the classes | 4.5e-9 | 1e-6, measured | "oracle: nci" |
| NCI: `s` and sign(λ₂)ρ at 50 points | 7.4e-6, 4.5e-7 | 1e-5, 1e-6, measured | "oracle: nci" |
| ELF with `damping = 0.002` at 50 points | 4.6e-7 | 1e-6 | "oracle: elf" |
| condensed Fukui indices of water | 9.5e-9 | 1e-6 | "fukui: water" |
