# Excited states and spectroscopy

TDDFT, the static polarizability and Raman activities are not written yet. This page records the oracle's code for them and the
data captured from it.

## The oracle's excited-state and response code

What the oracle at commit 8871d5f1 does, and how QuantumEngine treats each part: "same", "differs", or "defect" (a row under
"Known oracle defects" in [Parity with the oracle](parity.md)). Line numbers are of that commit.

| Oracle code | What it does | QuantumEngine |
|---|---|---|
| `scf/tddft.rs:91-197` | Spin-flip TDA from the α occupied to the β virtual orbitals with exchange `c_x (ij\|ab)`, 0.5 for a functional without exchange; full diagonalization | Same matrix; iterative by default |
| `scf/tddft.rs:141-165` | ⟨S²⟩ of a spin-flip state from its amplitudes, open orbitals of α and β matched by index | Defect: the overlap of the α and β orbitals is missing, so their arbitrary signs enter |
| `scf/tddft.rs:199-277` | Open-shell TDA: `Δε + (ia\|jb)` within each spin | Defect: no coupling of the spins, no exchange, no kernel, and every oscillator strength is 0.01 (`:267`) |
| `scf/tddft.rs:278-352` | Closed-shell singlets: `A = Δε + 2(ia\|jb) − c_x (ij\|ab) + 2K_xc`; for `rpa` the matrix `B` is `A` without `Δε` | TDA same for LDA; `B` is a defect: its exchange integral is `(ib\|ja)` |
| `scf/tddft.rs:355-372` | `rpa`: the product `(A − B)(A + B)`, which is not symmetric, goes to a symmetric eigensolver; negative squares are dropped | Defect |
| `dft/kernel.rs:15-120` | The kernel holds the second density derivative only, on 50 × 110 points per atom | Same for LDA on the SCF grid; defect for a gradient-dependent functional |
| `scf/tddft.rs:396` | Rotatory strength with the magnetic factor `−1/(2c)`, in atomic units under a cgs heading | Defect in sign and unit, once QuantumEngine's test of the definition confirms it |
| `scf/tddft.rs:450-532` | Triplets: `Δε − c_x (ij\|ab)` | Defect for a functional: no kernel |
| `runners/spectroscopy.rs:59-61` | `run tddft` with Hartree–Fock hands the solver a functional of ID 0 | Differs: CIS is a case of its own |
| `runners/spectroscopy.rs:244` | `run_mode spectroscopy` with Hartree–Fock takes the LDA kernel and no exchange | Defect |
| `spectroscopy/polarizability.rs:13-80` | Polarizability from dipoles of six SCFs at ±0.001 a.u. | Differs: from the response equations |
| `spectroscopy/raman.rs:31-104` | Two polarizabilities per mode at ±0.01 along the mass-weighted mode; `45 α'² + 7 γ'²`; modes below 50 cm⁻¹ get 0 | Same formula; analytic derivatives, every mode |
| `scf/cphf_electric.rs:9` | Uncoupled response | Not called by the polarizability or Raman code |
| `spectroscopy/nto.rs:173-372` | Natural transition orbitals of the five largest singular values, overlap on a small grid, labels by thresholds | Same decomposition, all pairs |
| `spectroscopy/convolution.rs:21-98`, `runners/spectroscopy.rs:119-139` | Spectra: Gaussians of width 15 nm from 200 to 800 nm at 601 points, 1239.84 eV nm; CSV files | Same files |

## Captured excited states and response properties

`[case.<name>]` in `test/oracle/references.toml`; all at `bench/oracle_cases/water.xyz` or the O2 triplet, SCF converged to 1e-10.

| Case | Quantity | Captured |
|---|---|---|
| `water_tda_lda_sto3g` | TDA singlets (Ha), first three | 0.422453, 0.507056, 0.519666 |
| `water_rpa_lda_sto3g` | "Full" response (Ha), first three | 0.419701, 0.506515, 0.526978: the third lies above TDA, which the right equations exclude; defect |
| `water_tda_pbe0_631g` | TDA singlets (Ha), first three | 0.302183, 0.379113, 0.384587; defect |
| `o2_sf_631g` | Spin-flip energies (eV), first four | 0.4554, 1.9674, 1.9674, 3.3516; ⟨S²⟩ is a defect |
| `water_pbe_631g_spectroscopy` | Polarizability, diagonal (a.u.) | 6.9832, 1.5411, 4.9456 |
| `water_pbe_631g_spectroscopy` | Raman activities (Å⁴/amu) | 14.4973, 83.1690, 43.0507 |

`run tddft` with `method rhf` stops: the exchange–correlation library refuses the functional of ID 0, exit code 101. The program
has no input for CIS that gives CIS values.

The `tddft`, `polarizability` and `raman` cells in `bench/results/oracle_cache/` hold the same quantities in full precision, also
for benzene (PBE0/STO-3G) and for water in RHF: polarizability 6.638699, 1.395080, 4.401905 (6-31G); Raman activities 9.277478,
47.799732, 21.550902 at the RHF/STO-3G minimum. The `tda` cell of O2 shows the open-shell defect: 0.01 for each strength.
