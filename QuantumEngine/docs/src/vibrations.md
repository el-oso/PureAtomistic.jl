# Vibrations

`QuantumEngine.Vibrations` holds the nuclear Hessian, the harmonic vibrational analysis,
thermochemistry and infrared intensities.

## Conventions

- Geometries are `3 × natom` matrices in bohr; a Cartesian vector is the column-major `vec` of such a
  matrix: atom `a`, axis `k` is entry `3 (a − 1) + k`. The Hessian is in Ha/bohr², so entry `(i, j)` is
  the derivative of gradient component `i` with respect to coordinate `j`.
- Masses are in amu. [`masses`](@ref QuantumEngine.Vibrations.masses) returns the mass of each atom
  (the most abundant isotope unless the atom carries another), or with `average = true` the standard
  atomic weight of its element; a ghost atom has no mass and throws.
- [`principal_moments`](@ref QuantumEngine.Vibrations.principal_moments) returns the three moments of
  inertia in amu bohr², ascending, about the center of mass of the masses given. A molecule is linear
  when the smallest moment is at most `linear_tol` times the largest; with `linear_tol = sqrt(eps(T))`
  a rotated linear molecule in `Float32` is still linear. A single atom has all
  moments zero and no rotation.
- Every error of the module starts with `vibrations:`.

## The oracle's vibrations code

What the oracle at commit 8871d5f1 does, file by file, and how QuantumEngine treats each part. Line
numbers are of that commit.

| Oracle code | What it does | QuantumEngine |
|---|---|---|
| `vibrations/hessian.rs:46` | Step `h = 0.001` bohr | Not needed: the Hessian is by automatic differentiation |
| `vibrations/hessian.rs:63-94` | Central difference `(G(R+h) − G(R−h)) / 2h` by rows (forward with `--forward-hessian`, `:63-78`) | Not needed (AD); `test/fd_hessian.jl` keeps a central difference as the test oracle |
| `vibrations/hessian.rs:53` | The `6N` displaced gradients run in parallel (rayon, one row per task) | Not needed (AD) |
| `vibrations/hessian.rs:134-140` | Each displaced SCF at `conv_tol = 1e-10`, started from the reference density | Not needed (AD) |
| `vibrations/hessian.rs:104-111` | Symmetrization `(H + Hᵀ)/2` | Ported: `hessian` symmetrizes after checking the asymmetry |
| `vibrations/hessian.rs:20-31`, `runners/mod.rs:56-62` | `--analytical-hessian` calls `src/hessian/`; `--forward-hessian` | `src/hessian/` is not ported; the flags have no counterpart |
| `vibrations/mod.rs:33-35` | Masses from `units.rs` standard atomic weights | Ported with `average_masses = true`; the default is the most abundant isotope |
| `vibrations/mod.rs:38-49` | Mass weighting `H_ij / √(m_i m_j)` | Ported (`_mass_weight!`) |
| `vibrations/mod.rs:63-92` | Translations, and rotations about the x, y and z axes through the center of mass | Deviates: rotations about the principal axes, so a linear molecule drops exactly one |
| `vibrations/mod.rs:94-106` | Gram–Schmidt, vectors of norm below 1e-6 dropped | Deviates: the principal-axis rotations are orthogonal already; the linear test is `_islinear` |
| `vibrations/mod.rs:108-113` | `P K P`, `P = I − Σ u uᵀ` | Ported (`_project!`) |
| `vibrations/mod.rs:116-120` | All `3N` eigenpairs of the projected matrix, ascending (faer) | Deviates: the `3N − 6` (`3N − 5`) vibrations are the eigenpairs farthest from the rigid motions; the others are `tr_eigenvalues` |
| `vibrations/mod.rs:125-138` | `ν = sign(λ) √|λ| √(E_h / (a₀² amu)) / (2π c · 100)` | Ported (`FREQ_CM1`) |
| `vibrations/mod.rs:155-179` | Table labels: `|ν| < 50` is "T/R", negative is "Im"; a minimum when no mode is below −50 | Belongs to the table writer |
| `vibrations/frequencies.rs:50-58` | Reduced mass `1 / Σ_j q_j² / m_j` | The same convention in `analyze`; the file is not compiled into the oracle (no `mod frequencies`), so the oracle reports no reduced masses |
| `vibrations/thermo.rs:33` | `P = atm × 101325` Pa | Ported |
| `vibrations/thermo.rs:44`, `:86` | Modes above 1 cm⁻¹ count | Ported (`min_frequency = 1`) |
| `vibrations/thermo.rs:56-60` | Sackur–Tetrode translational entropy; `U_trans = 3/2 RT` | Ported |
| `vibrations/thermo.rs:66-77` | Rotor: linear when the smallest moment is below 1e-45 kg m², then the largest moment in the linear-rotor formula | Deviates (defect): water's moments are 1.0e-47, 2.1e-47 and 3.1e-47 kg m², so the oracle treats water as linear; QuantumEngine uses the relative test `_islinear` |
| `vibrations/thermo.rs:90-91` | A mode with `x = hν/kT ≥ 50` is dropped from `S_vib` and `U_vib` | Deviates: `expm1` and `log1p`, no cut (at `x = 50` a dropped term is about 1e-20 R in `S_vib` and 1e-20 RT in `U_vib`) |
| `vibrations/thermo.rs:98-111` | `S_elec = R ln(2S+1)`; `U = E + ZPE + U_thermal`; `H = U + RT`; `G = H − TS` | Ported |
| `vibrations/thermo.rs:156-185` | Moments of inertia in kg m² from the standard atomic weights | Ported (`principal_moments`, amu bohr²) |
| `spectroscopy/ir.rs:39-64` | `dμ/dQ` by central differences along the mass-weighted mode, `δ = 0.01`, two SCFs per mode at the user's convergence from the default guess | Deviates: `dμ/dQ` from the polar tensor of the Hessian computation (`hessian` of a generic evaluator returns it; the SCF route is not written yet) |
| `spectroscopy/ir.rs:45` | Modes below 50 cm⁻¹, imaginary ones included, get intensity 0 | Deviates: every mode gets its intensity |
| `spectroscopy/ir.rs:71-72` | `I = 974.8801 |dμ/dQ|²` km/mol | Ported with `IR_KM_PER_MOL = 974.8801118` from CODATA 2018 (1.2e-8 relative) |
| `spectroscopy/dipole.rs:139-166` | `μ = Σ Z_a R_a − tr(P r)`, origin at the coordinate origin | Ported (`SCF.dipole_moment`) |
| `runners/vibrations.rs:11-82` | `run_frequency`: reference SCF, Hessian from it, frequencies, thermochemistry | Ported by the input path (not written yet) in the same order |
| `runners/vibrations.rs:93-115` | `run_opt_freq`: `optimize_geometry` with `grad_tol 5e-4` and the default `RedundantInternalBFGS` (`optimization/optimizer.rs:46`, dispatch `:190-191`); stops on non-convergence | Ported by the input path (not written yet) through `Geometry.optimize` |
| `runners/vibrations.rs:117-131` | A final SCF at the optimized geometry | Ported by the input path (not written yet) |
| `runners/spectroscopy.rs:180-203` | IR after the Hessian and frequencies | Ported by the input path (not written yet) in the same order |
| `input/parser.rs:104-111`, `input/types.rs:253-255` | `temperature` (298.15 K), `pressure` (1 atm), `symmetry_number`/`sigma` (1) | `thermochemistry` has the same defaults (`temperature`, `P_atm`, `symmetry_number`) |
| `system/units.rs:39-68`, `:132-144` | Standard atomic weights H–Zn; a ghost (`Bq`) gets its element's mass | Deviates for ghosts: `masses` throws. The weights equal `Units.element(Z).mass_average` for H, Li, B, C, N, O, Mg, Si, S, Cl, Ca, Ti, Fe, Cu, Zn; they differ in the last digits for He, Be, F, Ne, Na, Al, P, Ar, K, Sc, V, Cr, Mn, Co, Ni (Ar: 39.948 against 39.95) |
