# Solvation

`QuantumEngine.Solvation` puts a molecule into a conductor-like polarizable continuum (C-PCM). The solute
sits in a cavity, the union of atomic spheres; outside it the solvent is a medium of relative permittivity ε. The
solvent responds with charges on the surface of the cavity, which are computed in every iteration of the
self-consistent field. The SMD model adds radii of its own and a surface term for what the continuum leaves out.

```julia
using QuantumEngine.SCF, QuantumEngine.Solvation
options = SolvationOptions(; model = :cpcm, epsilon = 78.39, cavity = CavityOptions(; switching = :iswig))
r = run_scf(RestrictedReference(), mol, bs, WithSolvation(HartreeFock(PackedJK()), options))
r.energy_components.solvation
```

In an input file: `solvation pcm`, with `epsilon`, `pcm_radii` (the scale of the radii), `pcm_grid` (the points
per sphere) and `pcm_switching`, or `solvation smd`, with `solvent`, `epsilon`, `pcm_grid` and `pcm_switching`; see
[Input files](input.md).

## Equations

With `V_i` the electrostatic potential of the nuclei, the external point charges and the electrons at the surface point
`s_i`, the charges solve `A q = −f V`, `f = (ε − 1)/ε`, and the solvation energy is `G = ½ q·V`. The derivative of `G`
with respect to the density matrix, `−Σ_i q_i ⟨μ|1/|r − s_i||ν⟩`, is added to the Fock matrix of each spin. `G` is the
stationary value of `q·V + qᵀA q/(2f)` over the charges, so its nuclear gradient at a fixed density is
`qᵀ dV + qᵀ dA q/(2f)`, without a response of the charges.

The potential at the points is linear in the density. Its integrals are computed once per geometry when they fit the memory
limit of the run, `nao(nao + 1)/2` numbers per point, and an iteration then costs two matrix–vector products and one
solve with the factor of `A`. Above the limit they are computed in every iteration, and the workers of the run are
split between them and the Coulomb and exchange matrices.

## The two cavities

Each sphere carries the points of a Lebedev rule (`order`, 110 by default). The radii are Bondi's times 1.2; the
main-group elements that Bondi does not list take the radii of Mantina et al. (J. Phys. Chem. A 113, 5806 (2009)), and an element
in neither table needs `radii`, one radius per atom.

- `switching = :none`, the default and the oracle's cavity: a point inside another sphere is left out, and the charges are
  points, `A_ij = 1/r_ij`, `A_ii = 1.07 √(4π/a_i)`. The energy jumps when a geometry change covers or uncovers a point, by 1e-6
  to 1e-5 Ha in the scan of H2 of the item "pcm: smooth scan"; the gradient is the one at a fixed set of points. Points of two
  spheres can come so close that `A` is indefinite (water at 110 points is such a case); the equations still have a
  unique solution.
- `switching = :iswig`, the discretization of Lange and Herbert (J. Chem. Phys. 133, 244111 (2010)): the charges are Gaussians, and a
  smooth function switches each one off as another sphere covers it. The energy is continuous, and the gradient is that of
  the energy. Use it for geometry optimizations and scans. For water in HF/6-31G** it gives the published −6.93 kcal/mol
  (item "pcm: published").

## The SMD model

`SolvationOptions(; model = :smd, solvent)` is the model of Marenich, Cramer and Truhlar, J. Phys. Chem. B 113, 6378 (2009),
called M here, with part III of its supporting information (MS). `solvent` is a row of `Input.solvent_table()`, or an
`Input.Solvent` with descriptors of your own. The solvation term of the energy is `½ q·V + G_CDS`.

*Electrostatics.* The C-PCM of the sections above, with the permittivity of the solvent, on the Coulomb radii of M Table 3
without a scale: H 1.20, C 1.85, N 1.89, F 1.73, Si 2.47, P 2.12, S 2.49, Cl 2.38, Br 3.06 Å, and O 1.52 Å, plus
`1.8(0.43 − α)` Å in a solvent of hydrogen-bond acidity α below 0.43 (M eq 16). Another element has its radius of Bondi, or
2 Å where Bondi lists none (M p. 6384); a run from an input file names such elements in a warning. The authors solve the nonhomogeneous Poisson equation by IEF-PCM; this package has no IEF-PCM. In their comparison
(M Table 12, HF/6-31G*, neutral solutes) the C-PCM of the same program differs from it by 0.08 kcal/mol, mean unsigned, in solvents of
ε ≥ 32 and by 0.49 kcal/mol below, where it binds more strongly on average. With HF and C-PCM the mean unsigned error of the model in the 90
nonaqueous solvents is 0.95 kcal/mol instead of 0.73 (M Table 15).

*Surface term.* `G_CDS = Σ_k (σ_k + σ_M) A_k`. `A_k` is the exposed area of atom `k` on Bondi's radii plus 0.4 Å
(`solvent_radius`), with the smooth switching function and 770 points per sphere whatever the cavity of the charges, so that
the term has derivatives. The surface tension `σ_k` depends on the elements around atom `k`, by functions of the distances that
go smoothly to 0 (MS pp. S2 to S4); that of an element other than H, C, N, O, F, Si, S, Cl and Br is 0 (MS p. S3): among the elements with a radius of Bondi,
He, Li, Ne, Na, Mg, P, Ar, K, Ni, Cu, Zn, Ga, As, Se, Kr, Pd, Ag, Cd, In, Sn, Te, I, Xe, Pt, Au, Hg, Tl, Pb and U. Such an atom adds its area times `σ_M`, and two of them change the tension of other atoms: P that of an O beside
it, P and I that of an N through the carbon they share. The parameters are `σ̃ = σ̃[n] n + σ̃[α] α + σ̃[β] β` of the solvent
(M eq 8), or, in water, numbers of their own; the molecular surface tension `σ_M` comes from the surface tension γ and the fractions φ and ψ
of the solvent (M eq 9) and is 0 in water. The term does not depend on the density: it adds a constant to the SCF, and its gradient and second derivatives,
those of the surface tensions included, are PureTaylor series.

*Parameters.* The 37 that M keeps, in cal mol⁻¹ Å⁻² (M Tables 4 and 5):

- water, 13: H 48.69, C 129.74, H–C −60.77, C–C −72.95, O–C 68.69, N–C −48.22, N–C(3) 84.10, O–N 121.98, F 38.18, Cl 9.82, Br −8.72,
  S −9.10, O–P 68.85;
- factors of the refractive index, 12: C 58.10, H–C −36.37, C–C −62.05, O −17.56, H–O −19.39, O–C −15.70, N 32.62, C–N −99.76, Cl −24.31,
  Br −35.42, S −33.17, Si −18.04;
- of the acidity, 5: C 48.10, O 193.06, O–C 95.99, C–N 152.20, N–C −41.00;
- of the basicity, 4: C 32.87, O −43.79, O–O −128.16, O–N 79.13;
- molecular, 3: γ 0.35, φ² −4.19, ψ² −6.68.

A pair `X–Y` is the tension that atoms Y near an atom X add to that of X. The item "smd: parameters" compares every number, and the distances of MS, with a second
transcription of the printed tables (`test/data/smd_parameters.txt`).

*What the energy is.* The free energy of solvation is the energy of the SMD run minus that of the gas-phase run at the same geometry, for a
concentration of 1 mol/L in both phases; from 1 atm in the gas phase add 1.89 kcal/mol (M p. 6381).

### Comparison with published free energies

M prints no table of single solutes, but part II of its supporting information gives the mean signed error of each class of solutes
(Tables S1 and S2), and five classes have one member. For these the reference value of part I (Table S1) plus the signed error is the free
energy M computed. The tolerance of 0.3 kcal/mol was chosen before the first comparison, which had geometries in B3LYP/6-31G*. The columns for HF/6-31G* geometries were
computed after that result was known; the levels named below were taken from their sources before their results were.

*Geometries.* M does not state the level of its gas-phase geometries. The source it names for its training set is the Minnesota Solvation Database (refs 42 and 89).
The manual of its version 2012 (`comp.chem.umn.edu/mnsol`, "Version History") says that the geometries of version 2009 "were optimized using mPW1PW/MIDI! and HF/MIDI!".
Kelly, Cramer and Truhlar, J. Chem. Theory Comput. 1, 1133 (2005), called K here, the first source that manual names for the 274 aqueous data, used mPW1PW/MIDI! (written MPW25/MIDI!) for every unclustered solute and
B97-1/MG3S for the clusters with a water molecule (p. 22 of the authors' manuscript, `comp.chem.umn.edu/Truhlar/docs/final725.pdf`). The geometries here are
ones of this package at these levels, not the coordinates of the database. MIDI! has 5 d functions per shell (the authors' GAMESSPLUS manual); this package has Cartesian shells only and used 6. For H and O, MG3S was taken as
6-311+G(2df,2p), without a source for that. MIDI! (from the Basis Set Exchange), mPW1PW, B97-1 and M05-2X are not among the basis files and method words of this package: these runs used functionals of PureXC
in a script outside the repository; `test/data/smd_solutes.xyz` holds the resulting geometries.

| Solute | Solvent | M | `½ q·V` and distortion | `G_CDS` | Sum | Sum − M | in B3LYP |
|---|---|---|---|---|---|---|---|
| fluorobenzene | water | −1.24 | −4.69 | 3.39 | −1.30 | −0.06 | −0.04 |
| thiophene | water | −1.64 | −4.56 | 2.83 | −1.73 | −0.09 | −0.07 |
| tetramethylsilane | water | 3.79 | −1.80 | 5.58 | 3.78 | −0.01 | −0.04 |
| 3-bromopropene | water | −1.83 | −4.17 | 2.19 | −1.98 | −0.15 | −0.22 |
| dimethyl sulfoxide, n = 1.4170 | dimethyl sulfoxide | −8.55 | −8.90 | 0.07 | −8.83 | −0.28 | −0.23 |
| dimethyl sulfoxide, n = 1.4783 | dimethyl sulfoxide | −8.55 | −8.90 | −0.04 | −8.93 | **−0.38** | **−0.33** |

All columns but the last are HF/6-31G*, in kcal/mol; values in bold miss the tolerance. 3-bromopropene is in its gauche form, the lowest in B3LYP/6-31G*.
M cites the Minnesota Solvent Descriptor Database "Version 1999" (ref 89), whose table of July 9, 1999
(copy archived on June 3, 2001) prints n = 1.4170 for dimethyl sulfoxide, beside 1.4773 at 298 K. That M computed with 1.4170 is inferred from this citation; M does not print the value. The database gives 1.4783 since May 22, 2021, a correction its title page
announces "for DMSO only", and so does the solvent table of this package. The other solvents of this package have the same rows in both versions.

The difference from M depends on the geometry, in HF/6-31G*:

| Solute | mPW1PW/MIDI! | HF/MIDI! | B3LYP/6-31G* | HF/6-31G* |
|---|---|---|---|---|
| fluorobenzene | −0.06 | 0.03 | −0.14 | 0.05 |
| thiophene | −0.09 | −0.06 | −0.08 | 0.02 |
| tetramethylsilane | −0.01 | 0.08 | 0.06 | 0.12 |
| 3-bromopropene | −0.15 | −0.09 | **−0.37** | −0.09 |
| dimethyl sulfoxide, n = 1.4170 | −0.28 | −0.24 | −0.23 | |
| dimethyl sulfoxide, n = 1.4783 | **−0.38** | **−0.35** | **−0.33** | −0.09 |

The mean signed errors of small classes against those of M (Tables S1 and S2 of part II), at the mPW1PW/MIDI! geometries, same tolerance:

| Class (members) | HF: M | here | here, B3LYP/6-31G* geometry | B3LYP: M | here | here, B3LYP/6-31G* geometry |
|---|---|---|---|---|---|---|
| bromoalkanes (9), water | −0.66 | −0.79 | −0.92 | −0.23 | −0.43 | −0.52 |
| bromoarenes (4), water | −0.68 | −0.77 | −0.96 | 0.27 | 0.14 | −0.02 |
| nitriles (4), water | −0.25 | −0.31 | −0.36 | 0.95 | 0.90 | 0.87 |
| hydrazines (3), water | −0.76 | −1.04 | −0.82 | 0.06 | **−0.30** | −0.12 |
| H2, NH3, H2O, nonaqueous (29) | −1.39 | **−1.87** | **−1.71** | −1.01 | **−1.44** | **−1.32** |

Hydrazines miss in B3LYP: the difference is −0.36 kcal/mol (HF: −0.28). The largest error of the three members is that of 1,1-dimethylhydrazine, −0.98 (HF: −1.66). At the HF/MIDI! geometries
the differences are −0.13 (HF) and −0.26 (B3LYP); which of the two levels the database has for these solutes is not known. This is an open miss, without an explanation. The nonaqueous class misses by −0.48 and −0.43 (−0.18 and −0.21 at HF/6-31G* geometries). M gives −0.49 as the
mean difference of C-PCM from IEF-PCM for neutral solutes and ε below 32 (Table 12), so a difference of this size is expected; that it is the cause here is not shown.
The "bromotoluene" of part I, Table S1 (−2.37 kcal/mol, listed beside p-bromotoluene, −1.39) is taken as benzyl bromide. The manual of the Minnesota Solvation
Database, version 2009 (`comp.chem.umn.edu/mnsol/MNSol-v2009_Manual.pdf`), counts benzyl bromide and benzyl chloride among the 274 neutral solutes in
water. The 274 rows for water of that table name neither, but hold a "bromotoluene" and a "chlorotoluene" beside p-bromotoluene and o-chlorotoluene.

*The class H2, NH3, H2O, (H2O)2 in water* misses with the reference values that M prints. Its mean signed error (MSE) and mean unsigned error (MUE, M Table 6), with the monomers in mPW1PW/MIDI! and the
dimer in B97-1/MG3S, for two reference values of the dimer that the authors have printed:

| Method | MSE: M | −11.68 (M, part I) | −14.06 (K, Table 3) | MUE: M | −11.68 | −14.06 |
|---|---|---|---|---|---|---|
| M05-2X/MIDI!6D | 0.24 | **−0.50** | 0.09 | 1.05 | 0.97 | 1.00 |
| M05-2X/6-31G* | −1.13 | **−1.90** | −1.31 | 1.13 | **1.90** | 1.31 |
| M05-2X/6-31+G** | −1.46 | **−2.24** | −1.65 | 1.46 | **2.24** | 1.65 |
| B3LYP/6-31G* | −0.58 | **−1.34** | −0.75 | 0.76 | **1.43** | 0.84 |
| HF/6-31G* | −1.38 | **−2.16** | −1.57 | 1.38 | **2.16** | 1.57 |

With −11.68 the difference of the MSE is the same in the five methods, −0.74 to −0.78 (at the B3LYP/6-31G* geometries, where the MSE is −2.09 in HF and −1.26 in B3LYP, −0.71 and −0.68), as that of a reference value would be. With −14.06 it is −0.15 to −0.19, and the mean
unsigned errors agree with M Table 6 within 0.19. The value −14.06 lacks the term for the concentration of liquid water.
M (p. 6383) says that the clustered ions were corrected for it by RT ln 55.34 = 2.38 kcal/mol, and −11.68 is −14.06 + 2.38; the manual of 2009 (eq 14) corrects the dimer by
RT ln(2 · 55.34) = 2.79 instead, to −11.27. That M's statistics used −14.06 is inferred: no opened source says so.

The cavity grid is not the cause of a difference: from 110 to 590 points per sphere, hard or smooth, the electrostatic part of the five solutes changes
by at most 0.1 kcal/mol. The item "smd: published free energy" holds dimethyl sulfoxide with n = 1.4170, the largest difference of the five solutes. No single published value tests the C-PCM of
this package in a solvent of low permittivity, where M finds its difference to IEF-PCM largest.

## Correlation energies

An MP2 or double-hybrid energy in a solvent follows the PTE scheme ("perturbation theory on the energy only"): the
correlation energy of the solvated orbitals and orbital energies is added to the energy of the solvated run, and the
surface charges do not respond to it. The oracle does the same (`runners/single_point.rs:75-109`, `scf/scf_cycle.rs:391`).
The run logs the scheme. The correlation energies of RPA, BW-s2, CCSD and CCSD(T) are taken in the same way.
There is no gradient of a correlation energy in a solvent: an input that asks for one throws `NotImplemented`.

## Hessian and frequencies

`Vibrations.hessian` of a Hartree–Fock or Kohn–Sham method in a solvent holds the second derivatives of the solvated
energy, by implicit differentiation, without finite differences. With `w^x = V^x + A^x q/f`, the derivative of the
residual of the charge equations at a fixed density and fixed charges, the solvent adds

- `q·V^xy + qᵀA^xy q/(2f) + w^x·q^y`, with `A q^x = −f w^x`, to the Hessian at the fixed density
  (`solvation_hessian!`);
- `−Σ_i (q^x_i E_i + q_i E^x_i)`, `E_i` the matrix of `1/|r − s_i|`, to the first-order Fock matrix of each spin
  (`solvation_fock_derivative!`);
- the reaction field of the charges a first-order density induces to the coupled-perturbed equations
  (`solvation_response!`). It is symmetric, as the conjugate-gradient solver needs.

The surface points move with their atoms. The derivatives of the matrix elements and of the switching function are
PureTaylor series. When the integrals at the points do not fit the memory limit of the run, the Hessian computes them again in each
use, once for as many first-order densities as fit the limit. The solvent's terms are the same for every way to build J
and K, the density-fitted ones included. The SMD model adds the second derivatives of its surface term.

Use `switching = :iswig` for frequencies: in the hard cavity the Hessian, like the gradient, is that
of a fixed set of points and does not know that a point can appear or vanish. A point leaves the smooth cavity when its
switching function falls below 1e-8; on H2, at the distance where two of the 96 points leave, the solvent's part of the
Hessian at a fixed density changes by 3e-8 of its 5e-3 Ha/bohr² (item "solvation hessian: a point leaves").

A solvent does not change the masses: `Vibrations.analyze` takes those of the most abundant isotopes by default, and an
input run (`freq_from_input`) the standard atomic weights, as the oracle does (`average_masses = true`).

The memory limit of a run (`memory_limit_bytes`) is not the peak of its process. In a Hessian it bounds, each on its own,
the integrals kept at the surface points, or the buffers of one pass over them, the block of perturbed matrices and the
buffers of the response equations; with the first-order densities, the Hessian's own arrays reach up to about three times the
limit (`Vibrations.hessian`). Outside it are the factor of `A` and the derivatives of the potential and of the charges, `n² + 9N n`
numbers for `n` points and `N` atoms: 28 MB and 4 MB for tetraglycine in the smooth cavity (1881 points, 31 atoms); and the
integration grid, the compiled code and Julia's own memory.

The atomic polar tensor and the infrared intensities are those of the dipole of the solute alone, in the density the
solvent has polarized: the dipole of the surface charges is not in them.

## Speed

Linux timing host locked at 2000 MHz, `bench/oracle_gate.jl measure --kernels
scf_pcm,pcm_setup,pcm_first,pcm_iter,g_pcm,sasa,cds_gradient`
(`bench/results/oracle_gate_scf_measure_2026-12-22_solvation.json`, raw samples included): QuantumEngine's median
over 3 rounds of 10 calls in one warm process against the cached oracle cell, the faster of its two builds.
Speed-up is oracle / QuantumEngine; the oracle's `pcm_first` and `g_pcm` of benzene and its `hessian_total` are one sample each. Hard cavity, 110 points per sphere, HF/6-31G; `sasa` and `cds_gradient` run on
one thread.

| Kernel | Case | Oracle, 1 thread | QuantumEngine | Speed-up | Oracle, 4 threads | QuantumEngine | Speed-up |
|---|---|---|---|---|---|---|---|
| `scf_pcm`, a whole SCF | water | 1.129 s | 7.54 ms | 150 | 436 ms | 3.76 ms | 116 |
| `pcm_setup`, cavity and factorization | water | 0.962 ms | 0.281 ms | 3.4 | 0.959 ms | 0.262 ms | 3.7 |
| | benzene | 7.66 ms | 1.92 ms | 4.0 | 5.19 ms | 1.73 ms | 3.0 |
| `pcm_first`, integrals and first charges | water | 91.1 ms | 3.12 ms | 29 | 91.0 ms | 1.18 ms | 77 |
| | benzene | 5.40 s | 153 ms | 35 | 5.42 s | 41.3 ms | 131 |
| `pcm_iter`, charges and matrix of one iteration | water | 61.9 µs | 30.5 µs | 2.0 | 59.7 µs | 29.6 µs | 2.0 |
| | benzene | 4.12 ms | 0.421 ms | 9.8 | 4.16 ms | 0.203 ms | 21 |
| `g_pcm`, gradient | water | 1.498 s | 7.76 ms | 193 | 376 ms | 3.04 ms | 124 |
| | benzene | 128.5 s | 358 ms | 359 | 32.8 s | 106 ms | 311 |
| `sasa`, exposed areas | water | 1.60 µs | 1.24 µs | 1.30 | | | |
| | benzene | 12.1 µs | 6.92 µs | 1.75 | | | |
| `cds_gradient`, area gradient | water | 31.0 µs | 23.7 µs | 1.31 | | | |
| | benzene | 912 µs | 182 µs | 5.0 | | | |
| `hessian_total`, SCF, gradient and Hessian | water, STO-3G | 31.95 s | 37.8 ms | 846 | 8.22 s | 27.4 ms | 300 |

The `sasa` and `cds_gradient` cells are in `bench/results/oracle_gate_scf_measure_2026-12-23_smd_areas.json`, and the `hessian_total` cell
is in `bench/results/oracle_gate_scf_measure_2026-12-23_solvated_hessian.json`. The oracle's `hessian_total` starts from a
converged SCF and is that of central differences of solvated gradients; QuantumEngine's holds its own SCF.

The two `cds_gradient` arms do not compute the same number: the oracle differentiates the hard areas numerically and
gets 0 ("Known oracle defects" in [Parity with the oracle](parity.md)), QuantumEngine differentiates the smooth areas
analytically.

`pcm_first`, `pcm_iter` and `g_pcm` of the code that computes the integrals of several densities in
one pass are in `bench/results/oracle_gate_scf_measure_2026-12-22_solvation_stacks.json`: `g_pcm` of benzene takes 356 and 103 ms
at 1 and 4 threads.

## Memory

What a solvated run holds beside the gas-phase one, 6-31G, 110 points per sphere (`bench/solvation_memory.jl`):

| Molecule | Cavity | Points | Charges and factorization | Integrals in memory | Workspace with the integrals in blocks |
|---|---|---|---|---|---|
| benzene, 66 functions | hard | 378 | 1.2 MB | 6.7 MB | 3.1 MB |
| | smooth | 746 | 4.6 MB | 13.2 MB | 3.1 MB |
| C32H66, 420 functions | hard | 2780 | 62 MB | 1.97 GB | 121 MB |
| | smooth | 5558 | 248 MB | 3.93 GB | 121 MB |

The factorization grows with the square of the points, the integrals with the points times the packed density. The integrals are
kept when they fit the memory limit of the run and are computed in blocks when they do not. The surface term of SMD holds 0.4 MB for benzene and 3.1 MB for C32H66.

The peak resident memory of the whole process on `scf_pcm` of water, in the timing files, is 1.43 and 1.87 GB at 1 and 4 threads, against 15 MB for the
oracle at both. The arrays of the table are a small part of it.

## The oracle's solvation code

What the oracle at commit 8871d5f1 does, and how QuantumEngine treats each part: "same", "differs", or
"defect" (a row under "Known oracle defects" in [Parity with the oracle](parity.md)). Line numbers are of
that commit.

| Oracle code | What it does | QuantumEngine |
|---|---|---|
| `solvation/mod.rs:33-42` | Defaults: ε 78.39, van der Waals spheres times 1.2, 110 points per sphere | Same |
| `solvation/grid.rs:22-30` | Lebedev orders 6, 14, 26, 50, 110, 302; any other number means 110 | Differs: every order of `DFT.lebedev_orders`, and an error for another number |
| `solvation/grid.rs:33-39` | Radii: Bondi times the scale, `(Bondi + 1.4 Å)` times the scale (`sas`), or the SMD radii (`smd`) | Same |
| `solvation/grid.rs:88-114` | Radii of H to Ca; 1.50 Å for every heavier element, Zn and Cu included | Differs: Bondi's 1.39 and 1.40 Å for Zn and Cu, and an error for an element without a radius |
| `solvation/grid.rs:55-70` | A point is dropped when it lies inside another sphere by more than 1e-8 bohr² in the squared distance | Same for the hard cavity; a smooth cavity is an option |
| `solvation/grid.rs:75` | Area `w r²` | Same |
| `solvation/pcm.rs:347-376` | `A_ii = 1.07 √(4π/a_i)`, `A_ij = 1/r_ij`; `B = −(1 − 1/ε) A⁻¹` by inversion, with a panic for a singular `A` | Same matrix, factorized instead of inverted; a singular `A` is an error |
| `solvation/pcm.rs:62-95` | The integrals of every point as a full matrix per point, one thread, no use of the symmetry | Differs: packed matrices, or blocks when they do not fit the memory limit |
| `solvation/pcm.rs:43-60`, `:97-122` | Charges `q = B V` of the potential of nuclei and electrons at the points; energy ½ q·V | Same |
| `solvation/pcm.rs:183-193` | Fock contribution `Σ_i q_i ⟨μ|−1/|r − s_i||ν⟩` | Same |
| `solvation/pcm.rs:202-341` | Gradient at fixed charges, points moving with their atoms; no term for points that appear or vanish | Same for the hard cavity |
| `scf/scf_cycle.rs:459-482`, `scf/uhf.rs:183-210` | One update of the charges per iteration from the total density; the same matrix is added to both spins | Same |
| `vibrations/hessian.rs:63-94` | Frequencies in solvent: central differences of solvated gradients | Differs: analytic second derivatives of the same energy |
| `solvation/smd.rs:84-278` | 19 solvents. The surface tension is stored as `x · 14.3932` with x in mN/m, as cal mol⁻¹ Å⁻² | Defect: 1 mN/m is 1.43932 cal mol⁻¹ Å⁻² (10⁻²³ J Å⁻² · 6.02214·10²³ mol⁻¹ / 4.184 J cal⁻¹), so every stored value is ten times too large (water 1036.17 against 103.62) |
| `solvation/smd.rs:358-388` | SMD radii per element, without the dependence of O on the solvent's acidity | Differs: the radii of M Table 3 and eq 16, those of the oracle in water |
| `solvation/smd.rs:403-463` | Surface areas on the SMD Coulomb radii plus 0.4 Å, with the hard cut | Differs: Bondi's radii plus 0.4 Å (M p. 6382), smooth areas; `surface_areas` gives the oracle's numbers on its radii |
| `solvation/smd.rs:473-548` | Surface tension per element from a linear table without a source and without the pair terms of the published model; the stored solvent tension divided by 100 | Defect; QuantumEngine has the published parameters |
| `solvation/smd.rs:600-628` | Gradient of the surface term by central differences (1e-4 bohr) of hard-cut areas | Defect: the areas are constant between jumps, so the differences see only points that cross a surface; QuantumEngine differentiates smooth areas and the surface tensions |
| `scf/scf_cycle.rs:622-627`, `scf/uhf.rs:328-333` | The SMD surface term is added to the total energy after the SCF; the `SCF converged` line does not hold it | The captured converged energy is compared, the total is a defect |
| `runners/context.rs:29-50` | Report: `Solv Energy:` for C-PCM, the SMD table for SMD | Same layout, with ψ and `σ_M` added |

## Captured solvation runs

Water at `bench/oracle_cases/water.xyz` in 6-31G, ε = 78.39, 110 points per sphere unless stated (`[case.<name>]` in
`test/oracle/references.toml`). `Solvation` is ½ q·V.

| Case | Total energy (Ha) | Solvation (Ha) |
|---|---|---|
| `water_rhf_631g_pcm_1e10` | −75.997445075059 | −0.014617390969 |
| `water_rhf_631g_pcm302_1e10` (302 points, radii times 1.1) | −76.001236134978 | −0.019059908309 |
| `oh_uhf_631g_pcm_1e10` | −75.371619965816 | −0.009317036919 |
| `water_pbe_631g_pcm_1e10` | −76.309816563178 | −0.012869111769 |
| `water_rhf_631g_smd_1e10` (without its surface term, 9.577e-5) | −76.006347346936 | −0.02523889 |

`water_rhf_sto3g_pcm_freq` gives 2167.1555, 4136.7131 and 4374.5265 cm⁻¹, against 2175.9902, 4141.0987 and 4391.0278 in the gas
phase. In the same hard cavity and with the oracle's average atomic masses QuantumEngine gives
2167.1570, 4136.7125 and 4374.5299 cm⁻¹, 0.002, −0.001 and 0.003 cm⁻¹ from the oracle (item "solvation freq: input"). In the gas phase, at the same geometry and with the same masses, it gives 6.1, 1.5 and 0.4 cm⁻¹ less than
the capture, and central differences of its own gradient (0.001 bohr) agree with its analytic Hessian to 4e-7
Ha/bohr². `[gradient.water_rhf_631g_pcm]` and `[gradient.oh_uhf_631g_pcm]` hold the solvent's part as `solvation_gradient`
(`solvation` names the model).
