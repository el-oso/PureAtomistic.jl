# Real-space analysis

QuantumEngine finds the critical points of the density with their bond paths, divides the density into
atomic basins with their integrals and the localization and delocalization indices, and computes the
electron localization function (ELF) with its basins, the index of non-covalent interactions (NCI), the charges
of Hirshfeld, the independent gradient model based on them (IGMH), the Fukui functions of the frontier orbitals with the dual descriptor, and HOMA.
This page describes the functions of `QuantumEngine.Analysis`, records the oracle's analysis code, and gives the data captured from it. The
[API page](api.md#Real-space-analysis) has the full description of each function.

## The analysis of an input file

```julia
using QuantumEngine.Analysis
r = analysis_from_input("water.inp")   # writes water.log, water.ext, water.int, water.sum and water.sumviz
```

`analysis_from_input` runs the self-consistent field calculation of the input and writes the reports that `what` names:

| `what` | Files | Program of the oracle |
|---|---|---|
| `(:ext,)` | `.ext`: geometry, critical points, bond paths, energy densities | `aimext` |
| `(:int,)` | `.int`: populations, charges, volumes, energies, multipoles, `λ`, `δ`, Lagrangians of the atoms | `aimint` |
| `(:qtaim,)`, the default | the two above, the summary `.sum`, and `.sumviz`, a JSON file for viewers | `aimqb` |
| `()` | none | `run sp` |

For every `what` the log begins with the summary of the input and ends with the tables of the final results ([`write_results`](@ref QuantumEngine.SCF.write_results)): the coordinates, the orbital energies, the atomic
charges that `population` names, the spin populations and the dipole moment, then the number of worker threads and the names of the files written. For a method with a
correlation energy one line says that the tables, the Molden file and the checkpoint hold the orbitals of the reference. Settings of the input add files:

| Setting | File |
|---|---|
| `export_cube true` | `<output>.cube`: the density on 40³ points |
| `export_molden true` | `<output>.molden`: the basis set and the orbitals ([`molden_data`](@ref QuantumEngine.Analysis.molden_data)) |
| `checkpoint <file>` | the converged result, from which a later run with `load_checkpoint true` starts |

All files come from one analysis and one partition of the grid into atoms. The keyword `bader_method near_grid` or `grid`, or the argument
`partition`, selects it. The other arguments are `resolution`, the spacing of the grid (0.15 bohr), and `margin`, the distance of its edge from the outer
atoms (4.5 bohr). A method with a correlation energy is refused, since its density is not that of the orbitals, and so is every input whose
calculation is not built, such as one with an effective core potential.

A report prints the electrons on the grid beside those of the molecule. It warns when more than 0.05 are missing or
more than 0.1 are too many. A larger `margin` brings back only the electrons outside the grid. The plain sums of `grid` can also lose electrons next to the nuclei, or
count too many there; a smaller `resolution` reduces that error. It also says when the search for critical points is incomplete.

## The analysis of a result

The functions take a result `scf` of `run_scf`, its basis `bs` and the molecule `mol`:

```julia
a = analyze_density(scf, bs, mol; resolution = 0.1, nworkers = 4)   # a DensityAnalysis
a.atoms[1].charge, a.lambda[1], a.delta[1, 2]
write_reports("water", a)              # the four files
print(report(a))                       # one text in Markdown; format = :csv or :json
```

`analyze_density` calls these functions in turn. Each can also be called alone:

| Function | What it gives | Use |
|---|---|---|
| `cube_grid`, `gridpoint` | a regular grid around the molecule, a `CubeGrid`, and its points | the grid of all fields below |
| `evaluate_density`, `DensityAt` | the density with its analytic derivatives and the kinetic-energy density, on a grid or at any points; one density per spin for an open shell | the input of all analyses |
| `write_cube`, `read_cube` | Gaussian cube files of any field on a grid | pictures, exchange with other programs |
| `critical_points`, `poincare_hopf` | attractors, bond, ring and cage points with ρ, its curvatures and the energy densities `G`, `V`, `H` | which atoms are bonded, and the character of a bond: `∇²ρ < 0` and `H < 0` for a shared one |
| `bond_paths` | the lines of steepest ascent from the bond points to the atoms | the bonds of the molecular graph and their lengths |
| `hydrogen_bond_energy` | `½V` at a bond point | the estimated energy of a hydrogen bond; not for covalent bonds |
| `basins`, `grid_partition` | the partition of the grid into atoms, or into the basins of any field | the basis of the atomic properties |
| `basin_properties` | population, charge, volumes, dipole, quadrupole, kinetic energy and entropy of each atom | atomic charges and sizes |
| `delocalization_indices` | `λ(A)`, the electrons localized in an atom, and `δ(A, B)`, those shared by two | `δ` as a bond order |
| `basin_lagrangian` | `−¼ ∫∇²ρ` of each atom | the error of the surfaces between the atoms |

The other analyses are not part of the reports:

| Function | What it gives | Use |
|---|---|---|
| `elf` | the electron localization function, between 0 and 1; one field per spin for an open shell | where electrons are paired: shells, bonds, lone pairs |
| `core_radii`, `elf_basins` | the basins of the ELF with their populations and the cores each touches | electrons in a bond or lone pair. Linear molecules have rings of basins: add up the populations of the basins that touch the same atoms |
| `nci`, `write_nci_files` | the reduced gradient and `sign(λ₂)ρ`, the points of weak interactions in three classes, and their files | hydrogen bonds, dispersion contacts and steric clashes |
| `promolecular_density` | the density matrix of the free atoms side by side | `nci` without a calculation of the molecule |
| `hirshfeld_charges`, `hirshfeld_weights!` | charges, or weights at any points, from the shares of the free atoms (`FreeAtoms`) in the density | atomic charges without borders between the atoms |
| `igmh`, `write_igmh_files` | the IGMH descriptors `δg`, between and within fragments, with `sign(λ₂)ρ`, an index for every pair of atoms, and their files | which contacts hold two molecules together, and the share of each atom |
| `condensed_fukui` | the shares of each atom in the LUMO (`f⁺`) and HOMO (`f⁻`) | where a nucleophile or an electrophile attacks |
| `dual_descriptor`, `write_dual_files` | `f⁺ − f⁻` on a grid, and cube files | the same in space: positive where a nucleophile attacks |
| `homa` | the HOMA index of every ring from its bond lengths | aromaticity: 1 for a ring of ideal aromatic bonds |

```julia
g = cube_grid(mol; resolution = 0.1, margin = 4.0)
f = evaluate_density(scf, bs, g; derivatives = 2, tau = true, nworkers = 4)
field = elf(f)                                                       # closed shell; a tuple of two fields for an open one
elf_basins(field, f, g, mol, bs, core_radii(mol, bs)).basins
nci(f, g).classes
write_cube("elf.cube", mol, g, field; title = "ELF")
igmh(scf, bs, mol, g; nworkers = 4).delta_g_inter                    # the fragments are the molecules, or given as lists of atoms
```

IGMH is the method as its authors define it in the erratum (T. Lu and Q. Chen, doi:10.26434/chemrxiv-2022-g1m34; the article is J. Comput. Chem. 43, 539
(2022), read as the preprint doi:10.26434/chemrxiv-2021-628vh-v2): with the Hirshfeld weight `w` of an atom it takes `w ∇ρ − ρ ∇w`. The gradient of the atom's
density `w ρ` has a plus. The authors found the variant with the plus worse for showing interactions, and QuantumEngine does not offer it.

Every result is identical (`==`) for every number of workers. Positions and lengths are in bohr, energies in hartree.

## Speed against the oracle

QuantumEngine against the oracle's cached times on the Linux timing host (`bench/oracle_gate.jl measure`), clock held at 2000 MHz and
verified before and after. The QuantumEngine arm runs in a warm process per thread count, 3 rounds of 10 calls; a time is the median of
the calls, and the oracle's is the faster of its release and native builds. Speed-up is the oracle's time divided by QuantumEngine's.
Water is in RHF/6-31G at 0.15 bohr, benzene and the water dimer in RHF/STO-3G at 0.30 bohr. The raw samples are in `bench/results/`:
`oracle_gate_scf_measure_2026-12-22_analysis.json`, `oracle_gate_qtaim_elf_nci_2026-12-22.json`, `oracle_gate_dual_aimqb_2026-12-22.json` and
`oracle_gate_igmh_2026-12-23.json`, timed at the tags `archive/qe13-cells-timed-final`, `archive/qe13-qtaim-elf-nci-timed`,
`archive/qe13-dual-aimqb-timed` and `archive/qe13-igmh-timed`.

| Kernel | Case | QuantumEngine, 1 and 4 threads (ms) | Oracle, 1 and 4 threads (ms) | Speed-up |
|:-------|:-----|------------------------------------:|-----------------------------:|---------:|
| `density_grid` | water | 83.5, 21.7 | 610, 154 | 7.3, 7.1 |
| `density_grid` | benzene | 72.0, 19.6 | 774, 198 | 10.8, 10.1 |
| `cube_total` | water | 23.4, 11.2 | 116, 115 | 5.0, 10.3 |
| `cube_total` | benzene | 49.0, 17.9 | 335, 335 | 6.8, 18.8 |
| `qtaim_total`, `:near_grid` | water | 807, 239 | 14055, 3825 | 17.4, 16.0 |
| `qtaim_total`, `:near_grid` | benzene | 420, 135 | 15629, 4186 | 37.2, 31.0 |
| `qtaim_total`, `:grid_bader` | water | 366, 113 | 14055, 3825 | 38.5, 33.9 |
| `qtaim_total`, `:grid_bader` | benzene | 325, 104 | 15629, 4186 | 48.1, 40.4 |
| `aimqb_total`, `:near_grid` | water | 811, 240 | 28029, 7659 | 34.6, 31.9 |
| `aimqb_total`, `:near_grid` | benzene | 422, 140 | 31449, 8401 | 74.4, 60.0 |
| `aimqb_total`, `:grid_bader` | water | 368, 113 | 28029, 7659 | 76.2, 67.9 |
| `aimqb_total`, `:grid_bader` | benzene | 325, 106 | 31449, 8401 | 96.6, 79.4 |
| `elf_total` | water | 267, 123 | 901, 271 | 3.4, 2.2 |
| `elf_total` | benzene | 163, 69.8 | 1085, 292 | 6.6, 4.2 |
| `nci_total` | water | 508, 367 | 14372, 3634 | 28.3, 9.9 |
| `nci_total` | benzene | 291, 166 | 16501, 4196 | 56.7, 25.3 |
| `nci_total` | water dimer | 125, 85.4 | 3740, 957 | 30.0, 11.2 |
| `igmh_total` | water | 756, 259 | 6453, 1924 | 8.5, 7.4 |
| `igmh_total` | benzene | 499, 173 | 7573, 2173 | 15.2, 12.6 |
| `igmh_total` | water dimer | 216, 74.3 | 1890, 608 | 8.7, 8.2 |
| `dual_total` | water | 62.0, 40.5 | 202, 113 | 3.3, 2.8 |
| `dual_total` | benzene | 311, 150 | 1279, 495 | 4.1, 3.3 |
| `homa` | benzene, 1 thread | 0.00254 | 0.00603 | 2.4 |

`cube_total` is the density on 40³ points with its cube file, and `density_grid` the density on the grid of the topology analysis. `qtaim_total` is
`analyze_density`, and `aimqb_total` also writes the four report files; the oracle's `aimqb` runs the analysis twice. `elf_total`, `nci_total`,
`dual_total` and `igmh_total` write one, three, three and four files on both sides. The values of `igmh_total` differ by definition ([Parity with the oracle](parity.md)):
the oracle takes the other sign and one exponential per free atom, and QuantumEngine all second derivatives and every pair index.

A grid point takes 8 bytes for each quantity in Float64 and 4 for the label of its basin. Benzene in STO-3G at 0.30 bohr has about 10⁵ points, less than 1 MB for
the density. The grid of a molecule of 100 atoms in a box of 40 × 40 × 40 bohr at 0.15 bohr has 1.9·10⁷ points: 152 MB for the density and 76 MB for the labels.
The overlaps of the atomic orbitals over the basins, from which `delocalization_indices` starts, take `10 natoms nao²` values: 500 MB for 100 atoms with
250 AOs. `analysis_from_input` refuses a grid or overlaps above `memory_limit_bytes` before the calculation starts.
The points are evaluated in blocks, so the atomic orbitals of the whole grid are never in memory.

Memory on benzene, in MiB, at 1 and 4 threads. The oracle's value is the peak of its whole process:

| Kernel | Allocated by one call | Growth over three calls | Oracle |
|:-------|----------------------:|------------------------:|-------:|
| `elf_total` | 12.0, 15.8 | 28.0, 1.3 | 18, 24 |
| `nci_total` | 8.9, 11.5 | 10.3, 5.8 | 16, 16 |
| `qtaim_total`, `:near_grid` | 17.9, 31.4 | 13.9, 17.4 | 24, 24 |
| `aimqb_total`, `:near_grid` | 19.5, 33.0 | 11.1, 48.8 | 25, 26 |
| `dual_total` | 7.0, 7.7 | 19.5, 22.0 | 33, 31 |
| `igmh_total` | 6.5, 12.4 | 6.2, 14.4 | 13, 16 |

One call of `aimqb_total` adds at most 8.5 MiB to a session that has run the kernel on H2 only, counted as in [the correlation cells](correlation.md), against 26 MiB of
the oracle; three calls in a row without a garbage collection between them can hold 49 MiB at 4 threads.

## The oracle's analysis code

What the oracle at commit 8871d5f1 does, and how QuantumEngine treats each part: "same", "differs", or
"defect" (a row under "Known oracle defects" in [Parity with the oracle](parity.md)). Line numbers are of
that commit.

| Oracle code | What it does | QuantumEngine |
|---|---|---|
| `dft/density_eval.rs:16-27` | Density at points; the GPU only when asked for | Same values, evaluated in blocks |
| `analysis/qtaim.rs:211-245` | Grid from the smallest coordinate minus 4.5 bohr, `⌈extent/h⌉` points per axis, x slowest | Same |
| `analysis/qtaim.rs:283-334` | Basins: each point climbs to its highest neighbor of 26, without dividing by the distance, and the end belongs to the nearest atom; points with ρ < 1e-6 are left out | Defect: equivalent atoms get different charges, and on a coarse grid an atom may get no point; the near-grid method is the default, and the oracle's rule stays as `method = :grid_bader` |
| `analysis/qtaim.rs:336-420` | Populations, volumes (all, ρ ≥ 0.001, ρ ≥ 0.002), dipoles, traceless quadrupoles, entropy; energy `−∫G` with the exact orbital kinetic energy density | Same sums; the populations of the default partition are corrected for the error of the sum next to a nucleus (below) |
| `analysis/qtaim.rs:422-473` | `δ(A, B) = tr(P S_A P S_B)`, `λ(A) = ½ δ(A, A)` from the points with ρ > 1e-5, one in `n/200000` above 500,000 points | Same for a closed shell with every point, except `λ` of the default partition, which follows from the corrected population (below); defect for an open shell (the total density is used) |
| `analysis/qtaim.rs:475-498` | Lagrangian `−¼ ∫∇²ρ` with the Laplacian by differences on the grid | Differs: `basin_lagrangian`, the flux of the analytic `∇ρ` through the faces between the basins |
| `analysis/qtaim.rs:504` | Charge `Z − N(A)`; the net charge is printed as if the molecule were neutral | Differs: the molecule's charge is reported |
| `analysis/qtaim.rs:671-717` | Seeds: every inner point with ρ ≥ 1e-4 and `|∇ρ|² < 0.05`, and the midpoints of all pairs | Differs: the local minima of `|∇ρ|`, the nuclei and the midpoints first |
| `analysis/qtaim.rs:719-745`, `:646-669` | Newton's method, 50 iterations, given up at a step above 0.5 bohr; Hessian by differences of the gradient (1e-4 bohr) | Differs: step length limited to 0.3 bohr, analytic Hessian |
| `analysis/qtaim.rs:785-802` | Points closer than 0.01 bohr are one; sorted by falling density | Same distance; differs in the order: by kind (attractors, bond, ring and cage points), then by x, y and z |
| `analysis/qtaim.rs:808-908` | Bond paths: steps of 0.07 bohr along `∇ρ`, at most 120, ending within 0.35 bohr of a nucleus; one path per seed that reaches a bond point | Differs: the midpoint rule with the same step and radius; a nucleus ends a path only when the path points toward it, and a path that turns back stops; one path per bond point |
| `analysis/qtaim.rs:49-58` | Kinetic energy density of a critical point by Abramov's approximation, negative at a nucleus | Differs: the exact one; the approximation is kept as `G_abramov` |
| `analysis/qtaim.rs:66-83` | Interaction energies `E_HB = −½V` and `E_NCI = −0.429 V` for every critical point; we could open no source for the second factor | Differs: `E_HB = ½V`, negative for an attraction, for bond points only; `E_NCI` is not ported |
| `analysis/qtaim.rs:134-140` | Bond order `exp(1.8 (ρ − 0.25))`, without a source | Not ported |
| `analysis/qtaim.rs:540-557` | Poincaré–Hopf sum with every nucleus counted as an attractor | Same count from the points found |
| `analysis/aim.rs:133-362`, `:366-525`, `:527-728` | The `.ext`, `.int`, `.sum` and `.sumviz` reports; `aimqb` runs the whole analysis twice | Same layouts from one analysis, with a line for the dispersion energy in the `.sum` of an input that asks for it; the differences in content are rows of [Parity with the oracle](parity.md) |
| `io/cube.rs:7-87` | Cube file: `{:5} {:12.6}` header, values `{:13.5e} `, six per line, a line break after each z run | Same bytes in the header |
| `analysis/elf.rs:166-198` | ELF, 0 for ρ < 1e-10 and for D_h < 1e-12 (ρ below about 3.4e-8), times `1 − exp(−(ρ/0.002)²)`; the closed-shell formula on the one density matrix given, also for an open shell | Differs: 0 for ρ < 1e-10 only; one field per spin for an open shell; the damping is an option. Same formula for a closed shell |
| `analysis/elf.rs:207-430` | "Basins" as fixed spheres and distance rules | Not ported: basins from the partition of the ELF field |
| `analysis/nci.rs:73-83`, `:305-327` | Reduced gradient and sign(λ₂)ρ with gradient and Hessian by differences of ρ (1e-4 bohr) | Same definitions, analytic derivatives |
| `analysis/nci.rs:329-425` | Classes below −0.01, within ±0.01 and above 0.01 of sign(λ₂)ρ | Same |
| `analysis/igmh.rs:130-153` | Free atoms as one exponential of norm 1 for every element | Defect: a carbon atom weighs as much as a hydrogen; QuantumEngine takes the atomic SCF densities |
| `analysis/igmh.rs:157-181` | λ₂ from the three diagonal second differences alone | Defect: the off-diagonal elements are missing |
| `analysis/igmh.rs:183-221` | Fragments: atoms closer than 3.8 bohr (2.01 Å) are connected | Defect: a hydrogen bond shorter than that joins two molecules. The S22 water dimer (H···O 1.95 Å) is one fragment, so its `δg_inter` is 0 |
| `analysis/igmh.rs:293-313` | Integrals of `δg` by atom pair | Defect: the search for the pair leaves its inner loop only, so every pair holds the last pair's integral |
| `analysis/dual_descriptor.rs:101-300` | `|φ_LUMO|² − |φ_HOMO|²` at the fixed spacing 0.20 bohr, and Mulliken-type atomic indices, from one orbital each | Same for nondegenerate orbitals; differs for a degenerate level, which is averaged |
| `analysis/homa.rs:66-70`, `:114-123` | HOMA with CC, CN, CO and NN parameters and its EN and GEO parts, for the bonds given; the result is the last ring's | Same formulas, with CS and NO, one result per ring |

## Captured analyses

`aimqb` on RHF densities (`[case.<name>]` in `test/oracle/references.toml`; the four report files are in `test/oracle/captured/`). Every
Poincaré–Hopf sum is 1.

| Case | Spacing (bohr) | Attractors, bond, ring points | Integrated electrons | Seen |
|---|---|---|---|---|
| `water_rhf_631g_aimqb` | 0.15 | 3, 2, 0 | 10.0192 of 10 | O–H ρ 0.348857, ∇²ρ −1.672923; the two equivalent H hold 0.5361 and 0.5485 electrons |
| `benzene_rhf_sto3g_aimqb` | 0.30 | 12, 12, 1 | 44.0689 of 42 | ring point ρ 0.023667; the six equivalent C hold 5.84 to 6.95 electrons |
| `water_dimer_rhf_sto3g_aimqb` | 0.30 | 6, 5, 0 | 19.6414 of 20 | H···O ρ 0.022754, ∇²ρ 0.105995; three of the four H get no grid point at all |

A uniform grid does not resolve the density next to a nucleus. `basin_properties` and `elf_basins` therefore add to the basin
that holds a nucleus the exact integral minus the grid sum of `ρ_atom(r) exp(−(r/1.5)⁴)`, with `ρ_atom` the density of the spherical free
atom in the same basis and `r` in bohr. This correction is QuantumEngine's own. The error of the total number of electrons in RHF/6-31G, in a box with a
margin of 10 bohr:

| Molecule | raw, 0.15 bohr | 0.10 | 0.07 | corrected, 0.15 bohr | 0.10 | 0.07 | outside the default box |
|---|---|---|---|---|---|---|---|
| HCl | −0.6648 | 2.0814 | 0.1549 | 0.0005 | −0.0006 | −0.0000 | 0.008 |
| H2S | −0.3815 | 0.5402 | 0.1362 | 0.0008 | −0.0003 | −0.0001 | 0.013 |
| NaH | −0.2031 | 0.3831 | 0.0291 | −0.0002 | −0.0002 | −0.0002 | 0.043 |
| water | −0.0446 | 0.0218 | 0.0028 | 0.0003 | −0.0001 | −0.0000 | 0.0001 |
| N2 | −0.0983 | 0.0787 | 0.0047 | 0.0003 | −0.0002 | −0.0000 | 0.001 |

The last column is another loss: the electrons outside a box with the default margin of 4.5 bohr (at 0.07 bohr), which the correction does not
restore. A larger `margin` of `cube_grid` does. For diffuse atoms it is not small: 0.34 electrons of Na2 and 0.66 of K2 (RHF/6-31G). Above 0.05 electrons `basin_properties`
and `elf_basins` write a warning with the missing number, because the populations of the outer atoms are then lower bounds. The size of a raw error also depends on where the nucleus lies between the points: in the default box
HCl has 8.62 electrons too many at 0.15 bohr. With 1.0 and 2.0 bohr instead of 1.5 every population is the same within 3e-5.

What remains in a charge is the border between the basins, which follows the cells of the grid. Between the three spacings the corrected
populations of HCl, H2S, NaH and water change by up to 0.016 electrons with a margin of 10 bohr, and by up to 0.021 in the default box. Those of N2, 7.000 for
each atom by symmetry, change more. In the default box the two atoms have 6.870 and 7.128 at 0.15 bohr, 7.026 and 6.973 at 0.10, and 7.058 and 6.941
at 0.07; with a margin of 10 bohr 6.975 and 7.025, 7.027 and 6.973, and 6.975 and 7.025. The N2 difference is
explained by the place of the bond midpoint alone: a distance `d` from the middle between two planes of grid points
moves `d ∫ρ dA` electrons, with 2.08 electrons per bohr for the integral over the dividing plane, and this holds within 2e-4 at all
three spacings. Midway both atoms have 7.000, and with the midpoint on a plane of points 6.84 and 7.16 at 0.15 bohr, 6.90 and 7.10 at 0.10, and 6.93 and
7.07 at 0.07. So this error is bounded by a constant times the spacing, but need not fall from one spacing to the next. A charge has
this uncertainty, up to about one electron times the spacing in bohr for a bond like that of N2, and more digits than that mean nothing.

`delocalization_indices` takes `δ(A, B) = 2 Σ_σ tr(P_σ S_A P_σ S_B)` from the sums over the grid for every partition. The formula of `λ` depends on the partition:

- `:near_grid`, the default: `λ(A) = N(A) − ½ Σ_{B≠A} δ(A, B)`, with the corrected populations `N(A)` of `basin_properties`, which the caller passes. This is an
  identity for a density of one determinant (Hartree–Fock and Kohn–Sham, both spins summed). Fractional occupations, as with smearing, are
  refused.
- `:grid_bader`, the oracle's partition, and any other with `raw = true`: `λ(A) = Σ_σ tr(P_σ S_A P_σ S_A)`, the oracle's formula for a closed shell.

The raw `λ` is quadratic in the overlap of the basin, so the error next to a nucleus is larger in it than in a population. RHF/6-31G, `:near_grid`, default box, at
0.15 / 0.10 / 0.07 bohr:

| | HCl, Cl | H2S, S |
|---|---|---|
| `λ`, from the corrected population | 16.63 / 16.64 / 16.65 | 14.78 / 14.78 / 14.77 |
| `λ`, raw | 71.52 / 22.97 / 16.56 | 25.78 / 15.99 / 14.69 |
| `δ` with one H | 1.053 / 1.052 / 1.045 | 1.094 / 1.094 / 1.094 |
| raw `λ(A) + ½ Σ δ(A, B)` | 72.05 / 23.49 / 17.08 | 26.88 / 17.09 / 15.78 |
| population, raw | 25.79 / 19.24 / 17.13 | 18.96 / 16.41 / 15.83 |
| population, corrected | 17.16 / 17.16 / 17.17 | 15.88 / 15.87 / 15.87 |

The raw `λ` of a third-row atom is not usable at these spacings; `δ` of these bonds changes by up to 0.01. On the grid the raw `λ(A) + ½ Σ δ(A, B)` is
`Σ_σ tr(P_σ S_A P_σ Σ_B S_B)`. That is the raw population only where the sum `Σ_B S_B` is close to the overlap of the AOs: within 1e-3 for the H atoms, but up to
46 electrons away for Cl and S. For O in water the raw `λ` is 8.30, 8.34 and 8.26.

The Lagrangian of a basin whose surface has zero flux of `∇ρ` is 0. For O in water (RHF/6-31G, the geometry of `water_rhf_631g_aimqb`) the flux
gives, in atomic units:

| Spacing (bohr) | 0.20 | 0.15 | 0.10 | 0.075 |
|---|---|---|---|---|
| `:near_grid`, the default | −0.0252 | −0.0150 | −0.0131 | −0.0082 |
| `:grid_bader`, the oracle's partition | 0.1033 | 0.1113 | 0.1185 | 0.1094 |

With the oracle's partition it stays at about 0.11 at every spacing, a second and independent sign that this partition
is biased, while that of the default falls from 0.025 to 0.008.

At 0.30 bohr only sums over all basins are compared with the oracle, and these do not depend on the partition. The items "basins: oracle" (water, 0.15 bohr)
and "basins: brute force" test the ascent. The critical points do not depend on the grid.
`water_rhf_631g_cube` stores the header and every 97th value of the 40³ density cube.

The cells in `bench/results/oracle_cache/` hold the full-precision results of each kernel: critical points, populations, `λ`, `δ`, NCI
classes, condensed Fukui indices, and ELF, NCI, IGMH and orbital densities at 50 grid points. Water has no point in the NCI
window; the dimer has 16, all attractive, and benzene 114, all repulsive.
