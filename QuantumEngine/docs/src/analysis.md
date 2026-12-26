# Real-space analysis

QuantumEngine finds the critical points of the density with their bond paths, divides the density into
atomic basins with their integrals and the localization and delocalization indices, and computes the
electron localization function (ELF) with its basins, the index of non-covalent interactions (NCI), the charges
of Hirshfeld, the independent gradient model based on them (IGMH), the Fukui functions of the frontier orbitals with the dual descriptor, and HOMA.
This page describes the functions of `QuantumEngine.Analysis`, records the reference program's analysis code, and gives the data captured from it. The
[API page](api.md#Real-space-analysis) has the full description of each function.

## The analysis of an input file

```julia
using QuantumEngine.Analysis
r = analysis_from_input("water.inp")   # writes water.log, water.ext, water.int, water.sum and water.sumviz
```

`analysis_from_input` runs the self-consistent field calculation of the input and writes the reports that `what` names:

| `what` | Files | Program of the reference program |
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

