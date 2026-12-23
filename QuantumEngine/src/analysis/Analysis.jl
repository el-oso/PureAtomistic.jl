"""
    QuantumEngine.Analysis

Real-space analysis of an electron density. The regular grid `CubeGrid`, built around a molecule by
`cube_grid`, with its points `gridpoint`; the density with its gradient, second derivatives and
kinetic-energy density on such a grid or at any points, `evaluate_density`, which returns
`DensityFields`; the same quantities of the total density at a few points at a time without
allocation, `DensityAt`; Gaussian cube files, `write_cube` and `read_cube`; the critical points of the
density, `critical_points`, with the bond paths through them, `bond_paths`; and the partition of a grid into the
basins of a field, `grid_partition`, or of the atoms, `basins`, with the integrals over them, `basin_properties`,
the localization and delocalization indices, `delocalization_indices`, and the Lagrangian, `basin_lagrangian`; and the electron localization function, `elf`, with
its basins, `elf_basins`, and the core radii of the atoms, `core_radii`; and the index of non-covalent interactions,
`nci`, also of the density of the free atoms, `promolecular_density`, with its files, `write_nci_files`; and the
shares of the free atoms in the density, `hirshfeld_weights!` of `FreeAtoms`, with the charges `hirshfeld_charges`; the independent
gradient model based on them, `igmh`, with its files, `write_igmh_files`; the Fukui functions of the
frontier orbitals per atom, `condensed_fukui`, and their difference on a grid, `dual_descriptor`, with its files,
`write_dual_files`; and the aromaticity of rings, `homa`. `analyze_density` runs the critical points, the
partition into atoms and its integrals in one call, whose `DensityAnalysis` `write_reports` writes to the files of the oracle
(`write_ext`, `write_int`, `write_sum`, `write_sumviz`) and `report` prints; `analysis_from_input` does so for an input file
and writes its single point: the orbitals as a Molden file, `molden_data`, and the tables of the final results, `write_results`.
"""
module Analysis

using StaticArrays: SMatrix, SVector, setindex
using StrictMode: @strict_policy
import ..Integrals: chunk!
using ..Integrals: ChunkWorkers, dipole, overlap, run_chunks!
using ..Errors: @msg, InputError, NotImplemented, NumericalError
using ..Units: element, nelements, covalent_radius, ANGSTROM_TO_BOHR, AU_TO_DEBYE, BOHR_TO_ANGSTROM, HARTREE_TO_EV, HARTREE_TO_KCAL
using LinearAlgebra: Symmetric, dot, eigen, eigvals, mul!, norm
using Printf: Printf
using ..System: Atom, Molecule, nelectrons
using ..IO: Logger, Normal, MoldenData, MoldenOrbitals, MoldenShell, log_heading, log_print, log_run_end, log_section, log_warning, print_atom_table, print_total_energy, verbosity_from_input, log_path, output_base, check_outputs, is_path_separator, with_run_log, write_molden
using ..IO: fmt_exp, fmt_fixed, fmt_int, fmt_str, input_line, is_decimal_int, parse_coordinate
using ..IO: JSONValue, JSONNull, JSONBool, JSONInt, JSONFloat, JSONString, JSONArray, JSONObject, write_json
import ..Input
using ..Basis: BasisSet, ao_range, build_basis
using ..DFT: AOBatch, AtomicGridSpec, MolecularGrid, build_grid, evaluate_aos!, density_fields!, grid_level_spec, shell_extents, _shell_list!
import ..SCF
using ..SCF: EigenWorkspace, SCFResult, atomic_densities, lowdin_orthogonalizer!, scf_from_input, write_checkpoint, _atom_basis, _dispersion_energy, _input_dispersion

include("grid.jl")
include("density.jl")
include("cube.jl")
include("reactivity.jl")
include("topology.jl")
include("basins.jl")
include("elf.jl")
include("nci.jl")
include("hirshfeld.jl")
include("igmh.jl")
include("report.jl")
include("export.jl")
include("input.jl")

export CubeGrid, cube_grid, gridpoint
export DensityFields, evaluate_density, DensityAt
export write_cube, read_cube
export homa, RingHOMA
export condensed_fukui, dual_descriptor, DualDescriptor, write_dual_files
export CriticalPoint, critical_points, poincare_hopf, hydrogen_bond_energy, BondPath, bond_paths
export grid_partition, BasinPartition, basins, BasinProperties, basin_properties, delocalization_indices, basin_lagrangian
export elf, core_radii, ELFBasin, elf_basins
export nci, NCIClass, NCIResult, promolecular_density, write_nci_files
export FreeAtoms, hirshfeld_weights!, hirshfeld_charges
export igmh, IGMHResult, write_igmh_files
export DensityAnalysis, analyze_density, write_ext, write_int, write_sum, write_sumviz, write_reports, report
export analysis_from_input, molden_data, write_results
# The checks of a single point, which the command line also makes before a run that ends with one.
public _checked_input

# `QuantumEngineGPUExt` adds the method for a KernelAbstractions backend, which works on the blocks of the CPU evaluation.
public density_on_device
public _DensityJob, BLOCK_POINTS, _npoints, _nblocks, _fill_block!, _evaluate_block!

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
