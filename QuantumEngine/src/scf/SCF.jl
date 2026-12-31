"""
    QuantumEngine.SCF

The self-consistent field. It holds the run options `SCFOptions`, with the tolerance floors
`energy_floor`, `commutator_floor` and `density_floor`, their multiple `FLOOR_MULTIPLE` and the
overlap threshold `overlap_tol`; the references `RestrictedReference`, `UnrestrictedReference` and `RestrictedOpenReference`
(`AbstractReference`, with `nspin`); and the result types `SCFResult`, with its `EnergyComponents`
(summed by `total`), its `IterationRecord` history and the densities `total_density`,
`alpha_density` and `beta_density`, and `SCFSummary`; and the symmetric eigensolver
`symmetric_eigen!` with its buffers `EigenWorkspace`; the orthogonalizer `lowdin_orthogonalizer!`, the
Roothaan solve `roothaan!`, the occupations `occupations!` and the density `density!`; the
restricted open-shell effective Fock operator `rohf_fock!` with its gradient `rohf_gradient!`, and the
energy-weighted density `energy_weighted_density!`; and the starting guesses `DefaultGuess`, `GWHGuess`,
`CoreGuess`, `DensityGuess` and the superposition of atomic densities `SADGuess`, with `gwh_guess!`,
`core_guess!` and the configuration table `ground_state_configuration`; and the DIIS extrapolation
`DIIS`, with `push!`, `extrapolate!` and `reset!`; and the Fock builders:
the J/K paths `PackedJK`, `DirectJK`, `RIJ`, `RIJK` and `RIK` (`AbstractJKPath`), the method
`HartreeFock` (`AbstractMethod`), and `fock_builder`, which returns an `AbstractFockBuilder` (an
`HFBuilder` on every J/K path) with
`fock!`, `exact_exchange` and `on_iteration!`; the Kohn–Sham method `KohnSham`, whose builder is a `KSBuilder`; the method decorators `WithField`, whose builder is a
`FieldBuilder`, `WithHubbard`, whose builder is a `HubbardBuilder`, `WithSolvation`, whose builder is a `SolvationBuilder`, and `OnDevice`, whose builder is that of its method; and the run: the mixing schedule and damping `mix!`,
the level shift `level_shift!`, the `Stabilizer` record with `stabilize!`, the state `SCFState`
with its iteration `scf_step!`, the loop `resume_scf` and the whole run `run_scf`, restricted and
unrestricted, with the eigensolver `davidson` of a symmetric operator given by its `products!`, the stability analysis of a converged Hartree–Fock or Kohn–Sham result `stability`
(a `StabilityReport`, from the products of `orbital_hessian_product!` on a `StabilityWorkspace`) and
the `stability = :check | :follow` of `run_scf`; and the coupled-perturbed response of a converged Hartree–Fock
or Kohn–Sham result on a `ResponseWorkspace`: the operator `response_apply!`, the solver `solve_response!`, the
right-hand side `response_rhs!`, the first-order density `perturbed_density!` and the first-order
energy-weighted density `energy_weighted_derivative!`; and the analysis of a result: the spin contamination `spin_contamination` of an unrestricted
result, the atomic charges `population` of the kinds `Mulliken`, `Lowdin`, `OracleDDAPC` and `Bloechl` (`DDAPC`), the charges `esp_charges` fitted to the electrostatic potential at the points of `CHELPG` or `MerzKollman`, and the
dipole moment `dipole_moment`; and the checkpoint: the basis summary `BasisRecord`, `write_checkpoint`,
`read_checkpoint` and `compatible`; and the conversion of an input file into a run, `scf_from_input`.
"""
module SCF

using StrictMode: @strict_policy
using LinearAlgebra: mul!, Symmetric, eigen, norm, dot, SingularException
using StaticArrays: SVector
using TypeContracts: @contract, Self
using ..Errors: @msg, NumericalError, NotImplemented, FunctionalUnavailable, SCFCancelled, SCFNotConverged
using ..System: Atom, PointCharge, Molecule, nalpha, nbeta, nuclear_repulsion
import ..Input
import ..Integrals: park!, unpark!
using ..Units: AU_TO_DEBYE, BOLTZMANN_K, HARTREE_TO_JOULE, HARTREE_TO_EV, HARTREE_TO_KCAL, ANGSTROM_TO_BOHR, BOHR_TO_ANGSTROM, element, nelements
using ..IO: Logger, Silent, Normal, log_print, log_section, log_warning, print_atom_table, fmt_fixed, fmt_exp, fmt_int, fmt_str
using ..IO: QChkDataset, QChkGroup, QChkContainer, write_qchk, read_qchk, read_dataset, read_attribute, qchk_attributes
using ..Basis: BasisSet, Shell, build_basis, ao_range, shell_pairs, ncart, cartesian_component, primitive_norm
using PureTaylor: erfc
import ..DFT
using ..Dispersion: Dispersion
using ..DFT: XCSpec, XCWorkspace, XCSecondWorkspace, _kernel_rows, xc_kernel_contract!, xc_energy_potential!, AtomicGridSpec, grid_level_spec, build_grid, MolecularGrid, exx, pt2, resolve_functional, device_batches
using ..Input: Solvent, WATER
using ..Solvation: CavityOptions, build_cavity, CPCM, solvation_workspace, solvation_fock!, solvation_response!, SolvationDerivatives,
    SMDSurface, smd_has_radius, smd_surface_term, smd_surface_hessian!, _molecule64
using ..Integrals: MDEngine, PotentialWorkspace, potential!, JKWorkspace, PackedERI, PackedJKWorkspace, _check_packed_workspace, _packed_jk_bytes, jk!, coulomb!, exchange!, boys!, OneElectronWorkspace, overlap, overlap!,
    dipole, hermite_E!, hermite_index, _comp_offset, _lmax,
    kinetic!, nuclear_attraction!, RIContext, RI_RELATIVE_CUTOFF, ri_coulomb!, ri_exchange!, _check_jk_workspace, _threaded_molecule,
    _check_packed_eri, _check_aux_l, _check_threads, _check_nworkers as _check_default_threads, _ri_in_core
using ..Integrals: JKResponseWorkspace, jk_response!, ri_exchange_density!, DeviceTask, ri_device, check_device

include("options.jl")
include("results.jl")
include("eigen.jl")
include("orthogonal.jl")
include("density.jl")
include("guess.jl")
include("diis.jl")
include("fock.jl")
include("decorators.jl")
include("kohn_sham.jl")
include("solvation.jl")
include("device.jl")
include("workers.jl")
include("stabilize.jl")
include("rohf.jl")
include("sad.jl")
include("state.jl")
include("davidson.jl")
include("response.jl")
include("stability.jl")
include("newton.jl")
include("population.jl")
include("esp.jl")
include("tables.jl")
include("checkpoint.jl")
include("input.jl")

# The input-file conversion that `Gradients.gradient_from_input` and `Geometry.optimize_from_input` repeat for
# their own evaluators: the auxiliary basis set an input names, whether a Hubbard U selects any shell, the SCF
# options of the input and its plan.
public AUX_BASIS_DEFAULT, _packed_fits, _aux_basis, _hubbard_selects, _input_plan, _stage_reference, _input_options, _check_input_built, _pt2_fractions, _word_name, _input_dispersion, _dispersion_energy

# Whether an input's method adds a correlation energy, whose density no result holds: `Analysis.analysis_from_input` refuses it.
public _is_correlated
# The refusals of settings that a run does not act on; the runs without exports refuse those with `_check_no_export`.
public check_unused, _check_no_export

# The free-atom densities, which `Analysis` builds promolecular densities from.
public atomic_densities

# The convergence thresholds of an `scf_convergence` value, which `Vibrations.freq_from_input` applies at its
# own value.
public _tolerances

# The options of an evaluator with its own worker count and memory limit.
public _with_resources, run_workers, StartGuess, _start_guess, _word_guess

# The subspace of the paired iteration of the full linear response in `Response`.
public _seed_subspace, _append!, _max_subspace

# What the operators of `Response` take from a builder: the kernel workspace of its functional and the workspace of its exact
# J and K.
public XCTerm, _idle_builder, _check_response_context, _kernel_workers, _kernel_workspace, _response_jk_workspace, _response_has_jk, _exact_response!, _xc_term

# The J/K path of a run as a value, which the gradient, the Hessian and the response branch on.
public JKPath, _exact_path, _exact_share, _fits_j, _fits_k, _path_kind, _path_cutoff, _path_name, _with_path, _input_path

# The builder that carries the solvent of a converged run to its gradient.
public _with_continuum

# The exchange-correlation second derivatives of a Kohn–Sham word, which the Hessian of `Vibrations` builds and
# reads through its selected slot.
public XCSecondSum, _on_slot, _pt2_and_name

export SCFOptions, FLOOR_MULTIPLE, energy_floor, commutator_floor, density_floor, overlap_tol
export AbstractReference, RestrictedReference, UnrestrictedReference, RestrictedOpenReference, nspin
export rohf_fock!, rohf_gradient!, energy_weighted_density!
export EnergyComponents, total, IterationRecord, SCFResult, SCFSummary, correlation_energy
export total_density, alpha_density, beta_density
export EigenWorkspace, symmetric_eigen!
export lowdin_orthogonalizer!, roothaan!, occupations!, density!
export DefaultGuess, GWHGuess, CoreGuess, DensityGuess, SADGuess, ground_state_configuration, gwh_guess!, core_guess!
export DIIS, extrapolate!, reset!
export AbstractJKPath, PackedJK, DirectJK, RIJ, RIJK, RIK, AbstractMethod, HartreeFock
export WithField, FieldBuilder, WithHubbard, HubbardBuilder, WithSolvation, SolvationOptions, SolvationBuilder, OnDevice
export KohnSham, KohnShamWord, KSBuilder
export AbstractFockBuilder, HFBuilder, fock_builder, fock!, exact_exchange, on_iteration!
export Stabilizer, stabilize!, mix!, level_shift!, SCFState, scf_step!, resume_scf, run_scf
export davidson, products!
export StabilityReport, StabilityWorkspace, ROHFStabilityWorkspace, orbital_hessian_product!, stability, run_scf_follow
export ResponseWorkspace, orbital_sum_product!, orbital_difference_product!, response_apply!, solve_response!, response_rhs!, perturbed_density!, energy_weighted_derivative!
export spin_contamination, Mulliken, Lowdin, OracleDDAPC, Bloechl, DDAPC, population, dipole_moment, write_results
export CHELPG, MerzKollman, esp_points, esp_charges, ESPFit
export BasisRecord, write_checkpoint, read_checkpoint, compatible
export scf_from_input

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
