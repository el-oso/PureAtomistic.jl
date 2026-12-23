"""
    QuantumEngine.Response

Excited states and response properties of a converged self-consistent field result. It holds the
options `TDOptions` and the excited state `Excitation`; the matrices of the linear response as an operator on trial
vectors, `ResponseOperator`, the excited states `tddft` and the `⟨S²⟩` of a spin-flip state, `spin_square`; the response to a uniform electric field `cphf_electric`, with its
`FieldResponse`, and the static `polarizability`; the second-order response `field_second_order` with its `FieldSecondOrder`, the nuclear
derivatives `polarizability_gradient` of the polarizability and the `raman_activities` of the normal modes; the natural transition orbitals of a state,
`nto` with its `NTOResult`; the spectra `uv_spectrum` and `ecd_spectrum` of a list of states and the
line broadening `broaden` they use; the photoelectron lines `koopmans_pes`; and the text output
`write_spectrum_csv`; and the excited states of an input file, `tddft_from_input`, with the tables `write_uv_table`,
`write_nto_table` and `write_spin_flip_table`, and all spectra of an input file, `spectroscopy_from_input`, with `write_raman_table`,
`write_polarizability_table` and `write_pes_table`.
"""
module Response

using LinearAlgebra: Diagonal, I, LAPACK, Symmetric, UpperTriangular, cholesky, dot, eigen, issuccess, mul!, norm
using StaticArrays: SMatrix, SVector
using StrictMode: @strict_policy
using ..Errors: @msg, NotImplemented, NumericalError
using ..Units: AU_TO_DEBYE, BOHR_TO_ANGSTROM, BOHR_TO_METER, HARTREE_TO_EV, HARTREE_TO_JOULE, PLANCK_H, SPEED_OF_LIGHT
using ..System: Molecule
using ..IO: Logger, Normal, Silent, check_outputs, fmt_fixed, fmt_int, fmt_str, log_final_results, log_path, log_print, log_warning, output_base, verbosity_from_input, with_run_log
using ..Input: Input
using ..Basis: BasisSet, build_basis
using ..Integrals: FieldGradientWorkspace, MDEngine, OneElectronWorkspace, PerturbedWorkspace, angular_momentum, dipole, dipole_derivative!, overlap,
    _FIELD_PAIRS, field_gradient_contract!, kinetic_gradient!, nuclear_attraction_gradient!, overlap_gradient!, ri_exchange_density!
using ..DFT: AOBatch, MolecularGrid, ao_values, build_grid, evaluate_aos!, grid_level_spec, XCFieldWorkspace, XCSpec, XCWorkspace, pt2, xc_field_bytes, xc_gradient_field!, xc_second_potential!
using ..SCF: SCF, AbstractFockBuilder, HFBuilder, KSBuilder, ResponseWorkspace, SCFResult, SolvationBuilder, davidson,
    orbital_difference_product!, orbital_sum_product!, perturbed_density!, products!, response_apply!, solve_response!
using ..SCF: _append!, _on_slot, _max_subspace, _seed_subspace, _check_response_context, _kernel_workers, _kernel_workspace, _xc_term, _response_jk_workspace, _response_has_jk, _exact_response!, _exact_share, _fits_j, _fits_k, exact_exchange
using ..SCF: AbstractMethod, KohnSham, KohnShamWord, WithSolvation, XCSumTerm, XCTerm, _word_name, _word_pt2, KOHN_SHAM_WORDS, run_workers, _idle_builder, HartreeFock, RestrictedReference, SCFState, UnrestrictedReference, resume_scf
using ..Gradients: Evaluator, TwoElectronCrossWorkspace, TwoElectronGradientWorkspace, _first_guess, _fitted_cross!, _method_for, _runs_unrestricted, _with_workers
using ..Geometry: _with_input_evaluator
using ..Vibrations: HessianResult, VibrationalAnalysis, analyze, ir_intensities, write_frequency_table, write_ir_table,
    _check_in_core, _check_scf_hessian, _frequency_options, _scf_hessian, _write_mode_table, MODE_TR_CM1

include("operator.jl")
include("rpa.jl")
include("excitations.jl")
include("spinflip.jl")
include("nto.jl")
include("spectra.jl")
include("polarizability.jl")
include("raman.jl")
include("input.jl")
include("spectroscopy.jl")

export TDOptions, Excitation, ResponseOperator, tddft, spin_square, ROTATORY_CGS
export cphf_electric, FieldResponse, polarizability
export field_second_order, FieldSecondOrder, FIELD_PAIRS, polarizability_gradient, raman_activities
export nto, NTOResult
export broaden, uv_spectrum, ecd_spectrum, koopmans_pes, write_spectrum_csv, UV_EV_NM
export tddft_from_input, write_uv_table, write_nto_table, write_spin_flip_table
export spectroscopy_from_input, write_raman_table, write_polarizability_table, write_pes_table

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
