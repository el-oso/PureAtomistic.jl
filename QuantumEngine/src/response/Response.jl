"""
    QuantumEngine.Response

Excited states and response properties of a converged self-consistent field result. It holds the
options `TDOptions` and the excited state `Excitation`; the matrices of the linear response as an operator on trial
vectors, `ResponseOperator`, the excited states `tddft` and the `⟨S²⟩` of a spin-flip state, `spin_square`; the response to a uniform electric field `cphf_electric`, with its
`FieldResponse`, and the static `polarizability`; the natural transition orbitals of a state,
`nto` with its `NTOResult`; the spectra `uv_spectrum` and `ecd_spectrum` of a list of states and the
line broadening `broaden` they use; the photoelectron lines `koopmans_pes`; and the text output
`write_spectrum_csv`; and the excited states of an input file, `tddft_from_input`, with the tables `write_uv_table`,
`write_nto_table` and `write_spin_flip_table`.
"""
module Response

using LinearAlgebra: Diagonal, I, LAPACK, Symmetric, UpperTriangular, cholesky, dot, eigen, issuccess, mul!, norm
using StaticArrays: SMatrix, SVector
using StrictMode: @strict_policy
using ..Errors: @msg, NotImplemented, NumericalError
using ..Units: AU_TO_DEBYE, BOHR_TO_ANGSTROM, BOHR_TO_METER, HARTREE_TO_EV, HARTREE_TO_JOULE, PLANCK_H, SPEED_OF_LIGHT
using ..System: Molecule
using ..IO: Logger, Normal, Silent, check_outputs, fmt_fixed, fmt_int, fmt_str, log_path, log_print, log_warning, output_base, verbosity_from_input
using ..Input: Input
using ..Basis: BasisSet, build_basis
using ..Integrals: angular_momentum, dipole, overlap, jk_response!, ri_exchange_density!
using ..DFT: AOBatch, MolecularGrid, ao_values, build_grid, evaluate_aos!, grid_level_spec, XCSpec, pt2
using ..SCF: SCF, AbstractFockBuilder, HFBuilder, KSBuilder, RIBuilder, ResponseWorkspace, SCFResult, SolvationBuilder, davidson,
    orbital_difference_product!, orbital_sum_product!, perturbed_density!, products!, response_apply!, solve_response!
using ..SCF: _append!, _max_subspace, _seed_subspace, _check_response_context, _kernel_workers, _kernel_workspace, _xc_term, _response_jk_workspace, _response_source, RIJ, RIJK, RIK, exact_exchange
using ..SCF: AbstractMethod, KohnSham, KohnShamWord, WithSolvation, XCSumTerm, XCTerm, KOHN_SHAM_WORDS, _word_name, _word_pt2, run_workers, HartreeFock, RestrictedReference, SCFState, UnrestrictedReference, resume_scf
using ..Gradients: Evaluator, _first_guess, _method_for, _runs_unrestricted, _with_workers
using ..Geometry: _with_input_evaluator

include("operator.jl")
include("rpa.jl")
include("excitations.jl")
include("spinflip.jl")
include("nto.jl")
include("spectra.jl")
include("polarizability.jl")
include("input.jl")

export TDOptions, Excitation, ResponseOperator, tddft, spin_square, ROTATORY_CGS
export cphf_electric, FieldResponse, polarizability
export nto, NTOResult
export broaden, uv_spectrum, ecd_spectrum, koopmans_pes, write_spectrum_csv, UV_EV_NM
export tddft_from_input, write_uv_table, write_nto_table, write_spin_flip_table

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
