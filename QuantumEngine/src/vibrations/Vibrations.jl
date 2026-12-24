"""
    QuantumEngine.Vibrations

The nuclear Hessian, the harmonic vibrational analysis, ideal-gas rigid-rotor harmonic-oscillator
thermochemistry and infrared intensities. The result types are `HessianResult` (the Hessian with its
reference energy, gradient and atomic polar tensor), `VibrationalAnalysis` (frequencies, normal
modes and reduced masses) and `Thermochemistry`. The atomic masses are `masses`, the principal
moments of inertia about the center of mass `principal_moments`, and `_islinear` is the one test of a
linear molecule that the projection of rigid motions and the rotor share. `ts_from_input` and
`irc_from_input` run the transition-state search and the reaction path of an input file.
"""
module Vibrations

using LinearAlgebra: Symmetric, eigvals, eigen, mul!, norm, cross
using ..SCF: EigenWorkspace, symmetric_eigen!
using StaticArrays: SMatrix, SVector
using StrictMode: @strict_policy
using ..Errors: @msg
using ..System: Atom, Molecule, PointCharge
using PureTaylor: Taylor, coefficient, value
using ..Units: Units
using ..Errors: NotImplemented, SCFNotConverged
using ..Basis: BasisSet, build_basis
using ..Integrals: Integrals, MDEngine, HessianWorkspace, ERIHessianWorkspace, eri_hessian_contract!, one_electron_hessian_contract!,
    RIHessianWorkspace, ri_hessian_contract!, nuclear_repulsion_hessian!, PerturbedWorkspace, perturbed_one_electron!, fock_derivative!, dipole_derivative!
using ..SCF: AbstractMethod, WithSolvation, HartreeFock, _exact_path, _exact_share, RestrictedReference, UnrestrictedReference, SCFResult, SCFState,
    resume_scf, ResponseWorkspace, response_rhs!, solve_response!, perturbed_density!, energy_weighted_derivative!
using ..SCF: SCF, KohnSham, KohnShamWord, KOHN_SHAM_WORDS, HFBuilder, KSBuilder, SolvationBuilder, XCTerm, XCSumTerm, XCSecondSum, exact_exchange
using ..DFT: XCSpec, XCSecondWorkspace, xc_potential_derivative!, xc_hessian_fixed!, pt2
using ..Gradients: Gradients, Evaluator, GradientWorkspace, GradientResult, gradient!
using ..Gradients: _first_guess, _method_for, _runs_unrestricted, _with_dispersion, _with_workers
using ..Dispersion: D3Workspace, check_elements, dispersion_hessian!
using ..SCF: _response_continuum, _close_continuum, _solvation_derivatives, _add_surface_hessian!
using ..Solvation: solvation_hessian!, solvation_fock_derivative!
using ..Geometry: Geometry, Constraint, IRCResult, NEB_NEWTON_BELOW, OptimizationOptions, _with_input_evaluator, irc, saddle_point, write_irc_csv, write_irc_table, write_irc_xyz
using ..Input: Input
using ..IO: Logger, check_outputs, fmt_fixed, fmt_int, fmt_str, log_final_results, log_heading, log_path, log_print, Normal, output_base, verbosity_from_input, with_run_log
using ..Errors: OptimizationFailed
using ..SCF: SCF, SCFOptions, run_workers

include("types.jl")
include("masses.jl")
include("hessian.jl")
include("scf.jl")
include("analysis.jl")
include("thermo.jl")
include("ir.jl")
include("input.jl")
include("ts_input.jl")

export HessianResult, VibrationalAnalysis, Thermochemistry
export masses, principal_moments
export hessian, AD_CHUNK
export analyze, FREQ_CM1
export thermochemistry
export ir_intensities, IR_KM_PER_MOL
export ts_from_input, irc_from_input
export freq_from_input, write_frequency_table, write_thermo_report, write_ir_table

# What the spectroscopy run of `Response` takes: the Hessian of a converged result, the options of its self-consistent field, and the mode table.
public _check_scf_hessian, _check_in_core, _scf_hessian, _frequency_options, _write_mode_table, MODE_TR_CM1

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
