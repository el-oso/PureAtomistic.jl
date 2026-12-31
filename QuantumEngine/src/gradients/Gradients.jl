"""
    QuantumEngine.Gradients

Analytic nuclear gradients. It holds the result type `GradientResult`, whose `total` and
`components` are `3 × natom` matrices in Ha/bohr; the nuclear-repulsion gradient
`nuclear_repulsion_gradient!`; the energy-weighted density `energy_weighted_density!` of the
Pulay term; the one-electron and Pulay gradients `one_electron_gradient!` and `pulay_gradient!`;
and the two-electron gradient `two_electron_gradient!` of every J/K path of the SCF, on a
`TwoElectronGradientWorkspace`, with the gradient of a second density in the field of the first, `two_electron_cross_gradient!`; and the Hartree–Fock or Kohn–Sham gradient of a converged SCF, `gradient!` on a
`GradientWorkspace`; and the energy and gradient of a method on a molecule, `Evaluator`, with the force
output of an input file, `gradient_from_input`. The accumulating kernels add into an `natom × 3` matrix, the layout of the
derivative kernels of `Integrals`.
"""
module Gradients

using StrictMode: @strict_policy
using LinearAlgebra: BLAS, mul!
using ..Errors: @msg, NotImplemented
import ..Input
using ..Units: BOHR_TO_ANGSTROM, HARTREE_TO_EV
using ..IO: Logger, Normal, Silent, check_outputs, log_heading, log_print, log_run_end, print_total_energy
using ..System: Molecule, nalpha
using ..Basis: BasisFile, BasisSet, ncart, build_basis
using ..Integrals: Integrals, OneElectronWorkspace, kinetic_gradient!, nuclear_attraction_gradient!, overlap_gradient!
using ..Integrals: _coulomb_fit!, _top_atom, _unpack_column!, PotentialWorkspace, ERIGradientWorkspace, _GRAD_CHUNKS, ERIWorkspace, MDEngine, RIContext, eri_gradient_contract!,
    ThreeCenterGradientWorkspace, ri_three_center_gradient!, ri_two_center_gradient!, three_center_block!
using ..Dispersion: Dispersion
using ..DFT: XCGradientWorkspace, XCSpec, xc_gradient!
using ..Solvation: CPCM, SMDSurface, smd_surface_gradient!, solvation_gradient!
using ..SCF: KOHN_SHAM_WORDS, KohnShamWord, XCSumTerm, _each_slot, _on_slot, AbstractFockBuilder, AbstractJKPath, HFBuilder, JKPath, KSBuilder, XCTerm, _exact_path, _exact_share, _fits_j, _fits_k, _path_cutoff, _path_kind, RestrictedReference,
    SCFResult, UnrestrictedReference, exact_exchange, AbstractMethod, AbstractReference, DefaultGuess, GWHGuess, CoreGuess, SADGuess, StartGuess, DensityGuess, HartreeFock, KohnSham,
    SCFOptions, SCFState, SolvationBuilder, WithSolvation, _with_continuum, _with_resources, fock_builder, run_workers, nspin, resume_scf, scf_from_input, write_results
import ..SCF

include("result.jl")
include("nuclear.jl")
include("weighted.jl")
include("one_electron.jl")
include("two_electron.jl")
include("cross.jl")
include("assemble.jl")
include("evaluator.jl")

export GradientResult, GRADIENT_COMPONENTS, nuclear_repulsion_gradient!, energy_weighted_density!,
    OneElectronGradientWorkspace, one_electron_gradient!, pulay_gradient!
export RIGradientWorkspace, TwoElectronGradientWorkspace, two_electron_gradient!
export TwoElectronCrossWorkspace, two_electron_cross_gradient!
export GradientWorkspace, gradient!, gradient
export Evaluator, gradient_from_input
public mp2_evaluator, mp2_energy_gradient, cross_workspace_bytes, log_final_point

# The refusals of `gradient_from_input` for inputs whose energy it does not differentiate, repeated by the
# input paths of `Geometry`, and whether the method of an input has an MP2 energy.
public _check_gradient_input, _fitted_cross!, _has_mp2, _scf_evaluator

# The D3(BJ) term of an evaluator, added by the evaluators of other modules.
public _with_dispersion

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
