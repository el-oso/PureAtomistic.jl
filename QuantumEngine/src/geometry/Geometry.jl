"""
    QuantumEngine.Geometry

Geometry optimization on an evaluator `evaluator(mol) -> (E, G)`, where `G` is the `3 × natom`
gradient in Ha/bohr of the energy `E`. It holds the options, state and result of a minimization
(`OptimizationOptions`, `OptimizationState`, `OptimizationResult`), the convergence test
`converged`, the contract `AbstractOptimizer` that every optimizer satisfies through `step!` and
`converged`, and the oracle's `[OPT]` log line and the trajectory frame (`write_opt_line`,
`write_trajectory_frame`). The redundant internal coordinates of a molecule are built by
`internals`, with their B-matrix (`bmatrix!`), its pseudo-inverse (`ginverse!`) and the Newton
back-transformation of a step in them to Cartesians (`back_transform!`). The simplified Lindh model
Hessian is `model_hessian!` (`model_hessian` allocates). `RICOptimizer` is the quasi-Newton
minimizer in those coordinates, `CartesianBFGS` and `CartesianLBFGS` the minimizers in Cartesian
coordinates, and `optimize` the driver loop that runs an optimizer on an evaluator,
with geometric constraints (`Constraint`) held by the constrained step (`range_space_step!` from an
inverse Hessian, `constrained_step!` from a Hessian) and the Newton restore `restore_constraints!`.
The nudged elastic band between two molecules is `neb`, with the force on one image `neb_force!`
and the initial band `interpolate_images`.
The partitioned rational-function step of a transition-state search is `prfo_step!` with its
`PRFOWorkspace`, and the Bofill update of a Hessian is `bofill_update!`. The transition-state search
is `saddle_point` (result `SaddleResult`) and the highest point of a straight path is `lst_maximum`.
The intrinsic reaction coordinate from a transition state is `irc` (result `IRCResult`, steps `irc_quadratic_step!` and `irc_step!`),
written by `write_irc_xyz` and `write_irc_csv`.
The library path of an input file is `optimize_from_input` and `neb_from_input`.
"""
module Geometry

using LinearAlgebra: BlasInt, mul!
using LinearAlgebra.LAPACK: getrf!, getrs!, potrf!, potri!
using PureTaylor: Taylor, derivatives, value, variable
using StaticArrays: SVector
using StrictMode: @strict_policy
using TypeContracts: @contract, Self
using ..Errors: @msg, NotImplemented, OptimizationFailed
using ..Input: Input, ConstraintKind, FreezeAtom, FreezeBond, FreezeAngle
using ..System: Atom, Molecule, basis_element
using ..Units: BOHR_TO_ANGSTROM, HARTREE_TO_EV, HARTREE_TO_KCAL
using ..IO: Logger, Normal, Silent, check_outputs, fmt_exp, fmt_fixed, fmt_int, fmt_str, log_box, log_final_results, log_heading, log_path, log_print, log_section, output_base, write_xyz, with_run_log
using ..SCF: SCF, EigenWorkspace, HartreeFock, KohnShamWord, StartGuess, WithSolvation, symmetric_eigen!
using ..Gradients: Gradients, Evaluator
using ..Basis: build_basis

include("types.jl")
include("internals.jl")
include("model_hessian.jl")
include("constraints.jl")
include("ric.jl")
include("cartesian.jl")
include("prfo.jl")
include("reduced.jl")
include("saddle.jl")
include("irc_quadratic.jl")
include("irc.jl")
include("neb.jl")
include("input.jl")

export OptimizationOptions, OptimizationState, OptimizationResult, AbstractOptimizer
export converged, step!, write_opt_line, write_trajectory_frame
export PrimitiveKind, Stretch, Bend, Torsion, Primitive, RedundantInternals
export LindhWorkspace, ModelHessianWorkspace, model_hessian, model_hessian!
export NEBOptions, NEBResult, interpolate_images, neb_force!, neb
export optimize_from_input, neb_from_input
export internals, bmatrix, bmatrix!, primitive_values!, ginverse!, back_transform!
export RICOptimizer, CartesianBFGS, CartesianLBFGS, optimize, OptimizationStepError
export Constraint, constraint_rows!, ConstrainedStepWorkspace, constrained_step!, constrained_step
export ConstraintWorkspace, restore_constraints!, RangeSpaceWorkspace, range_space_step!
export PRFOWorkspace, prfo_step!, bofill_update!
export SaddleResult, saddle_point, lst_maximum
export IRCWorkspace, irc_step!, IRCQuadraticWorkspace, irc_quadratic_step!, IRCResult, irc, write_irc_xyz, write_irc_csv, write_irc_table
public _with_input_evaluator, _with_mp2_evaluator, _moved_atoms

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
