"""
    QuantumEngine.Embedding

Energies composed of several runs: `counterpoise`, the interaction energy of the fragments of a complex with the
correction of its basis-set superposition error, a `CounterpoiseResult` over `Fragment`s; and the two-layer ONIOM method,
the `ONIOMEvaluator` over an `ONIOMPartition` of a molecule with its `LinkAtom`s. `bsse_from_input`, `oniom_from_input` and
`oniom_optimize_from_input` run an input file, the second with an `ONIOMResult`.
"""
module Embedding

using LinearAlgebra: norm
using StrictMode: @strict_policy
using ..Errors: @msg, NotImplemented, SCFNotConverged
import ..Input
using ..Input: InputFile
using ..IO: Logger, Normal, Silent, check_outputs, fmt_fixed, log_path, log_print, log_run_end, log_warning, output_base, verbosity_from_input, with_run_log
using ..System: Atom, Molecule, nuclear_repulsion
using ..Units: ANGSTROM_TO_BOHR, HARTREE_TO_KCAL, covalent_radius, element
using ..Basis: build_basis
using ..SCF: scf_from_input, WithSolvation, HartreeFock, KohnShamWord, JKPath, _check_input_built, _check_no_export, _is_correlated
using ..Gradients: Evaluator
using ..Correlation: MP2Evaluator, frozen_core
using ..Geometry: Constraint, OptimizationOptions, RICOptimizer, optimize, _with_input_evaluator, _with_mp2_evaluator

include("counterpoise.jl")
include("oniom.jl")
include("input.jl")

export Fragment, CounterpoiseResult, counterpoise
export LinkAtom, ONIOMPartition, model_molecule, oniom_gradient!, ONIOMEvaluator
export bsse_from_input, oniom_from_input, oniom_optimize_from_input, ONIOMResult

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
