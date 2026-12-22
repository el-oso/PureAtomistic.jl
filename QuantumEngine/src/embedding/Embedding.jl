"""
    QuantumEngine.Embedding

Energies composed of several runs: `counterpoise`, the interaction energy of the fragments of a complex with the
correction of its basis-set superposition error, a `CounterpoiseResult` over `Fragment`s; and the two-layer ONIOM method,
the `ONIOMEvaluator` over an `ONIOMPartition` of a molecule with its `LinkAtom`s.
"""
module Embedding

using LinearAlgebra: norm
using StrictMode: @strict_policy
using ..Errors: @msg, NotImplemented, SCFNotConverged
import ..Input
using ..Input: InputFile
using ..IO: Logger, Normal, Silent, log_print, log_warning
using ..System: Atom, Molecule, nuclear_repulsion
using ..Units: ANGSTROM_TO_BOHR, covalent_radius, element
using ..Basis: build_basis
using ..SCF: scf_from_input, WithSolvation
using ..Gradients: Evaluator

include("counterpoise.jl")
include("oniom.jl")

export Fragment, CounterpoiseResult, counterpoise
export LinkAtom, ONIOMPartition, model_molecule, oniom_gradient!, ONIOMEvaluator

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
