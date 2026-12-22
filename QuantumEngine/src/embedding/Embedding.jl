"""
    QuantumEngine.Embedding

Energies composed of several runs: `counterpoise`, the interaction energy of the fragments of a complex with the
correction of its basis-set superposition error, a `CounterpoiseResult` over `Fragment`s.
"""
module Embedding

using StrictMode: @strict_policy
using ..Errors: @msg, NotImplemented
import ..Input
using ..Input: InputFile
using ..IO: Logger, Normal, Silent, log_print
using ..System: Atom, Molecule, nuclear_repulsion
using ..Basis: build_basis
using ..SCF: scf_from_input

include("counterpoise.jl")

export Fragment, CounterpoiseResult, counterpoise

# Last statement: the policy checks the methods defined above it. No function of this module ends in !,
# so there is no :noalloc line.
@strict_policy (:typestable, :noboxing)

end
