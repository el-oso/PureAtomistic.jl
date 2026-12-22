"""
    QuantumEngine.Dynamics

Born–Oppenheimer molecular dynamics, run by PureAtomistic on QuantumEngine's energies and
gradients. `EvaluatorPotential` is an evaluator `(mol) -> (E, G)` as a PureAtomistic potential,
and `molecule_system` the PureAtomistic `System` of a molecule. Everything in this module is in
PureAtomistic's units: lengths in Å, energies in eV, times in fs, masses in amu and temperatures in
K. The conversion from atomic units happens in `energy_forces!` and `molecule_system`.
"""
module Dynamics

import PureAtomistic
using PureAtomistic: AbstractPotential, PotentialResult
using StaticArrays: SVector
using StrictMode: @strict_policy
using TypeContracts: @verify
using ..Errors: @msg
using ..System: Atom, Molecule
using ..Units: ANGSTROM_TO_BOHR, BOHR_TO_ANGSTROM, HARTREE_TO_EV
using ..SCF: HartreeFock, PackedJK
using ..Gradients: Evaluator
using ..Vibrations: masses

include("potential.jl")

# Checked at precompile time: every method of PureAtomistic's potential contract exists and infers
# its declared return type.
for T in (Float64, Float32)
    @verify EvaluatorPotential{T, Evaluator{T, HartreeFock{PackedJK}}}
end

export EvaluatorPotential, molecule_system

# Last statement: the policy checks the methods defined above it. No function of this module ends in !,
# so there is no :noalloc line.
@strict_policy (:typestable, :noboxing)

end
