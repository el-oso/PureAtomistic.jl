"""
    QuantumEngine.Dynamics

Born–Oppenheimer molecular dynamics, run by PureAtomistic on QuantumEngine's energies and
gradients. `EvaluatorPotential` is an evaluator `(mol) -> (E, G)` as a PureAtomistic potential,
`molecule_system` the PureAtomistic `System` of a molecule, and `run_md` a run with the options `MDOptions`,
whose failed step is an `MDStepError`; `md_from_input`
is the run of an input file. Everything in this module is in
PureAtomistic's units: lengths in Å, energies in eV, times in fs, masses in amu and temperatures in
K. The conversion from atomic units happens in `energy_forces!` and `molecule_system`.
"""
module Dynamics

import PureAtomistic
using PureAtomistic: AbstractPotential, PotentialResult, AbstractThermostat, BerendsenThermostat, BussiThermostat, NoseHooverChain,
    extended_energy
using PureAtomistic.Analysis: vacf, velocity_spectrum!
using PureAtomistic.Systems: kinetic_energy, maxwell_boltzmann!, remove_rotation!, temperature, total_momentum
using Random: Xoshiro
using StaticArrays: SVector
using StrictMode: @strict_policy
using TypeContracts: @verify
using ..Errors: @msg, NotImplemented, QuantumEngineError
using ..Input: Input
using ..IO: Logger, Normal, Silent, check_outputs, fmt_fixed, fmt_int, log_final_results, log_path, log_print, output_base, verbosity_from_input, with_run_log
using ..System: Atom, Molecule
using ..Units: ANGSTROM_TO_BOHR, BOHR_TO_ANGSTROM, HARTREE_TO_EV
using ..SCF: HartreeFock, JKPath
using ..Gradients: Evaluator
using ..Geometry: _with_input_evaluator
using ..Vibrations: masses

include("potential.jl")
include("run.jl")
include("input.jl")

# Checked at precompile time: every method of PureAtomistic's potential contract exists and infers
# its declared return type.
for T in (Float64, Float32)
    @verify EvaluatorPotential{T, Evaluator{T, HartreeFock{JKPath{T}}}}
end

export EvaluatorPotential, molecule_system, MDOptions, MDStepError, run_md, md_from_input

# Last statement: the policy checks the methods defined above it. No function of this module ends in !,
# so there is no :noalloc line.
@strict_policy (:typestable, :noboxing)

end
