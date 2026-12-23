"""
    QuantumEngine

A quantum-chemistry program in pure Julia. Its submodules are `Errors` (the error types),
`Units` (physical constants and the element table), `System` (atoms, molecules, electron
counts and the nuclear repulsion), `IO` (the xyz, PDB, CIF and Molden files, the logger and the
number formats), `Input` (the typed input file, the words of its keywords, the `.inp` parser and
the JSON and dictionary readers),
`Basis` (Gaussian basis sets: the shell geometry and the molecular basis, built by `build_basis`) and
`Integrals` (molecular integrals: the Boys function `boys!` and `boys`), `DFT` (Kohn–Sham density
functional theory: the functional registry and the radial and Lebedev quadrature of atomic grids),
`Solvation` (implicit solvation: the molecular cavity and the polarizable continuum), `Dispersion` (the D3(BJ) dispersion correction), `SCF` (the self-consistent field: its options,
references and result types), `Correlation` (correlation energies on a self-consistent field
result: RI-MP2), `Gradients` (analytic nuclear gradients), `Geometry` (geometry optimization),
`Vibrations` (the Hessian, harmonic analysis, thermochemistry and infrared intensities), `Analysis`
(the density and its derivatives on grids, and Gaussian cube files), `Response` (excited states, their
natural transition orbitals and spectra), `Dynamics` (molecular dynamics, run by PureAtomistic), `Embedding` (energies
composed of several runs: counterpoise-corrected interaction energies and the two-layer ONIOM method) and `CLI` (the command line).
"""
module QuantumEngine

using StrictMode: @strict_policy

include("errors/Errors.jl")
include("units/Units.jl")
include("system/System.jl")
include("io/IO.jl")
include("dispersion/Dispersion.jl")
include("input/Input.jl")
include("basis/Basis.jl")
include("integrals/Integrals.jl")
include("dft/DFT.jl")
include("solvation/Solvation.jl")
include("scf/SCF.jl")
include("gradients/Gradients.jl")
include("correlation/Correlation.jl")
include("geometry/Geometry.jl")
include("vibrations/Vibrations.jl")
include("analysis/Analysis.jl")
include("response/Response.jl")
include("dynamics/Dynamics.jl")
include("embedding/Embedding.jl")
include("cli/CLI.jl")

using .Errors: QuantumEngineError, InputError, BasisError, SCFNotConverged, SCFCancelled, OptimizationFailed,
    NotImplemented, FunctionalUnavailable, NumericalError, InputWarning
using .Units: Element, element
using .System: Atom, PointCharge, Molecule, basis_element, nelectrons, nalpha, nbeta,
    nuclear_repulsion
using .IO: XYZFrame, read_xyz, write_xyz, read_pdb, read_cif
using .Input: InputFile, ParsedInput, parse_input, parse_inp, parse_json, parse_dict, molecule
using .Basis: BasisSet, build_basis
using .Integrals: BOYS_T_LARGE, BOYS_M_MAX, boys!, boys
using .SCF: SCFOptions, AbstractReference, RestrictedReference, UnrestrictedReference, SCFResult

export QuantumEngineError, InputError, BasisError, SCFNotConverged, SCFCancelled, OptimizationFailed,
    NotImplemented, FunctionalUnavailable, NumericalError, InputWarning
export Element, element
export Atom, PointCharge, Molecule, basis_element, nelectrons, nalpha, nbeta, nuclear_repulsion
export XYZFrame, read_xyz, write_xyz, read_pdb, read_cif
export InputFile, ParsedInput, parse_input, parse_inp, parse_json, parse_dict, molecule
export BasisSet, build_basis
export BOYS_T_LARGE, BOYS_M_MAX, boys!, boys
export SCFOptions, AbstractReference, RestrictedReference, UnrestrictedReference, SCFResult

public Errors, Units, System, IO, Dispersion, Input, Basis, Integrals, DFT, Solvation, SCF, Correlation, Gradients, Geometry, Vibrations, Analysis, Response, Dynamics, Embedding, CLI

include("precompile.jl")

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
