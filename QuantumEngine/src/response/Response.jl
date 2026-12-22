"""
    QuantumEngine.Response

Excited states and response properties of a converged self-consistent field result. It holds the
options `TDOptions` and the excited state `Excitation`; the natural transition orbitals of a state,
`nto` with its `NTOResult`; the spectra `uv_spectrum` and `ecd_spectrum` of a list of states and the
line broadening `broaden` they use; the photoelectron lines `koopmans_pes`; and the text output
`write_spectrum_csv`.
"""
module Response

using LinearAlgebra: LAPACK, dot
using StaticArrays: SVector
using StrictMode: @strict_policy
using ..Errors: @msg
using ..Units: HARTREE_TO_EV
using ..System: Molecule
using ..IO: fmt_fixed
using ..Basis: BasisSet
using ..Integrals: dipole
using ..DFT: AOBatch, MolecularGrid, ao_values, build_grid, evaluate_aos!, grid_level_spec
using ..SCF: SCFResult

include("excitations.jl")
include("nto.jl")
include("spectra.jl")

export TDOptions, Excitation
export nto, NTOResult
export broaden, uv_spectrum, ecd_spectrum, koopmans_pes, write_spectrum_csv, UV_EV_NM

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
