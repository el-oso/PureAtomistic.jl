"""
    QuantumEngine.Correlation

Correlation energies on a self-consistent field result. It holds the frozen-core count
`FrozenCore` with its default `frozen_core`, the density-fitted molecular-orbital integrals
`MOIntegrals` built by `ri_mo_integrals`, and the second-order Møller–Plesset energy `mp2`, restricted
and unrestricted, with its allocation-free contraction `mp2_energy!` on an `MP2Workspace`, and the
double-hybrid energy `double_hybrid_energy` on a Kohn–Sham result; the direct RPA energy `drpa`
with `drpa_energy!` on a `DRPAWorkspace`; and second-order Brillouin–Wigner theory `bws2` on a `BWS2Workspace`, with its
`BWS2Result`. `exact_mo_integrals` fills an `MOIntegrals` with factors of the four-center integrals themselves, so every
method runs on fitted or on exact integrals.
"""
module Correlation

using StrictMode: @strict_function, @strict_policy
using LinearAlgebra: mul!, BLAS, LAPACK
using ..Errors: @msg, NumericalError, NotImplemented
using ..System: Molecule
using ..IO: Logger, Normal, fmt_fixed, log_print
import ..Input
using ..Basis: BasisFile, BasisSet, build_basis
using ..SCF: SCF, SCFResult, RestrictedReference, UnrestrictedReference, RestrictedOpenReference, EigenWorkspace, symmetric_eigen!, DIIS, extrapolate!,
    HartreeFock, KohnSham, KohnShamWord, WithSolvation, ResponseWorkspace, SCFState, resume_scf, response_apply!, solve_response!,
    AbstractMethod, AbstractFockBuilder, HFBuilder, KSBuilder, SolvationBuilder, XCTerm, XCSumTerm, XCSecondSum, KOHN_SHAM_WORDS
using ..Dispersion: check_elements, d3_parameters
using ..DFT: XCSpec, XCWorkspace, XCSecondWorkspace, xc_second_bytes, _kernel_rows, xc_potential_gradient!, pt2, resolve_functional
using ..Integrals: RIContext, PackedERI, MDEngine, ri_mo_tensor, ChunkWorkers, run_chunks!, _check_nworkers, two_center, ri_three_center_gradient!,
    ri_two_center_gradient!, _unpack_column!
using ..Gradients: Gradients, Evaluator, GradientResult, GradientWorkspace, TwoElectronCrossWorkspace, gradient!, one_electron_gradient!, pulay_gradient!,
    two_electron_cross_gradient!, cross_workspace_bytes, widest_shell, _add_packed_weight!, _first_guess, _method_for, _path_label, _remember, _ri_blocks, _runs_unrestricted, _same_atoms
import ..Integrals: chunk!

include("mp2.jl")
include("double_hybrid.jl")
include("rpa.jl")
include("bws2.jl")
include("factors.jl")
include("ccsd.jl")
include("triples.jl")
include("mp2_nuclear.jl")
include("mp2_density.jl")
include("mp2_gradient.jl")
include("input.jl")

export FrozenCore, frozen_core, MOIntegrals, ri_mo_integrals, MP2Workspace, mp2_energy!, mp2, double_hybrid_energy
export DRPAWorkspace, drpa_energy!, drpa, BWS2Workspace, BWS2Result, bws2, exact_mo_integrals, mo_integrals
export CCSDResult, CCSDWorkspace, ccsd_residual!, ccsd, ccsd_t
export MP2Density, MP2GradientWorkspace, mp2_relaxed_density!, mp2_gradient!, dropped_metric_eigenvalues, MP2Evaluator

@strict_function signatures = [
    (MP2Workspace{Float64, _MP2Job{Float64, Array{Float64, 3}}}, MOIntegrals{Float64, Array{Float64, 3}}, Vector{Float64}, FrozenCore),
    (MP2Workspace{Float32, _MP2Job{Float32, Array{Float32, 3}}}, MOIntegrals{Float32, Array{Float32, 3}}, Vector{Float32}, FrozenCore),
    (
        MP2Workspace{Float64, _MP2Job{Float64, Array{Float64, 3}}}, NTuple{2, MOIntegrals{Float64, Array{Float64, 3}}},
        NTuple{2, Vector{Float64}}, FrozenCore,
    ),
    (
        MP2Workspace{Float32, _MP2Job{Float32, Array{Float32, 3}}}, NTuple{2, MOIntegrals{Float32, Array{Float32, 3}}},
        NTuple{2, Vector{Float32}}, FrozenCore,
    ),
] mp2_energy!

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
