"""
    QuantumEngine.Solvation

Implicit solvation by a conductor-like polarizable continuum (C-PCM). It holds the molecular cavity
(`CavityOptions`, `Cavity`, `build_cavity`): the union of atomic spheres covered with Lebedev points,
with a hard cut where two spheres overlap or with the smooth switching function of Lange and
Herbert; the equations of the charges on its surface (`CPCM`, `solve_charges!`); and their coupling to a
density: the solvent's term of the Fock matrix (`solvation_workspace`, `solvation_fock!`), its
response to a change of the density (`solvation_response!`) and the gradient of
the solvation energy at a fixed density (`solvation_gradient!`), with its second derivatives
and the first derivatives of the Fock term (`SolvationDerivatives`, `solvation_hessian!`,
`solvation_fock_derivative!`); and the exposed areas of a union of
spheres with their first and second derivatives (`surface_areas`, `surface_area_gradient!`, `surface_area_hessian!`, with an `AreaWorkspace`).
Of the SMD model it holds the Coulomb radii (`smd_radii`, `smd_has_radius`), the atomic surface tensions (`smd_surface_tensions`) and the surface
term with its derivatives (`smd_surface_term`, `smd_surface_gradient!`, `smd_surface_hessian!`).
"""
module Solvation

using LinearAlgebra: BlasInt, dot
using LinearAlgebra.LAPACK: potrf!, potrs!, sytrf!, sytrs!
using StaticArrays: SMatrix, SVector
using StrictMode: @strict_function, @strict_policy
import ..Integrals: chunk!
using ..Integrals: ChunkWorkers, run_chunks!, boys, PotentialWorkspace, compute_integrals!, potential!, potential_fock!, field!,
    potential_gradient!, PotentialDerivativeWorkspace, potential_derivative!, potential_fock_derivative!, potential_hessian!
using PureTaylor: Taylor, variable, value, coefficient, compose, fast_exp
using ..DFT: lebedev_orders, lebedev_rule
using ..Errors: @msg
using ..Input: Solvent, WATER
using ..Basis: BasisSet
using ..System: Molecule, Atom, PointCharge
using ..Units: element, ANGSTROM_TO_BOHR, BOHR_TO_ANGSTROM, HARTREE_TO_KCAL

include("cavity.jl")
include("cpcm.jl")
include("fock.jl")
include("gradient.jl")
include("hessian.jl")
include("smd.jl")

export CavityOptions, Cavity, build_cavity
export CPCM, solve_charges!, solvation_workspace, solvation_fock!, solvation_response!, solvation_gradient!
export SolvationDerivatives, solvation_hessian!, solvation_fock_derivative!
export surface_areas, surface_area_gradient!, surface_area_hessian!, AreaWorkspace
export SMDSurface, smd_radii, smd_has_radius, smd_surface_tensions, smd_surface_term, smd_surface_gradient!, smd_surface_hessian!

# A policy checks concrete signatures at load; these are the instantiations of the generic `!`
# functions it checks.
@strict_function signatures = [(CPCM{Float64}, Vector{Float64}), (CPCM{Float32}, Vector{Float32})] solve_charges!
@strict_function signatures = [
    (Matrix{Float64}, CPCM{Float64}, BasisSet{Float64}, Matrix{Float64}, Molecule{Float64, Vector{Atom{Float64}}}, PotentialWorkspace{Float64}),
    (Matrix{Float32}, CPCM{Float32}, BasisSet{Float32}, Matrix{Float32}, Molecule{Float64, Vector{Atom{Float64}}}, PotentialWorkspace{Float32}),
] solvation_fock!
@strict_function signatures = [
    (Matrix{Float64}, CPCM{Float64}, BasisSet{Float64}, Matrix{Float64}, Molecule{Float64, Vector{Atom{Float64}}}, PotentialWorkspace{Float64}),
    (Matrix{Float32}, CPCM{Float32}, BasisSet{Float32}, Matrix{Float32}, Molecule{Float64, Vector{Atom{Float64}}}, PotentialWorkspace{Float32}),
] solvation_gradient!

@strict_function signatures = [(Matrix{Float64}, SMDSurface), (Matrix{Float32}, SMDSurface)] smd_surface_gradient!
@strict_function signatures = [(Matrix{Float64}, SMDSurface), (Matrix{Float32}, SMDSurface)] smd_surface_hessian!

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
