"""
    QuantumEngine.Gradients

Analytic nuclear gradients. It holds the result type `GradientResult`, whose `total` and
`components` are `3 × natom` matrices in Ha/bohr; the nuclear-repulsion gradient
`nuclear_repulsion_gradient!`; the energy-weighted density `energy_weighted_density!` of the
Pulay term; and the one-electron and Pulay gradients `one_electron_gradient!` and
`pulay_gradient!`. The accumulating kernels add into an `natom × 3` matrix, the layout of the
derivative kernels of `Integrals`.
"""
module Gradients

using StrictMode: @strict_policy
using LinearAlgebra: mul!
using PureTaylor: variable, coefficient
using ..Errors: @msg
using ..System: Molecule
using ..Basis: BasisSet
using ..Integrals: Integrals, OneElectronWorkspace, kinetic_gradient!, nuclear_attraction_gradient!, overlap_gradient!

include("result.jl")
include("nuclear.jl")
include("weighted.jl")
include("one_electron.jl")

export GradientResult, GRADIENT_COMPONENTS, nuclear_repulsion_gradient!, energy_weighted_density!,
    OneElectronGradientWorkspace, one_electron_gradient!, pulay_gradient!

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
