"""
    QuantumEngine.Gradients

Analytic nuclear gradients. It holds the result type `GradientResult`, whose `total` and
`components` are `3 × natom` matrices in Ha/bohr; the nuclear-repulsion gradient
`nuclear_repulsion_gradient!`; and the energy-weighted density `energy_weighted_density!` of the
Pulay term. The accumulating kernels add into an `natom × 3` matrix, the layout of the
derivative kernels of `Integrals`.
"""
module Gradients

using StrictMode: @strict_policy
using LinearAlgebra: mul!
using PureTaylor: variable, coefficient
using ..Errors: @msg
using ..System: Molecule

include("result.jl")
include("nuclear.jl")
include("weighted.jl")

export GradientResult, GRADIENT_COMPONENTS, nuclear_repulsion_gradient!, energy_weighted_density!

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
