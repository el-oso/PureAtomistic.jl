"""
    QuantumEngine.Integrals

Molecular integrals over Cartesian Gaussian shells. It holds the Boys function `boys!` and `boys`,
evaluated from a table of `F_m(i/16)` by Taylor expansion below `BOYS_T_LARGE` and by upward
recurrence from `½√(π/t)` above it, for orders up to `BOYS_M_MAX`; the Hermite expansion
coefficients `hermite_E!` of a Gaussian product; the Hermite Coulomb table `hermite_R!`,
packed by `hermite_index`; the shell-pair data `ShellPairData` of a basis set, indexed by
`pair_index`; the one-electron matrices `overlap`, `kinetic`, `nuclear_attraction` and
`core_hamiltonian`, with their workspace forms on a `OneElectronWorkspace`; the property
matrices `dipole`, `angular_momentum` and `esp_matrix`; the McMurchie–Davidson
electron-repulsion integrals `eri_shell_quartet!` of an `MDEngine`, with their `IntegralThresholds`,
`ERIWorkspace` and Schwarz bounds `schwarz_bounds`; and the integral-direct Coulomb and
exchange matrices `jk!`, `coulomb!` and `exchange!` on a `JKWorkspace`, with the engine contract
of `AbstractIntegralEngine`; the in-core packed integral store `PackedERI`, with its `jk!`; and
density fitting: the metric `two_center` and the three-center integrals `three_center!` of an
auxiliary basis set (`three_center_block!` for the columns of a range of auxiliary shells), and the Coulomb and exchange matrices `ri_coulomb!` and `ri_exchange!` of an
`RIContext`, with the metric cutoffs `RI_J_METRIC_CUTOFF`, `RI_INVSQRT_CUTOFF` and `RI_RELATIVE_CUTOFF`; and the
molecular-orbital transforms `mo_eri_ovov`, `mo_eri_oovv` and `ri_mo_tensor`; and the first
derivatives: `overlap_gradient!`, `kinetic_gradient!` and `nuclear_attraction_gradient!` of the
one-electron matrices, the ERI gradient contracted with densities `eri_gradient_contract!` on an
`ERIGradientWorkspace`, and the density-fitting gradients `ri_three_center_gradient!` and
`ri_two_center_gradient!`; and the second derivatives of the one-electron matrices,
`overlap_hessian!`, `kinetic_hessian!` and `nuclear_attraction_hessian!` on a `HessianWorkspace`, by
PureTaylor numbers through the generic kernels, which, with `eri_shell_quartet!`, also accept a basis
set whose centers are Taylor numbers; and the second derivatives of the Hartree–Fock energy terms at
fixed densities: `eri_hessian_contract!` on an `ERIHessianWorkspace`, `ri_hessian_contract!` on an
`RIHessianWorkspace`, `one_electron_hessian_contract!` and `nuclear_repulsion_hessian!`; and the linear-response forms: the Coulomb and
exchange matrices of a stack of densities in one pass over the integrals, `jk_response!` on a
`JKResponseWorkspace`, and the density-fitted exchange of general densities `ri_exchange_density!`;
and the first-order perturbed matrices on a `PerturbedWorkspace`, by PureTaylor numbers:
`perturbed_one_electron!` (`S^x`, `h^x`), `fock_derivative!` (`G^x` at fixed densities, on an
engine or an `RIContext`) and `dipole_derivative!`; and the electrostatic potential
of a density at many points `potential!` on a `PotentialWorkspace`, with its adjoint `potential_fock!`, its
derivative along the points `field!` and along the basis functions `potential_gradient!`, and the first and second
derivatives for points that move with the atoms, on a `PotentialDerivativeWorkspace`.
A `JKWorkspace`, `OneElectronWorkspace`, `PackedJKWorkspace` or `RIContext` with `nworkers > 1` runs its calls on a pool of worker
tasks (`ChunkWorkers`) that it starts and `close` stops.
The submodule `Special` holds `erf` and `erfc`.
"""
module Integrals

using LinearAlgebra: BLAS, Symmetric, eigen, mul!
using StaticArrays: SVector
using StrictMode: @strict_function, @strict_policy
using TypeContracts: @contract, @verify, Self
using ..Basis: BasisSet, Shell, ncart, cartesian_component, primitive_norm, ao_range, shell_pairs
using ..Errors: @msg
using ..System: Atom, Molecule
using PureTaylor: Taylor, coefficient, value, variable

include("boys_table.jl")
include("boys.jl")
include("special.jl")
include("hermite.jl")
include("hermite_r.jl")
include("pairs.jl")
include("workers.jl")
include("device.jl")
include("one_electron.jl")
include("properties.jl")
include("eri.jl")
include("jk.jl")
include("packed.jl")
include("ri.jl")
include("mo.jl")
include("derivatives.jl")
include("second_derivatives.jl")
include("second_contract.jl")
include("jk_response.jl")
include("field_contract.jl")
include("perturbed.jl")
include("potential.jl")
include("potential_derivatives.jl")

export BOYS_T_LARGE, BOYS_M_MAX, boys!, boys
export hermite_E!, pair_index, ShellPairData
export hermite_index, hermite_R_length, hermite_R!
export OneElectronWorkspace, overlap, overlap!, kinetic, kinetic!, nuclear_attraction, nuclear_attraction!
export core_hamiltonian
export dipole, angular_momentum, esp_matrix
export AbstractIntegralEngine, IntegralThresholds, ERIWorkspace, MDEngine, eri_shell_quartet!, schwarz_bounds
export JKWorkspace, jk!, coulomb!, exchange!
export PackedERI, PackedJKWorkspace
export RI_J_METRIC_CUTOFF, RI_INVSQRT_CUTOFF, RI_RELATIVE_CUTOFF, AbstractRIContext, RIContext, two_center, three_center!, three_center_block!
export ri_coulomb!, ri_exchange!
export mo_eri_ovov, mo_eri_oovv, ri_mo_tensor
export overlap_gradient!, kinetic_gradient!, nuclear_attraction_gradient!, ERIGradientWorkspace, eri_gradient_contract!
export ThreeCenterGradientWorkspace, ri_three_center_gradient!, ri_two_center_gradient!
export HessianWorkspace, overlap_hessian!, kinetic_hessian!, nuclear_attraction_hessian!
export overlap_hessian, kinetic_hessian, nuclear_attraction_hessian
export ERIHessianWorkspace, eri_hessian_contract!, RIHessianWorkspace, ri_hessian_contract!
export one_electron_hessian_contract!, nuclear_repulsion_hessian!
export JKResponseWorkspace, jk_response!, ri_exchange_density!
export FieldGradientWorkspace, field_gradient_contract!
export PerturbedWorkspace, perturbed_one_electron!, dipole_derivative!, fock_derivative!
export PotentialWorkspace, compute_integrals!, potential!, potential_fock!, field!, potential_gradient!
export PotentialDerivativeWorkspace, potential_derivative!, potential_fock_derivative!, potential_hessian!
public Special
public ChunkWorkers, run_chunks!, chunk!, park!, unpark!
public DeviceTask, run_device!, device_work, ri_device, check_device

# What the extension's device for the fitted J and K takes from its context.
public _RI_COULOMB, _ri_orbitals, _ri_device_host, _coulomb_fit!, _unpack_column!

# The most workers of `ERIHessianWorkspace` and of the second derivatives of the electrostatic potential.
public _HESS_CHUNKS, _FIELD_PAIRS

# A policy checks concrete signatures at load; these are the instantiations of the generic `!`
# functions it checks.
@strict_function signatures = [(Vector{Float64}, Int, Float64), (Vector{Float32}, Int, Float32)] boys!
@strict_function signatures = [
    (Array{Float64, 3}, Int, Int, Float64, Float64, Float64),
    (Array{Float64, 3}, Int, Int, Float64, Float64, Float64, Float64),
    (Array{Float32, 3}, Int, Int, Float32, Float32, Float32),
    (Array{Float32, 3}, Int, Int, Float32, Float32, Float32, Float32),
] hermite_E!
@strict_function signatures = [
    (Vector{Float64}, Vector{Float64}, Int, Float64, SVector{3, Float64}),
    (Vector{Float64}, Vector{Float64}, Int, Float64, SVector{3, Float64}, typeof(boys!)),
    (Vector{Float32}, Vector{Float32}, Int, Float32, SVector{3, Float32}),
    (Vector{Float32}, Vector{Float32}, Int, Float32, SVector{3, Float32}, typeof(boys!)),
] hermite_R!
@strict_function signatures = [
    (Matrix{Float64}, BasisSet{Float64}, OneElectronWorkspace{Float64, typeof(boys!)}),
    (Matrix{Float32}, BasisSet{Float32}, OneElectronWorkspace{Float32, typeof(boys!)}),
] overlap!
@strict_function signatures = [
    (Matrix{Float64}, BasisSet{Float64}, OneElectronWorkspace{Float64, typeof(boys!)}),
    (Matrix{Float32}, BasisSet{Float32}, OneElectronWorkspace{Float32, typeof(boys!)}),
] kinetic!
@strict_function signatures = [
    (Matrix{Float64}, BasisSet{Float64}, Molecule{Float64, Vector{Atom{Float64}}}, OneElectronWorkspace{Float64, typeof(boys!)}),
    (Matrix{Float32}, BasisSet{Float32}, Molecule{Float64, Vector{Atom{Float64}}}, OneElectronWorkspace{Float32, typeof(boys!)}),
] nuclear_attraction!
@strict_function signatures = [
    (Array{Float64, 4}, ERIWorkspace{Float64}, MDEngine{Float64, typeof(boys!)}, Int, Int, Int, Int),
    (Array{Float32, 4}, ERIWorkspace{Float32}, MDEngine{Float32, typeof(boys!)}, Int, Int, Int, Int),
] eri_shell_quartet!
@strict_function signatures = [
    (Tuple{Matrix{Float64}}, Tuple{Matrix{Float64}}, JKWorkspace{Float64, MDEngine{Float64, typeof(boys!)}}, MDEngine{Float64, typeof(boys!)}, Tuple{Matrix{Float64}}),
    (NTuple{2, Matrix{Float64}}, NTuple{2, Matrix{Float64}}, JKWorkspace{Float64, MDEngine{Float64, typeof(boys!)}}, MDEngine{Float64, typeof(boys!)}, NTuple{2, Matrix{Float64}}),
    (Tuple{Matrix{Float32}}, Tuple{Matrix{Float32}}, JKWorkspace{Float32, MDEngine{Float32, typeof(boys!)}}, MDEngine{Float32, typeof(boys!)}, Tuple{Matrix{Float32}}),
    (NTuple{2, Matrix{Float32}}, NTuple{2, Matrix{Float32}}, JKWorkspace{Float32, MDEngine{Float32, typeof(boys!)}}, MDEngine{Float32, typeof(boys!)}, NTuple{2, Matrix{Float32}}),
    (Tuple{Matrix{Float64}}, Tuple{Matrix{Float64}}, PackedERI{Float64}, Tuple{Matrix{Float64}}),
    (NTuple{2, Matrix{Float64}}, NTuple{2, Matrix{Float64}}, PackedERI{Float64}, NTuple{2, Matrix{Float64}}),
    (Tuple{Matrix{Float32}}, Tuple{Matrix{Float32}}, PackedERI{Float32}, Tuple{Matrix{Float32}}),
    (NTuple{2, Matrix{Float32}}, NTuple{2, Matrix{Float32}}, PackedERI{Float32}, NTuple{2, Matrix{Float32}}),
    (Tuple{Matrix{Float64}}, Tuple{Matrix{Float64}}, PackedJKWorkspace{Float64}, Tuple{Matrix{Float64}}),
    (NTuple{2, Matrix{Float64}}, NTuple{2, Matrix{Float64}}, PackedJKWorkspace{Float64}, NTuple{2, Matrix{Float64}}),
    (Tuple{Matrix{Float32}}, Tuple{Matrix{Float32}}, PackedJKWorkspace{Float32}, Tuple{Matrix{Float32}}),
    (NTuple{2, Matrix{Float32}}, NTuple{2, Matrix{Float32}}, PackedJKWorkspace{Float32}, NTuple{2, Matrix{Float32}}),
] jk!
@strict_function signatures = [
    (Matrix{Float64}, JKWorkspace{Float64, MDEngine{Float64, typeof(boys!)}}, MDEngine{Float64, typeof(boys!)}, Matrix{Float64}),
    (Matrix{Float32}, JKWorkspace{Float32, MDEngine{Float32, typeof(boys!)}}, MDEngine{Float32, typeof(boys!)}, Matrix{Float32}),
] coulomb!
@strict_function signatures = [
    (Matrix{Float64}, JKWorkspace{Float64, MDEngine{Float64, typeof(boys!)}}, MDEngine{Float64, typeof(boys!)}, Matrix{Float64}),
    (Matrix{Float32}, JKWorkspace{Float32, MDEngine{Float32, typeof(boys!)}}, MDEngine{Float32, typeof(boys!)}, Matrix{Float32}),
] exchange!
@strict_function signatures = [
    (Matrix{Float64}, ERIWorkspace{Float64}, MDEngine{Float64, typeof(boys!)}, BasisSet{Float64}),
    (Matrix{Float32}, ERIWorkspace{Float32}, MDEngine{Float32, typeof(boys!)}, BasisSet{Float32}),
] three_center!
@strict_function signatures = [
    (Matrix{Float64}, ERIWorkspace{Float64}, MDEngine{Float64, typeof(boys!)}, BasisSet{Float64}, UnitRange{Int}),
    (Matrix{Float32}, ERIWorkspace{Float32}, MDEngine{Float32, typeof(boys!)}, BasisSet{Float32}, UnitRange{Int}),
] three_center_block!
@strict_function signatures = [
    (Matrix{Float64}, RIContext{Float64, MDEngine{Float64, typeof(boys!)}}, Matrix{Float64}),
    (Matrix{Float32}, RIContext{Float32, MDEngine{Float32, typeof(boys!)}}, Matrix{Float32}),
    (Matrix{Float64}, DeviceTask{Float64}, Matrix{Float64}),
    (Matrix{Float32}, DeviceTask{Float32}, Matrix{Float32}),
] ri_coulomb!
@strict_function signatures = [
    (Matrix{Float64}, RIContext{Float64, MDEngine{Float64, typeof(boys!)}}, Matrix{Float64}),
    (Matrix{Float32}, RIContext{Float32, MDEngine{Float32, typeof(boys!)}}, Matrix{Float32}),
    (Matrix{Float64}, DeviceTask{Float64}, Matrix{Float64}),
    (Matrix{Float32}, DeviceTask{Float32}, Matrix{Float32}),
] ri_exchange!

@strict_function signatures = [
    (NTuple{3, Matrix{Float64}}, BasisSet{Float64}, Int, OneElectronWorkspace{Float64, typeof(boys!)}),
    (NTuple{3, Matrix{Float32}}, BasisSet{Float32}, Int, OneElectronWorkspace{Float32, typeof(boys!)}),
] overlap_gradient!
@strict_function signatures = [
    (NTuple{3, Matrix{Float64}}, BasisSet{Float64}, Int, OneElectronWorkspace{Float64, typeof(boys!)}),
    (NTuple{3, Matrix{Float32}}, BasisSet{Float32}, Int, OneElectronWorkspace{Float32, typeof(boys!)}),
] kinetic_gradient!
@strict_function signatures = [
    (NTuple{3, Matrix{Float64}}, BasisSet{Float64}, Molecule{Float64, Vector{Atom{Float64}}}, Int, OneElectronWorkspace{Float64, typeof(boys!)}),
    (NTuple{3, Matrix{Float32}}, BasisSet{Float32}, Molecule{Float64, Vector{Atom{Float64}}}, Int, OneElectronWorkspace{Float32, typeof(boys!)}),
] nuclear_attraction_gradient!
# `eri_gradient_contract!` takes the required keyword `exx`, which a signature list cannot carry; the
# sweep of `test/strict/check.jl` judges its specializations compiled by the workload.
@strict_function signatures = [
    (Matrix{Float64}, RIContext{Float64, MDEngine{Float64, typeof(boys!)}}, Matrix{Float64}),
    (Matrix{Float32}, RIContext{Float32, MDEngine{Float32, typeof(boys!)}}, Matrix{Float32}),
    (Matrix{Float64}, ThreeCenterGradientWorkspace{Float64, MDEngine{Float64, typeof(boys!)}}, Matrix{Float64}),
    (Matrix{Float32}, ThreeCenterGradientWorkspace{Float32, MDEngine{Float32, typeof(boys!)}}, Matrix{Float32}),
] ri_three_center_gradient!
@strict_function signatures = [
    (Matrix{Float64}, RIContext{Float64, MDEngine{Float64, typeof(boys!)}}, Matrix{Float64}),
    (Matrix{Float32}, RIContext{Float32, MDEngine{Float32, typeof(boys!)}}, Matrix{Float32}),
] ri_two_center_gradient!
@strict_function signatures = [(NTuple{9, Matrix{Float64}}, BasisSet{Float64}, Int, Int, HessianWorkspace{Float64})] overlap_hessian!
@strict_function signatures = [(NTuple{9, Matrix{Float64}}, BasisSet{Float64}, Int, Int, HessianWorkspace{Float64})] kinetic_hessian!
@strict_function signatures = [
    (NTuple{9, Matrix{Float64}}, BasisSet{Float64}, Molecule{Float64, Vector{Atom{Float64}}}, Int, Int, HessianWorkspace{Float64}),
] nuclear_attraction_hessian!
# `eri_hessian_contract!` and `ri_hessian_contract!` take the required keyword `exx`; the sweep judges
# their specializations compiled by the workload.
@strict_function signatures = [
    (Matrix{Float64}, HessianWorkspace{Float64}, BasisSet{Float64}, Molecule{Float64, Vector{Atom{Float64}}}, Matrix{Float64}, Matrix{Float64}),
] one_electron_hessian_contract!
@strict_function signatures = [(Matrix{Float64}, Molecule{Float64, Vector{Atom{Float64}}})] nuclear_repulsion_hessian!
@strict_function signatures = [
    (Vector{Float64}, BasisSet{Float64}, Matrix{Float64}, Matrix{Float64}, PotentialWorkspace{Float64}),
    (Vector{Float32}, BasisSet{Float32}, Matrix{Float32}, Matrix{Float32}, PotentialWorkspace{Float32}),
] potential!
@strict_function signatures = [
    (Matrix{Float64}, BasisSet{Float64}, Vector{Float64}, Matrix{Float64}, PotentialWorkspace{Float64}),
    (Matrix{Float32}, BasisSet{Float32}, Vector{Float32}, Matrix{Float32}, PotentialWorkspace{Float32}),
] potential_fock!
@strict_function signatures = [
    (Matrix{Float64}, BasisSet{Float64}, Matrix{Float64}, Matrix{Float64}, PotentialWorkspace{Float64}),
    (Matrix{Float32}, BasisSet{Float32}, Matrix{Float32}, Matrix{Float32}, PotentialWorkspace{Float32}),
] field!
@strict_function signatures = [
    (Matrix{Float64}, BasisSet{Float64}, Matrix{Float64}, Vector{Float64}, Matrix{Float64}, PotentialWorkspace{Float64}),
    (Matrix{Float32}, BasisSet{Float32}, Matrix{Float32}, Vector{Float32}, Matrix{Float32}, PotentialWorkspace{Float32}),
] potential_gradient!
@strict_function signatures = [(DeviceTask{Float64}, Int), (DeviceTask{Float32}, Int)] run_device!

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
