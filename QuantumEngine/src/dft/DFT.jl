"""
    QuantumEngine.DFT

Kohn–Sham density functional theory on molecular grids. It holds the functional registry: the
method words of the input with their PureXC functionals, `XCSpec`, built by `resolve_functional`
and listed by `available_functionals`, with the exact-exchange fraction `exx` and the PT2 fractions
`pt2` read from the functional; and the quadrature of the atomic grids: the Mura–Knowles radial rule
(`mura_knowles_radial`), the grid levels (`grid_level_spec`) and the Lebedev angular rules
(`lebedev_rule`), the double-exponential radial rule (`DE2Radial`), and the pruned atomic grids of
`PruningScheme` and `ShellPartition` (`DFT.nwchem_default`, `DFT.sg2_like` and `DFT.sg3_like` build grids but are
not exported: their energy errors exceed 1e-6 Eh on part of the reference set, `docs/src/dft.md`); and the molecular grid: the Becke partition (`becke_weights!`,
`becke_weight_gradient!` and its contraction `becke_weight_gradient_contract!`) and `build_grid`, which returns a `MolecularGrid` of spatial batches with
their shell lists; and the nuclear gradient of the exchange-correlation energy at a fixed density,
restricted and unrestricted (`XCGradientWorkspace`, `xc_gradient!`); and the exchange-correlation
kernel contracted with perturbed density matrices (`XCSecondWorkspace`, `xc_kernel_contract!`), the nuclear
derivative of the potential matrix (`xc_potential_derivative!`), its trace with a second density matrix
(`xc_potential_gradient!`) and the nuclear Hessian of the
exchange-correlation energy (`xc_hessian_fixed!`) at a fixed density; and the second derivatives in a homogeneous
field of the potential matrix (`xc_second_potential!`) and of the nuclear gradient (`xc_gradient_field!`), for
densities given to second order in the field (`XCFieldWorkspace`).
"""
module DFT

using StrictMode: @strict_policy
using PureXC: AbstractFunctional, XC, family, exx_fraction, pt2_fractions, xc_evaluate!, xc_outputs,
    lda_x, lda_c_vwn, pbe_x, pbe_c, b88_x, lyp_c, pbe, b3lyp, b2plyp, dsd_pbep86, mpw2plyp, tpss
using LinearAlgebra: BLAS, mul!
using PureTaylor: Taylor, variable, value, coefficient, fast_exp
import ..Integrals: chunk!, park!, unpark!
using ..Integrals: _FIELD_PAIRS, ChunkWorkers, DeviceTask, run_chunks!, _check_threads, _claim!, _release!, _run_claimed!
using ..Errors: @msg, FunctionalUnavailable, NumericalError
using ..System: Molecule, basis_element
using ..Basis: BasisSet, Shell, primitive_norm, ncart, cartesian_component
using ..Units: element, bragg_slater_radius, ANGSTROM_TO_BOHR

include("registry.jl")
include("pruning.jl")
include("radial.jl")
include("angular.jl")
include("becke.jl")
include("grid.jl")
include("aos.jl")
include("density.jl")
include("xc.jl")
include("device.jl")
include("xc_gradient.jl")
include("xc_second.jl")
include("xc_field.jl")

export XCSpec, exx, pt2, resolve_functional, available_functionals
export BRAGG_SLATER, mura_knowles_radial!, mura_knowles_radial, AtomicGridSpec, grid_level_spec,
    lebedev_rule, lebedev_orders, orbit_points!, orbit_points, PruningScheme, pruned_order
export DE2Radial, double_exponential_radial!, double_exponential_radial, ShellPartition
export BeckeWorkspace, becke_weights!, becke_weight_gradient!, becke_weight_gradient_contract!, MolecularGrid, shell_extents, build_grid
export AOBatch, evaluate_aos!, ao_values, ao_gradient, ao_hessian
export kinetic_energy_density!, density_fields!, density_hessian!, batch_rho, batch_sigma, batch_tau, batch_gradient
export XCWorkspace, xc_energy_potential!
export XCGradientWorkspace, xc_gradient!
export XCSecondWorkspace, xc_kernel_contract!, xc_potential_derivative!, xc_potential_gradient!, xc_hessian_fixed!
export XCFieldWorkspace, xc_second_potential!, xc_gradient_field!

# `density!` is public but not exported: `SCF` exports a function of that name.
public density!

# The shells that reach a block of points; `Analysis` screens its blocks with them.
public _shell_list!

# The memory of an `XCSecondWorkspace`, of the kernel it keeps per grid point and of an `XCFieldWorkspace`, checked against a limit before one is made.
public xc_second_bytes, _kernel_rows, xc_field_bytes

# `QuantumEngineGPUExt` adds the methods for a KernelAbstractions backend.
public xc_device, device_density, device_potential, device_batches

# `QuantumEngineGPUExt` evaluates the same functions on a device.
public AO_LMAX, _component_norm

# The command line sets it.
public ONE_BLAS_THREAD

# The registry's methods that have a functional, each as a `Val`: `SCF` derives its Kohn–Sham words
# from this tuple.
public AVAILABLE

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
