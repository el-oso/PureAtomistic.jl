# Graphics processors

`QuantumEngineGPUExt` is a package extension that Julia loads together with KernelAbstractions. On a KernelAbstractions
backend such as `ROCBackend()` it forms

- the density-fitted Coulomb and exchange matrices: `fock_builder(HartreeFock(RIJK(aux)), …; backend)`, or
  [`Integrals.ri_device`](@ref QuantumEngine.Integrals.ri_device) for a fitting context;
- the exchange-correlation potential: [`DFT.XCWorkspace`](@ref QuantumEngine.DFT.XCWorkspace) with `backend`;
- the density with its derivatives and the kinetic-energy density on a grid or at given points:
  [`Analysis.evaluate_density`](@ref QuantumEngine.Analysis.evaluate_density) with `backend`, which `Analysis.analysis_from_input` hands
  on for the density of its reports and of its cube file.

## The fitted J and K

The device holds the three-center tensor with every pair of functions, `nao² · naux` numbers, and for the exchange of `nocc`
orbitals `2 nocc · nao · naux + naux²` more, besides a few matrices of the size of J. `device_memory_limit_bytes` (2 GiB unless given)
bounds all of it, and the error names the bytes
needed. The fitting context must be in core. The metric of the Coulomb fit is applied on the host. Exact matrices, the gradients
and the response stay on the CPU.

On the AMD GPU that the speed gate uses, in Float64 with 6-31G and `def2-universal-jkfit`, K takes 3.3 ms for benzene and 136 ms for
tetraglycine, 4.7 and 4.2 times faster than four CPU threads. J takes 2.2 ms for tetraglycine, 6.2 times faster. For benzene the device
is slower: J takes 0.32 ms against 0.19 ms on four CPU threads, a ratio of 0.58 and a loss of 0.14 ms per build.

KernelAbstractions is a weak dependency. An installation of QuantumEngine without it holds no binary package
([Dependencies](@ref)), and nothing below concerns it.

## The exchange-correlation potential

The device evaluates the orbitals at the points of the grid, the densities, and the potential matrix from the coefficients of each
point. The functional is evaluated on the host by the workers of the `XCWorkspace`, between the two passes. A batch of points
in which the device finds a negative density is evaluated again on the host, which tells rounding from an error. The device holds
two matrices of `nao²` numbers, 23 numbers per grid point, and the buffers of one block of 4096 points;
`device_memory_limit_bytes` bounds the sum.

## The density on grids

`evaluate_density(scf, bs, points; backend)` gives the fields of the CPU up to rounding. The points go to the device in passes of at
most 262,144, so the memory of the device does not grow with the grid: a pass holds 3 numbers per point and the fields asked for, up to 11 per
point and density, besides the buffers of one block of 4096 points and the density matrices. `device_memory_limit_bytes` bounds
the sum. A block of 256 points in which the device finds a negative density or a value that is not finite is evaluated again on
the host, which tells rounding from an error. The search for critical points, which evaluates a gradient on the grid of its own, and
`DensityAt` stay on the CPU.

On the AMD GPU that the speed gate uses, in Float64, the density of benzene in STO-3G on 107,880 points takes 6.3 ms and that of
tetraglycine in 6-31G on 3,462,886 points 288 ms, 2.7 and 3.3 times faster than four CPU threads.

The evaluation runs in a task of the thread pool of the caller, which waits, so it needs no thread of its own.

## The device task

A device is reached only from a task of its own ([`Integrals.DeviceTask`](@ref QuantumEngine.Integrals.DeviceTask)), so start
Julia with one thread more than the calculation uses for each device: the fitted J and K take one, the exchange-correlation term another. Launching a kernel may allocate on the host; those bytes are spent
in that task, and the calling function allocates none.

## Precision

The device works in the element type of the basis set. A backend without Float64 (Metal) refuses a `Float64`
basis set: build it with `build_basis(mol, name, Float32)`.

## macOS

The CPU backend of KernelAbstractions 0.10 hangs on Apple M-series chips while hwloc reads the processor's
topology, and the package already runs a kernel on that backend when it is precompiled. Export
`HWLOC_COMPONENTS=-darwin` before installing, precompiling or loading any environment that holds
KernelAbstractions. Linux needs nothing.

## Tests

The items tagged `:gpu` live in `test/gpu/` and run on the backend that `QUANTUMENGINE_GPU_BACKEND` names (`CPU`,
`Metal`, `CUDA` or `AMDGPU`), in the environment of that name:

```
export QUANTUMENGINE_GPU_BACKEND=CPU
julia --project=QuantumEngine/test/gpu/cpu -e 'using Pkg; Pkg.instantiate()'
julia --project=QuantumEngine/test/gpu/cpu QuantumEngine/test/gpu/runtests.jl
```

Each push runs the items of `test/gpu/enabled.toml` on the CPU backend of KernelAbstractions.

The functions that touch a device stand in the submodule `Launch` of the extension, which StrictMode checks for
type stability of their own bodies and not for boxing. It does not check the code that KernelAbstractions generates for a device, since that code calls functions that exist
only for the device compiler.

```@docs
QuantumEngine.DFT.xc_device
QuantumEngine.DFT.device_density
QuantumEngine.DFT.device_potential
QuantumEngine.Analysis.density_on_device
```
