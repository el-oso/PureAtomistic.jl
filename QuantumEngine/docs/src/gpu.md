# Graphics processors

`QuantumEngineGPUExt` is a package extension that Julia loads together with KernelAbstractions. It
forms the density-fitted Coulomb and exchange matrices on a GPU: `fock_builder(HartreeFock(RIJK(aux)), …; backend)` with a
KernelAbstractions backend such as `ROCBackend()`, or [`Integrals.ri_device`](@ref QuantumEngine.Integrals.ri_device) for a
fitting context. The exchange-correlation term and the density on point grids are not built: `xc_device` checks the
precision of the basis set and then throws `NotImplemented`.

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

## The device task

A device is reached only from a task of its own ([`Integrals.DeviceTask`](@ref QuantumEngine.Integrals.DeviceTask)), so start
Julia with one thread more than the calculation uses. Launching a kernel may allocate on the host; those bytes are spent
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
```
