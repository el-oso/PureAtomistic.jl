# Graphics processors

`QuantumEngineGPUExt` is a package extension that Julia loads together with KernelAbstractions. It is meant to
run the exchange-correlation term, the density-fitted Coulomb and exchange matrices and the density on point
grids on a GPU. None of these is built: the extension checks the precision of the basis set and then throws
`NotImplemented`.

KernelAbstractions is a weak dependency. An installation of QuantumEngine without it holds no binary package
([Dependencies](@ref)), and nothing below concerns it.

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

StrictMode does not check the code that KernelAbstractions generates for a device, since that code calls functions that exist
only for the device compiler.

```@docs
QuantumEngine.DFT.xc_device
```
