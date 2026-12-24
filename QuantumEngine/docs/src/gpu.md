# Graphics processors

`QuantumEngineGPUExt` is a package extension that Julia loads together with KernelAbstractions. On a KernelAbstractions
backend such as `ROCBackend()` it forms

- the density-fitted Coulomb and exchange matrices: `fock_builder(HartreeFock(RIJK(aux)), …; backend)`, or
  [`Integrals.ri_device`](@ref QuantumEngine.Integrals.ri_device) for a fitting context;
- the exchange-correlation potential: [`DFT.XCWorkspace`](@ref QuantumEngine.DFT.XCWorkspace) with `backend`;
- the density with its derivatives and the kinetic-energy density on a grid or at given points:
  [`Analysis.evaluate_density`](@ref QuantumEngine.Analysis.evaluate_density) with `backend`, which `Analysis.analysis_from_input` hands
  on for the density of its reports and of its cube file.

## A run on a device

[`SCF.OnDevice`](@ref QuantumEngine.SCF.OnDevice) puts a method on a device. Load the package of the GPU, build the method as for the CPU, and wrap it:

```
using QuantumEngine, AMDGPU
using QuantumEngine.SCF, QuantumEngine.DFT
mol = molecule(parse_input("benzene.inp").input)
bs, aux = build_basis(mol, "6-31g"), build_basis(mol, "def2-universal-jkfit")
method = KohnSham(resolve_functional(Val(:b3lyp), Float64), RIJK(aux))
run_scf(RestrictedReference(), mol, bs, OnDevice(method, ROCBackend()); options = SCFOptions(nworkers = 4))
```

| GPU | package | backend | precision |
|---|---|---|---|
| AMD | AMDGPU | `ROCBackend()` | Float64, Float32 |
| NVIDIA | CUDA | `CUDABackend()` | Float64, Float32 |
| Apple | Metal | `MetalBackend()` | Float32 |

An input file asks for a device with `compute_mode`, and the caller gives the backend: `scf_from_input(f, inp, mol, bs, logger; backend = ROCBackend())`. A
mode without a backend, and a backend with `compute_mode cpu`, are errors: no run falls back to the CPU without a message.

| part of the run | `compute_mode hybrid`, `offload_jk = false` | `compute_mode gpu`, `OnDevice(method, backend)` |
|---|---|---|
| exchange-correlation potential | device | device |
| the functional itself | CPU | CPU |
| density-fitted J and K | CPU | device |
| exact J and K | CPU | CPU |
| integrals, guess, diagonalization, correlation energy, gradient, response | CPU | CPU |

The log names the parts on the device and those on the CPU (`scf: on the device: exchange-correlation, J; on the CPU: K`), and at the end the number of grid
batches that the CPU evaluated again. Hartree-Fock without density fitting has nothing for a device and is refused. The other runs of an input
file, such as gradients, optimizations and frequencies, refuse `gpu` and `hybrid`; so do the command line, which loads no GPU package, the
stability analysis, the Newton iteration and an `Evaluator` for the decorator. A gradient after a run on a device is computed on the CPU, from the same builder.

Julia needs `nworkers` threads and one more for each of the two devices: `-t 6` for 4 workers with a functional and a fitted J or K.

On the AMD GPU that the speed gate uses, against the CPU of the same host with 4 workers and one thread of BLAS, which was faster there than 4 or 12,
in Float64 with PBE and 6-31G on the grid of level 1, medians of 7 whole runs in warm processes. The runs on the device had the 6 threads of BLAS that Julia started with; with
one they take 0.99 and 22.3 s.

| run | iterations | CPU | device | speed-up |
|---|---|---|---|---|
| benzene, `compute_mode hybrid`, exact J, from `GWHGuess()` | 14 | 2.63 s | 0.97 s | 2.7 |
| tetraglycine, `compute_mode gpu`, fitted J (PBE forms no K), from `GWHGuess()` | 71 | 63.3 s | 21.6 s | 2.9 |

The iterations are the same on both sides, and the energies differ by less than 1e-11 Ha. Beside 4 workers, BLAS with Julia's own number of threads slows the run on the CPU: set
`LinearAlgebra.BLAS.set_num_threads(1)` there. Of the exchange-correlation potential alone, benzene gains a factor of 3.0, tetraglycine 2.5 and C32H66 (420 functions) 2.3; for water the device is not faster.

More CPU threads narrow the gap. Against the best of 4, 8 and 12 threads on the 12 cores of that host, the two runs gain 1.2 and 1.3, the potential gains 1.4 for benzene, 1.2 for tetraglycine and 1.08 for C32H66, and
the density of water on a grid, 1.35 times faster than with 4 threads, is slower on the device (0.83).

A short run does not gain from a device, because the first run of a Julia process compiles the kernels. Water with PBE in 6-31G on an NVIDIA GPU took 9.7 to
10.1 s in a fresh process, nearly all of it compilation, and 330 MiB more memory than on the CPU, where it took 0.23 s; the second run of the process took 0.4 s. A run
without a device compiles nothing for one.

## The fitted J and K

The device holds the three-center tensor with every pair of functions, `nao² · naux` numbers, and for the exchange of `nocc`
orbitals `2 nocc · nao · naux + naux²` more, besides a few matrices of the size of J. `device_memory_limit_bytes` (2 GiB unless given)
bounds all of it, and the error names the bytes
needed. The fitting context must be in core. The metric of the Coulomb fit is applied on the host. Exact matrices, the gradients
and the response stay on the CPU.

On the AMD GPU that the speed gate uses, in Float64 with 6-31G and `def2-universal-jkfit`, K takes 3.7 ms for benzene and 136 ms for
tetraglycine, 4.5 and 4.3 times faster than four CPU threads. J takes 2.3 ms for tetraglycine, 6.4 times faster. For benzene the device
is slower: J takes 0.34 ms against 0.20 ms on four CPU threads, a loss of 0.14 ms per build that a whole SCF does not show.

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

On the AMD GPU that the speed gate uses, in Float64, the density of benzene in STO-3G on 107,880 points takes 6.7 ms and that of
tetraglycine in 6-31G on 3,462,886 points 302 ms, 2.5 and 3.2 times faster than four CPU threads.

The evaluation runs in a task of the thread pool of the caller, which waits, so it needs no thread of its own.

## Device memory

`device_memory_limit_bytes` holds for each device by itself: a run with a functional and a fitted J or K may take twice its value. The errors name the bytes
that one device needs.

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
QuantumEngine.DFT.device_batches
```
