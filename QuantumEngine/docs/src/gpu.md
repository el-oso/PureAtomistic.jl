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

The times below, unless a line names another device, are of an AMD Radeon AI PRO R9700 against the CPU of its host, an AMD Ryzen 9 5900X (12 cores). Whole runs of 2026-12-31, against the CPU with 4 workers and one thread of BLAS, which was faster there than 4 or 12,
in Float64 with PBE and 6-31G on the grid of level 1, in warm processes. The runs on the device had the 6 threads of BLAS
that Julia started with (records `gpu_card_scf_2026-12-31.json` and `gpu_card_scf_cpu12_2026-12-31.json`).

| run | iterations | CPU, 4 workers | CPU, 12 workers | device | speed-up over 4 workers | over 12 workers |
|---|---|---|---|---|---|---|
| benzene, `compute_mode hybrid`, exact J | 11 | 2.09 s | 1.08 s | 0.78 s | 2.7 | 1.39 |
| tetraglycine, `compute_mode gpu`, fitted J (PBE forms no K) | 22 | 20.1 s | 9.43 s | 5.82 s | 3.5 | 1.62 |

The times with 4 workers and on the device are medians of 3 rounds, those with 12 workers are one round. All runs start from the default guess, the atomic densities.

### Where the time goes

The parts of one run with PBE in 6-31G, a fitted J for both molecules, the grid of level 1 and 4 workers, on the same card and CPU, in Float64
(`bench/gpu_parts.jl`, record `gpu_parts_amdgpu_2026-12-25.json`). They were measured before the device stored the orbitals: the exchange-correlation term now takes 24 ms for benzene and
133 ms for tetraglycine on this card, and 134 and 584 ms on the CPU (record `gpu_card_blocks_2026-12-31.json`). The iterations stop once the energy changes by less than 1e-8 Ha, so there are fewer than in the runs above.

| part | benzene, CPU | benzene, device | tetraglycine, CPU | tetraglycine, device |
|---|---|---|---|---|
| setup, once | 0.48 s | 0.34 s | 4.28 s | 4.32 s |
| all iterations (8 and 16) | 1.28 s | 0.37 s | 13.2 s | 4.01 s |
| one iteration | 160 ms | 45 ms | 823 ms | 250 ms |
| exchange-correlation in it | 162 ms | 44 ms | 799 ms | 241 ms |
| of that, the density at the points | | 23 ms | | 125 ms |
| of that, the potential matrix | | 16 ms | | 99 ms |
| J | 0.40 ms | 0.33 ms | 15 ms | 2.7 ms |
| diagonalization | 0.3 ms | 0.3 ms | 3.9 ms | 4.0 ms |

- **The setup stays on the CPU.** It is half of the run of tetraglycine on the device, and nearly all of it is the fit of J: the metric
  with its eigenvectors, and the three-center integrals. A faster card does not shorten it. In the table one worker formed the metric and half of the workers the
  integrals (`bench/setup_parts.jl`, record `setup_parts_2026-12-25.json`). Now all workers form both: on six cores of an AMD Ryzen 5 7640U the setup of
  tetraglycine takes 2.2 s with 4 workers and 1.9 s with 6; with the division of the table it takes 4.0 and 3.2 s (record `setup_workers_2026-12-26.json`).
- **The functional stays on the CPU**: PBE with its potential takes 2.3 ms at the 260,398 points of benzene and 5.8 ms at the 662,260 of tetraglycine on four threads of the
  Ryzen 9 5900X, a small part of the iterations of this table. On the NVIDIA card below, the copies of the points, the functional and the rest of the work on the host are
  a third of an evaluation for benzene and 17 % for tetraglycine.
- **The card is slow in Float64**, in which all of this runs: it reaches 4.0e11 multiply-adds per second there and 1.23e13 in Float32.

A card helps, then, for molecules of about the size of benzene and larger, with a functional, in runs of many iterations. Against 12 free cores the Radeon AI PRO R9700 gains 1.4 and 1.6 in the runs above.
Of the potential alone, the NVIDIA GeForce RTX 4070 is 3.3 times faster for benzene and 3.1 for tetraglycine than 4 of the 6 cores of its
host, an AMD Ryzen 5 7640U; it has not been compared with a CPU of more cores, and whole runs have not been timed on it.

The iterations are the same on both sides, and the energies differ by less than 2e-11 Ha. Beside 4 workers, BLAS with Julia's own number of threads slows the run on the CPU: set
`LinearAlgebra.BLAS.set_num_threads(1)` there. Of the exchange-correlation potential alone, benzene gains a factor of 5.5 and
tetraglycine 4.4. Before the device stored the orbitals C32H66 (420 functions) gained 2.3, and water nothing; these two have not been timed since.

More CPU threads narrow the gap:
the density of water on a grid, 1.35 times faster than with 4 threads, is slower on the device (0.83).

A short run does not gain from a device, because the first run of a Julia process compiles the kernels. Water with PBE in 6-31G on an NVIDIA GeForce RTX 4070 took 9.7 to
10.1 s in a fresh process, nearly all of it compilation, and 330 MiB more memory than on the CPU, where it took 0.23 s; the second run of the process took 0.4 s. A run
without a device compiles nothing for one.

### The parts of the potential on two cards

One evaluation of the exchange-correlation potential on an NVIDIA GeForce RTX 4070 at 2790 MHz, 2026-12-26, and on the Radeon AI PRO R9700, 2026-12-31: PBE, 6-31G, closed shell, the grid of level 1, Float64, all orbitals
stored, 4 workers. Medians of 11 calls in one warm process (`bench/gpu_xc_split.jl`), in ms; each part is waited for.

| part | RTX 4070, benzene | RTX 4070, tetraglycine | R9700, benzene | R9700, tetraglycine |
|---|---|---|---|---|
| orbitals, once per run | 6.4 | 28.7 | 5.8 | 22.4 |
| gathering of P | 0.4 | 0.9 | 0.5 | 1.3 |
| P Φ | 10.7 | 74.0 | 6.6 | 45.8 |
| density at the points | 2.5 | 11.1 | 2.4 | 13.1 |
| densities to the host | 2.8 | 7.0 | 0.8 | 1.9 |
| functional, on the host | 4.1 | 10.6 | 5.5 | 14.1 |
| coefficients to the card | 2.8 | 7.0 | 0.8 | 1.9 |
| B | 0.7 | 2.5 | 1.2 | 3.9 |
| product Φ Bᵀ | 8.2 | 60.0 | 5.9 | 43.0 |
| scatter into V | 0.4 | 0.9 | 0.5 | 1.3 |
| P to the card and V to the host | 0.04 | 0.2 | 0.05 | 0.1 |
| **whole evaluation** | **33.2** | **178.8** | **26.0** | **135.4** |

The two matrix products are three quarters of the evaluation of tetraglycine on the NVIDIA card and two thirds on the AMD card. The product Φ Bᵀ takes 1.15e10 multiply-adds there, which at the 2.1e11 per second measured on this card in Float64
need 55 ms. On the Radeon AI PRO R9700 they would need 29 ms at its 4.0e11 per second, and the product takes 43 ms.

The orbitals are evaluated once per run and are not in the sum. The block size of 2048 points was chosen on this card, where 4096 points take 192 ms for tetraglycine and the same time for benzene (record `gpu_gate_cuda_blocks_2026-12-26.json`). On the
Radeon AI PRO R9700, 1024, 2048, 4096 and 8192 points take 38.2, 24.5, 22.0 and 21.2 ms for benzene and 156, 133, 132 and 157 ms for tetraglycine (record `gpu_card_blocks_2026-12-31.json`).

## An Apple GPU

The GPU of an Apple M6 against four threads of the CPU of the same chip, both in Float32, which is all that Metal has; medians of 21 calls in one warm process. The potential
is PBE in 6-31G on the grid of level 1. Whole runs were not timed there, and the fitted J and K are missing because the metric of `def2-universal-jkfit` needs Float64.

| part | molecule | CPU | device | speed-up |
|---|---|---|---|---|
| exchange-correlation potential | water | 3.58 ms | 3.12 ms | 1.15 |
| exchange-correlation potential | benzene | 59.3 ms | 18.6 ms | 3.19 |
| exchange-correlation potential | tetraglycine | 292 ms | 108 ms | 2.70 |
| density on 107,880 points | benzene, STO-3G | 7.83 ms | 4.10 ms | 1.91 |
| density on 3,462,886 points | tetraglycine, 6-31G | 498 ms | 178 ms | 2.80 |

The potential is of 2026-12-26 with the blocks of 2048 points that every backend uses (record `gpu_gate_metal_blocks_2026-12-26.json`). With 4096 points it takes 2.40 ms for water, 16.4 ms for
benzene and 112 ms for tetraglycine there: the larger blocks are faster for the small molecules on this GPU, the smaller ones for tetraglycine. The densities are of 2026-12-24.

## The fitted J and K

The device holds the three-center tensor with every pair of functions, `nao² · naux` numbers, and for the exchange of `nocc`
orbitals `2 nocc · nao · naux + naux²` more, besides a few matrices of the size of J. `device_memory_limit_bytes` (2 GiB unless given)
bounds all of it, and the error names the bytes
needed. The fitting context must be in core. The metric of the Coulomb fit is applied on the host. Exact matrices, the gradients
and the response stay on the CPU.

On the Radeon AI PRO R9700, in Float64 with 6-31G and `def2-universal-jkfit`, K takes 3.7 ms for benzene and 136 ms for
tetraglycine, 4.5 and 4.3 times faster than four threads of the Ryzen 9 5900X. J takes 2.3 ms for tetraglycine, 6.4 times faster. For benzene the device
is slower: J takes 0.34 ms against 0.20 ms on four CPU threads, a loss of 0.14 ms per build that a whole SCF does not show.

KernelAbstractions is a weak dependency. An installation of QuantumEngine without it holds no binary package
([Dependencies](@ref)), and nothing below concerns it.

## The exchange-correlation potential

The device evaluates the orbitals at the points of the grid, the densities, and the potential matrix from the coefficients of each
point. The functional is evaluated on the host by the workers of the `XCWorkspace`, between the two passes. A batch of points
in which the device finds a negative density is evaluated again on the host, which tells rounding from an error. The device holds
two matrices of `nao²` numbers, 23 numbers per grid point, and the buffers of one block of 2048 points; the error names these bytes when
`device_memory_limit_bytes` is below them.

What the limit leaves free holds the orbitals and their gradient, 4 numbers per function and point of a block, which do not change during a run: they are
evaluated once, for as many blocks as fit. The orbitals of the other blocks are evaluated twice in every iteration, once for each pass over the grid. In 6-31G on the grid of
level 1, in Float64, all orbitals take 0.53 GB for benzene and 2.7 GB for tetraglycine, so the default limit of 2 GiB holds all of the first and about
three quarters of the second. A higher limit is faster: 175 ms against 190 ms per evaluation for tetraglycine on an NVIDIA GeForce RTX 4070.

## The density on grids

`evaluate_density(scf, bs, points; backend)` gives the fields of the CPU up to rounding. The points go to the device in passes of at
most 262,144, so the memory of the device does not grow with the grid: a pass holds 3 numbers per point and the fields asked for, up to 11 per
point and density, besides the buffers of one block of 4096 points and the density matrices. `device_memory_limit_bytes` bounds
the sum. A block of 256 points in which the device finds a negative density or a value that is not finite is evaluated again on
the host, which tells rounding from an error. The search for critical points, which evaluates a gradient on the grid of its own, and
`DensityAt` stay on the CPU.

On the Radeon AI PRO R9700, in Float64, the density of benzene in STO-3G on 107,880 points takes 6.7 ms and that of
tetraglycine in 6-31G on 3,462,886 points 302 ms, 2.5 and 3.2 times faster than four threads of the Ryzen 9 5900X.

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
