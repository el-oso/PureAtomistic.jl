# Graphics processors

`PureXCGPUExt` is a package extension that Julia loads together with KernelAbstractions. It evaluates a functional at every point of
arrays that lie in the memory of a graphics processor:

```julia
using PureXC, CUDA
device = xc_device(CUDABackend())
f, k = pbe_x(Float64), Val(1)
ρ, σ = CUDA.rand(Float64, 1_000_000), CUDA.rand(Float64, 1_000_000)
out = map(CuArray, xc_outputs(f, k, Array(ρ), Array(σ)))
xc_evaluate!(device, out, f, k, ρ, σ)
```

| processor | package | backend | number types |
|---|---|---|---|
| NVIDIA | CUDA | `CUDABackend()` | Float64, Float32 |
| Apple | Metal | `MetalBackend()` | Float32 |
| AMD | AMDGPU | `ROCBackend()` | Float64, Float32 |

## When it pays

Compare with the CPU threads you would use otherwise. The figures here are for order 1 against four of them.

- **Data that is already on the device.** With the copies of the inputs to the device and of the outputs back, `pbe_x` is slower than four CPU threads
  on both cards below. On the AMD card `pbe_c` and `scan_x` stay ahead, by a factor of 1.1 to 1.6 in both precisions; on the NVIDIA card, whose
  connection copies more slowly, all are slower. So keep the arrays on the card between two calls, and copy only what the host needs.
- **Float32.** The AMD card is 7 to 26 times faster than four threads in Float32 and 2.1 to 4.5 times in Float64, the NVIDIA card 1.0 to 1.6 times in
  Float64. A multiply-add in Float64 is 31 times slower than in Float32 on the AMD card and 70 times on the NVIDIA card. At order 2 many functionals are evaluated in Float64 for Float32
  inputs too ([Evaluation](evaluation.md)): there `pbe_c` and `scan_x` gain a factor of 3 to 5 on the AMD card.
- **Many points.** At 100,000 points instead of 1,000,000 the AMD card gains 1.1 to 2.9 in Float64 and 1.0 to 5.2 in Float32. A call takes some tens of
  microseconds whatever its size (56 µs of it on the AMD card to read back one number), and the first call for each functional, order and spin case
  compiles for 0.1 to 10 s.

The loops for the CPU are unchanged, and an installation without KernelAbstractions holds none of this.

## What runs

| functional | in Float64 | on a device without Float64 |
|---|---|---|
| hand-written LDA, GGA and meta-GGA, and their sums | yes | at the orders that PureXC evaluates in Float32 ([Evaluation](evaluation.md)); not `mpw91_x`, `tpss_c` and the sums with them |
| generated, with an energy | yes | only as `math_functional(name, Float32, Float32)`; not the forms of `ksdt_xc`, `wpbeh_x` and `prhg07_2d_x`, which take a step in Float64 |
| generated potentials without an energy, such as `lb_x` and `tb09_x` | yes, with [`xc_potential!`](@ref) | only with Float32 parameters; not `prhg07_prp10_2d_x` |
| nonlocal correlation (VV10, vdW-DF) and exact exchange | no | no |

What does not run is refused with an error; nothing falls back to the CPU silently. With Float32 parameters `soft_1d_x`, `exponential_1d_x` and `fd_lb94_x` run on no
device, because their integrals have a form for a device in Float64 only; with Float64 parameters, the default, they need a device with Float64. Every functional of the table compiles for a device. The values were compared for the
functionals named below, at orders 0 to 2. Higher orders are not tested on a device.

### Generated functionals in Float32

A generated functional is evaluated in Float64 for Float32 inputs too, which costs the time of Float64 on a card. `math_functional(name, Float32, Float32)` evaluates
in Float32. On the NVIDIA card below, restricted at order 1 and 1,000,000 points, that is 20 times faster for `rpbe_x` (23 µs against 453) and 33 times for `r2scan_x` (50 µs against 1641).
The errors against 256 bits, in units of `eps(Float32)` = 1.2e-7 of the value, restricted, at densities from 1e-8 to 1e3, reduced gradients from 0 to 100 and α from 0 to 50
(in Float64 the largest is 0.5):

| output | `rpbe_x`: median | 99 % below | largest | `r2scan_x`: median | 99 % below | largest |
|---|---|---|---|---|---|---|
| `e` | 0.5 | 2 | 2 | 0.8 | 28 | 60 |
| `vrho` | 0.6 | 2 | 3 | 1.2 | 660 | 4300 |
| `vsigma` | 2.2 | lost | lost | 5.5 | 470 | 1100 |
| `vtau` | | | | 3.8 | 470 | 1100 |
| `v2rho2` | 1.4 | 16 | 25 | 2.9 | 1400 | 3600 |
| other second derivatives | 2.5 to 3.4 | lost | lost | 5.6 to 16 | 1400 to 16000 | 3600 to 41000 |

"Lost" is a zero in place of a value that is not zero. In `rpbe_x` this happens at reduced gradients from 18 to 24, at every density, where the exponential of the formula leaves the
range of Float32. In `r2scan_x` no value is lost.

At lower densities the powers of the density leave the range of Float32 as well. `vrho` of both functionals is not finite where a spin density is below about 5e-11, which restricted is a density of 1e-10.
In `rpbe_x`, restricted, the energy and `vsigma` are off by up to 7e-6 at a density of 1e-13, by 0.2 % at 1e-14 and by 80 % or more at 3e-15; polarized, the smaller spin density decides. The density threshold
cuts off only part of these points: it is 1e-15 in `rpbe_x` and 1e-11 in `r2scan_x`.

**Below a spin density of about 1e-10 the potential can be `NaN` or `Inf`. The tail of every molecule has such points, so a molecule needs the default, `math_functional(name, Float32)`, which evaluates in Float64.**

So the Float32 form fits energies, and the first derivatives of a GGA where every spin density is above 1e-10.
It does not fit second derivatives, nor the potential of a meta-GGA where a relative error of 1e-3 matters.

## Values

On the NVIDIA and the AMD card the outputs in Float64 are equal to those of the CPU to the last bit. This was measured at order 2 at every point of the oracle grid of
22 functionals, one or more of each class, restricted and polarized, 94 million numbers: `lda_c_pw`, `hl_c`, `pw_erf_c`, `csc_1d_c`,
`prm_2d_c`, `pbe_x`, `pbe_c`, `lyp_c`, `b86_x`, `ft97_c`, `lc94_k`, `b3lyp`, `ityh_x`, `hse06_xc`, `scan_x`, `scan_c`, `tpss_c`, `m06l_c`, `r2scan_c`,
`mbeef_x`, `br89_x` and `scanl_x`.

`pbe_x` has two forms, chosen at each point by its σ (see [Evaluation](evaluation.md)), and a device chooses by the same rule. On the NVIDIA card
`pbe_x` and `pbe` were compared with the CPU at orders 0 to 3 at 102,400 points, of which up to one in eight has σ near or above the border 2^64: all 21 million numbers are equal.

On the Apple processor the outputs of `pbe_x` in Float32 are equal to those of the CPU to the last bit at orders 0 to 2 at 100,000 points, and so are the values of the tests, which cover
five functionals at a few points. All tests pass on the three processors.

A formula that calls `exp`, `log`, `sin` or a similar function takes the one of the device. These can differ from those of Julia in the last bit; the tests allow
a relative difference of 2e-12 there.

Equal values need a compiler that does not fuse a product and a sum into one operation. AMDGPU and Metal needed no option for it. CUDA fuses them unless told not to; `PureXCCUDAExt`, which Julia loads
with CUDA, tells it not to for the kernels of PureXC. That costs up to 10 % of the time of most functionals and 32 % at worst. With fused operations a difference of two equal terms is no longer zero,
and `v2rho2` of `hl_c` was off by 8e-5 of its value where one spin density was near the threshold.

## Invalid points

A device cannot throw the errors of the CPU. A kernel evaluates no point that is not valid, such as a negative density, and sets one number in the memory
of the device instead, which every call reads back. If it is set, the host copies the inputs and throws the error of the CPU at the first invalid point.
No functional of the table throws at a valid point.

A call allocates no arrays. One device serves one call at a time: give each task its own [`xc_device`](@ref).

## Times

Order 1 (energy and potential) at 1,000,000 points of the oracle grid, medians, in nanoseconds per point. "With copies" is the device with the copies
of the inputs to it and of the outputs back. The speed-up is the time of four CPU threads divided by that of the device without copies.
A time runs on the clock of the host from the launch to the end of the wait. The events of the card itself (`CUDA.@elapsed`), which leave out launch and wait,
give 3 to 5 % less in Float64 and 3 to 5 µs less in Float32 for `pbe_x` on the NVIDIA card.

**NVIDIA GeForce RTX 4070** (driver 580.159.03) beside an AMD Ryzen 5 7640U, connected by USB4 (40 Gbit/s, reported as PCIe 4.0 with 4 lanes), Float64. The card reaches 1.5e13
multiply-adds per second in Float32 and 2.1e11 in Float64. The connection limits the copies alone, not the times in the column "device".

| functional | spin case | CPU, 1 thread | CPU, 4 threads | device | with copies | speed-up |
|---|---|---|---|---|---|---|
| `pbe_x` | restricted | 5.6 | 1.4 | 1.4 | 12.1 | 1.0 |
| `pbe_x` | polarized | 12.2 | 3.1 | 2.9 | 25.9 | 1.1 |
| `pbe_c` | restricted | 18.8 | 4.7 | 3.4 | 14.1 | 1.4 |
| `pbe_c` | polarized | 37.0 | 9.1 | 8.3 | 30.7 | 1.1 |
| `scan_x` | restricted | 16.4 | 4.2 | 2.8 | 17.7 | 1.5 |
| `scan_x` | polarized | 36.0 | 10.0 | 6.1 | 37.2 | 1.6 |
| `tpss_x` | restricted | 21.0 | 5.3 | 3.9 | 18.7 | 1.4 |
| `tpss_x` | polarized | 44.9 | 11.8 | 7.3 | 39.1 | 1.6 |

In Float32 the same card takes 0.05 ns per point for `pbe_x` restricted and 0.12 polarized, against 1.6 and 2.6 in Float64 (points of
`limits_bench.jl`).

**AMD Radeon AI PRO R9700** beside an AMD Ryzen 9 5900X (record `PureXC/bench/results/gpu_amdgpu_2026-12-25.json`):

| functional | spin case | type | CPU, 1 thread | CPU, 4 threads | device | with copies | speed-up |
|---|---|---|---|---|---|---|---|
| `pbe_x` | restricted | Float64 | 8.95 | 2.26 | 1.08 | 4.04 | 2.1 |
| `pbe_x` | polarized | Float64 | 20.0 | 5.05 | 1.82 | 8.21 | 2.8 |
| `pbe_c` | restricted | Float64 | 27.0 | 6.78 | 2.41 | 5.38 | 2.8 |
| `pbe_c` | polarized | Float64 | 54.9 | 13.8 | 4.70 | 11.1 | 2.9 |
| `scan_x` | restricted | Float64 | 28.3 | 7.16 | 1.74 | 5.89 | 4.1 |
| `scan_x` | polarized | Float64 | 59.3 | 14.9 | 3.32 | 12.0 | 4.5 |
| `pbe_x` | restricted | Float32 | 3.55 | 0.91 | 0.13 | 1.64 | 7 |
| `pbe_x` | polarized | Float32 | 7.99 | 2.01 | 0.16 | 3.38 | 13 |
| `pbe_c` | restricted | Float32 | 11.1 | 2.78 | 0.19 | 1.70 | 15 |
| `pbe_c` | polarized | Float32 | 19.9 | 5.02 | 0.33 | 3.56 | 15 |
| `scan_x` | restricted | Float32 | 10.0 | 2.51 | 0.15 | 2.26 | 17 |
| `scan_x` | polarized | Float32 | 21.8 | 5.48 | 0.21 | 4.60 | 26 |

What the two cards reach, with the kernels of `limits_bench.jl`:

| | R9700, Float32 | R9700, Float64 | RTX 4070, Float32 | RTX 4070, Float64 |
|---|---|---|---|---|
| multiply-adds per second | 1.23e13 | 4.0e11 | 1.5e13 | 2.1e11 |
| memory, reads and writes | 0.60 TB/s | 0.60 TB/s | | |
| copies between host and device, each way | 14 GB/s | 14 GB/s | 3.8 GB/s | 3.8 GB/s |

**Apple M6**, Float32, the processor's own GPU, which shares its memory with the CPU:

| functional | spin case | CPU, 1 thread | CPU, 4 threads | device | with copies | speed-up |
|---|---|---|---|---|---|---|
| `pbe_x` | restricted | 2.56 | 0.85 | 0.25 | 0.52 | 3.5 |
| `pbe_x` | polarized | 5.55 | 1.91 | 0.44 | 1.18 | 4.3 |

`PureXC/bench/gpu/evaluate_bench.jl` measures the times and compares the values, `limits_bench.jl` measures the parts of a call, and
`device_scan.jl` compiles every functional for a device.
