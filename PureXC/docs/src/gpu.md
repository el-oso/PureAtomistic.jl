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
| AMD | AMDGPU | `ROCBackend()` | Float64, Float32; not tested |

## When it pays

- **Data that is already on the device.** Copying the inputs to the device and the outputs back takes longer than the evaluation of a
  cheap functional, and the gain is lost: see "with copies" in the tables.
- **Float32, or a processor made for Float64.** Consumer cards compute in Float64 far slower than in Float32
  (a multiply-add 70 times slower on the NVIDIA card below). In Float64 such a card gains little over a few CPU threads.
- **Many points.** A call takes some tens of microseconds whatever its size, and the first call for each functional, order and spin case
  compiles for 0.1 to 10 s.

The loops for the CPU are unchanged, and an installation without KernelAbstractions holds none of this.

## What runs

| functional | in Float64 | on a device without Float64 |
|---|---|---|
| hand-written LDA, GGA and meta-GGA, and their sums | yes | at the orders that PureXC evaluates in Float32 ([Evaluation](evaluation.md)); not `mpw91_x`, `tpss_c` and the sums with them |
| generated, with an energy | yes | only as `math_functional(name, Float32, Float32)`; not the forms of `ksdt_xc`, `wpbeh_x` and `prhg07_2d_x`, which take a step in Float64 |
| generated potentials without an energy, such as `lb_x` and `tb09_x` | yes, with [`xc_potential!`](@ref) | only with Float32 parameters; not `prhg07_prp10_2d_x` |
| nonlocal correlation (VV10, vdW-DF) and exact exchange | no | no |

What does not run is refused with an error; nothing falls back to the CPU silently. Every functional of the table compiles for a device. The values were compared for the
functionals named below, at orders 0 to 2. Higher orders are not tested on a device.

## Values

On the NVIDIA card the outputs in Float64 are equal to those of the CPU to the last bit. This was measured at order 2 at every point of the oracle grid of
22 functionals, one or more of each class, restricted and polarized, 94 million numbers: `lda_c_pw`, `hl_c`, `pw_erf_c`, `csc_1d_c`,
`prm_2d_c`, `pbe_x`, `pbe_c`, `lyp_c`, `b86_x`, `ft97_c`, `lc94_k`, `b3lyp`, `ityh_x`, `hse06_xc`, `scan_x`, `scan_c`, `tpss_c`, `m06l_c`, `r2scan_c`,
`mbeef_x`, `br89_x` and `scanl_x`.

On the Apple processor the outputs of `pbe_x` in Float32 are equal to those of the CPU to the last bit at orders 0 to 2 at 100,000 points, and so are the values of the tests, which cover
five functionals at a few points. AMD processors have an environment for the tests (`PureXC/test/gpu/amdgpu`), which has not been run.

A formula that calls `exp`, `log`, `sin` or a similar function takes the one of the device. These can differ from those of Julia in the last bit; the tests allow
a relative difference of 2e-12 there.

Equal values need a compiler that does not fuse a product and a sum into one operation. CUDA fuses them unless told not to; `PureXCCUDAExt`, which Julia loads
with CUDA, tells it not to for the kernels of PureXC. That costs up to 10 % of the time of most functionals and 32 % at worst. With fused operations a difference of two equal terms is no longer zero,
and `v2rho2` of `hl_c` was off by 8e-5 of its value where one spin density was near the threshold.

## Points that need the host

A device cannot throw the errors of the CPU. A kernel evaluates no point that is not valid, such as a negative density, and none at which the functional could throw. It sets one
number in the memory of the device instead, which every call reads back. If it is set, the host copies the inputs, throws the error of the CPU at the first invalid point, and evaluates the others itself. Only `soft_1d_x` needs
that at a valid density: with a parameter `b` that is zero, negative or extreme, or at a density above 1e150.

A call allocates no arrays. One device serves one call at a time: give each task its own [`xc_device`](@ref).

## Times

Order 1 (energy and potential) at 1,000,000 points of the oracle grid, medians, in nanoseconds per point. "With copies" is the device with the copies
of the inputs to it and of the outputs back. The speed-up is the time of four CPU threads divided by that of the device without copies.

**NVIDIA GeForce RTX 4070** (driver 580.159.03) beside an AMD Ryzen 5 7640U, Float64. The card reaches 1.5e13 multiply-adds per second in Float32
and 2.1e11 in Float64.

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

**Apple M6**, Float32, the processor's own GPU, which shares its memory with the CPU:

| functional | spin case | CPU, 1 thread | CPU, 4 threads | device | with copies | speed-up |
|---|---|---|---|---|---|---|
| `pbe_x` | restricted | 2.56 | 0.85 | 0.25 | 0.52 | 3.5 |
| `pbe_x` | polarized | 5.55 | 1.91 | 0.44 | 1.18 | 4.3 |

`PureXC/bench/gpu/evaluate_bench.jl` measures the times and compares the values, `limits_bench.jl` measures the parts of a call, and
`device_scan.jl` compiles every functional for a device.
