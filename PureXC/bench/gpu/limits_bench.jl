# What limits xc_evaluate! on a device: pbe_x at order 1 on 10^6 points in Float32 and Float64, as a whole call and in its
# parts, by the size of the work-group and without bounds checks, beside the rate of multiply-adds that the device reaches.
#
#   PUREXC_GPU_BACKEND=CUDA julia --project=PureXC/bench/gpu/cuda PureXC/bench/gpu/limits_bench.jl <out.json>
module LimitsBench

    using Chairmarks: @be
    using JSON: JSON
    using KernelAbstractions: KernelAbstractions, @index, @kernel, allocate, synchronize
    using PureXC: PureXC, pbe_x, xc_device, xc_evaluate!, xc_outputs
    using Statistics: median
    using StrictMode: @strict_policy

    const EXT = Base.get_extension(PureXC, :PureXCGPUExt)

    upload(backend, A) = (D = allocate(backend, eltype(A), size(A)); copyto!(D, A); synchronize(backend); D)

    @kernel inbounds = true function unchecked_kernel!(out, status, r, f, fe, k, x)
        j = @index(Global, Linear)
        EXT._evaluate_item!(out, status, r, f, fe, k, x, j)
    end

    # Independent chains in one item, so that the latency of one operation does not bound the rate.
    const CHAINS = 8
    @inline function multiply_adds(x, a, n)
        y = ntuple(i -> x + i, Val(CHAINS))
        for _ in 1:n
            y = map(v -> muladd(v, a, x), y)
        end
        return sum(y)
    end
    @kernel function multiply_add_kernel!(y, a, n)
        j = @index(Global, Linear)
        y[j] = multiply_adds(convert(eltype(y), j), a, n)
    end

    run_kernel(kernel, backend, args, n) = (kernel(args...; ndrange = n); synchronize(backend); nothing)
    seconds(b) = median(b).time

    function measure(backend, ::Type{T}, polarized, n) where {T}
        f, k = pbe_x(T), Val(1)
        ρ = T[0.01 + 2 * mod(0.618 * i, 1) for i in 1:n]
        σ = T(0.3) .* ρ .^ 2
        x = polarized ? (repeat(ρ', 2), repeat(σ', 3)) : (ρ, σ)
        out = map(a -> upload(backend, a), xc_outputs(f, k, x...))
        xd = map(a -> upload(backend, a), x)
        device = xc_device(backend)
        args = (out, device.status, Val(T), f, f, k, xd)
        checked, unchecked = EXT.Launch.evaluate_kernel!, unchecked_kernel!
        row = Dict{String, Any}("T" => string(T), "polarized" => polarized, "n" => n)
        xc_evaluate!(device, out, f, k, xd...)
        row["call"] = seconds(@be xc_evaluate!($device, $out, $f, $k, $xd...) seconds = 0.3 evals = 1)
        row["status word"] = seconds(@be EXT.Launch.read_status!($device) seconds = 0.1 evals = 1)
        for (name, inexact) in ("kernel" => checked(backend), "kernel without bounds checks" => unchecked(backend), ("kernel, groups of $g" => checked(backend, g) for g in (32, 64, 128, 256))...)
            kernel = EXT.Launch.with_exact_options(inexact)
            run_kernel(kernel, backend, args, n)
            row[name] = seconds(@be run_kernel($kernel, $backend, $args, $n) seconds = 0.3 evals = 1)
        end
        return row
    end

    # Multiply-adds per second.
    function multiply_add_rate(backend, ::Type{T}, n, len) where {T}
        y, kernel = allocate(backend, T, n), multiply_add_kernel!(backend)
        args = (y, T(0.5), len)
        run_kernel(kernel, backend, args, n)
        return CHAINS * n * len / seconds(@be run_kernel($kernel, $backend, $args, $n) seconds = 0.5 evals = 1)
    end

    function main(backend, precisions, path)
        rows = Any[]
        for T in precisions, polarized in (false, true)
            push!(rows, measure(backend, T, polarized, 1_000_000))
            println(rows[end])
        end
        for T in precisions
            push!(rows, Dict("T" => string(T), "multiply-adds per second" => multiply_add_rate(backend, T, 1_000_000, T === Float64 ? 1024 : 8192)))
            println(rows[end])
        end
        open(io -> JSON.json(io, rows), path, "w")
        return nothing
    end

    @strict_policy (:typestable, :noboxing)

end

Sys.isapple() && get!(ENV, "HWLOC_COMPONENTS", "-darwin")
const NAME = get(ENV, "PUREXC_GPU_BACKEND", "CPU")
if NAME == "Metal"
    using Metal
    LimitsBench.main(MetalBackend(), (Float32,), ARGS[1])
elseif NAME == "CUDA"
    using CUDA
    LimitsBench.main(CUDABackend(), (Float32, Float64), ARGS[1])
else
    using KernelAbstractions
    LimitsBench.main(CPU(), (Float32, Float64), ARGS[1])
end
