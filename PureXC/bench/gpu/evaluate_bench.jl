# xc_evaluate! on a device against PureXC on the CPU, at the points of the speed bench (`bench/points.jl`).
#
#   PUREXC_GPU_BACKEND=Metal julia -t 4 --project=PureXC/bench/gpu/metal PureXC/bench/gpu/evaluate_bench.jl check|equal|exact|time <out.json>
#
# `check` compares every output with that of the CPU at the same precision, in units of eps of the CPU's value, and, for Float32,
# both with the CPU in Float64 at the same points. `equal` counts the entries at order 2 in Float64 at every point of the
# oracle grid that are not those of the CPU, which must be none. `exact` compares the device and the CPU in Float64 with values of 256 bits. `time` measures the CPU with one thread and with four, each on its own part
# of the points, the device with the arrays in its memory, and the device with the copies of the inputs and outputs.
# A cell that needs Float64 on a device without it is skipped.
module EvaluateBench

    using Chairmarks: @be
    using JSON: JSON
    using KernelAbstractions: KernelAbstractions
    using PureXC: PureXC, xc_device, xc_evaluate!, xc_outputs
    using Statistics: median
    using StrictMode: @strict_policy

    # The functionals, by default all of them: a list separated by commas in PUREXC_BENCH_NAMES.
    const NAMES = split(get(ENV, "PUREXC_BENCH_NAMES", "pbe_x,pbe_c,scan_x,tpss_x"), ',')
    # The number type of `time`; a device without Float64 is measured in Float32.
    const PRECISION = get(ENV, "PUREXC_BENCH_PRECISION", "Float64")
    # The numbers of points of `time`.
    const SIZES = parse.(Int, split(get(ENV, "PUREXC_BENCH_SIZES", "100000,1000000"), ','))
    # The orders that `time` measures.
    const ORDERS = parse.(Int, split(get(ENV, "PUREXC_BENCH_ORDERS", "0,1,2"), ','))
    const EXT = Base.get_extension(PureXC, :PureXCGPUExt)
    const SPINS = (:restricted, :polarized)

    upload(backend, A) = (D = KernelAbstractions.allocate(backend, eltype(A), size(A)); copyto!(D, A); KernelAbstractions.synchronize(backend); D)
    part(a::Vector, r) = a[r]
    part(a::Matrix, r) = a[:, r]

    supported(f, k, T, backend) = KernelAbstractions.supports_float64(backend) || !EXT._needs_float64(T, f, k)

    # The largest, and the 99.9 % quantile, of |a - b| in eps of b, an entry below floatmin counted in eps of floatmin.
    function deviation(a, b, ::Type{T}) where {T}
        d = sort!([isequal(x, T(y)) ? 0.0 : Float64(abs(Float64(x) - Float64(y)) / eps(max(abs(T(y)), floatmin(T)))) for (x, y) in zip(vec(a), vec(b))])
        return (; max = last(d), q999 = d[ceil(Int, 0.999 * length(d))], differing = count(!iszero, d) / length(d))
    end

    function check(backend, population, draw, functional)
        device = xc_device(backend)
        rows = Any[]
        for name in NAMES, spin in SPINS, T in (Float32, Float64), K in 0:2
            f, k = functional(name, T), Val(K)
            T === Float64 && !KernelAbstractions.supports_float64(backend) && continue
            if !supported(f, k, T, backend)
                push!(rows, (; name, spin, T = string(T), K, skipped = "evaluated in Float64"))
                continue
            end
            pops = population(name, spin)
            x = draw(T === Float64 ? pops.f64 : pops.f32, 100_000, T, spin)
            # σαβ of parallel gradients, rounded to Float32, can exceed the bound that Float64 checks.
            spin === :polarized && T === Float32 && length(x) > 1 && (x[2][2, :] .*= 0.999f0)
            host = xc_evaluate!(xc_outputs(f, k, x...), f, k, x...)
            dev = map(a -> upload(backend, fill!(similar(a), T(NaN))), host)
            xd = map(a -> upload(backend, a), x)
            t_first = @elapsed xc_evaluate!(device, dev, f, k, xd...)
            # The values compared are those of the kernel alone, before the host evaluates the marked points again.
            foreach(a -> fill!(a, T(NaN)), values(dev))
            fk = f isa PureXC.MathMix ? f.semilocal : f
            R, fe = PureXC._loop_functional(fk, k, x...)
            EXT.Launch.evaluate_kernel!(backend)(dev, device.status, Val(R), fk, fe, k, xd; ndrange = 100_000)
            marked = EXT.Launch.read_status!(device)
            d = map(Array, dev)
            f64, x64 = functional(name, Float64), map(a -> Float64.(a), x)
            exact = T === Float32 ? xc_evaluate!(xc_outputs(f64, k, x64...), f64, k, x64...) : host
            for n in keys(host)
                fields = (; name, spin, T = string(T), K, field = n, t_first, marked, device_cpu = deviation(d[n], host[n], T))
                push!(rows, T === Float32 ? (; fields..., device_exact = deviation(d[n], exact[n], T), cpu_exact = deviation(host[n], exact[n], T)) : fields)
                println(last(rows))
            end
            flush(stdout)
        end
        return rows
    end

    function equal(backend, population, arrays, functional)
        device, rows, k = xc_device(backend), Any[], Val(2)
        for name in NAMES, spin in SPINS
            f, pop = functional(name, Float64), population(name, spin).f64
            x = arrays(pop, eachindex(pop), Float64, spin)
            host = xc_evaluate!(xc_outputs(f, k, x...), f, k, x...)
            dev = map(Array, xc_evaluate!(device, map(a -> upload(backend, a), host), f, k, map(a -> upload(backend, a), x)...))
            differing = [(; field = n, device = d, cpu = h, input = string(pop[i[2]])) for n in keys(host) for (i, d, h) in zip(CartesianIndices(host[n]), dev[n], host[n]) if !isequal(d, h)]
            push!(rows, (; name, spin, entries = sum(length, host), differing = length(differing), first_ones = first(differing, 20)))
            println(last(rows))
        end
        return rows
    end

    # The relative errors of the device and of the CPU in Float64 at the orders 1 and 2 at every point of the oracle grid: per output the largest of each,
    # how many are above 1e-10, at how many entries each is the closer one, and the value and input of the entry where each is worst.
    function exact(backend, population, arrays, functional)
        device, rows = xc_device(backend), Any[]
        for name in NAMES, spin in SPINS, K in 1:2
            k, f, big_f, pop = Val(K), functional(name, Float64), functional(name, BigFloat), population(name, spin).f64
            x = arrays(pop, eachindex(pop), Float64, spin)
            host = xc_evaluate!(xc_outputs(f, k, x...), f, k, x...)
            dev = map(Array, xc_evaluate!(device, map(a -> upload(backend, a), host), f, k, map(a -> upload(backend, a), x)...))
            values_big = [PureXC._xc_derivatives_unchecked(big_f, k, map(v -> big.(v), p)...) for p in pop]
            for n in keys(host)
                reference = reduce(hcat, [collect(BigFloat, v[n]) for v in values_big])
                relative(a) = [iszero(r) ? Float64(abs(v)) : Float64(abs((v - r) / r)) for (v, r) in zip(vec(a), vec(reference))]
                d, c = relative(dev[n]), relative(host[n])
                worst(e) = (i = argmax(e); (Float64(vec(reference)[i]), string(pop[cld(i, size(reference, 1))])))
                push!(rows, (; name, spin, K, field = n, entries = length(d), device = maximum(d), cpu = maximum(c), device_above = count(>(1.0e-10), d), cpu_above = count(>(1.0e-10), c), device_closer = count(d .< c), cpu_closer = count(c .< d), device_worst = worst(d), cpu_worst = worst(c)))
                println(last(rows))
            end
            flush(stdout)
        end
        return rows
    end

    cpu_parts(outs, f, k, xs) = (
        Threads.@sync for i in eachindex(outs, xs)
            Threads.@spawn xc_evaluate!(outs[i], f, k, xs[i]...)
        end
    )

    function with_copies(device, backend, host, dev, f, k, xh, xd)
        foreach(copyto!, xd, xh)
        xc_evaluate!(device, dev, f, k, xd...)
        foreach(copyto!, values(host), values(dev))
        KernelAbstractions.synchronize(backend)
        return nothing
    end

    function time_cells(backend, population, draw, functional; seconds = 0.3)
        T = PRECISION == "Float32" || !KernelAbstractions.supports_float64(backend) ? Float32 : Float64
        device = xc_device(backend)
        rows = Any[]
        for name in NAMES, spin in SPINS, K in ORDERS
            f, k = functional(name, T), Val(K)
            supported(f, k, T, backend) || continue
            pops = population(name, spin)
            for n in SIZES
                x = draw(T === Float64 ? pops.f64 : pops.f32, n, T, spin)
                host = xc_outputs(f, k, x...)
                xd, dev = map(a -> upload(backend, a), x), map(a -> upload(backend, a), host)
                ranges = collect(Iterators.partition(1:n, cld(n, 4)))
                xs = [map(a -> part(a, r), x) for r in ranges]
                outs = [map(a -> part(a, r), host) for r in ranges]
                # Compiled before the timing.
                xc_evaluate!(host, f, k, x...)
                cpu_parts(outs, f, k, xs)
                first_call = @elapsed xc_evaluate!(device, dev, f, k, xd...)
                with_copies(device, backend, host, dev, f, k, x, xd)
                samples = (;
                    cpu1 = [s.time for s in (@be xc_evaluate!($host, $f, $k, $x...) seconds = seconds evals = 1).samples],
                    cpu4 = [s.time for s in (@be cpu_parts($outs, $f, $k, $xs) seconds = seconds evals = 1).samples],
                    device = [s.time for s in (@be xc_evaluate!($device, $dev, $f, $k, $xd...) seconds = seconds evals = 1).samples],
                    copies = [s.time for s in (@be with_copies($device, $backend, $host, $dev, $f, $k, $x, $xd) seconds = seconds evals = 1).samples],
                )
                push!(rows, (; name, spin, K, n, T = string(T), first_call, medians = map(median, samples), samples))
                println(name, ' ', spin, " K=", K, " n=", n, "  ns/point ", map(s -> round(1.0e9 * median(s) / n; digits = 2), samples), "  first call ", round(first_call; digits = 2), " s")
                flush(stdout)
            end
        end
        return rows
    end

    @strict_policy (:typestable, :noboxing)

end

Sys.isapple() && get!(ENV, "HWLOC_COMPONENTS", "-darwin")
const NAME = get(ENV, "PUREXC_GPU_BACKEND", "CPU")
if NAME == "CPU"
    using KernelAbstractions
    const BACKEND = KernelAbstractions.CPU()
else
    @eval using $(Symbol(NAME))
    const BACKEND = NAME == "Metal" ? Metal.MetalBackend() : NAME == "CUDA" ? CUDA.CUDABackend() : AMDGPU.ROCBackend()
end
include(joinpath(@__DIR__, "..", "..", "test", "libxc", "grid.jl"))
include(joinpath(@__DIR__, "..", "points.jl"))
const POPULATIONS = Dict{Any, Any}()
population(name, spin) = get!(() -> grid_populations(PureXC, name, spin), POPULATIONS, (name, spin))
draw_points(pop, n, T, spin) = draw(pop, n, T, spin, SEED)
functional(name, T) = bench_functional(PureXC, name, T)

const MODE, OUT = ARGS
const ROWS = MODE == "check" ? EvaluateBench.check(BACKEND, population, draw_points, functional) :
    MODE == "equal" ? EvaluateBench.equal(BACKEND, population, arrays, functional) :
    MODE == "exact" ? EvaluateBench.exact(BACKEND, population, arrays, functional) :
    EvaluateBench.time_cells(BACKEND, population, draw_points, functional)
open(io -> EvaluateBench.JSON.json(io, (; backend = NAME, julia = string(VERSION), threads = Threads.nthreads(), rows = ROWS); allownan = true), OUT, "w")
