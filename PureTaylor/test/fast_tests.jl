@testmodule FastKernels begin
    using PureTaylor
    using Test

    # Each kernel but fast_sqrt (checked for equality with Base's sqrt) with its Base reference and its
    # documented domain: (name, kernel, reference, Float32 intervals, Float64 intervals). The intervals
    # are closed and do not cross zero; together they cover the domain.
    const KERNELS = (
        (:cbrt, fast_cbrt, cbrt, ((floatmin(Float32), floatmax(Float32)),), ((floatmin(Float64), floatmax(Float64)),)),
        (:cbrt_twostep, PureTaylor.fast_cbrt_twostep, cbrt, ((floatmin(Float32), floatmax(Float32)),), ((floatmin(Float64), floatmax(Float64)),)),
        (:invcbrt, fast_invcbrt, x -> inv(cbrt(x)), ((floatmin(Float32), floatmax(Float32)),), ((floatmin(Float64), floatmax(Float64)),)),
        (:log, fast_log, log, ((floatmin(Float32), floatmax(Float32)),), ((floatmin(Float64), floatmax(Float64)),)),
        (:log1p, fast_log1p, log1p, ((nextfloat(-1.0f0), -0.0f0), (0.0f0, floatmax(Float32))), ((nextfloat(-1.0), -0.0), (0.0, floatmax(Float64)))),
        (:exp, fast_exp, exp, ((-85.0f0, -0.0f0), (0.0f0, 85.0f0)), ((-700.0, -0.0), (0.0, 700.0))),
        (:expm1, fast_expm1, expm1, ((-85.0f0, -0.0f0), (0.0f0, 85.0f0)), ((-700.0, -0.0), (0.0, 700.0))),
    )

    # Error of `y` in units of the spacing `eps(r)` at the reference `r`; zero when they are equal,
    # which covers infinite and zero references. A NaN error counts as Inf, so that it is the largest.
    _nan_as_inf(e::Float64) = isnan(e) ? Inf : e
    ulps(y::Float32, r::Float32) = y == r ? 0.0 : _nan_as_inf(abs(Float64(y) - Float64(r)) / Float64(eps(r)))
    ulps(y::Float64, r::BigFloat) = y == r ? 0.0 : _nan_as_inf(Float64(abs(big(y) - r) / eps(Float64(r))))
    ulps(y::Float32, r::BigFloat) = y == r ? 0.0 : _nan_as_inf(Float64(abs(big(y) - r) / eps(Float32(r))))

    # The largest error of `f` over the points `decode.(xs)` and the point where it occurs, against `g`
    # evaluated by `ref`, computed in `Threads.nthreads()` chunks.
    function max_error(f, g, ref, xs; decode = identity)
        chunks = collect(Iterators.partition(xs, cld(length(xs), Threads.nthreads())))
        tasks = map(chunks) do chunk
            Threads.@spawn begin
                worst, xworst = 0.0, decode(first(chunk))
                for u in chunk
                    x = decode(u)
                    e = ulps(f(x), ref(g, x))
                    if e > worst
                        worst, xworst = e, x
                    end
                end
                (worst, xworst)
            end
        end
        return reduce((a, b) -> a[1] >= b[1] ? a : b, fetch.(tasks))
    end

    # The number of points `decode.(xs)` where `f` and `g` differ, computed in `Threads.nthreads()` chunks.
    function mismatches(f, g, xs; decode = identity)
        chunks = collect(Iterators.partition(xs, cld(length(xs), Threads.nthreads())))
        tasks = map(chunk -> Threads.@spawn(count(u -> f(decode(u)) != g(decode(u)), chunk)), chunks)
        return sum(fetch.(tasks))
    end

    # The bit patterns of every Float32 in [lo, hi] (same sign).
    function float32_bits(lo::Float32, hi::Float32)
        a, b = minmax(reinterpret(UInt32, lo), reinterpret(UInt32, hi))
        return a:b
    end
    decode32(u::UInt32) = reinterpret(Float32, u)

    # Float32 oracle: the Base function evaluated in Float64, rounded to Float32.
    ref32(g, x::Float32) = Float32(g(Float64(x)))
    # Float64 oracle: the Base function in 128-bit BigFloat.
    ref64(g, x::Float64) = setprecision(() -> g(big(x)), BigFloat, 128)
    # The oracle of fast_atan in both precisions: Base's atan in 128-bit BigFloat.
    refbig(g, x::Union{Float32, Float64}) = setprecision(() -> g(big(x)), BigFloat, 128)

    # The bound of fast_atan, in ulps of the rounded atan(big(x)).
    const ATAN_TOL = 2.0

    # Points on both sides of each reduction boundary b of fast_atan (|x| = tan(π/8), 1 and
    # 1/tan(π/8), where 1/|x| crosses tan(π/8)), with both signs: the 100
    # floats next to b on each side, and b·(1 ± d) for `n` values d log-uniform in [eps/2, 1/4]
    # drawn by `points` (points32 or points64).
    function atan_boundary_points(::Type{T}, points, n::Int, rng) where {T}
        xs = T[]
        for b in (T(tan(big(π) / 8)), one(T), T(1 / tan(big(π) / 8)))
            y, z = b, prevfloat(b)
            for _ in 1:100
                push!(xs, y, z)
                y, z = nextfloat(y), prevfloat(z)
            end
            d = points(eps(one(T)) / 2, T(0.25), n, rng)
            append!(xs, b .* (1 .+ d), b .* (1 .- d))
        end
        return vcat(xs, -xs)
    end

    # Float64 test points in [lo, hi] (same sign): `n` log-uniform samples, the ends, every power of
    # two in the interval and its two neighbors.
    function points64(lo::Float64, hi::Float64, n::Int, rng)
        s = signbit(lo) ? -1.0 : 1.0
        a, b = minmax(abs(lo), abs(hi))
        a = max(a, nextfloat(0.0))
        b = min(b, floatmax(Float64))
        la, lb = log(a), log(b)
        xs = [s * clamp(exp(la + (lb - la) * rand(rng)), a, b) for _ in 1:n]
        for e in exponent(a):exponent(b), x in (prevfloat(2.0^e), 2.0^e, nextfloat(2.0^e))
            a <= x <= b && push!(xs, s * x)
        end
        append!(xs, (lo, hi))
        return xs
    end

    # fast_atan over part `k` of `K` equal parts of the bit patterns of the nonnegative finite Float32s,
    # against atan(big(x)); the negative ones follow from fast_atan(-x) == -fast_atan(x) (exact: the
    # kernel takes |x| and copies the sign of x onto the result), which carries the bound over.
    function check_atan_part(k, K)
        bits = float32_bits(0.0f0, floatmax(Float32))
        n = length(bits)
        part = bits[(div((k - 1) * n, K) + 1):div(k * n, K)]
        @test first(max_error(fast_atan, atan, refbig, part; decode = decode32)) <= ATAN_TOL
        @test iszero(mismatches(x -> fast_atan(-x), x -> -fast_atan(x), part; decode = decode32))   # exact
    end

    # Float32 test points in [lo, hi] (same sign): `n` log-uniform samples, the ends, every power of
    # two in the interval and its two neighbors.
    function points32(lo::Float32, hi::Float32, n::Int, rng)
        s = signbit(lo) ? -1.0f0 : 1.0f0
        a, b = minmax(abs(lo), abs(hi))
        a = max(a, nextfloat(0.0f0))
        b = min(b, floatmax(Float32))
        la, lb = log(Float64(a)), log(Float64(b))
        xs = [s * clamp(Float32(exp(la + (lb - la) * rand(rng))), a, b) for _ in 1:n]
        for e in exponent(a):exponent(b), x in (prevfloat(2.0f0^e), 2.0f0^e, nextfloat(2.0f0^e))
            a <= x <= b && push!(xs, s * x)
        end
        append!(xs, (lo, hi))
        return xs
    end
end

@testitem "fast kernels keep the precision of their argument" begin
    for f in (fast_sqrt, fast_cbrt, PureTaylor.fast_cbrt_twostep, fast_invcbrt, fast_log, fast_log1p, fast_exp, fast_expm1, fast_atan)
        @test f(1.5f0) isa Float32
        @test f(1.5) isa Float64
    end
end

@testitem "fast kernels fall back to Base for other Reals" begin
    using ForwardDiff
    @test fast_cbrt(big"2.0") == cbrt(big"2.0")                    # exact: the same Base call
    @test PureTaylor.fast_cbrt_twostep(big"2.0") == cbrt(big"2.0")    # exact: the same Base call
    for (f, g) in ((fast_sqrt, sqrt), (fast_invcbrt, x -> inv(cbrt(x))), (fast_log, log), (fast_log1p, log1p), (fast_exp, exp), (fast_expm1, expm1), (fast_atan, atan))
        @test f(big"0.7") == g(big"0.7")                            # exact: the same Base call
    end
    @test ForwardDiff.derivative(fast_log, 2.0) == ForwardDiff.derivative(log, 2.0)   # exact: the same Base call
end

# The property the kernels exist for: a loop calling them can be vectorized.
@testitem "fast kernels compile to branch-free code without calls" begin
    using InteractiveUtils: code_llvm
    for f in (fast_sqrt, fast_cbrt, PureTaylor.fast_cbrt_twostep, PureTaylor.fast_cbrt_pair, fast_invcbrt, fast_log, fast_log1p, fast_exp, fast_expm1, fast_atan), T in (Float32, Float64)
        io = IOBuffer()
        code_llvm(io, f, (T,); debuginfo = :none, optimize = true)
        ir = String(take!(io))
        @test occursin("ret ", ir)                                  # the IR was captured
        @test !occursin(r"\bbr i1\b", ir)
        calls = [m.match for m in eachmatch(r"\bcall\b[^\n]*", ir)]
        @test all(c -> occursin(r"@llvm\.", c), calls)
        @test !occursin(r"\bswitch\b", ir)
        T === Float32 && @test !occursin(r"\bdouble\b", ir)             # Float32 stays Float32
    end
end

# Exhaustive over every Float32 of each documented domain. Oracle: the Base function evaluated in
# Float64 and rounded to Float32. Bound (c), measured margin: 4 ulps for every kernel but fast_sqrt.
# fast_sqrt is the IEEE square root, correctly rounded, so it equals Base's sqrt exactly.
@testitem "fast kernels: Float32 accuracy, exhaustive" tags = [:exhaustive, :shard1] setup = [FastKernels] begin
    using .FastKernels: KERNELS, max_error, mismatches, float32_bits, decode32, ref32
    @testset "sqrt Float32" begin
        @test mismatches(fast_sqrt, sqrt, float32_bits(0.0f0, Inf32); decode = decode32) == 0   # exact
    end
    # Largest error measured over the whole domain (Apple M-series, Julia 1.13), in ulps of the rounded
    # reference: cbrt 1, invcbrt 1, log 1, log1p 1, exp 1, expm1 2. The tolerance, 4 ulps, is at most
    # 4 times (≤ 100 times) each of them.
    tol = 4.0
    for (name, f, g, iv32, _) in KERNELS
        @testset "$name Float32" begin
            worst = maximum(first(max_error(f, g, ref32, float32_bits(lo, hi); decode = decode32)) for (lo, hi) in iv32)
            @test worst <= tol
        end
    end
end

# fast_atan over every finite Float32 against atan(big(x)), in eight items of equal numbers of bit
# patterns, one per CI shard: the oracle is slow (about 2^31 evaluations of a 128-bit atan). Bound (c),
# measured margin: ATAN_TOL = 2 ulps; largest error measured (Apple M-series, Julia 1.13): 1.3314 ulps.
@testitem "fast kernels: Float32 accuracy, exhaustive, atan part 1 of 8" tags = [:exhaustive, :shard1] setup = [FastKernels] begin
    FastKernels.check_atan_part(1, 8)
end
@testitem "fast kernels: Float32 accuracy, exhaustive, atan part 2 of 8" tags = [:exhaustive, :shard2] setup = [FastKernels] begin
    FastKernels.check_atan_part(2, 8)
end
@testitem "fast kernels: Float32 accuracy, exhaustive, atan part 3 of 8" tags = [:exhaustive, :shard3] setup = [FastKernels] begin
    FastKernels.check_atan_part(3, 8)
end
@testitem "fast kernels: Float32 accuracy, exhaustive, atan part 4 of 8" tags = [:exhaustive, :shard4] setup = [FastKernels] begin
    FastKernels.check_atan_part(4, 8)
end
@testitem "fast kernels: Float32 accuracy, exhaustive, atan part 5 of 8" tags = [:exhaustive, :shard5] setup = [FastKernels] begin
    FastKernels.check_atan_part(5, 8)
end
@testitem "fast kernels: Float32 accuracy, exhaustive, atan part 6 of 8" tags = [:exhaustive, :shard6] setup = [FastKernels] begin
    FastKernels.check_atan_part(6, 8)
end
@testitem "fast kernels: Float32 accuracy, exhaustive, atan part 7 of 8" tags = [:exhaustive, :shard7] setup = [FastKernels] begin
    FastKernels.check_atan_part(7, 8)
end
@testitem "fast kernels: Float32 accuracy, exhaustive, atan part 8 of 8" tags = [:exhaustive, :shard8] setup = [FastKernels] begin
    FastKernels.check_atan_part(8, 8)
end

# 10^7 log-uniform samples over each documented domain, its ends, the powers of two and their
# neighbors, and for log, log1p and expm1 the region near the point where the function is zero; the
# exhaustive item covers every point but runs only on request. Oracle: the Base function evaluated
# in Float64 and rounded to Float32.
# Bound (c), measured margin: 4 ulps for every kernel but fast_sqrt, which is correctly rounded and
# equals Base's sqrt exactly. Largest error measured with this seed (Apple M-series, Julia 1.13), in
# ulps of the rounded reference: cbrt 1, cbrt_twostep 1, invcbrt 1, log 1, log1p 1, exp 1, expm1 2,
# the same as over the whole domain. The tolerance, 4 ulps, is at most 4 times (≤ 100 times) each of them.
@testitem "fast kernels: Float32 accuracy, sampled" setup = [FastKernels] begin
    using .FastKernels: KERNELS, max_error, mismatches, points32, ref32, refbig, ATAN_TOL, atan_boundary_points
    using Random: Xoshiro
    n = 10^7
    @testset "sqrt Float32, sampled" begin
        @test mismatches(fast_sqrt, sqrt, points32(0.0f0, Inf32, n, Xoshiro(20261121))) == 0       # exact
    end
    tol = 4.0
    for (name, f, g, iv32, _) in KERNELS
        rng = Xoshiro(20261121)
        xs = reduce(vcat, (points32(lo, hi, n ÷ length(iv32), rng) for (lo, hi) in iv32))
        if name === :log
            # log is zero at 1: points 1 ± d, d log-uniform in [eps/2, 1/4].
            d = points32(eps(1.0f0) / 2, 0.25f0, n ÷ 10, rng)
            append!(xs, 1 .+ d, 1 .- d)
        elseif name in (:log1p, :expm1)
            # zero at 0: n/10 uniform points in [-0.35, 0.35], which contains expm1's reduction
            # boundary ln2/2.
            append!(xs, 0.35f0 .* (2 .* rand(rng, Float32, n ÷ 10) .- 1))
        end
        @testset "$name Float32, sampled" begin
            @test first(max_error(f, g, ref32, xs)) <= tol
        end
    end
    # fast_atan: n log-uniform samples over each sign of the finite floats, their ends and powers of
    # two, and the points of `atan_boundary_points` around each reduction boundary. Oracle:
    # atan(big(x)). Bound (c), measured margin: ATAN_TOL = 2 ulps; largest error measured with this
    # seed (Apple M-series, Julia 1.13): 1.3232 ulps.
    rng = Xoshiro(20261125)
    xs = vcat(points32(0.0f0, floatmax(Float32), n ÷ 2, rng), points32(-0.0f0, -floatmax(Float32), n ÷ 2, rng))
    append!(xs, atan_boundary_points(Float32, points32, n ÷ 20, rng))
    @testset "atan Float32, sampled" begin
        @test first(max_error(fast_atan, atan, refbig, xs)) <= ATAN_TOL
    end
end

# 10^7 log-uniform samples over each documented domain, its ends, the powers of two and their
# neighbors, and for log, log1p and expm1 the region near the point where the function is zero.
# Oracle: the Base function in 128-bit BigFloat. Bound (c), measured margin: 4 ulps for every kernel
# but fast_sqrt, which is correctly rounded and equals Base's sqrt exactly.
@testitem "fast kernels: Float64 accuracy, sampled" setup = [FastKernels] begin
    using .FastKernels: KERNELS, max_error, mismatches, points64, ref64, refbig, ATAN_TOL, atan_boundary_points
    using Random: Xoshiro
    n = 10^7
    @testset "sqrt Float64" begin
        @test mismatches(fast_sqrt, sqrt, points64(0.0, Inf, n, Xoshiro(20261120))) == 0           # exact
    end
    # Largest error measured with this seed (Apple M-series, Julia 1.13), in ulps: cbrt 1.3249,
    # cbrt_twostep 1.3637, invcbrt 1.5603, log 0.8489, log1p 1.4369, exp 1.0404, expm1 2.2245. The
    # tolerance, 4 ulps, is at most 5 times (≤ 100 times) each of them.
    tol = 4.0
    for (name, f, g, _, iv64) in KERNELS
        rng = Xoshiro(20261120)
        xs = reduce(vcat, (points64(lo, hi, n ÷ length(iv64), rng) for (lo, hi) in iv64))
        if name === :log
            # log is zero at 1: points 1 ± d, d log-uniform in [eps/2, 1/4].
            d = points64(eps(1.0) / 2, 0.25, n ÷ 10, rng)
            append!(xs, 1 .+ d, 1 .- d)
        elseif name in (:log1p, :expm1)
            # zero at 0: n/10 uniform points in [-0.35, 0.35], which contains expm1's reduction
            # boundary ln2/2.
            append!(xs, 0.35 .* (2 .* rand(rng, Float64, n ÷ 10) .- 1))
        end
        @testset "$name Float64" begin
            @test first(max_error(f, g, ref64, xs)) <= tol
        end
    end
    # fast_atan: n log-uniform samples over each sign of the finite floats, their ends and powers of
    # two, and the points of `atan_boundary_points` around each reduction boundary. Oracle:
    # atan(big(x)). Bound (c), measured margin: ATAN_TOL = 2 ulps; largest error measured with this
    # seed (Apple M-series, Julia 1.13): 1.3197 ulps.
    rng = Xoshiro(20261125)
    xs = vcat(points64(0.0, floatmax(Float64), n ÷ 2, rng), points64(-0.0, -floatmax(Float64), n ÷ 2, rng))
    append!(xs, atan_boundary_points(Float64, points64, n ÷ 20, rng))
    @testset "atan Float64" begin
        @test first(max_error(fast_atan, atan, refbig, xs)) <= ATAN_TOL
    end
end

# The accuracy checkers report a NaN result inside the domain as an infinite error, wherever it lies
# among the points: a kernel that is wrong at one point by returning NaN is the worst case.
@testitem "fast kernels: accuracy checkers report a NaN result" setup = [FastKernels] begin
    using .FastKernels: max_error, mismatches, float32_bits, decode32, ref32, points64, ref64
    using Random: Xoshiro
    nan_at_2(x) = x == 2 ? oftype(x, NaN) : fast_log(x)
    @test max_error(nan_at_2, log, ref32, float32_bits(1.5f0, 3.0f0); decode = decode32) == (Inf, 2.0f0)
    xs = points64(1.5, 3.0, 1000, Xoshiro(1))
    @test 2.0 in xs && last(xs) != 2.0
    @test max_error(nan_at_2, log, ref64, xs) == (Inf, 2.0)
    nan_sqrt(x) = x == 2 ? oftype(x, NaN) : fast_sqrt(x)
    @test mismatches(nan_sqrt, sqrt, float32_bits(1.5f0, 3.0f0); decode = decode32) == 1
    @test mismatches(nan_sqrt, sqrt, xs) == 1
end

@testitem "fast_cbrt_pair is fast_cbrt and fast_invcbrt" begin
    for T in (Float32, Float64), x in (floatmin(T), T(1.0e-7), T(0.3), one(T), T(1.7), T(5.0e6), floatmax(T))
        @test PureTaylor.fast_cbrt_pair(x) === (fast_cbrt(x), fast_invcbrt(x))
    end
    @test PureTaylor.fast_cbrt_pair(big"2.0") == (cbrt(big"2.0"), inv(cbrt(big"2.0")))   # exact: the same Base calls
end
