# The Boys function of `Integrals`: values against the BigFloat series, the stored table, the
# generator, Float32, the errors, generic indexing and allocation.

# Class (b): 2 ulp for the table value and the Taylor sum, plus at most 1 ulp per neutrally stable
# recurrence step, where s is the number of steps from the starting order (nmax − m below
# BOYS_T_LARGE, m at and above). Measured worst: 8.0 ulp below BOYS_T_LARGE (s = 15) and 6.7 ulp at
# t = 36 (s = 13); the largest error minus s is 1.5 ulp.
@testitem "boys: values against BigFloat" setup = [BoysReference] begin
    using .BoysReference: boys_big, ulp_error
    using Random: MersenneTwister
    ts = vcat(
        [0.0, 1.0e-12, 1.0e-10, 1 / 32, 0.1, 1.0, 5.0, 14.9, 15.1, 30.0, 35.97, 36.0, 36.03, 59.9, 60.1, 200.0],
        rand(MersenneTwister(3), 200) .* 40,
    )
    failures = String[]
    for t in ts
        refs = [boys_big(m, big(t)) for m in 0:BOYS_M_MAX]
        for nmax in (0, 4, 8, 16, BOYS_M_MAX)
            F = boys!(zeros(nmax + 1), nmax, t)
            for m in 0:nmax
                s = t < BOYS_T_LARGE ? nmax - m : m
                e = ulp_error(F[begin + m], refs[m + 1])
                e <= 2 + s || push!(failures, "t = $t, nmax = $nmax, m = $m: $e ulp > $(2 + s)")
            end
        end
    end
    isempty(failures) || foreach(println, first(failures, 20))
    @test isempty(failures)
end

# Each stored value is the BigFloat value rounded to nearest, and at every node the first omitted
# term of the 8-term Taylor sum, |δ|^8/8! · F_{n+8}/F_n with |δ| ≤ 1/32, is below eps/4 for every
# order n ≤ BOYS_M_MAX. Measured time: 8 s, so the item is not tagged :slow.
@testitem "boys: every table entry" setup = [BoysReference] begin
    using .BoysReference: boys_big, ulp_error
    using QuantumEngine.Integrals: BOYS_TABLE
    @test length(BOYS_TABLE) == 577
    @test all(row -> length(row) == BOYS_M_MAX + 8, BOYS_TABLE)
    failures = String[]
    bound = big(eps(Float64)) / 4
    for i in 0:576
        refs = [boys_big(m, big(i) / 16) for m in 0:(BOYS_M_MAX + 8)]
        for m in 0:(BOYS_M_MAX + 7)
            e = ulp_error(BOYS_TABLE[i + 1][m + 1], refs[m + 1])
            e <= 0.5 || push!(failures, "i = $i, m = $m: $e ulp")
        end
        for n in 0:BOYS_M_MAX
            r = (big(1) / 32)^8 / factorial(big(8)) * refs[n + 9] / refs[n + 1]
            r <= bound || push!(failures, "i = $i, n = $n: truncation $(Float64(r)) > eps/4")
        end
    end
    isempty(failures) || foreach(println, first(failures, 20))
    @test isempty(failures)
end

@testitem "boys: the generator reproduces the table" tags = [:slow] begin
    root = pkgdir(QuantumEngine)
    out = tempname()
    script = joinpath(root, "gen", "boys_table.jl")
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(joinpath(root, "gen")) $script $out`
    @test success(addenv(cmd, "JULIA_LOAD_PATH" => join(["@", "@stdlib"], Sys.iswindows() ? ";" : ":")))
    @test read(out) == read(joinpath(root, "src", "integrals", "boys_table.jl"))
    rm(out; force = true)
end

# Float32 arguments are evaluated in Float64 and each value is rounded once.
@testitem "boys: Float32" begin
    for t in (2.5, 40.0)
        F64 = boys!(zeros(17), 16, t)
        F32 = boys!(zeros(Float32, 17), 16, Float32(t))
        @test F32 == Float32.(F64)
        @test boys(7, Float32(t)) == Float32(boys(7, t))
    end
end

@testitem "boys: errors" begin
    @test_throws "integrals: Boys order 23 is above BOYS_M_MAX = 22" boys!(zeros(30), 23, 1.0)
    @test_throws "integrals: Boys order 23 is above BOYS_M_MAX = 22" boys(23, 1.0)
    @test_throws "integrals: Boys order -1 is negative" boys!(zeros(3), -1, 1.0)
    @test_throws "integrals: Boys order -1 is negative" boys(-1, 1.0)
    @test_throws "integrals: Boys argument must be finite and ≥ 0, got -1.0" boys!(zeros(3), 2, -1.0)
    @test_throws "integrals: Boys argument must be finite and ≥ 0, got -1.0" boys!(zeros(Float32, 3), 2, -1.0f0)
    @test_throws "integrals: Boys argument must be finite and ≥ 0, got -1.0" boys(2, -1.0f0)
    @test_throws "integrals: Boys argument must be finite and ≥ 0, got Inf" boys!(zeros(3), 2, Inf)
    @test_throws "integrals: Boys argument must be finite and ≥ 0, got NaN" boys(2, NaN)
    @test_throws "integrals: Boys scratch has length 4, order 8 needs 9" boys!(zeros(4), 8, 1.0)
    @test_throws DimensionMismatch boys!(zeros(Float32, 4), 8, 1.0f0)
    msg = "integrals: boys! supports Float32 and Float64; the table has Float64 accuracy"
    @test_throws msg boys!(zeros(BigFloat, 3), 2, big(1.0))
    @test_throws msg boys(2, big(1.0))
    @test_throws ArgumentError boys!(zeros(BigFloat, 3), 2, big(1.0))
end

# The relative error of ½√(π/t) as F_0(t) is erfc(√t), below 2^-4000 at t = 3000, and the working
# precision of the reference leaves at least 1,200 bits, so the two agree to 2^-1000.
@testitem "boys: references are accurate at large t" setup = [BoysReference] begin
    using .BoysReference: boys_big
    for t in (3000.0, 20000.0)
        ref = boys_big(0, big(t))
        exact = setprecision(BigFloat, 4096) do
            sqrt(BigFloat(π) / t) / 2
        end
        @test abs(ref - exact) / exact < big(2)^-1000
    end
    @test_throws ArgumentError boys_big(0, big(50001.0))
end

@testitem "boys: generic indexing" begin
    using OffsetArrays: OffsetArray
    for t in (3.0, 40.0)
        ref = boys!(zeros(17), 16, t)
        F = OffsetArray(zeros(17), -8:8)
        @test boys!(F, 16, t) === F
        @test parent(F) == ref
        v = view(zeros(20), 2:18)
        @test boys!(v, 16, t) == ref
        @test boys(16, t) == boys!(zeros(17), 16, t)[end]
    end
end

@testitem "boys: allocation-free" tags = [:checks] begin
    using StrictModeTest
    F64 = zeros(17)
    F32 = zeros(Float32, 17)
    # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
    for t in (3.0, 40.0)
        @test (@test_noalloc boys!(F64, 16, t)) === F64
        @test (@test_noalloc boys!(F32, 16, Float32(t))) === F32
        @test (@test_noalloc boys(16, t)) == F64[end]
        @test (@test_noalloc boys(16, Float32(t))) == F32[end]
    end
end
