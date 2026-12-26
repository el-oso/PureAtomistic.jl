# The helpers of the nonlocal benchmarks (`bench/nlc_grid.jl`, `bench/nlc_limit.jl`,
# `bench/nlc_micro.jl`): the grid file, the operation counts of the pair loop and the limit arithmetic.

@testmodule NLCBench begin
    using PureXC
    const BENCH = joinpath(pkgdir(PureXC), "bench")
    include(joinpath(BENCH, "nlc_grid.jl"))
    include(joinpath(BENCH, "nlc_limit.jl"))
    include(joinpath(BENCH, "nlc_micro.jl"))

    # The optimized IR and the native-loop mnemonics of the VV10 pair loop, compiled in a child process: code
    # coverage instrumentation in this process keeps the loop from vectorizing.
    function pair_loop_artifacts()
        script = """
        using PureXC
        include($(repr(joinpath(BENCH, "nlc_limit.jl"))))
        term = vv10(Float64; b = 6.0, C = 0.01, density_threshold = 1.0e-13)
        print(repr((NLCLimit.pair_loop_ir(term, 8), NLCLimit.native_loop_mnemonics(term, 8))))
        """
        out = read(`$(Base.julia_cmd()) --color=no --check-bounds=auto --code-coverage=none --project=$(Base.active_project()) -e $script`, String)
        return eval(Meta.parse(out))
    end
end

@testitem "bench grid: the file round-trips and the density spans many decades" setup = [NLCBench] begin
    using .NLCBench: NLCGrid
    g = NLCGrid.molecular_grid(; nrad = 12, nang = 20)
    @test 0 < length(g) <= 4 * 12 * 20
    @test all(>(0), g.w) && all(>(0), g.n) && all(>=(0), g.sigma)
    @test NLCGrid.density_decades(g) > 16
    path = NLCGrid.write_grid(tempname(), g)
    @test startswith(readline(path), "#")
    g2 = NLCGrid.read_grid(path)
    @test g2.r == g.r && g2.w == g.w && g2.n == g.n && g2.sigma == g.sigma
    # The density is a sum of exponentials, so n = 0 only past underflow and |∇n|² <= (2 ζ_max n)² * 4.
    @test all(g.sigma .<= (2 * 1.3 * 4) .^ 2 .* g.n .^ 2)
    bad = tempname()
    write(bad, "1 2 3 4 5\n")
    @test_throws "expected 6 columns" NLCGrid.read_grid(bad)
    # Deterministic: a second generation is identical.
    @test NLCGrid.molecular_grid(; nrad = 12, nang = 20).n == g.n
end

@testitem "bench limit: counts of a known loop, the pair loop's counts against its native code, and the limit" setup = [NLCBench] begin
    using .NLCBench: NLCLimit
    # A hand-written loop of 2 pairs per iteration in 2 lanes: one vector each of fmul, a contracted
    # fmul/fadd pair, an fma, a fdiv, a negate and a store.
    ir = """
    vector.body:
      %index = phi i64 [ 0, %vector.ph ], [ %index.next, %vector.body ]
      %a = load <2 x double>, ptr %p, align 8
      %b = fmul <2 x double> %a, %a
      %c = fmul contract <2 x double> %a, %b
      %d = fadd reassoc contract <2 x double> %c, %b
      %e = call <2 x double> @llvm.fma.v2f64(<2 x double> %a, <2 x double> %b, <2 x double> %d)
      %f = fdiv <2 x double> splat (double 1.000000e+00), %e
      %g = fsub <2 x double> zeroinitializer, %f
      store <2 x double> %g, ptr %p, align 8
      %index.next = add nuw i64 %index, 2
      br i1 %x, label %middle.block, label %vector.body

    middle.block:
      ret void
    """
    c = NLCLimit.pair_counts(ir)
    @test (c.fma, c.mul, c.add, c.neg, c.div, c.load, c.store) == (2.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0)
    @test c.pairs_per_iteration == 2 && c.lanes == 2
    @test_throws "no vectorized-or-scalar loop" NLCLimit.pair_counts("top:\n  ret void\n")

    # The pair loop of the order-1 potential: one division per pair, and the IR counts equal the
    # instructions of the host's assembly loop.
    ir, mn = NLCBench.pair_loop_artifacts()
    c = NLCLimit.pair_counts(ir)
    @test c.div == 1.0 && c.sqrt == 0.0 && c.gather == 0.0
    @test c.load > 0 && c.store == 3.0
    cls(rx) = sum((v for (k, v) in mn if occursin(rx, k)); init = 0)
    perpair(k) = k * c.lanes / c.pairs_per_iteration
    if Sys.ARCH === :aarch64
        @test perpair(cls(r"^fmla\.")) == c.fma
        @test perpair(cls(r"^fmul\.")) == c.mul
        @test perpair(cls(r"^f(add|sub)\.")) == c.add + c.neg
        @test perpair(cls(r"^fdiv\.")) == c.div
    else
        @test perpair(cls(r"^vfn?madd")) == c.fma
        @test perpair(cls(r"^vmulpd")) == c.mul
        @test perpair(cls(r"^v(add|sub)pd")) == c.add + c.neg
        @test perpair(cls(r"^vdivpd")) == c.div
    end

    # The Zen 5 limit is the larger of the unit times; with one division per pair the floating-point units bind.
    z = NLCLimit.zen5_rates()
    t = NLCLimit.pair_time(c, z)
    @test t.unit === :fma_mul && t.divide == c.div / z.divide && t.fma_mul == c.fma / z.fma + c.mul / z.mul
    @test t.ns == max(t.fma_mul, t.add, t.divide)
    # At the limit's own pair rate the share is 1.
    @test NLCLimit.share(c, z, 1.0e9 / t.ns) ≈ 1.0
    @test NLCLimit.pairs(5) == 10
end

@testitem "bench micro: the unit kernels stay finite and their signatures are strict" setup = [NLCBench] tags = [:checks] begin
    using .NLCBench: NLCMicro
    using StrictModeTest
    for op in (NLCMicro.FMA(), NLCMicro.Mul(), NLCMicro.Add(), NLCMicro.Div()), N in (2, 4)
        s = NLCMicro.run_op(op, Val(N), 1000, 1.0)
        @test all(isfinite, (v.value for chain in s for v in chain))
    end
    sigs = [(NLCMicro.run_op, (T, Val{N}, Int, Float64)) for T in (NLCMicro.FMA, NLCMicro.Mul, NLCMicro.Add, NLCMicro.Div) for N in (2, 4)]
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end

@testitem "bench micro: Float32 lanes and the square-root kernel stay finite and strict" setup = [NLCBench] tags = [:checks] begin
    using .NLCBench: NLCMicro
    using StrictModeTest
    ops = (NLCMicro.FMA, NLCMicro.Mul, NLCMicro.Add, NLCMicro.Div, NLCMicro.Sqrt)
    for T in (Float64, Float32), op in ops, N in (1, 2, 4)
        s = NLCMicro.run_op(T, op(), Val(N), 1000, 1.0)
        @test eltype(first(s)) === VecElement{T}
        @test all(isfinite, (v.value for chain in s for v in chain))
    end
    sigs = [(NLCMicro.run_op, (Type{T}, op, Val{N}, Int, Float64)) for T in (Float64, Float32) for op in ops for N in (1, 4)]
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end

@testitem "bench limit: the regions of a vdW-DF1 pair and the limit from them" setup = [NLCBench] begin
    using .NLCBench: NLCLimit
    tab = PureXC.VDW_KERNEL_TABLE
    pts = [(0.3, 0.2) => :small, (1.5, 2.5) => :large, (5.0, 40.0) => :large, (300.0, 2.0) => :cont, (250.0, 250.0) => :asymptote]
    @test all(((d, r),) -> NLCLimit.region_of(tab, d...) === NLCLimit.region_of(tab, Float32.(d)...) === r, pts)
    for T in (Float64, Float32), k in (Val(0), Val(1))
        @test all(((d, r),) -> NLCLimit.region_pair(Val(r), tab, T.(d)..., k)[1] === PureXC.vdw_kernel(tab, T.(d)...).phi, pts)
        @test all(((d, r),) -> NLCLimit.region_pair(Val(r), tab, T.(d)..., Val(1))[d[1] >= d[2] || r in (:small, :asymptote) ? 2 : 3] === PureXC.vdw_kernel(tab, T.(d)...).dphi_dd1, pts)
    end

    # Fractions of sampled pairs sum to one and are reproducible.
    x = collect(range(0.0, 8.0; length = 40)); q0 = collect(range(0.5, 2.0; length = 40))
    f = NLCLimit.region_fractions(tab, x, zero(x), zero(x), q0, 5000, 3)
    @test sum(values(f)) ≈ 1 && f == NLCLimit.region_fractions(tab, x, zero(x), zero(x), q0, 5000, 3)

    # The limit is the fraction-weighted time of the regions and the two measured parts; a sqrt-bound count takes the sqrt unit.
    rates = NLCLimit.Rates("test", 10.0, 10.0, 10.0, 1.0, false, 0.5)
    c = NLCLimit.Counts(0, 0, 0, 0, 0, 3, 0, 0, 0, 1, 1)
    @test NLCLimit.pair_time(c, rates).unit === :sqrt && NLCLimit.pair_time(c, rates).ns == 6.0
    regions = Dict(r => c for r in NLCLimit.REGIONS)
    frac = Dict(:small => 0.5, :large => 0.25, :cont => 0.25, :asymptote => 0.0)
    lim = NLCLimit.vdw_pair_limit(regions, frac, rates; grouping_ns = 2.0, memory_ns = 1.0)
    @test lim.arithmetic_ns == 6.0 && lim.ns == 9.0

    # The measured parts: the blocks of sampled pairs, and coordinates moved into a few cells at the same place within the cell.
    ws = nlc_workspace(vdw_df1(), 600)
    r = [10.0 * sin(i * j) for i in 1:3, j in 1:600]
    nlc_prepare!(ws, vdw_df1(), Val(0), r, ones(600), fill(0.1, 600), fill(0.01, 600))
    blocks = NLCLimit.sample_pairs(ws, 1000)
    @test length(blocks) == 3 && all(b -> all(>(0), b[1]), blocks)
    far, near = NLCLimit.large_coordinates(tab, blocks, false), NLCLimit.large_coordinates(tab, blocks, true)
    @test length(far) == length(near) > 0 && all(((s, t),) -> all(<(8), s) && all(<(4), t), near)
    @test all(((a, b),) -> all(isapprox.(a[1] .- floor.(a[1]), b[1] .- floor.(b[1]); atol = 1.0e-12)), zip(far, near))
end

# The region fractions of a bench cell sample the kept points of the workspace only: its vectors are as
# long as its capacity, and the entries past `nkept` are not points of the grid.
@testitem "bench limit: region fractions sample only the kept points" setup = [NLCBench] begin
    using .NLCBench: NLCLimit
    tab = PureXC.VDW_KERNEL_TABLE
    term = vdw_df1()
    ws = nlc_workspace(term, 20)
    N = 10
    r = zeros(3, N)
    r[1, :] .= 0.001 .* (1:N)
    kept = nlc_prepare!(ws, term, Val(0), r, ones(N), fill(0.1, N), fill(0.01, N))
    @test kept == N
    # Entries past nkept placed where every pair with a kept point is in the asymptote region.
    ws.x[(N + 1):end] .= 1.0e6
    ws.p[1][(N + 1):end] .= 50.0
    f = NLCLimit.kept_region_fractions(tab, ws, 2000, 3)
    @test f[:small] == 1.0
    @test f == NLCLimit.region_fractions(tab, ws.x[1:N], ws.y[1:N], ws.z[1:N], ws.p[1][1:N], 2000, 3)
end
