# The helpers of the nonlocal benchmarks (`bench/nlc_grid.jl`, `bench/nlc_limit.jl`,
# `bench/nlc_micro.jl`): the grid file, the micro-kernels.

@testmodule NLCBench begin
    using PureXC
    const BENCH = joinpath(pkgdir(PureXC), "bench")
    include(joinpath(BENCH, "nlc_grid.jl"))
    include(joinpath(BENCH, "nlc_limit.jl"))
    include(joinpath(BENCH, "nlc_micro.jl"))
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
