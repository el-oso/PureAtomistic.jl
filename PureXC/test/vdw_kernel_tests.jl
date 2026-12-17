# The vdW-DF kernel reference of `scans/vdw_kernel_reference.jl`.

@testmodule VdWReference begin
    include(joinpath(@__DIR__, "scans", "vdw_kernel_generator.jl"))
    include(joinpath(@__DIR__, "scans", "vdw_kernel_hermite.jl"))
end

@testitem "vdW-DF reference kernel: value, symmetry, asymptote" setup = [VdWReference] begin
    V = VdWReference.VdWKernelReference
    cfg = V.default_config(Float64)
    @test V.kernel_phi(1.0, 1.0, cfg) ≈ 0.117473288971811 rtol = 1.0e-12
    @test V.kernel_phi(0.3, 2.0, cfg) ≈ V.kernel_phi(2.0, 0.3, cfg) rtol = 1.0e-12
    C = 12 * (4π / 9)^3
    for (d, dp) in ((30.0, 25.0), (40.0, 40.0))
        asym = -C / (d^2 * dp^2 * (d^2 + dp^2))
        @test V.kernel_phi(d, dp, cfg) ≈ asym rtol = 1.0e-2
    end
end

# [D04]: the integral of 4π D² φ(D, D) over all D vanishes. The terms below and beyond D = 40 are each
# about 1e-3 in magnitude.
@testitem "vdW-DF reference kernel: uniform-gas sum rule" setup = [VdWReference] begin
    V = VdWReference.VdWKernelReference
    below, tail, total = V.sum_rule()
    @test abs(below) > 1.0e-3 && abs(tail) > 1.0e-3
    @test abs(total) < 1.0e-9
end

@testitem "vdW-DF reference kernel: strict signatures" tags = [:checks] setup = [VdWReference] begin
    using StrictModeTest
    V = VdWReference.VdWKernelReference
    sigs = Tuple[]
    # BigFloat fails :noboxing even for `x -> x * x + 1` (heap-allocated number type), so only Float64 is proved.
    for T in (Float64,)
        push!(sigs, (V.kernel_phi, (T, T, V.Config)))
        push!(sigs, (V.nu_of, (T, T, T)))
        push!(sigs, (V.cos_minus_sinc, (T,)))
        push!(sigs, (V.gauss_legendre, (Type{T}, Int)))
        push!(sigs, (V.panel_nodes, (Vector{T}, V.Config)))
        push!(sigs, (V.graded_edges, (T, T, T, T, T)))
        push!(sigs, (V.pair_form, (NTuple{4, Complex{T}},)))
    end
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end

# The table of `src/nlc/vdw_kernel.jl` against the reference kernel. The reference is Float64 where
# max(d, d′) ≥ 0.5 and 128-bit BigFloat below (Float64 loses digits there).
@testitem "vdW-DF kernel table matches the reference" setup = [VdWReference] begin
    using Random
    V = VdWReference.VdWKernelReference
    G = VdWReference.VdWKernelGenerator
    tab = PureXC.VDW_KERNEL_TABLE
    rng = MersenneTwister(11)
    cfg = V.default_config(Float64)
    worst = Ref(0.0)
    for _ in 1:150
        hi = exp(log(0.5) + rand(rng) * log(400.0))
        lo = min(expm1(rand(rng) * log1p(30.0)), hi)
        hi + lo < 1 && continue
        want = V.kernel_phi(hi, lo, cfg)
        got = PureXC.vdw_kernel(tab, hi, lo).phi
        R = hi^2 * (hi^2 + lo^2) * (1 + lo^2)
        worst[] = max(worst[], abs(got - want) * R / max(abs(want) * R, 1.0))
    end
    @test worst[] < 3.0e-11
    # Above the large grid the table continues ψ in 1/d²; the reference is noise-limited there.
    worst[] = 0.0
    for _ in 1:30
        hi = exp(log(200.0) + rand(rng) * log(15.0))
        lo = expm1(rand(rng) * log1p(24.0))
        want = V.kernel_phi(hi, lo, cfg)
        got = PureXC.vdw_kernel(tab, hi, lo).phi
        R = hi^2 * (hi^2 + lo^2) * (1 + lo^2)
        worst[] = max(worst[], abs(got - want) * R / max(abs(want) * R, 1.0))
    end
    @test worst[] < 1.0e-9
    for _ in 1:6
        S = 10^(-6 + 6 * rand(rng))
        r = sqrt(rand(rng)^2)
        d1 = S * (1 + r) / 2
        d2 = S * (1 - r) / 2
        want = setprecision(BigFloat, 128) do
            Float64(V.kernel_phi(BigFloat(d1), BigFloat(d2), G.BIG_CONFIG))
        end
        @test PureXC.vdw_kernel(tab, d1, d2).phi ≈ want rtol = 1.0e-11
    end
end

@testitem "vdW-DF kernel table is symmetric and continuous" setup = [VdWReference] begin
    using Random
    tab = PureXC.VDW_KERNEL_TABLE
    K = PureXC.vdw_kernel
    rng = MersenneTwister(5)
    for _ in 1:2000
        a = exp(randn(rng) * 3)
        b = exp(randn(rng) * 3)
        a + b > 0 || continue
        @test K(tab, a, b).phi === K(tab, b, a).phi
    end
    @test K(tab, 0.0, 1.0).phi === K(tab, 1.0, 0.0).phi
    # The small region ends at S = 1, the asymptote starts at d′ = 24 and the large grid ends at d = 200.
    for w in (0.0, 0.2, 0.7, 0.99)
        r = sqrt(w)
        a = K(tab, (1 - 1.0e-12) * (1 + r) / 2, (1 - 1.0e-12) * (1 - r) / 2)
        b = K(tab, (1 + 1.0e-12) * (1 + r) / 2, (1 + 1.0e-12) * (1 - r) / 2)
        @test abs(a.phi - b.phi) < 1.0e-9 * abs(a.phi)
        @test abs(a.dphi_dd1 - b.dphi_dd1) < 5.0e-9 * abs(a.dphi_dd1)
    end
    for hi in (24.0, 30.0, 60.0, 150.0)
        a = K(tab, hi, 24 * (1 - 1.0e-12))
        b = K(tab, hi, 24 * (1 + 1.0e-12))
        @test abs(a.phi - b.phi) < 1.0e-10 * abs(a.phi)
        @test abs(a.dphi_dd1 - b.dphi_dd1) < 1.0e-10 * abs(a.dphi_dd1)
    end
    for lo in (0.3, 4.0, 12.0)
        a = K(tab, 200 * (1 - 1.0e-12), lo)
        b = K(tab, 200 * (1 + 1.0e-12), lo)
        @test abs(a.phi - b.phi) < 1.0e-10 * abs(a.phi)
        @test abs(a.dphi_dd1 - b.dphi_dd1) < 1.0e-8 * abs(a.dphi_dd1)
    end
    @test_throws "both arguments are zero" K(tab, 0.0, 0.0)
end

# The partial derivative of the table against the derivative of the quadrature by PureTaylor, through
# the weights of the integrals (Float64 in the large region, 128-bit BigFloat in the small one).
@testitem "vdW-DF kernel table derivative equals the differentiated quadrature" setup = [VdWReference] begin
    using Random, PureTaylor
    V = VdWReference.VdWKernelReference
    tab = PureXC.VDW_KERNEL_TABLE
    rng = MersenneTwister(3)
    cfg = V.default_config(Float64)
    for _ in 1:300
        d1 = exp(log(0.5) + rand(rng) * log(400.0))
        d2 = expm1(rand(rng) * log1p(30.0))
        d1 + d2 < 1 && continue
        p = V.kernel_phi(variable(Val(1), Val(1), Val(1), d1), d2, cfg)
        want = derivatives(p, (1.0,))[2]
        got = PureXC.vdw_kernel(tab, d1, d2)
        @test got.dphi_dd1 ≈ want rtol = 1.0e-9 atol = 1.0e-9 * abs(value(p)) / max(d1, d2)
    end
    # The continuation above d = 200.
    for _ in 1:12
        d1 = exp(log(200.0) + rand(rng) * log(15.0))
        d2 = expm1(rand(rng) * log1p(30.0))
        p = V.kernel_phi(variable(Val(1), Val(1), Val(1), d1), d2, cfg)
        want = derivatives(p, (1.0,))[2]
        got = PureXC.vdw_kernel(tab, d1, d2)
        @test got.dphi_dd1 ≈ want rtol = 1.0e-9 atol = 1.0e-9 * abs(value(p)) / max(d1, d2)
    end
    # The small region, where the Float64 quadrature keeps its digits for max(d, d′) ≥ 0.1.
    for _ in 1:10
        S = 0.2 + 0.8 * rand(rng)
        r = rand(rng)
        d1 = S * (1 + r) / 2
        d2 = S * (1 - r) / 2
        p = V.kernel_phi(variable(Val(1), Val(1), Val(1), d1), d2, cfg)
        want = derivatives(p, (1.0,))[2]
        @test PureXC.vdw_kernel(tab, d1, d2).dphi_dd1 ≈ want rtol = 1.0e-9 atol = 1.0e-9 * abs(value(p)) / max(d1, d2)
    end
    # Below 0.1 the quadrature is differentiated in 128-bit BigFloat.
    G = VdWReference.VdWKernelGenerator
    for _ in 1:4
        S = 10^(-4 + 3 * rand(rng))
        r = rand(rng)
        d1 = S * (1 + r) / 2
        d2 = S * (1 - r) / 2
        want = setprecision(BigFloat, 128) do
            p = V.kernel_phi(variable(Val(1), Val(1), Val(1), BigFloat(d1)), BigFloat(d2), G.BIG_CONFIG)
            Float64(derivatives(p, (big(1.0),))[2])
        end
        @test PureXC.vdw_kernel(tab, d1, d2).dphi_dd1 ≈ want rtol = 1.0e-10
    end
end

# The small and continuation grids regenerate to the word, and nodes of the large grid recomputed by the
# generator equal the committed ones.
@testitem "vdW-DF kernel table regenerates" setup = [VdWReference] begin
    using Random
    H = VdWReference.VdWKernelHermite
    G = VdWReference.VdWKernelGenerator
    tab = PureXC.VDW_KERNEL_TABLE
    ser = H.read_small_series(H.SMALL_PATH)
    series = H.small_data(ser, tab.ns, tab.nw)
    @test series[(1:length(series)) .% 9 .!= 1] == tab.small[(1:length(series)) .% 9 .!= 1]
    @test H.cont_data(tab.nu, tab.nyc) == tab.cont
    rng = MersenneTwister(9)
    # Independent 128-bit quadrature at grid nodes of the small region.
    for _ in 1:6
        S = rand(rng, 1:(tab.ns - 1)) * tab.smax / tab.ns
        w = rand(rng, 1:(tab.nw - 1)) / tab.nw
        r = sqrt(w)
        want = setprecision(BigFloat, 128) do
            G.small_value(BigFloat, S, w) - 2 / BigFloat(π) * log(BigFloat(S))
        end
        got = PureXC.vdw_kernel(tab, S * (1 + r) / 2, S * (1 - r) / 2).phi
        @test got ≈ Float64(want) rtol = 1.0e-13
    end
    hx = (tab.x1 - tab.x0) / tab.nx
    hy = log1p(tab.dasym) / tab.ny
    for _ in 1:40
        i = rand(rng, 0:(tab.nx))
        j = rand(rng, 0:(tab.ny))
        node = H.large_grid_node(i, j, tab.nx, tab.ny)
        o = 9 * (i + (tab.nx + 1) * j)
        for m in 1:9
            @test tab.large[o + m] ≈ node[m] * hx^((m - 1) % 3) * hy^((m - 1) ÷ 3) rtol = 1.0e-13 atol = 1.0e-14
        end
    end
end

@testitem "vdW-DF kernel table strict signatures" tags = [:checks] begin
    using StrictModeTest
    TB = PureXC.VdWKernelTable
    sigs = Tuple[]
    for T in (Float32, Float64)
        push!(sigs, (PureXC.vdw_kernel, (TB, T, T)))
        push!(sigs, (PureXC._large_region, (TB, T, T)))
        push!(sigs, (PureXC._asymptote_partials, (T, T, T)))
        push!(sigs, (PureXC._quintic, (Vector{Float64}, Int, Int, T, T)))
        push!(sigs, (PureXC._cell_row, (Vector{Float64}, Int, T)))
    end
    DD = PureXC._DD
    V = Vector{Float64}
    append!(
        sigs, Tuple[
            (PureXC._dd_two_sum, (Float64, Float64)), (PureXC._dd_add, (DD, DD)), (PureXC._dd_neg, (DD,)), (PureXC._dd_scale, (Float64, DD)),
            (PureXC._dd_lin, (Float64, DD, Float64, DD, Float64, DD)), (PureXC._hermite_monomials, (DD, DD, DD, DD, DD, DD)),
            (PureXC._dd_node, (V, Int, Int)), (PureXC._node_offset, (Int, Int, Int)),
            (PureXC._cell_monomials!, (V, Int, V, Int, Int, Int)), (PureXC._vdw_cells, (V, Int, Int)),
        ]
    )
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end

# The monomial cells converted at load time reproduce, at the four corners of a cell, the nine node numbers
# of each corner (exact evaluation of the stored coefficients in 256-bit arithmetic), for cells of all three grids.
@testitem "vdW-DF kernel cells reproduce the node data" begin
    using Random
    tab = PureXC.VDW_KERNEL_TABLE
    rng = MersenneTwister(21)
    # ∂ᵃ_s ∂ᵇ_t of Σ c[k + 6l + 1] sᵏ tˡ at (s, t) ∈ {0, 1}².
    function corner(c, s, t, a, b)
        total = zero(BigFloat)
        for k in 0:5, l in 0:5
            fk = k >= a ? prod(k:-1:(k - a + 1); init = 1) * big(s)^(k - a) : zero(BigFloat)
            fl = l >= b ? prod(l:-1:(l - b + 1); init = 1) * big(t)^(l - b) : zero(BigFloat)
            total += big(c[k + 6l + 1]) * fk * fl
        end
        return total
    end
    setprecision(BigFloat, 256) do
        for (nodes, cells, n1, n2) in ((tab.small, tab.small_cells, tab.ns, tab.nw), (tab.large, tab.large_cells, tab.nx, tab.ny), (tab.cont, tab.cont_cells, tab.nu, tab.nyc))
            @test length(cells) == 36 * n1 * n2
            @test all(isfinite, cells)
            for _ in 1:12
                i = rand(rng, 0:(n1 - 1))
                j = rand(rng, 0:(n2 - 1))
                c = view(cells, (36 * (i + n1 * j) + 1):(36 * (i + n1 * j) + 36))
                scale = maximum(abs, c)
                for (di, dj) in ((0, 0), (1, 0), (0, 1), (1, 1)), a in 0:2, b in 0:2
                    node = nodes[9 * (i + di + (n1 + 1) * (j + dj)) + a + 3b + 1]
                    @test abs(corner(c, di, dj, a, b) - node) <= 1.0e-13 * (abs(node) + scale)
                end
            end
        end
    end
end

# The table reader, run at load time for the committed file, reads it again and rejects a damaged file.
@testitem "vdW-DF kernel table reader" begin
    path = joinpath(pkgdir(PureXC), "src", "nlc", "data", "vdw_kernel_table.bin")
    tab = PureXC._read_vdw_kernel_table(path)
    @test all(f -> getfield(tab, f) == getfield(PureXC.VDW_KERNEL_TABLE, f), fieldnames(PureXC.VdWKernelTable))
    bytes = read(path)
    mktempdir() do dir
        bad(name, b) = (p = joinpath(dir, name); write(p, b); p)
        @test_throws "expected the table header" PureXC._read_vdw_kernel_table(bad("a", bytes[9:end]))
        @test_throws "truncated data" PureXC._read_vdw_kernel_table(bad("b", bytes[1:(end - 8)]))
        @test_throws "trailing data" PureXC._read_vdw_kernel_table(bad("c", [bytes; zeros(UInt8, 8)]))
    end
end

@testitem "vdW-DF kernel table is finite and exact on the d′ = 0 edge" setup = [VdWReference] begin
    using Random, PureTaylor
    V = VdWReference.VdWKernelReference
    tab = PureXC.VDW_KERNEL_TABLE
    @test all(isfinite, tab.small)
    @test all(isfinite, tab.large)
    @test all(isfinite, tab.cont)
    rng = MersenneTwister(5)
    cfg = V.default_config(Float64)
    # d′ = 1e-9 stands for the edge: the quadrature at exactly d′ = 0 differs from its limit d′ → 0 by 2.4e-9
    # relative (measured at d = 3).
    for _ in 1:20
        d1 = exp(log(0.5) + rand(rng) * log(400.0))
        d2 = 1.0e-9
        p = V.kernel_phi(variable(Val(1), Val(1), Val(1), d1), d2, cfg)
        got = PureXC.vdw_kernel(tab, d1, d2)
        @test got.phi ≈ value(p) rtol = 3.0e-11
        @test got.dphi_dd1 ≈ derivatives(p, (1.0,))[2] rtol = 1.0e-9 atol = 1.0e-9 * abs(value(p)) / d1
    end
end
