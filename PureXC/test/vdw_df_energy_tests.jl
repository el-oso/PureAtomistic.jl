# The vdW-DF1 pair sum on grids (`src/nlc/vdw_df.jl`); the diagonal term is omitted.

# The discrete energy of a grid in any number type, with the interpolated kernel and no diagonal term;
# with `Taylor` inputs, its derivatives.
@testmodule VdWGrid begin
    using PureXC, PureTaylor, Random

    function energy(term, r, w, n, g)
        keep = findall(>=(term.density), map(value, n))
        p = Dict(i => PureXC._vdw_q0(term, n[i], g[i]) for i in keep)
        E = zero(first(values(p))) * zero(w[1])
        for i in keep, j in keep
            i == j && continue
            R2 = (r[1, i] - r[1, j])^2 + (r[2, i] - r[2, j])^2 + (r[3, i] - r[3, j])^2
            Φ = PureXC._nlc_pair(term, Val(0), R2, (p[i],), (p[j],)).phi
            E += w[i] * n[i] * w[j] * n[j] * Φ / 2
        end
        return E
    end

    # ∂E/∂n_i and ∂E/∂γ_i of the BigFloat energy by first-order PureTaylor in (n_i, γ_i).
    function gradient(term, r, w, n, g)
        B = BigFloat
        tb = PureXC.vdw_df1(B; density_threshold = B(term.density))
        rb, wb, nb, gb = B.(r), B.(w), B.(n), B.(g)
        dn, dg = similar(nb), similar(gb)
        for i in eachindex(nb)
            ns = [variable(Val(2), Val(1), Val(1), nb[j], j == i ? one(B) : zero(B)) for j in eachindex(nb)]
            gs = [variable(Val(2), Val(1), Val(2), gb[j], j == i ? one(B) : zero(B)) for j in eachindex(gb)]
            d = derivatives(energy(tb, rb, wb, ns, gs), (one(B), one(B)))
            dn[i], dg[i] = d[2], d[3]
        end
        return dn, dg
    end

    function cluster(N; seed = 1)
        rng = MersenneTwister(seed)
        return (
            r = 4 .* rand(rng, 3, N), w = 0.2 .+ rand(rng, N),
            n = exp10.(-3 .+ 3 .* rand(rng, N)), g = exp10.(-6 .+ 4 .* rand(rng, N)),
        )
    end

    function run(term, k, grid)
        N = length(grid.w)
        T = PureXC._nlc_number_type(term)
        out = k == Val(0) ? (; e = zeros(T, N)) : (; e = zeros(T, N), vrho = zeros(T, N), vsigma = zeros(T, N))
        E = nlc_evaluate!(out, nlc_workspace(term, N), term, k, grid.r, grid.w, grid.n, grid.g)
        return E, out
    end
end

@testitem "vdW-DF energy and potential equal the discrete energy of the interpolated kernel" setup = [VdWGrid, RoundingBoundSupport] begin
    term = PureXC.vdw_df1()
    tb = PureXC.vdw_df1(BigFloat)
    for (N, seed) in ((14, 1), (12, 2), (6, 3))
        grid = VdWGrid.cluster(N; seed)
        E, out = VdWGrid.run(term, Val(1), grid)
        Eb = VdWGrid.energy(tb, big.(grid.r), big.(grid.w), big.(grid.n), big.(grid.g))
        @test abs(E - Eb) <= 16 * N * eps() * abs(Eb)
        @test abs(sum(grid.w .* out.e) - E) <= 4 * N * eps() * abs(E)
        dn, dg = VdWGrid.gradient(term, grid.r, grid.w, grid.n, grid.g)
        # Per entry: the first-order rounding bound of `scans/rounding_bound.jl`.
        ws = nlc_workspace(term, N)
        nlc_prepare!(ws, term, Val(1), grid.r, grid.w, grid.n, grid.g)
        @test ws.nkept == N
        bound = RoundingBoundSupport.RoundingBound.entry_bounds(term, ws)
        for i in 1:N
            @test abs(grid.w[i] * out.vrho[i] - dn[i]) <= grid.w[i] * bound.vrho[i]
            @test abs(grid.w[i] * out.vsigma[i] - dg[i]) <= grid.w[i] * bound.vsigma[i]
        end
        E0, out0 = VdWGrid.run(term, Val(0), grid)
        @test E0 == E && out0.e == out.e
    end
end

@testitem "vdW-DF never calls the plain kernel at R = 0" setup = [VdWGrid] begin
    term = PureXC.vdw_df1()
    tab = PureXC.VDW_KERNEL_TABLE
    @test_throws "both arguments are zero" PureXC.vdw_kernel(tab, 0.0, 0.0)
    @test_throws DomainError PureXC._nlc_pair(term, Val(0), 0.0, (1.0,), (1.0,))
    # One point has no pair: the diagonal term is omitted, so every output is zero; in the block loops of the hardware types and in the plain loop.
    grid = (r = zeros(3, 1), w = [0.4], n = [0.3], g = [0.2])
    # Two distinct points at one position make the pair kernel throw.
    two = (r = zeros(3, 2), w = [0.4, 0.4], n = [0.3, 0.3], g = [0.2, 0.2])
    for t in (term, PureXC.vdw_df1(Float32), PureXC.vdw_df1(BigFloat))
        E, out = VdWGrid.run(t, Val(1), grid)
        E0, out0 = VdWGrid.run(t, Val(0), grid)
        @test iszero(E) && iszero(E0) && iszero(out.e) && iszero(out.vrho) && iszero(out.vsigma) && iszero(out0.e)
        @test_throws DomainError VdWGrid.run(t, Val(0), two)
        @test_throws DomainError VdWGrid.run(t, Val(1), two)
    end
end

@testitem "vdW-DF thresholds and generic indexing" setup = [VdWGrid] begin
    using OffsetArrays
    term = PureXC.vdw_df1()
    grid = VdWGrid.cluster(9; seed = 4)
    N = 9
    E, out = VdWGrid.run(term, Val(1), grid)
    # A point below the density threshold is left out and has zero outputs.
    low = (; r = grid.r, w = grid.w, n = copy(grid.n), g = grid.g)
    low.n[5] = 0.999e-15
    El, outl = VdWGrid.run(term, Val(1), low)
    keep = setdiff(1:N, 5)
    sub = (r = low.r[:, keep], w = low.w[keep], n = low.n[keep], g = low.g[keep])
    Es, outs = VdWGrid.run(term, Val(1), sub)
    @test iszero(outl.e[5]) && iszero(outl.vrho[5]) && iszero(outl.vsigma[5])
    @test outl.vrho[keep] == outs.vrho && outl.e[keep] == outs.e && El == Es
    # Offset axes on every array.
    r = OffsetArray(grid.r, 0:2, 4:12)
    o = (; e = OffsetArray(zeros(N), 4:12), vrho = OffsetArray(zeros(N), 4:12), vsigma = OffsetArray(zeros(N), 4:12))
    Eo = nlc_evaluate!(o, nlc_workspace(term, N), term, Val(1), r, OffsetArray(grid.w, 4:12), OffsetArray(grid.n, 4:12), OffsetArray(grid.g, 4:12))
    @test Eo == E && collect(o.vrho) == out.vrho && collect(o.vsigma) == out.vsigma && axes(o.e) == (4:12,)
end

@testitem "vdW-DF strict signatures" tags = [:checks] begin
    using StrictModeTest
    sigs = Tuple[]
    for T in (Float32, Float64)
        F = PureXC.VdWDFCorrelation{T}
        P = NTuple{1, T}
        push!(sigs, (PureXC._vdw_q0, (F, T, T)))
        push!(sigs, (PureXC._nlc_point, (F, Val{0}, T, T)))
        push!(sigs, (PureXC._nlc_point, (F, Val{1}, T, T)))
        push!(sigs, (PureXC._nlc_pair, (F, Val{0}, T, P, P)))
        push!(sigs, (PureXC._nlc_pair, (F, Val{1}, T, P, P)))
        push!(sigs, (PureXC._nlc_omit_diagonal, (F,)))
    end
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end

# The grid layer with the vdW-DF term, at Float32 and Float64, as the VV10 entry points are proved.
@testitem "vdW-DF grid layer: StrictMode signatures" tags = [:checks] begin
    using StrictModeTest
    for T in (Float32, Float64)
        term = PureXC.VdWDFCorrelation{T}
        ws = PureXC.NLCWorkspace{T, 1}
        V, M = Vector{T}, Matrix{T}
        out0 = @NamedTuple{e::V}
        out1 = @NamedTuple{e::V, vrho::V, vsigma::V}
        outp = @NamedTuple{e::V, vrho::M, vsigma::M}
        bang = Tuple[]
        plain = Tuple[]
        for (k, out) in ((Val{0}, out0), (Val{1}, out1))
            push!(plain, (PureXC._nlc_row, (term, k, ws, Int)), (PureXC._nlc_point_outputs, (term, k, ws, Int, T, T)))
            push!(bang, (nlc_prepare!, (ws, term, k, M, V, V, V)), (nlc_prepare!, (ws, term, k, M, V, M, M)))
            push!(bang, (nlc_accumulate!, (out, ws, term, k, UnitRange{Int})), (nlc_evaluate!, (out, ws, term, k, M, V, V, V)))
        end
        push!(bang, (nlc_accumulate!, (outp, ws, term, Val{1}, UnitRange{Int})), (nlc_evaluate!, (outp, ws, term, Val{1}, M, V, M, M)))
        fs = test_signatures([plain; bang]; guarantees = (:typestable, :noboxing))
        @test iszero(StrictModeTest.StrictMode.nfailures(fs))
        fs = test_signatures(bang; guarantees = (:noalloc,))
        @test iszero(StrictModeTest.StrictMode.nfailures(fs))
    end
end

# Float32 against the exact value) of the same function: `vdw_df1(BigFloat)` (128 bits) on the
# Float32 inputs, widened. Each entry's error is counted in eps(Float32) of its own exact value, and the
# largest error of an array against 16 eps(Float32) times the largest exact value of the array.
@testitem "vdW-DF Float32 and polarized grids" setup = [VdWGrid, RoundingBoundSupport] begin
    N = 40
    t64, t32, tb = PureXC.vdw_df1(), PureXC.vdw_df1(Float32), PureXC.vdw_df1(BigFloat)
    e32 = big(eps(Float32))
    for seed in (5, 6, 7)
        grid = VdWGrid.cluster(N; seed)
        g32 = map(a -> Float32.(a), grid)
        E32, o32 = VdWGrid.run(t32, Val(1), g32)
        Eb, ob = setprecision(BigFloat, 128) do
            VdWGrid.run(tb, Val(1), map(a -> big.(a), g32))
        end
        E64, o64 = VdWGrid.run(t64, Val(1), map(a -> Float64.(a), g32))
        @test isfinite(E32) && all(isfinite, o32.vrho) && all(isfinite, o32.vsigma)
        @test abs(big(E32) - Eb) <= 16 * e32 * abs(Eb)
        ws = nlc_workspace(t32, N)
        nlc_prepare!(ws, t32, Val(1), g32.r, g32.w, g32.n, g32.g)
        @test ws.nkept == N
        bound = RoundingBoundSupport.RoundingBound.entry_bounds(t32, ws)
        for name in (:e, :vrho, :vsigma)
            got, want = getfield(o32, name), getfield(ob, name)
            err = abs.(big.(got) .- want)
            @test all(i -> err[i] <= getfield(bound, name)[i], eachindex(want))
            @test maximum(err) <= 16 * e32 * maximum(abs, want)
            # The error of an array in units of the eps of its number type, against the same quantity of the Float64
            # run on the same inputs: the algorithm loses no more than its conditioning costs in either type.
            err64 = abs.(big.(getfield(o64, name)) .- want)
            @test maximum(err) / (e32 * maximum(abs, want)) <= 4 * max(maximum(err64) / (big(eps()) * maximum(abs, want)), 1)
        end
    end
    # Polarized: the same outputs in the layout of xc_evaluate!.
    grid = VdWGrid.cluster(N; seed = 5)
    ρ = vcat((grid.n ./ 2)', (grid.n ./ 2)')
    σ = vcat((grid.g ./ 4)', (grid.g ./ 4)', (grid.g ./ 4)')
    E, out = VdWGrid.run(t64, Val(1), grid)
    op = (; e = zeros(N), vrho = zeros(2, N), vsigma = zeros(3, N))
    Ep = nlc_evaluate!(op, nlc_workspace(t64, N), t64, Val(1), grid.r, grid.w, ρ, σ)
    @test Ep == E && op.e == out.e && op.vrho[1, :] == out.vrho == op.vrho[2, :]
    @test op.vsigma[2, :] == 2 .* out.vsigma
end

@testitem "vdW-DF1 is the nonlocal term of pbe_vdw and b88_vdw" setup = [VdWGrid] begin
    for build in (pbe_vdw, b88_vdw), T in (Float64, Float32)
        @test nonlocal_term(build(T)) isa PureXC.VdWDFCorrelation{T}
    end
    # The semilocal outputs do not depend on the nonlocal term, bit for bit.
    ρ = [0.01, 0.2, 1.3, 0.05]
    σ = [1.0e-4, 0.3, 0.9, 2.0e-3]
    for build in (pbe_vdw, b88_vdw)
        f = build()
        plain = XC(f.terms)
        for k in (Val(0), Val(1))
            @test xc_evaluate!(xc_outputs(f, k, ρ, σ), f, k, ρ, σ) == xc_evaluate!(xc_outputs(plain, k, ρ, σ), plain, k, ρ, σ)
        end
    end
    # nlc_evaluate! with the term of the functional is the direct call.
    grid = VdWGrid.cluster(14; seed = 1)
    term = nonlocal_term(pbe_vdw())
    E, out = VdWGrid.run(term, Val(1), grid)
    out2 = (; e = zeros(14), vrho = zeros(14), vsigma = zeros(14))
    E2 = nlc_evaluate!(out2, nlc_workspace(nonlocal_term(b88_vdw()), 14), nonlocal_term(b88_vdw()), Val(1), grid.r, grid.w, grid.n, grid.g)
    @test E2 == E && out2 == out
end

# The committed 300-point cluster of `scans/vdw_grid_reference.jl`: E, e, vrho and vsigma with the exact
# kernel (quadrature values and derivatives, no table), diagonal omitted. The pair kernel of the table is
# within 3e-11 of the quadrature in value and 1e-9 in derivative (`vdW-DF kernel table matches the
# reference`), so the energy and energy density are bounded by 1e-10 and the potential entries by 1e-9 of
# the largest entry of their array; the plan's outer bound is 1e-6 relative.
@testitem "vdW-DF grid sums equal the committed exact-kernel reference" begin
    using TOML
    d = TOML.parsefile(joinpath(pkgdir(PureXC), "test", "scans", "data", "vdw_grid_reference.toml"))
    inp, ref = d["inputs"], d["vdw_df1"]
    r = vcat(Float64.(inp["x"])', Float64.(inp["y"])', Float64.(inp["z"])')
    w, n, g = Float64.(inp["w"]), Float64.(inp["n"]), Float64.(inp["gamma"])
    term = PureXC.vdw_df1(density_threshold = ref["threshold"])
    N = length(w)
    out = (; e = zeros(N), vrho = zeros(N), vsigma = zeros(N))
    E = nlc_evaluate!(out, nlc_workspace(term, N), term, Val(1), r, w, n, g)
    @test abs(E - ref["E"]) <= 1.0e-6 * abs(ref["E"])
    @test abs(E - ref["E"]) <= 1.0e-10 * abs(ref["E"])
    for (name, bound) in ((:e, 1.0e-10), (:vrho, 1.0e-9), (:vsigma, 1.0e-9))
        want = Float64.(ref[String(name)])
        got = getfield(out, name)
        @test maximum(abs, got .- want) <= 1.0e-6 * maximum(abs, want)
        @test maximum(abs, got .- want) <= bound * maximum(abs, want)
    end
end

# The trait methods have constant bodies; calling them through an abstractly typed reference runs the
# methods themselves, which the compiler would otherwise fold away.
@testitem "vdW-DF term traits" begin
    for T in (Float64, Float32)
        term = Ref{Any}(vdw_df1(T))
        @test PureXC._nlc_nparams(term[]) == 1
        @test PureXC._nlc_omit_diagonal(term[]) === true
    end
    other = Ref{Any}(vv10())
    @test PureXC._nlc_omit_diagonal(other[]) === false
end

# The loops over blocks of pairs (`src/nlc/vdw_block.jl`).
@testitem "vdW-DF blocks: every pair equals vdw_kernel" begin
    using Random
    tab = PureXC.VDW_KERNEL_TABLE
    rng = MersenneTwister(3)
    n = PureXC._BLOCK
    for T in (Float64, Float32)
        memory = PureXC._BlockMemory{T}()
        GC.@preserve memory begin
            c = PureXC._block(memory)
            @test length(c.R) == n
            @test_throws BoundsError c.phi[n + 1]
            @test_throws BoundsError c.phi[0] = zero(T)
            # Arguments in every region, some far out; and blocks of one region alone, of which the other lists stay empty.
            spread(lo, hi) = T.(exp.(log(lo) .+ rand(rng, n) .* log(hi / lo)))
            for (a, b) in ((spread(1.0e-3, 1.0e3), spread(1.0e-3, 1.0e3)), (spread(1.0e-4, 0.4), spread(1.0e-4, 0.4)), (spread(30, 1.0e9), spread(30, 1.0e9)), (spread(1, 190), spread(0.1, 20)), (spread(0.1, 20), spread(201, 1.0e12)))
                for m in (1, 7, n), k in (Val(1), Val(0))
                    c.d1[1:m] = a[1:m]
                    c.d2[1:m] = b[1:m]
                    PureXC._kernel_pairs!(c, tab, m, k)
                    # The same steps on the same numbers: the values are equal, not only close.
                    @test all(p -> c.phi[p] == PureXC.vdw_kernel(tab, a[p], b[p]).phi, 1:m)
                    k isa Val{1} || continue
                    @test all(p -> c.g1[p] == PureXC.vdw_kernel(tab, a[p], b[p]).dphi_dd1, 1:m)
                    @test all(p -> c.g2[p] == PureXC.vdw_kernel(tab, b[p], a[p]).dphi_dd1, 1:m)
                end
            end
            c.d1[1:3] = T[1, 0, 2]
            c.d2[1:3] = T[1, 0, 2]
            @test_throws "both arguments are zero" PureXC._kernel_pairs!(c, tab, 3, Val(1))
        end
    end
end

@testitem "vdW-DF blocks: half sum, row sums and ranges of points" begin
    using Random
    rng = MersenneTwister(8)
    # More than two blocks of points, over distances and densities that reach all four regions; point 100 lies below the threshold.
    N = 600
    r, w = 30 .* rand(rng, 3, N), 0.2 .+ rand(rng, N)
    n, g = exp10.(-6 .+ 7 .* rand(rng, N)), zeros(N)
    g .= exp10.(-2 .+ 2 .* rand(rng, N)) .* n .^ (8 / 3)
    n[100] = 1.0e-16
    tab = PureXC.VDW_KERNEL_TABLE
    for T in (Float64, Float32)
        term = vdw_df1(T)
        x = map(a -> T.(a), (r, w, n, g))
        ws = nlc_workspace(term, N)
        output() = (; e = zeros(T, N), vrho = zeros(T, N), vsigma = zeros(T, N))
        whole, rows = output(), output()
        E = nlc_evaluate!(whole, ws, term, Val(1), x...)
        nlc_accumulate!(rows, ws, term, Val(1), 1:N)
        # The sums of |terms| of each point, by the pair function one pair at a time.
        K = ws.nkept
        @test K == N - 1
        seen = zeros(Int, 4)
        A, B, sA, sB = zeros(K), zeros(K), zeros(K), zeros(K)
        for i in 1:K, j in 1:K
            i == j && continue
            R2 = (ws.x[i] - ws.x[j])^2 + (ws.y[i] - ws.y[j])^2 + (ws.z[i] - ws.z[j])^2
            p = PureXC._nlc_pair(term, Val(1), R2, (ws.p[1][i],), (ws.p[1][j],))
            a, b = Float64(ws.q[j]) * p.phi, Float64(ws.q[j]) * p.dphi[1]
            A[i] += a
            B[i] += b
            sA[i] += abs(a)
            sB[i] += abs(b)
            d1, d2 = sqrt(R2) * ws.p[1][i], sqrt(R2) * ws.p[1][j]
            seen[d1 + d2 < tab.smax ? 1 : min(d1, d2) >= tab.dasym ? 2 : max(d1, d2) > tab.hi_cont ? 3 : 4] += 1
        end
        @test all(>(100), seen)
        for out in (whole, rows), i in 1:N
            s = ws.slot[i]
            if iszero(s)
                @test iszero(out.e[i]) && iszero(out.vrho[i]) && iszero(out.vsigma[i])
                continue
            end
            # At most K additions, in any order, of terms that carry a few roundings each: (K + 32) eps(T) times the sum of their sizes.
            u = (K + 32) * eps(T)
            nd, dn, dg = Float64(ws.n[s]), Float64(ws.dn[1][s]), Float64(ws.dg[1][s])
            @test abs(out.e[i] - nd * A[s] / 2) <= u * nd * sA[s]
            @test abs(out.vrho[i] - (A[s] + nd * dn * B[s])) <= u * (sA[s] + abs(nd * dn) * sB[s])
            @test abs(out.vsigma[i] - nd * dg * B[s]) <= u * abs(nd * dg) * sB[s]
        end
        # Order 0 gives the energies of order 1 to the bit.
        zero_order = (; e = zeros(T, N))
        @test nlc_evaluate!(zero_order, ws, term, Val(0), x...) == E && zero_order.e == whole.e
        # Any split of the points into ranges, each in its own task, gives the numbers of one call.
        nlc_prepare!(ws, term, Val(1), x...)
        for parts in (2, 5, 13)
            split_rows = output()
            ranges = [(div((q - 1) * N, parts) + 1):div(q * N, parts) for q in 1:parts]
            @sync for range in ranges
                Threads.@spawn nlc_accumulate!(split_rows, ws, term, Val(1), range)
            end
            @test split_rows == rows
        end
    end
end

@testitem "vdW-DF blocks: a call in a task with a stack of 256 KB" begin
    using Random
    # The work arrays of a call lie on the stack of its task: 32 KB in Float64, once per call, since no call nests another. A stack of
    # 256 KB is eight times that; a call that needs more ends in a stack overflow here.
    @test sizeof(PureXC._BlockMemory{Float32}) < sizeof(PureXC._BlockMemory{Float64}) <= 32 * 1024
    rng = MersenneTwister(8)
    N = 600
    r, w = 30 .* rand(rng, 3, N), 0.2 .+ rand(rng, N)
    n = exp10.(-6 .+ 7 .* rand(rng, N))
    g = exp10.(-2 .+ 2 .* rand(rng, N)) .* n .^ (8 / 3)
    for T in (Float64, Float32)
        term = vdw_df1(T)
        x = map(a -> T.(a), (r, w, n, g))
        ws = nlc_workspace(term, N)
        output() = (; e = zeros(T, N), vrho = zeros(T, N), vsigma = zeros(T, N))
        function both()
            whole, rows = output(), output()
            nlc_evaluate!(whole, ws, term, Val(1), x...)
            nlc_accumulate!(rows, ws, term, Val(1), 1:N)
            return whole, rows
        end
        # The first call compiles, which needs a stack of its own size.
        expected = both()
        @test fetch(schedule(Task(both, 256 * 1024))) == expected
    end
end

@testitem "vdW-DF blocks: StrictMode signatures" tags = [:checks] begin
    using StrictModeTest
    bang = Tuple[]
    for T in (Float32, Float64), k in (Val{0}, Val{1})
        ws = PureXC.NLCWorkspace{T, 1}
        push!(bang, (PureXC._nlc_half_sums!, (PureXC.VdWDFCorrelation{T}, k, ws)), (PureXC._vdw_row!, (PureXC._Block{T}, k, ws, Int)))
    end
    fs = test_signatures(bang; guarantees = (:typestable, :noboxing, :noalloc))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end
