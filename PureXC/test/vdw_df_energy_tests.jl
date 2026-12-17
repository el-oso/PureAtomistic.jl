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

    # The sums of the absolute values of the terms that form each entry, by the same pair terms as `energy`:
    # `sn[i]` and `sg[i]` of ∂E/∂n_i and ∂E/∂γ_i (a pair term w_i n_i w_j n_j Φ_ij of the full sum), `se[i]` of
    # e_i = (n_i/2) Σ_j w_j n_j Φ_ij. They scale the rounding error of a sum whose terms cancel: a sum of m
    # terms in precision ε is off by at most m ε Σ|terms|, so a bound relative to the size of the result is
    # not available for an entry that nearly cancels.
    function abs_scales(term, r, w, n, g)
        B = BigFloat
        keep = findall(>=(term.density), n)
        N = length(n)
        sn, sg, se = zeros(B, N), zeros(B, N), zeros(B, N)
        pt = [PureXC._nlc_point(term, Val(0), n[i], g[i]).p[1] for i in 1:N]
        for i in keep
            ni = variable(Val(2), Val(1), Val(1), B(n[i]), one(B))
            gi = variable(Val(2), Val(1), Val(2), B(g[i]), one(B))
            pi = PureXC._vdw_q0(term, ni, gi)
            for j in keep
                j == i && continue
                R2 = (r[1, i] - r[1, j])^2 + (r[2, i] - r[2, j])^2 + (r[3, i] - r[3, j])^2
                Φ = PureXC._nlc_pair(term, Val(0), R2, (pi,), (pt[j] + 0 * pi,)).phi
                d = derivatives(w[i] * ni * w[j] * n[j] * Φ, (one(B), one(B)))
                sn[i] += abs(d[2])
                sg[i] += abs(d[3])
                se[i] += n[i] * abs(w[j] * n[j] * value(Φ)) / 2
            end
        end
        return sn, sg, se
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

@testitem "vdW-DF energy and potential equal the discrete energy of the interpolated kernel" setup = [VdWGrid] begin
    term = PureXC.vdw_df1()
    tb = PureXC.vdw_df1(BigFloat)
    for (N, seed) in ((14, 1), (12, 2), (6, 3))
        grid = VdWGrid.cluster(N; seed)
        E, out = VdWGrid.run(term, Val(1), grid)
        Eb = VdWGrid.energy(tb, big.(grid.r), big.(grid.w), big.(grid.n), big.(grid.g))
        @test abs(E - Eb) <= 16 * N * eps() * abs(Eb)
        @test abs(sum(grid.w .* out.e) - E) <= 4 * N * eps() * abs(E)
        dn, dg = VdWGrid.gradient(term, grid.r, grid.w, grid.n, grid.g)
        sn, sg, _ = VdWGrid.abs_scales(tb, big.(grid.r), big.(grid.w), big.(grid.n), big.(grid.g))
        for i in 1:N
            @test abs(grid.w[i] * out.vrho[i] - dn[i]) <= 256 * N * eps() * sn[i]
            @test abs(grid.w[i] * out.vsigma[i] - dg[i]) <= 256 * N * eps() * sg[i]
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
    # One point has no pair: the diagonal term is omitted, so every output is zero.
    grid = (r = zeros(3, 1), w = [0.4], n = [0.3], g = [0.2])
    E, out = VdWGrid.run(term, Val(1), grid)
    E0, out0 = VdWGrid.run(term, Val(0), grid)
    @test iszero(E) && iszero(E0) && iszero(out.e) && iszero(out.vrho) && iszero(out.vsigma) && iszero(out0.e)
    # Two distinct points at one position make the pair kernel throw.
    two = (r = zeros(3, 2), w = [0.4, 0.4], n = [0.3, 0.3], g = [0.2, 0.2])
    @test_throws DomainError VdWGrid.run(term, Val(0), two)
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

# Float32 against the exact value of the same function: `vdw_df1(BigFloat)` (128 bits) on the
# Float32 inputs, widened. Each entry's error is counted in eps(Float32) of the sum of the absolute values of
# its terms, and the largest error of an array against N times eps times the largest such sum
# (`VdWGrid.abs_scales`): the rounding error of a sum is bounded by its number of terms times eps times
# the sum of their absolute values, so the size of a result that cancels does not bound it.
@testitem "vdW-DF Float32 and polarized grids" setup = [VdWGrid] begin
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
        @test isfinite(E32) && all(isfinite, o32.vrho) && all(isfinite, o32.vsigma)
        @test abs(big(E32) - Eb) <= 16 * e32 * abs(Eb)
        gb = map(a -> big.(a), g32)
        sn, sg, se = setprecision(BigFloat, 128) do
            VdWGrid.abs_scales(tb, gb.r, gb.w, gb.n, gb.g)
        end
        scales = (e = se, vrho = sn ./ gb.w, vsigma = sg ./ gb.w)
        for (name, bound) in ((:e, 1024), (:vrho, 4096), (:vsigma, 400))
            got, want = getfield(o32, name), getfield(ob, name)
            err = abs.(big.(got) .- want)
            scale = getfield(scales, name)
            @test all(i -> err[i] <= bound * e32 * scale[i], eachindex(want))
            # The rounding error of a sum of N terms is at most N eps Σ|terms|.
            @test maximum(err) <= N * e32 * maximum(scale)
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
