# The vdW-DF1 pair sum on grids (`src/nlc/vdw_df.jl`) and its diagonal term.

# The discrete energy of a grid in any number type, with the interpolated kernel and the cell average
# on the diagonal; with `Taylor` inputs, its derivatives.
@testmodule VdWGrid begin
    using PureXC, PureTaylor, Random

    function energy(term, r, w, n, g)
        keep = findall(>=(term.density), map(value, n))
        p = Dict(i => PureXC._vdw_q0(term, n[i], g[i]) for i in keep)
        E = zero(first(values(p))) * zero(w[1])
        for i in keep, j in keep
            Φ = if i == j
                PureXC._nlc_self(term, Val(0), w[i], (p[i],)).phi
            else
                R2 = (r[1, i] - r[1, j])^2 + (r[2, i] - r[2, j])^2 + (r[3, i] - r[3, j])^2
                PureXC._nlc_pair(term, Val(0), R2, (p[i],), (p[j],)).phi
            end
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
        for i in 1:N
            @test abs(grid.w[i] * out.vrho[i] - dn[i]) <= 256 * N * eps() * abs(dn[i])
            @test abs(grid.w[i] * out.vsigma[i] - dg[i]) <= 256 * N * eps() * abs(dg[i])
        end
        E0, out0 = VdWGrid.run(term, Val(0), grid)
        @test E0 == E && out0.e == out.e
    end
end

# The diagonal term: the average of φ over the sphere of the cell, against a composite Gauss-Legendre
# quadrature of the reference kernel with the logarithm integrated exactly.
@testitem "vdW-DF diagonal term equals the cell average of the kernel" setup = [VdWReference] begin
    using PureTaylor
    V = VdWReference.VdWKernelReference
    G = VdWReference.VdWKernelGenerator
    term = PureXC.vdw_df1()
    gx, gw = V.gauss_legendre(Float64, 16)
    cfg = V.default_config(Float64)
    edges = (0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 24.0)
    # ∫₀^D d² |φ(d, d)| dd sets the scale of the cancellation in M.
    function reference(D, phi)
        M = 0.0
        scale = 0.0
        for p in 1:(length(edges) - 1)
            lo = edges[p]
            lo < D || break
            hi = min(edges[p + 1], D)
            h = (hi - lo) / 2
            for i in eachindex(gx)
                d = lo + h * (1 + gx[i])
                v = phi(d)
                M += h * gw[i] * d^2 * (v + 2 / π * log(2d))
                scale += h * gw[i] * d^2 * abs(v)
            end
        end
        M -= 2 / π * D^3 * (log(2D) / 3 - 1 / 9)
        return 3 * M / D^3, 3 * scale / D^3
    end
    # Float64 quadrature above D = 0.4 (the integrand's small-d digits weigh d²), 128-bit below.
    for D in (0.4, 3.0, 20.0)
        want, scale = reference(D, d -> V.kernel_phi(d, d, cfg))
        got = PureXC._nlc_self(term, Val(0), 4π / 3 * D^3, (1.0,)).phi
        @test abs(got - want) <= 1.0e-9 * scale
    end
    # Where the closed form of the sum rule is not yet exact the integral sets the value; the quadrature
    # reproduces it to 2e-9 relative at D = 5 and 10.
    for D in (5.0, 10.0)
        want, _ = reference(D, d -> V.kernel_phi(d, d, cfg))
        @test PureXC._nlc_self(term, Val(0), 4π / 3 * D^3, (1.0,)).phi ≈ want rtol = 1.0e-8
    end
    D = 0.05
    want, scale = reference(
        D, d -> setprecision(BigFloat, 128) do
            Float64(V.kernel_phi(BigFloat(d), BigFloat(d), G.BIG_CONFIG))
        end
    )
    @test abs(PureXC._nlc_self(term, Val(0), 4π / 3 * D^3, (1.0,)).phi - want) <= 1.0e-9 * scale
    # Above D = 24 the asymptote and the sum rule give C/(2 D⁶).
    C = 12 * (4π / 9)^3
    for D in (24.0, 30.0, 100.0)
        @test PureXC._nlc_self(term, Val(0), 4π / 3 * D^3, (1.0,)).phi ≈ C / (2 * D^6) rtol = 1.0e-15
    end
    jump = abs(
        PureXC._nlc_self(term, Val(0), 4π / 3 * (24 * (1 - 1.0e-12))^3, (1.0,)).phi -
            PureXC._nlc_self(term, Val(0), 4π / 3 * (24 * (1 + 1.0e-12))^3, (1.0,)).phi,
    )
    @test jump <= 1.0e-8 * C / (2 * 24.0^6)
end

# The first-slot partial of the diagonal is half the derivative of Φ_ii(q, q) with respect to q.
@testitem "vdW-DF diagonal derivative equals the PureTaylor derivative" setup = [VdWGrid] begin
    using PureTaylor
    B = BigFloat
    tb = PureXC.vdw_df1(B)
    term = PureXC.vdw_df1()
    for (q, w) in ((0.7, 0.05), (2.5, 0.3), (0.01, 1.0), (30.0, 5.0), (0.2, 4000.0))
        x = variable(Val(1), Val(1), Val(1), B(q))
        Φ = PureXC._nlc_self(tb, Val(0), B(w), (x,)).phi
        want = derivatives(Φ, (B(1),))[2] / 2
        got = PureXC._nlc_self(term, Val(1), w, (q,))
        @test got.dphi[1] ≈ Float64(want) rtol = 1.0e-9
        @test got.phi ≈ Float64(value(Φ)) rtol = 1.0e-12
    end
end

@testitem "vdW-DF never calls the plain kernel at R = 0" setup = [VdWGrid] begin
    term = PureXC.vdw_df1()
    tab = PureXC.VDW_KERNEL_TABLE
    @test_throws "both arguments are zero" PureXC.vdw_kernel(tab, 0.0, 0.0)
    @test_throws DomainError PureXC._nlc_pair(term, Val(0), 0.0, (1.0,), (1.0,))
    # One point: the energy is ½ q² Φ_ii with the cell average, and its energy density is n Φ_ii q / 2.
    grid = (r = zeros(3, 1), w = [0.4], n = [0.3], g = [0.2])
    E, out = VdWGrid.run(term, Val(1), grid)
    q0 = PureXC._nlc_point(term, Val(0), 0.3, 0.2).p[1]
    Φ = PureXC._nlc_self(term, Val(0), 0.4, (q0,)).phi
    @test E ≈ 0.5 * (0.4 * 0.3)^2 * Φ rtol = 4 * eps()
    E0, _ = VdWGrid.run(term, Val(0), grid)
    @test E0 ≈ E rtol = 4 * eps()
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
        push!(sigs, (PureXC._nlc_self, (F, Val{0}, T, P)))
        push!(sigs, (PureXC._nlc_self, (F, Val{1}, T, P)))
        push!(sigs, (PureXC._vdw_self, (Type{T}, T, T)))
        push!(sigs, (PureXC._vdw_diagonal, (T,)))
    end
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end

# Float32 against the exact value of the same function: `vdw_df1(BigFloat)` (128 bits) on the
# Float32 inputs, widened. Each entry's error is counted in eps(Float32) of its own exact value;
# measured over clusters 5, 6, 7 of 40 points: energy 0.7-4.6, e 114-505, vrho 52-2073,
# vsigma 60-191. The large relative counts are entries whose exact value is far below the largest of
# the array (a sign change of the sum over pairs); against the largest exact value of the array the
# error is at most 6.3 eps(Float32) (e), 2.2 (vrho) and 2.7 (vsigma) on cluster 7.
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
        for (name, bound) in ((:e, 1024), (:vrho, 4096), (:vsigma, 400))
            got, want = getfield(o32, name), getfield(ob, name)
            err = abs.(big.(got) .- want)
            @test all(i -> err[i] <= bound * e32 * abs(want[i]), eachindex(want))
            @test maximum(err) <= 16 * e32 * maximum(abs, want)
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
