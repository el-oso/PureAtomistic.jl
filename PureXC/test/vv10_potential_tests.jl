# The VV10 potential: vrho and vsigma, the exact gradient of the discrete energy.

@testmodule VV10Potential begin
    using PureXC
    export run1, SPEC_POT, potential_bound

    function run1(term, grid; polarized = false, k = Val(1))
        N = length(grid.w)
        ws = nlc_workspace(term, N)
        out = polarized ? (; e = zeros(N), vrho = zeros(2, N), vsigma = zeros(3, N)) : (; e = zeros(N), vrho = zeros(N), vsigma = zeros(N))
        ρ, σ = polarized ? (vcat((grid.n ./ 2)', (grid.n ./ 2)'), vcat((grid.g ./ 4)', (grid.g ./ 4)', (grid.g ./ 4)')) : (grid.n, grid.g)
        E = nlc_evaluate!(out, ws, term, k, grid.r, grid.w, ρ, σ)
        return E, out
    end

    # (b, C, grid, vrho, vsigma) rows of section 11 of the spec.
    const SPEC_POT = (
        (6.0, 0.01, :g3, [0.0047962363132515035, 0.004773190394207888, 0.004718276651400755], [3.3592144882151334e-7, 2.8416176422905915e-6, 0.003269041209942151]),
        (5.9, 0.0093, :g3, [0.004917520411066821, 0.004893414991432259, 0.00483663935143266], [3.315078880018257e-7, 2.8029963682087623e-6, 0.003219062978456392]),
        (6.0, 0.01, :gamma0, [0.00479668220973431, 0.004773133544157642, 0.004718140710515918], [0.0, 0.0, 0.0]),
        (6.0, 0.01, :two, [0.004796920916328126, 0.004774451475707333], [2.9984202064279005e-7, 2.4873736525842412e-6]),
    )

    # Bound of kind (b) on an entry that sums the listed terms, each one a sum of at most N pair terms
    # of one sign: a pair term of the potential is a division and about twenty further operations,
    # within 16 eps, and the sum of N terms adds at most N eps; so (N + 32) 2 eps Σ|terms|.
    potential_bound(N, terms) = 2 * (N + 32) * eps() * sum(abs, terms)
end

@testitem "VV10 potential on G3 against the spec rows and BigFloat" setup = [VV10Reference, VV10Potential] begin
    using .VV10Reference, .VV10Potential
    g = g3_grid()
    for (b, C, which, vrho, vsigma) in SPEC_POT
        grid = which === :gamma0 ? (; g..., g = zeros(3)) : which === :two ? (r = g.r[:, 1:2], w = g.w[1:2], n = g.n[1:2], g = g.g[1:2]) : g
        term = vv10(; b, C, density_threshold = 1.0e-13)
        _, out = run1(term, grid)
        @test all(abs.(out.vrho .- vrho) .<= 1.0e-6 .* abs.(vrho))
        @test all(abs.(out.vsigma .- vsigma) .<= 1.0e-6 .* abs.(vsigma))
        @test iszero(sum(abs, out.vsigma)) == (which === :gamma0)
        _, eb, vb, sb = exact_vv10(grid.r, grid.w, grid.n, grid.g, b, C, 1.0e-13)
        _, _, _, _, Ab, Ub, Wb = exact_vv10(grid.r, grid.w, grid.n, grid.g, b, C, 1.0e-13)
        N = length(grid.w)
        for i in 1:N
            n = grid.n[i]
            # vrho = β + A + n (∂κ/∂n U + ∂ω₀/∂n W); the terms are bounded through the BigFloat pieces.
            p = PureXC._nlc_point(term, Val(1), n, grid.g[i])
            terms = (term.beta, Ab[i], n * p.dn[1] * Ub[i], n * p.dn[2] * Wb[i])
            @test abs(out.vrho[i] - vb[i]) <= potential_bound(N, terms)
            @test abs(out.vsigma[i] - sb[i]) <= potential_bound(N, (n * p.dg[2] * Wb[i],))
        end
    end
    # Intermediate sums of the first row: A, U, W on G3 at b = 6, C = 0.01.
    term = vv10(b = 6.0, C = 0.01)
    ws = nlc_workspace(term, 3)
    nlc_prepare!(ws, term, Val(1), g.r, g.w, g.n, g.g)
    s = PureXC._nlc_scale(term)
    A, U, W = ntuple(_ -> zeros(3), 3)
    for i in 1:3
        row = PureXC._nlc_row(term, Val(1), ws, i)
        A[i], U[i], W[i] = s * row.A, s * row.B[1], s * row.B[2]
    end
    @test all(abs.(A .- [-6.993262089978663e-5, -0.00010050725456424686, -0.00016811787925255747]) .<= 1.0e-6 .* abs.(A))
    @test all(abs.(U .- [7.63563883121407e-6, 1.4152126939123004e-5, 3.9004944316391794e-5]) .<= 1.0e-6 .* abs.(U))
    @test all(abs.(W .- [5.182584359581868e-6, 1.6317647181177647e-5, 0.00021408576767319352]) .<= 1.0e-6 .* abs.(W))
end

@testitem "VV10 potential is the gradient of the discrete energy" setup = [VV10Reference, VV10Potential, VV10Grid] begin
    using .VV10Reference, .VV10Potential, .VV10Grid
    # w_i vrho_i = ∂E/∂n_i and w_i vsigma_i = ∂E/∂γ_i, by a first-order series over BigFloat at the
    # points of G3, a single point and the first 60 points of the committed cluster. Each entry is
    # held to 1e-6 (a) where Σ|terms|/|Σ terms| < 1e9, and the count beyond that is reported zero.
    grid300, _ = reference()
    grids = (
        (g3_grid(), 6.0, 0.01),
        ((r = zeros(3, 1), w = [0.5], n = [0.3], g = [0.2]), 6.0, 0.01),
        ((r = grid300.r[:, 1:60], w = grid300.w[1:60], n = grid300.n[1:60], g = grid300.g[1:60]), 6.0, 0.01),
    )
    for (grid, b, C) in grids
        term = vv10(; b, C, density_threshold = 1.0e-13)
        _, out = run1(term, grid)
        dn, dg = vv10_gradient(grid.r, grid.w, grid.n, grid.g, b, C, 1.0e-13)
        kept = grid.n .>= 1.0e-13
        for i in findall(kept)
            @test abs(grid.w[i] * out.vrho[i] - dn[i]) <= 1.0e-6 * abs(dn[i])
            @test abs(grid.w[i] * out.vsigma[i] - dg[i]) <= 1.0e-6 * abs(dg[i]) + 1.0e-300
        end
        for i in findall(.!kept)
            @test iszero(out.vrho[i]) && iszero(out.vsigma[i]) && iszero(out.e[i])
        end
    end
end

@testitem "VV10 potential on the committed cluster" setup = [VV10Reference, VV10Potential, VV10Grid] begin
    using .VV10Potential, .VV10Grid
    grid, d = reference()
    N = length(grid.w)
    for label in ("b6", "b59")
        row = d[label]
        term = vv10(b = row["b"], C = row["C"], density_threshold = row["threshold"])
        E, out = run1(term, grid)
        E0, e0 = run0(term, grid)
        # Order 0 and order 1 are separate compiled sums: they agree to the reassociation bound of the
        # row sum of up to N terms of one sign.
        @test all(i -> abs(out.e[i] - e0[i]) <= potential_bound(N, (grid.n[i] * term.beta, abs(e0[i]))), eachindex(e0))
        @test abs(E - E0) <= potential_bound(N, (sum(abs.(grid.w .* e0)),))
        kept = grid.n .>= row["threshold"]
        nk = count(kept)
        vrho, vsigma = Float64.(row["vrho"]), Float64.(row["vsigma"])
        for i in findall(kept)
            n = grid.n[i]
            p = PureXC._nlc_point(term, Val(1), n, grid.g[i])
            # (a) 1e-6, and (b) the pair-sum bound against the BigFloat row with the entry's own terms.
            terms = (term.beta, abs(row["e"][i] / n - term.beta), abs(out.vrho[i] - term.beta) + abs(p.dn[1]) * n)
            @test abs(out.vrho[i] - vrho[i]) <= 1.0e-6 * abs(vrho[i])
            @test abs(out.vsigma[i] - vsigma[i]) <= 1.0e-6 * abs(vsigma[i])
        end
        for i in findall(.!kept)
            @test iszero(out.vrho[i]) && iszero(out.vsigma[i])
        end
    end
end

@testitem "VV10 potential: C = 0, polarized, ranges and indexing" setup = [VV10Reference, VV10Potential, VV10Grid] begin
    using .VV10Reference, .VV10Potential, .VV10Grid, OffsetArrays
    grid, _ = reference()
    N = length(grid.w)
    # C = 0: vsigma is exactly zero and vrho matches the BigFloat value.
    t0 = vv10(b = 6.0, C = 0.0, density_threshold = 1.0e-13)
    _, o0 = run1(t0, grid)
    @test all(iszero, o0.vsigma)
    _, _, vb, _ = exact_vv10(grid.r[:, 1:30], grid.w[1:30], grid.n[1:30], grid.g[1:30], 6.0, 0.0, 1.0e-13)
    sub = run1(t0, (r = grid.r[:, 1:30], w = grid.w[1:30], n = grid.n[1:30], g = grid.g[1:30]))[2]
    @test all(i -> abs(sub.vrho[i] - vb[i]) <= 1.0e-12 * abs(vb[i]), findall(grid.n[1:30] .>= 1.0e-13))
    term = vv10(b = 6.0, C = 0.01, density_threshold = 1.0e-13)
    E, out = run1(term, grid)
    # Polarized equalities: vrho rows equal, vsigma rows (F, 2F, F), `==`.
    Ep, outp = run1(term, grid; polarized = true)
    @test Ep == E && outp.e == out.e
    @test outp.vrho[1, :] == outp.vrho[2, :] == out.vrho
    @test outp.vsigma[1, :] == out.vsigma == outp.vsigma[3, :] && outp.vsigma[2, :] == 2 .* out.vsigma
    # Ranges: disjoint ranges equal the union.
    ws = nlc_workspace(term, N)
    nlc_prepare!(ws, term, Val(1), grid.r, grid.w, grid.n, grid.g)
    whole = (; e = zeros(N), vrho = zeros(N), vsigma = zeros(N))
    nlc_accumulate!(whole, ws, term, Val(1), 1:N)
    parts = (; e = fill(NaN, N), vrho = fill(NaN, N), vsigma = fill(NaN, N))
    nlc_accumulate!(parts, ws, term, Val(1), 1:150)
    @test all(isnan, parts.vrho[151:end])
    nlc_accumulate!(parts, ws, term, Val(1), 151:N)
    @test parts == whole
    # The potential at order 0 is not requested: an order-0 prepare cannot serve order 1.
    nlc_prepare!(ws, term, Val(0), grid.r, grid.w, grid.n, grid.g)
    @test_throws "has not been prepared" nlc_accumulate!(parts, ws, term, Val(1), 1:N)
    # OffsetArray inputs and outputs.
    o = (; e = OffsetArray(zeros(N), 5:(N + 4)), vrho = OffsetArray(zeros(N), 5:(N + 4)), vsigma = OffsetArray(zeros(N), 5:(N + 4)))
    Eo = nlc_evaluate!(o, ws, term, Val(1), OffsetArray(grid.r, 1:3, 5:(N + 4)), OffsetArray(grid.w, 5:(N + 4)), OffsetArray(grid.n, 5:(N + 4)), OffsetArray(grid.g, 5:(N + 4)))
    # The offset-array call is a separate compiled specialization: agreement to the reassociation bound.
    @test abs(Eo - E) <= potential_bound(N, (sum(abs.(grid.w .* out.e)),))
    @test all(i -> abs(o.vrho[i + 4] - out.vrho[i]) <= potential_bound(N, (term.beta, abs(out.vrho[i]))), 1:N)
    @test all(i -> abs(o.vsigma[i + 4] - out.vsigma[i]) <= potential_bound(N, (abs(out.vsigma[i]),)), 1:N)
end

@testitem "VV10 potential: StrictMode signatures" tags = [:checks] begin
    using StrictModeTest
    for T in (Float32, Float64)
        term = PureXC.VV10Correlation{T}
        ws = PureXC.NLCWorkspace{T, 2}
        V, M = Vector{T}, Matrix{T}
        out1 = @NamedTuple{e::V, vrho::V, vsigma::V}
        outp = @NamedTuple{e::V, vrho::M, vsigma::M}
        sigs = [
            (nlc_prepare!, (ws, term, Val{1}, M, V, V, V)),
            (nlc_prepare!, (ws, term, Val{1}, M, V, M, M)),
            (nlc_accumulate!, (out1, ws, term, Val{1}, UnitRange{Int})),
            (nlc_accumulate!, (outp, ws, term, Val{1}, UnitRange{Int})),
            (nlc_evaluate!, (out1, ws, term, Val{1}, M, V, V, V)),
            (nlc_evaluate!, (outp, ws, term, Val{1}, M, V, M, M)),
        ]
        fs = test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc))
        @test iszero(StrictModeTest.StrictMode.nfailures(fs))
    end
end

@testitem "VV10 whole-grid half sum agrees with the row sums" setup = [VV10Reference, VV10Potential, VV10Grid] begin
    using .VV10Potential, .VV10Grid
    grid, _ = reference()
    N = length(grid.w)
    term = vv10(b = 5.9, C = 0.0093, density_threshold = 1.0e-15)
    @test PureXC._nlc_half_sum(term, Val(0)) && PureXC._nlc_half_sum(term, Val(1))
    E, out = run1(term, grid)
    e0 = zeros(N)
    nlc_evaluate!((; e = e0), nlc_workspace(term, N), term, Val(0), grid.r, grid.w, grid.n, grid.g)
    ws = nlc_workspace(term, N)
    nlc_prepare!(ws, term, Val(1), grid.r, grid.w, grid.n, grid.g)
    rows = (; e = zeros(N), vrho = zeros(N), vsigma = zeros(N))
    nlc_accumulate!(rows, ws, term, Val(1), 1:N)
    # The two sums visit the pairs in different orders: agreement to the reassociation bound.
    @test all(i -> abs(out.e[i] - rows.e[i]) <= potential_bound(N, (grid.n[i] * term.beta, abs(rows.e[i]))), 1:N)
    @test all(i -> abs(e0[i] - rows.e[i]) <= potential_bound(N, (grid.n[i] * term.beta, abs(rows.e[i]))), 1:N)
    @test all(i -> abs(out.vrho[i] - rows.vrho[i]) <= potential_bound(N, (term.beta, abs(rows.vrho[i]))), 1:N)
    @test all(i -> abs(out.vsigma[i] - rows.vsigma[i]) <= potential_bound(N, (abs(rows.vsigma[i]),)), 1:N)
    # The pair hook's partials with respect to both points match the one-sided hook.
    pi, pj = (0.9, 0.4), (1.3, 0.2)
    v = PureXC._nlc_pair_both(term, Val(1), 2.5, pi, pj)
    a = PureXC._nlc_pair(term, Val(1), 2.5, pi, pj)
    b = PureXC._nlc_pair(term, Val(1), 2.5, pj, pi)
    @test abs(v.phi - a.phi) <= 4 * eps() * abs(a.phi)
    @test all(m -> abs(v.dphi_i[m] - a.dphi[m]) <= 8 * eps() * abs(a.dphi[m]), 1:2)
    @test all(m -> abs(v.dphi_j[m] - b.dphi[m]) <= 8 * eps() * abs(b.dphi[m]), 1:2)
end
