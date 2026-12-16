# The VV10 pair sum at order 0: energy and energy density on a grid.

@testmodule VV10Grid begin
    using PureXC, TOML
    export reference, run0, G3ROWS, entry_bound

    # The committed 300-point cluster and the BigFloat rows of `test/scans/nlc_grid_reference.jl`.
    function reference()
        d = TOML.parsefile(joinpath(pkgdir(PureXC), "test", "scans", "data", "vv10_grid_reference.toml"))
        inp = d["inputs"]
        grid = (
            r = vcat(Float64.(inp["x"])', Float64.(inp["y"])', Float64.(inp["z"])'),
            w = Float64.(inp["w"]), n = Float64.(inp["n"]), g = Float64.(inp["gamma"]),
        )
        return grid, d
    end

    # Entry bound of kind (b): e_i = n_i (β + A_i/2) sums at most N pair terms of one sign (A) and a
    # constant, each pair term within 8 eps of its exact value (a division, products and sums of at
    # most ten operations); the sum of N terms adds at most N eps; so
    # |error| <= (N + 16) 2 eps Σ|terms|.
    entry_bound(N, terms) = 2 * (N + 16) * eps() * sum(abs, terms)

    function run0(term, grid)
        N = length(grid.w)
        ws = nlc_workspace(term, N)
        out = (; e = zeros(N))
        E = nlc_evaluate!(out, ws, term, Val(0), grid.r, grid.w, grid.n, grid.g)
        return E, out.e
    end

    # (E, e) rows of section 11 of the spec: (b, C, grid keyword) => (E, e).
    const G3ROWS = (
        (6.0, 0.01, :g3, 0.0010311061998762576, [0.0014435801992120627, 0.0002398323340270656, 4.762841368197157e-6]),
        (5.9, 0.0093, :g3, 0.0010572307312221034, [0.0014801837082038382, 0.0002458982973322747, 4.883002727420424e-6]),
        (6.0, 0.01, :gamma0, 0.0010310870503150223, [0.0014435614474464324, 0.00023982547057889463, 4.762244184093934e-6]),
        (6.0, 0.01, :two, 0.0010217374764038558, [0.0014437584673011752, 0.00023988659420261452]),
    )
end

@testitem "VV10 energy on G3 against the spec rows and BigFloat" setup = [VV10Reference, VV10Grid] begin
    using .VV10Reference, .VV10Grid
    g = g3_grid()
    for (b, C, which, E, e) in G3ROWS
        grid = which === :gamma0 ? (; g..., g = zeros(3)) : which === :two ? (r = g.r[:, 1:2], w = g.w[1:2], n = g.n[1:2], g = g.g[1:2]) : g
        term = vv10(; b, C, density_threshold = 1.0e-13)
        Ef, ef = run0(term, grid)
        # (a) 1e-6 against the spec rows.
        @test abs(Ef - E) <= 1.0e-6 * abs(E)
        @test all(abs.(ef .- e) .<= 1.0e-6 .* abs.(e))
        # (b) against the 256-bit sum at the exact inputs, N <= 3 terms per entry.
        Eb, eb = exact_vv10(grid.r, grid.w, grid.n, grid.g, b, C, 1.0e-13)
        @test abs(Ef - Eb) <= entry_bound(3, (Eb,)) * 2
        N = length(grid.w)
        for i in 1:N
            terms = (grid.n[i] * term.beta, grid.n[i] * (eb[i] / grid.n[i] - term.beta))
            @test abs(ef[i] - eb[i]) <= entry_bound(N, terms)
        end
    end
    # One point alone: e = 0.0014468223591323104 (spec), b = 6.
    term = vv10(b = 6.0, C = 0.01)
    _, e1 = run0(term, (r = g.r[:, 1:1], w = [0.5], n = [0.3], g = [0.2]))
    @test abs(e1[1] - 0.0014468223591323104) <= 1.0e-6 * 0.0014468223591323104
end

@testitem "VV10 energy on the committed 300-point cluster" setup = [VV10Reference, VV10Grid] begin
    using .VV10Grid
    grid, d = reference()
    N = length(grid.w)
    for label in ("b6", "b59")
        row = d[label]
        term = vv10(b = row["b"], C = row["C"], density_threshold = row["threshold"])
        E, e = run0(term, grid)
        ref = Float64.(row["e"])
        kept = grid.n .>= row["threshold"]
        @test count(kept) > 200 && (label == "b59" ? count(kept) == N : count(kept) < N)
        # Dropped points have exact zeros.
        @test all(iszero, e[.!kept]) && all(iszero, ref[.!kept])
        nk = count(kept)
        worst_a = 0.0
        for i in findall(kept)
            terms = (grid.n[i] * term.beta, abs(ref[i] - grid.n[i] * term.beta))
            # (b): the rounding bound of the sum, and (a) 1e-6 where β and A/2 do not cancel
            # beyond a factor 1e9 (the cancellation rule of the spec).
            @test abs(e[i] - ref[i]) <= entry_bound(nk, terms)
            if sum(terms) / abs(ref[i]) < 1.0e9
                worst_a = max(worst_a, abs(e[i] - ref[i]) / abs(ref[i]))
            end
        end
        @test worst_a <= 1.0e-6
        # E sums e over the weights: terms are of both signs, so bound by Σ|w e|.
        @test abs(E - row["E"]) <= entry_bound(nk, (sum(abs.(grid.w .* ref)),)) * 2
        @test abs(E - row["E"]) <= 1.0e-6 * abs(row["E"])
    end
end

@testitem "VV10 pair kernel: values, asymptote and the diagonal" setup = [VV10Reference, VV10Grid] begin
    using .VV10Reference
    term = vv10(b = 6.0, C = 0.01)
    # Φ_12 from the row sum A_1 of a two-point grid with weights (0, 1): rule N5 removes the diagonal
    # term of point 1 (its weight is zero), so A_1 = n_2 Φ_12 / scale.
    function phi12(R2)
        r = [0.0 sqrt(R2); 0.0 0.0; 0.0 0.0]
        ws = nlc_workspace(term, 2)
        nlc_prepare!(ws, term, Val(0), r, [0.0, 1.0], [0.3, 0.05], [0.2, 1.0e-3])
        return PureXC._nlc_scale(term) * PureXC._nlc_row(term, Val(0), ws, 1).A / 0.05
    end
    @test abs(phi12(4.0) - (-0.00024447779805277474)) <= 1.0e-6 * 0.00024447779805277474
    @test abs(phi12(0.0) - (-0.0004985792449208345)) <= 1.0e-6 * 0.0004985792449208345
    # (c) R⁶ Φ at R = 1e6 against the limit −3/(2 ω₀ ω₀′ (ω₀ + ω₀′)) of the spec.
    @test abs(1.0e6^6 * phi12(1.0e12) - (-1.7832698513422154)) <= 1.0e-9 * 1.7832698513422154
    # The diagonal of a single point is −3/(4 κ³): one point of weight 1.
    ws = nlc_workspace(term, 1)
    nlc_prepare!(ws, term, Val(0), zeros(3, 1), [1.0], [0.3], [0.2])
    p = PureXC._nlc_point(term, Val(0), 0.3, 0.2).p
    @test abs(PureXC._nlc_scale(term) * PureXC._nlc_row(term, Val(0), ws, 1).A / 0.3 - (-0.0003221214762097866)) <= 1.0e-6 * 0.0003221214762097866
    @test abs(PureXC._nlc_scale(term) * PureXC._nlc_row(term, Val(0), ws, 1).A / 0.3 + 3 / (4 * p[1]^3)) <= 4 * eps() * 3 / (4 * p[1]^3)
end

@testitem "VV10 uniform-gas limit" setup = [VV10Reference, VV10Grid] begin
    # A central point of weight 0 inside constant density n = 0.2: β + A/2 vanishes ([VV10] Eq. (10),
    # the uniform gas). The shells use the midpoint rule on R = t/(1 - t) with weights 4π R² dR; the
    # row of the central point is O(N) pairs. The residue is the quadrature's, about 1e-14 absolute at
    # one million nodes (measured by this item), against β = 0.005.
    M = 1_000_000
    t = ((1:M) .- 0.5) ./ M
    R = t ./ (1 .- t)
    wq = 4pi .* R .^ 2 ./ (1 .- t) .^ 2 ./ M
    r = zeros(3, M + 1)
    r[1, 2:end] = R
    term = vv10(b = 5.9, C = 0.0093)
    ws = nlc_workspace(term, M + 1)
    n = fill(0.2, M + 1)
    nlc_prepare!(ws, term, Val(0), r, [0.0; wq], n, zeros(M + 1))
    A = PureXC._nlc_scale(term) * PureXC._nlc_row(term, Val(0), ws, 1).A
    @test abs(term.beta + A / 2) <= 1.0e-9 * term.beta
end

@testitem "VV10 thresholds, ranges, weights and generic indexing" setup = [VV10Reference, VV10Grid] begin
    using .VV10Reference, .VV10Grid, OffsetArrays
    g = g3_grid()
    term = vv10(b = 6.0, C = 0.01, density_threshold = 1.0e-13)
    # A third density below the threshold: the third point has zero outputs and the others are those
    # of the two-point grid, bit for bit; at the threshold the point is kept.
    low = (; g..., n = [0.3, 0.05, 0.999e-13])
    E, e = run0(term, low)
    E2, e2 = run0(term, (r = g.r[:, 1:2], w = g.w[1:2], n = g.n[1:2], g = g.g[1:2]))
    @test iszero(e[3]) && e[1:2] == e2 && E == E2
    _, ek = run0(term, (; g..., n = [0.3, 0.05, 1.0e-13]))
    @test !iszero(ek[3])
    # Ranges of the committed cluster: disjoint ranges equal the union; outputs outside are untouched.
    grid, _ = reference()
    N = length(grid.w)
    ws = nlc_workspace(term, N)
    nlc_prepare!(ws, term, Val(0), grid.r, grid.w, grid.n, grid.g)
    whole = (; e = zeros(N))
    parts = (; e = fill(NaN, N))
    nlc_accumulate!(whole, ws, term, Val(0), 1:N)
    nlc_accumulate!(parts, ws, term, Val(0), 1:100)
    @test all(isnan, parts.e[101:end])
    nlc_accumulate!(parts, ws, term, Val(0), 101:N)
    @test parts.e == whole.e
    # A negative and a zero weight against the exact sum.
    w = copy(grid.w[1:40])
    w[3] = 0.0
    w[7] = -0.3
    sub = (r = grid.r[:, 1:40], w, n = grid.n[1:40], g = grid.g[1:40])
    Ef, ef = run0(term, sub)
    Eb, eb = exact_vv10(sub.r, sub.w, sub.n, sub.g, 6.0, 0.01, 1.0e-13)
    kept = sub.n .>= 1.0e-13
    @test all(i -> abs(ef[i] - eb[i]) <= entry_bound(40, (sub.n[i] * term.beta, abs(eb[i] - sub.n[i] * term.beta))), findall(kept))
    @test !iszero(ef[3])
    # OffsetArray inputs and outputs.
    o = (; e = OffsetArray(zeros(N), 0:(N - 1)))
    Eo = nlc_evaluate!(o, ws, term, Val(0), OffsetArray(grid.r, 1:3, 0:(N - 1)), OffsetArray(grid.w, 0:(N - 1)), OffsetArray(grid.n, 0:(N - 1)), OffsetArray(grid.g, 0:(N - 1)))
    Er, er = run0(term, grid)
    @test Eo == Er && collect(o.e) == er
end

@testitem "VV10 pair sum: StrictMode signatures" tags = [:checks] begin
    using StrictModeTest
    for T in (Float32, Float64)
        term = PureXC.VV10Correlation{T}
        ws = PureXC.NLCWorkspace{T, 2}
        V, M = Vector{T}, Matrix{T}
        out0 = @NamedTuple{e::V}
        sigs = [
            (nlc_prepare!, (ws, term, Val{0}, M, V, V, V)),
            (nlc_prepare!, (ws, term, Val{0}, M, V, M, M)),
            (nlc_accumulate!, (out0, ws, term, Val{0}, UnitRange{Int})),
            (nlc_evaluate!, (out0, ws, term, Val{0}, M, V, V, V)),
        ]
        fs = test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc))
        @test iszero(StrictModeTest.StrictMode.nfailures(fs))
    end
end
