# The shared grid layer of the nonlocal correlation terms, with a toy kernel of one parameter.

# The reference module of the nonlocal tests: the three-point grid G3, a random cluster, the toy
# kernel Φ = scale / (1 + R² (p_i + p_j)) with p = √n + n γ / (1 + n), and the discrete energy and its
# gradient in any number type, the gradient by first-order PureTaylor over BigFloat.
@testmodule NLCReference begin
    using PureXC, PureTaylor, Random
    export ToyNLC, ToyHalfNLC, ToyFlagNLC

    struct ToyNLC{T} <: PureXC.NonlocalCorrelation{T}
        density::T
        beta::T
    end
    ToyNLC(T::Type = Float64; density = 1.0e-10, beta = 0.002) = ToyNLC{T}(convert(T, density), convert(T, beta))

    const SCALE = -3 // 2

    toy_p(n, g) = sqrt(n) + n * g / (1 + n)
    toy_phi(R2, pi, pj) = 1 / (1 + R2 * (pi + pj))

    PureXC._nlc_nparams(::ToyNLC) = 1
    PureXC._nlc_beta(t::ToyNLC) = t.beta
    PureXC._nlc_scale(::ToyNLC{T}) where {T} = convert(T, SCALE)
    PureXC._nlc_point(::ToyNLC, ::Val{0}, n, g) = (; p = (toy_p(n, g),))
    PureXC._nlc_point(::ToyNLC, ::Val{1}, n, g) =
        (; p = (toy_p(n, g),), dn = (1 / (2 * sqrt(n)) + g / (1 + n)^2,), dg = (n / (1 + n),))
    PureXC._nlc_pair(::ToyNLC, ::Val{0}, R2, pi, pj) = (; phi = toy_phi(R2, pi[1], pj[1]))
    function PureXC._nlc_pair(::ToyNLC, ::Val{1}, R2, pi, pj)
        phi = toy_phi(R2, pi[1], pj[1])
        return (; phi, dphi = (-R2 * phi * phi,))
    end

    # The same kernel as a term that declares the symmetry of its pair function and so takes the
    # half sum with the generic `_nlc_pair_both`.
    struct ToyHalfNLC{T} <: PureXC.NonlocalCorrelation{T}
        density::T
        beta::T
    end
    ToyHalfNLC(t::ToyNLC{T}) where {T} = ToyHalfNLC{T}(t.density, t.beta)
    inner(t::ToyHalfNLC{T}) where {T} = ToyNLC{T}(t.density, t.beta)
    PureXC._nlc_nparams(t::ToyHalfNLC) = PureXC._nlc_nparams(inner(t))
    PureXC._nlc_beta(t::ToyHalfNLC) = t.beta
    PureXC._nlc_scale(t::ToyHalfNLC) = PureXC._nlc_scale(inner(t))
    PureXC._nlc_point(t::ToyHalfNLC, k::Val, n, g) = PureXC._nlc_point(inner(t), k, n, g)
    PureXC._nlc_pair(t::ToyHalfNLC, k::Val, R2, pi, pj) = PureXC._nlc_pair(inner(t), k, R2, pi, pj)
    PureXC._nlc_half_sum(::ToyHalfNLC, ::Val) = true

    # The toy kernel with the half sum `H` and the omitted diagonal `O` declared.
    struct ToyFlagNLC{T, H, O} <: PureXC.NonlocalCorrelation{T}
        density::T
        beta::T
    end
    ToyFlagNLC{H, O}(t::ToyNLC{T}) where {T, H, O} = ToyFlagNLC{T, H, O}(t.density, t.beta)
    inner(t::ToyFlagNLC{T}) where {T} = ToyNLC{T}(t.density, t.beta)
    PureXC._nlc_nparams(t::ToyFlagNLC) = PureXC._nlc_nparams(inner(t))
    PureXC._nlc_beta(t::ToyFlagNLC) = t.beta
    PureXC._nlc_scale(t::ToyFlagNLC) = PureXC._nlc_scale(inner(t))
    PureXC._nlc_point(t::ToyFlagNLC, k::Val, n, g) = PureXC._nlc_point(inner(t), k, n, g)
    PureXC._nlc_pair(t::ToyFlagNLC, k::Val, R2, pi, pj) = PureXC._nlc_pair(inner(t), k, R2, pi, pj)
    PureXC._nlc_half_sum(::ToyFlagNLC{T, H}, ::Val) where {T, H} = H
    PureXC._nlc_omit_diagonal(::ToyFlagNLC{T, H, O}) where {T, H, O} = O

    # G3: three points, weights, densities and contracted gradients.
    g3() = (
        r = [0.0 1.5 0.0; 0.0 0.0 2.0; 0.0 0.0 1.0],
        w = [0.5, 1.25, 2.0],
        n = [0.3, 0.05, 0.001],
        g = [0.2, 1.0e-3, 1.0e-7],
    )

    # A random cluster of N points: positions in a box, positive weights, densities over four decades.
    function cluster(N; seed = 1)
        rng = MersenneTwister(seed)
        return (
            r = 4 .* rand(rng, 3, N), w = 0.2 .+ rand(rng, N),
            n = exp10.(-3 .+ 3 .* rand(rng, N)), g = exp10.(-6 .+ 4 .* rand(rng, N)),
        )
    end

    # The discrete energy (β Σ w n + the double sum) of the grid, in the number type of its inputs;
    # points with n below the threshold of `term` take no part.
    function exact_energy(term, r, w, n, g)
        keep = findall(>=(term.density), map(value, n))
        E = zero(zero(eltype(n)) + zero(eltype(r)) + zero(eltype(w)) + zero(eltype(g)))
        scale = convert(typeof(term.beta), SCALE)
        p = map(toy_p, n, g)
        for i in keep
            E += term.beta * w[i] * n[i]
            for j in keep
                R2 = (r[1, i] - r[1, j])^2 + (r[2, i] - r[2, j])^2 + (r[3, i] - r[3, j])^2
                E += scale * w[i] * n[i] * w[j] * n[j] * toy_phi(R2, p[i], p[j]) / 2
            end
        end
        return E
    end

    # ∂E/∂n_i and ∂E/∂γ_i of the BigFloat discrete energy, by a first-order PureTaylor in (n_i, γ_i).
    function exact_gradient(term, r, w, n, g)
        B = BigFloat
        t = ToyNLC(B; density = term.density, beta = term.beta)
        rb, wb, nb, gb = B.(r), B.(w), B.(n), B.(g)
        dn, dg = similar(nb), similar(gb)
        for i in eachindex(nb)
            # Every point carries the same series type; only point i has a nonzero seed.
            ns = [variable(Val(2), Val(1), Val(1), nb[j], j == i ? one(B) : zero(B)) for j in eachindex(nb)]
            gs = [variable(Val(2), Val(1), Val(2), gb[j], j == i ? one(B) : zero(B)) for j in eachindex(gb)]
            # `derivatives` lists the value first, then ∂/∂n and ∂/∂γ.
            d = derivatives(exact_energy(t, rb, wb, ns, gs), (one(B), one(B)))
            dn[i], dg[i] = d[2], d[3]
        end
        return dn, dg
    end

    big_energy(term, grid) = exact_energy(ToyNLC(BigFloat; beta = term.beta, density = term.density), big.(grid.r), big.(grid.w), big.(grid.n), big.(grid.g))

    # The outputs of `nlc_evaluate!` on a grid.
    function run(term, k, grid; polarized = false)
        N = length(grid.w)
        T = PureXC._nlc_number_type(term)
        ws = nlc_workspace(term, N)
        out = k == Val(0) ? (; e = zeros(T, N)) :
            polarized ? (; e = zeros(T, N), vrho = zeros(T, 2, N), vsigma = zeros(T, 3, N)) :
            (; e = zeros(T, N), vrho = zeros(T, N), vsigma = zeros(T, N))
        ρ, σ = polarized ? split_spin(grid.n, grid.g) : (grid.n, grid.g)
        E = nlc_evaluate!(out, ws, term, k, grid.r, grid.w, ρ, σ)
        return E, out
    end

    # n = ρα + ρβ and γ = σαα + 2σαβ + σββ with exactly representable parts: halves and quarters.
    split_spin(n, g) = (vcat((n ./ 2)', (n ./ 2)'), vcat((g ./ 4)', (g ./ 4)', (g ./ 4)'))
end

@testitem "toy kernel: discrete gradient identity against PureTaylor over BigFloat" setup = [NLCReference] begin
    using .NLCReference
    for grid in (NLCReference.g3(), NLCReference.cluster(12))
        term = ToyNLC()
        E, out = NLCReference.run(term, Val(1), grid)
        Eb = NLCReference.big_energy(term, grid)
        # (b): each entry sums at most N terms, each within a few eps.
        N = length(grid.w)
        @test abs(E - Eb) <= 16 * N * eps() * abs(Eb)
        dn, dg = NLCReference.exact_gradient(term, grid.r, grid.w, grid.n, grid.g)
        for i in 1:N
            @test abs(grid.w[i] * out.vrho[i] - dn[i]) <= 16 * N * eps() * abs(dn[i])
            @test abs(grid.w[i] * out.vsigma[i] - dg[i]) <= 16 * N * eps() * abs(dg[i])
        end
        # e is the energy density: E = Σ w e.
        @test abs(sum(grid.w .* out.e) - E) <= 4 * N * eps() * abs(E)
        # Order 0 returns the same energy density.
        E0, out0 = NLCReference.run(term, Val(0), grid)
        @test E0 == E && out0.e == out.e
    end
end

@testitem "toy kernel: one point and the diagonal" setup = [NLCReference] begin
    using .NLCReference
    # One point: Φ = 1 on the diagonal, so A = scale q; vrho and vsigma come from B = -q R² Φ² = 0
    # at R = 0 plus nothing else, and the gradient identity holds with the diagonal counted once.
    term = ToyNLC()
    grid = (r = zeros(3, 1), w = [0.5], n = [0.3], g = [0.2])
    E, out = NLCReference.run(term, Val(1), grid)
    q = 0.5 * 0.3
    A = -1.5 * q
    @test out.e[1] ≈ 0.3 * (0.002 + A / 2) rtol = 4eps()
    @test out.vrho[1] ≈ 0.002 + A rtol = 4eps()
    @test iszero(out.vsigma[1])
    dn, dg = NLCReference.exact_gradient(term, grid.r, grid.w, grid.n, grid.g)
    @test grid.w[1] * out.vrho[1] ≈ dn[1] rtol = 8eps()
    # Two coincident-in-p points one unit apart: the diagonal terms matter in B.
    two = (r = [0.0 1.0; 0.0 0.0; 0.0 0.0], w = [0.5, 0.7], n = [0.3, 0.2], g = [0.2, 0.1])
    _, out2 = NLCReference.run(term, Val(1), two)
    dn2, dg2 = NLCReference.exact_gradient(term, two.r, two.w, two.n, two.g)
    @test all(i -> abs(two.w[i] * out2.vrho[i] - dn2[i]) <= 16 * eps() * abs(dn2[i]), 1:2)
    @test all(i -> abs(two.w[i] * out2.vsigma[i] - dg2[i]) <= 16 * eps() * abs(dg2[i]), 1:2)
end

@testitem "toy kernel: ranges, thresholds and weights" setup = [NLCReference] begin
    using .NLCReference
    term = ToyNLC()
    grid = NLCReference.cluster(20)
    N = 20
    ws = nlc_workspace(term, N)
    nlc_prepare!(ws, term, Val(1), grid.r, grid.w, grid.n, grid.g)
    whole = (; e = zeros(N), vrho = zeros(N), vsigma = zeros(N))
    parts = (; e = fill(NaN, N), vrho = fill(NaN, N), vsigma = fill(NaN, N))
    nlc_accumulate!(whole, ws, term, Val(1), 1:N)
    nlc_accumulate!(parts, ws, term, Val(1), 1:7)
    # A range writes only its own entries.
    @test all(isnan, parts.e[8:end]) && all(isnan, parts.vrho[8:end]) && all(isnan, parts.vsigma[8:end])
    nlc_accumulate!(parts, ws, term, Val(1), 8:N)
    @test parts == whole
    nlc_accumulate!(parts, ws, term, Val(1), 1:0)
    @test parts == whole

    # A sub-threshold point is left out as an inner and an outer point and has zero outputs.
    low = (; r = copy(grid.r), w = copy(grid.w), n = copy(grid.n), g = copy(grid.g))
    low.n[5] = 0.999e-10
    E, out = NLCReference.run(term, Val(1), low)
    keep = setdiff(1:N, 5)
    sub = (r = low.r[:, keep], w = low.w[keep], n = low.n[keep], g = low.g[keep])
    Es, outs = NLCReference.run(term, Val(1), sub)
    @test iszero(out.e[5]) && iszero(out.vrho[5]) && iszero(out.vsigma[5])
    @test out.e[keep] == outs.e && out.vrho[keep] == outs.vrho && out.vsigma[keep] == outs.vsigma
    @test E == Es
    # n equal to the threshold is kept.
    low.n[5] = 1.0e-10
    _, out = NLCReference.run(term, Val(1), low)
    @test !iszero(out.e[5])

    # A zero weight contributes nothing as an inner point but has its own outputs; a negative weight
    # equals the exact energy.
    wgrid = (; r = grid.r, w = copy(grid.w), n = grid.n, g = grid.g)
    wgrid.w[3] = 0.0
    wgrid.w[4] = -0.4
    E, out = NLCReference.run(term, Val(1), wgrid)
    Eb = NLCReference.big_energy(term, wgrid)
    @test abs(E - Eb) <= 16 * N * eps() * abs(Eb)
    @test !iszero(out.e[3])
end

@testitem "toy kernel: polarized equalities" setup = [NLCReference] begin
    using .NLCReference
    term = ToyNLC()
    grid = NLCReference.cluster(10)
    E, out = NLCReference.run(term, Val(1), grid)
    Ep, outp = NLCReference.run(term, Val(1), grid; polarized = true)
    @test Ep == E && outp.e == out.e
    @test outp.vrho[1, :] == outp.vrho[2, :] == out.vrho
    @test outp.vsigma[1, :] == out.vsigma && outp.vsigma[3, :] == out.vsigma
    @test outp.vsigma[2, :] == 2 .* out.vsigma
    # Antiparallel gradients: γ = 0 and the outputs are those of γ = 0.
    ρ = vcat((grid.n ./ 2)', (grid.n ./ 2)')
    σ = vcat(fill(0.01, 1, 10), fill(-0.01, 1, 10), fill(0.01, 1, 10))
    _, out0 = NLCReference.run(term, Val(1), (; grid..., g = zeros(10)))
    ws = nlc_workspace(term, 10)
    o = (; e = zeros(10), vrho = zeros(2, 10), vsigma = zeros(3, 10))
    nlc_evaluate!(o, ws, term, Val(1), grid.r, grid.w, ρ, σ)
    @test o.e == out0.e && o.vrho[1, :] == out0.vrho
    # The threshold is on the total density.
    ρt = fill(0.6e-10, 2, 10)
    σt = fill(0.0, 3, 10)
    nlc_evaluate!(o, ws, term, Val(1), grid.r, grid.w, ρt, σt)
    @test !any(iszero, o.e)
    nlc_evaluate!(o, ws, term, Val(1), grid.r, grid.w, fill(0.4e-10, 2, 10), σt)
    @test all(iszero, o.e) && all(iszero, o.vrho) && all(iszero, o.vsigma)
end

@testitem "toy kernel: input errors" setup = [NLCReference] begin
    using .NLCReference
    term = ToyNLC()
    g = NLCReference.g3()
    ws = nlc_workspace(term, 3)
    out() = (; e = zeros(3), vrho = zeros(3), vsigma = zeros(3))
    ev(; r = g.r, w = g.w, n = g.n, γ = g.g, o = out(), k = Val(1), ws = ws) = nlc_evaluate!(o, ws, term, k, r, w, n, γ)
    @test ev() isa Float64
    @test_throws "xc: ρ = -0.3 is negative" ev(n = [-0.3, 0.05, 0.001])
    @test_throws "xc: σ = -1.0 is negative" ev(γ = [-1.0, 1.0e-3, 1.0e-7])
    @test_throws "xc: ρ = NaN is not finite" ev(n = [NaN, 0.05, 0.001])
    @test_throws "xc: x = NaN is not finite" ev(r = [NaN 1.5 0.0; 0.0 0.0 2.0; 0.0 0.0 1.0])
    @test_throws "xc: w = Inf is not finite" ev(w = [0.5, Inf, 2.0])
    @test_throws "xc: r must have 3 rows" ev(r = g.r[1:2, :])
    @test_throws DimensionMismatch ev(w = g.w[1:2])
    @test_throws DimensionMismatch ev(n = g.n[1:2])
    @test_throws DimensionMismatch ev(o = (; e = zeros(2), vrho = zeros(3), vsigma = zeros(3)))
    @test_throws DimensionMismatch ev(o = (; e = zeros(3), vrho = zeros(3, 3), vsigma = zeros(3, 3)))
    @test_throws "a nonlocal correlation is available at orders 0 and 1" ev(k = Val(2))
    @test_throws "xc: the workspace holds 3 points, the grid has 4" nlc_prepare!(ws, term, Val(0), zeros(3, 4), ones(4), fill(0.1, 4), fill(0.1, 4))
    @test_throws "xc: the output has no field vrho" ev(o = (; e = zeros(3)))
    # |σαβ| beyond √(σαα σββ).
    ρp = [0.1 0.1 0.1; 0.1 0.1 0.1]
    σp = [0.01 0.01 0.01; 0.02 0.02 0.02; 0.01 0.01 0.01]
    @test_throws "xc: σαβ = 0.02 exceeds" nlc_prepare!(ws, term, Val(0), g.r, g.w, ρp, σp)
    # Float32 σ: the slack is 8 eps(Float32), as for the semilocal functionals.
    aa, bb = 0.3f0, 0.7f0
    ρ32 = fill(0.1f0, 2, 3)
    for (ab, ok) in ((nextfloat(sqrt(aa) * sqrt(bb)), true), (sqrt(aa) * sqrt(bb) * (1 + 16 * eps(Float32)), false))
        σ32 = repeat([aa, ab, bb], 1, 3)
        point() = xc_derivatives(pbe(), Val(0), (0.1f0, 0.1f0), (aa, ab, bb))
        grid() = nlc_prepare!(ws, term, Val(0), g.r, g.w, ρ32, σ32)
        if ok
            @test point() isa NamedTuple
            @test grid() == 3
        else
            msg = "xc: σαβ = $ab exceeds √(σαα·σββ) for σαα = $aa, σββ = $bb"
            @test_throws msg point()
            @test_throws msg grid()
        end
    end
    # An output sharing memory with an input.
    buf = zeros(3)
    @test_throws "an output shares memory" nlc_evaluate!((; e = buf), ws, term, Val(0), g.r, g.w, buf, g.g)
    # Accumulate before a prepare, and at an order above the prepared one.
    fresh = nlc_workspace(term, 3)
    @test_throws "has not been prepared" nlc_accumulate!(out(), fresh, term, Val(0), 1:3)
    nlc_prepare!(fresh, term, Val(0), g.r, g.w, g.n, g.g)
    @test_throws "has not been prepared" nlc_accumulate!(out(), fresh, term, Val(1), 1:3)
    @test_throws "outside the prepared grid" nlc_accumulate!(out(), fresh, term, Val(0), 1:4)
end

@testitem "toy kernel: generic indexing" setup = [NLCReference] begin
    using .NLCReference, OffsetArrays
    term = ToyNLC()
    grid = NLCReference.cluster(9)
    E, out = NLCReference.run(term, Val(1), grid)
    N = 9
    # Offset axes on every array.
    r = OffsetArray(grid.r, 0:2, 4:12)
    w = OffsetArray(grid.w, 4:12)
    n = OffsetArray(grid.n, 4:12)
    γ = OffsetArray(grid.g, 4:12)
    o = (; e = OffsetArray(zeros(N), 4:12), vrho = OffsetArray(zeros(N), 4:12), vsigma = OffsetArray(zeros(N), 4:12))
    ws = nlc_workspace(term, N)
    Eo = nlc_evaluate!(o, ws, term, Val(1), r, w, n, γ)
    @test Eo == E && collect(o.e) == out.e && collect(o.vrho) == out.vrho && collect(o.vsigma) == out.vsigma
    @test axes(o.e) == (4:12,)
    # Ranges of the offset axis.
    o2 = (; e = OffsetArray(zeros(N), 4:12), vrho = OffsetArray(zeros(N), 4:12), vsigma = OffsetArray(zeros(N), 4:12))
    nlc_accumulate!(o2, ws, term, Val(1), 4:6)
    nlc_accumulate!(o2, ws, term, Val(1), 7:12)
    @test collect(o2.vrho) == out.vrho
    # Views of larger arrays.
    big_r = rand(3, 20)
    big_r[:, 3:11] = grid.r
    bw = rand(20)
    bw[3:11] = grid.w
    bn = rand(20)
    bn[3:11] = grid.n
    bg = rand(20)
    bg[3:11] = grid.g
    bo = (; e = zeros(20), vrho = zeros(20), vsigma = zeros(20))
    vo = map(a -> view(a, 3:11), bo)
    Ev = nlc_evaluate!(vo, ws, term, Val(1), view(big_r, :, 3:11), view(bw, 3:11), view(bn, 3:11), view(bg, 3:11))
    @test Ev == E && vo.e == out.e && vo.vrho == out.vrho
    @test all(iszero, bo.e[[1:2; 12:20]])
    # Polarized offset arrays.
    ρ, σ = NLCReference.split_spin(grid.n, grid.g)
    po = (; e = OffsetArray(zeros(N), 4:12), vrho = OffsetArray(zeros(2, N), 1:2, 4:12), vsigma = OffsetArray(zeros(3, N), 0:2, 4:12))
    Ep = nlc_evaluate!(po, ws, term, Val(1), r, w, OffsetArray(ρ, 5:6, 4:12), OffsetArray(σ, 1:3, 4:12))
    @test Ep == E && collect(po.vrho)[1, :] == out.vrho && collect(po.vsigma)[2, :] == 2 .* out.vsigma
end

@testitem "toy kernel: a request other than orders 0 and 1 is rejected" setup = [NLCReference] begin
    using .NLCReference
    term = ToyNLC()
    g = NLCReference.g3()
    ws = nlc_workspace(term, 3)
    o = (; e = zeros(3), vrho = zeros(3), vsigma = zeros(3))
    msg = "xc: a nonlocal correlation is available at orders 0 and 1, got Val(force)"
    @test_throws msg nlc_prepare!(ws, term, Val(:force), g.r, g.w, g.n, g.g)
    @test_throws msg nlc_evaluate!(o, ws, term, Val(:force), g.r, g.w, g.n, g.g)
    @test_throws msg nlc_accumulate!(o, ws, term, Val(:force), 1:3)
    # A rejected request leaves the outputs of a valid one as they are.
    E, out = NLCReference.run(term, Val(1), g)
    @test E == nlc_evaluate!(o, ws, term, Val(1), g.r, g.w, g.n, g.g) && o.vrho == out.vrho
    @test isnothing(nonlocal_term(pbe()))
end

@testitem "toy kernel: StrictMode signatures of the grid layer" tags = [:checks] setup = [NLCReference] begin
    using .NLCReference, StrictModeTest
    T = Float64
    term = ToyNLC{T}
    ws = PureXC.NLCWorkspace{T, 1}
    V = Vector{T}
    M = Matrix{T}
    out0 = @NamedTuple{e::V}
    out1 = @NamedTuple{e::V, vrho::V, vsigma::V}
    outp = @NamedTuple{e::V, vrho::M, vsigma::M}
    plain = Tuple[]
    bang = Tuple[]
    for k in (Val{0}, Val{1})
        push!(plain, (PureXC._nlc_row, (term, k, ws, Int)))
        push!(plain, (PureXC._nlc_point_outputs, (term, k, ws, Int, T, T)))
        push!(bang, (nlc_prepare!, (ws, term, k, M, V, V, V)))
        push!(bang, (nlc_prepare!, (ws, term, k, M, V, M, M)))
        push!(bang, (nlc_accumulate!, (k == Val{0} ? out0 : out1, ws, term, k, UnitRange{Int})))
        push!(bang, (nlc_evaluate!, (k == Val{0} ? out0 : out1, ws, term, k, M, V, V, V)))
    end
    push!(bang, (nlc_accumulate!, (outp, ws, term, Val{1}, UnitRange{Int})))
    push!(bang, (nlc_evaluate!, (outp, ws, term, Val{1}, M, V, M, M)))
    fs = test_signatures([plain; bang]; guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
    fs = test_signatures(bang; guarantees = (:noalloc,))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end

@testitem "pair loop index range: shared axes and the mismatch error" begin
    a, b = zeros(3), view(zeros(5), 2:4)
    @test PureXC._nlc_eachindex(a, b, a) == axes(a, 1)
    @test PureXC._nlc_eachindex(a) == axes(a, 1)
    @test_throws "arrays of the pair loop differ in axes" PureXC._nlc_eachindex(a, zeros(4))
    @test_throws DimensionMismatch PureXC._nlc_eachindex(a, view(zeros(5), 1:2), b)
end

@testitem "toy kernel: the half sum with the generic pair_both equals the row sums" setup = [NLCReference] begin
    using .NLCReference
    # 3 and 40 points lie in one block of the half sum, 1100 in three.
    for grid in (NLCReference.g3(), NLCReference.cluster(40), NLCReference.cluster(1100))
        toy = ToyNLC()
        E, o = NLCReference.run(toy, Val(1), grid)
        Eh, oh = NLCReference.run(ToyHalfNLC(toy), Val(1), grid)
        # Bounds on the rounding of the two summation orders; measured worst 0 (energy) and 2.3e-16 (outputs).
        @test Eh ≈ E rtol = 1.0e-13
        @test NLCReference.run(ToyHalfNLC(toy), Val(0), grid)[2].e ≈ o.e rtol = 1.0e-12
        for f in (:e, :vrho, :vsigma)
            @test getfield(oh, f) ≈ getfield(o, f) rtol = 1.0e-12
        end
    end
end

@testitem "toy kernel: the half sum omits the diagonal when the term does" setup = [NLCReference] begin
    using .NLCReference
    for grid in (NLCReference.g3(), NLCReference.cluster(40))
        toy = ToyNLC()
        E, o = NLCReference.run(ToyFlagNLC{false, true}(toy), Val(1), grid)
        Eh, oh = NLCReference.run(ToyFlagNLC{true, true}(toy), Val(1), grid)
        Ed, _ = NLCReference.run(ToyFlagNLC{true, false}(toy), Val(1), grid)
        @test Eh ≈ E rtol = 1.0e-13
        @test !(Ed ≈ E)
        @test NLCReference.run(ToyFlagNLC{true, true}(toy), Val(0), grid)[2].e ≈ o.e rtol = 1.0e-12
        for f in (:e, :vrho, :vsigma)
            @test getfield(oh, f) ≈ getfield(o, f) rtol = 1.0e-12
        end
    end
end
