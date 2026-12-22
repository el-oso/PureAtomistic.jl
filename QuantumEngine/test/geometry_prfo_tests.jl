# The partitioned rational-function step, the Bofill update and the trust radius of `Geometry`, on
# closed-form spectra and seeded random ones.

@testmodule PRFOCheck begin
    using LinearAlgebra: Diagonal, I, Symmetric, eigvals, norm, qr
    using Random: Xoshiro, rand, randn
    using QuantumEngine.Geometry: PRFOWorkspace, prfo_step!

    """Whether every entry of `a` and `b` agrees within 8 eps: two runs of one computation differ by the order of a few sums at most."""
    same(a, b) = axes(a) == axes(b) && all(isapprox.(a, b; rtol = 8 * eps(eltype(a))))

    # The step and the shifts for the eigenpairs `b`, `V` and the gradient `g`, following mode `p`.
    function step(b, V, g, p, trust; kick = false, force_floor = 0, tau = 0)
        T = eltype(b)
        ws = PRFOWorkspace{T}(length(b))
        h, predicted = prfo_step!(zeros(T, length(b)), ws, b, V, g, p, trust; kick, force_floor, tau)
        return h, predicted, ws
    end

    function orthogonal(rng, T, n)
        return Matrix{T}(Matrix(qr(randn(rng, T, n, n)).Q))
    end

    # The step in the eigenbasis in BigFloat for the eigenvalues b and gradient F, scaled to the radius
    # trust, and the length of the unscaled step. The offset δ = b_min − λ_n is bisected.
    function reference(b, F, p, trust)
        bb, FF = big.(b), big.(F)
        minimized = [i for i in eachindex(bb) if i != p]
        bmin = minimum(bb[minimized])
        lo = max(bmin, big(0))
        hi = lo + sqrt(sum(i -> FF[i]^2, minimized))
        for _ in 1:400
            δ = (lo + hi) / 2
            f = bmin - δ + sum(i -> FF[i]^2 / ((bb[i] - bmin) + δ), minimized)
            f > 0 ? (lo = δ) : (hi = δ)
        end
        δ = (lo + hi) / 2
        c = similar(bb)
        for i in minimized
            c[i] = -FF[i] / ((bb[i] - bmin) + δ)
        end
        c[p] = (bb[p] + sqrt(bb[p]^2 + 4 * FF[p]^2)) / 2 / FF[p]
        len = sqrt(sum(abs2, c))
        return len > trust ? c .* (trust / len) : c, len
    end
end

@testitem "prfo: closed form" setup = [PRFOCheck] begin
    for T in (Float64, Float32)
        b, F = T[-1, 1], T[1, 1]
        h, predicted, ws = PRFOCheck.step(b, Matrix{T}(PRFOCheck.I, 2, 2), F, 1, T(10))
        r = 2 / (1 + sqrt(T(5)))
        @test abs(h[1] - r) <= 8 * eps(T)
        @test abs(h[2] + r) <= 8 * eps(T)
        # Fᵀh = 0 and the two curvature terms cancel.
        @test abs(predicted) <= 8 * eps(T)
        # The Newton limit of the minimized modes: h_i → −F_i / b_i as F → 0.
        b3 = T[-1, 1, 2]
        F3 = T(1.0e-3) .* T[1, 1, 1]
        h3, = PRFOCheck.step(b3, Matrix{T}(PRFOCheck.I, 3, 3), F3, 1, T(10))
        @test h3[2] ≈ -F3[2] / b3[2] rtol = 1.0e-2
        @test h3[3] ≈ -F3[3] / b3[3] rtol = 1.0e-2
        @test h3[1] > 0
    end
end

@testitem "prfo: oracle 2d model" setup = [PRFOCheck] begin
    # E = −x² + y² at (1, 1): g = (−2, 2), H = diag(−2, 2), the negative mode followed, trust 1.0.
    for T in (Float64, Float32)
        h, = PRFOCheck.step(T[-2, 2], Matrix{T}(PRFOCheck.I, 2, 2), T[-2, 2], 1, T(1))
        @test abs(h[1] + T(0.61803)) <= 1.0e-4
        @test abs(h[2] + T(0.61803)) <= 1.0e-4
    end
end

@testitem "prfo: shifts" setup = [PRFOCheck] begin
    using Random: Xoshiro, rand, randn
    rng = Xoshiro(7)
    for T in (Float64, Float32), trial in 1:20
        n = 6
        b = sort(T(6) .* rand(rng, T, n) .- 3)
        V = PRFOCheck.orthogonal(rng, T, n)
        g = randn(rng, T, n)
        p = 1 + trial % n
        h, predicted, ws = PRFOCheck.step(b, V, g, p, T(1.0e3))
        λp, λn = ws.shifts
        F = V' * g
        @test λp > 0
        minimized = [i for i in 1:n if i != p]
        # The lowest root lies on the branch below every minimized eigenvalue and below zero.
        @test λn < min(0, minimum(b[minimized]))
        # A forward error bound on λ_n: the residual of the secular function r(λ) = λ − Σ F_i²/(λ − b_i)
        # is at most 16 eps |λ_n| times its slope, the rounding of λ_n propagated through r.
        terms = [big(F[i])^2 / (big(λn) - big(b[i])) for i in minimized]
        slope = 1 + sum(i -> (big(F[i]) / (big(λn) - big(b[i])))^2, minimized)
        @test abs(big(λn) - sum(terms)) <= 16 * eps(T) * abs(λn) * slope
        # The step solves (H − Λ) h = −g with Λ = V diag(λ_n, …, λ_p, …, λ_n) Vᵀ.
        λ = [i == p ? λp : λn for i in 1:n]
        Hm = V * PRFOCheck.Diagonal(b) * V'
        resid = (Hm - V * PRFOCheck.Diagonal(λ) * V') * h + g
        @test PRFOCheck.norm(resid) <= 200 * eps(T) * (PRFOCheck.norm(Hm - V * PRFOCheck.Diagonal(λ) * V') * PRFOCheck.norm(h) + PRFOCheck.norm(g))
        @test abs(predicted - (g' * h + h' * Hm * h / 2)) <= 200 * eps(T) * (abs(g' * h) + abs(h' * Hm * h) / 2)
    end
    # No cancellation for a large negative curvature: λ_p to 4 eps relative.
    for T in (Float64, Float32)
        b, g = T[-1.0e8, 1], T[1, 0.5]
        _, _, ws = PRFOCheck.step(b, Matrix{T}(PRFOCheck.I, 2, 2), g, 1, T(1))
        bb = big(b[1])
        exact = (bb + sqrt(bb^2 + 4 * big(g[1])^2)) / 2
        @test abs(ws.shifts[1] - exact) <= 4 * eps(T) * exact
    end
end

@testitem "prfo: shift forms of the followed mode" setup = [PRFOCheck] begin
    # The two forms of λ_p on both sides of b_p = 0, and F_p = 0.
    for T in (Float64, Float32), bp in T[-3, -1.0e-3, 0, 1.0e-3, 3]
        I2 = Matrix{T}(PRFOCheck.I, 2, 2)
        _, _, ws = PRFOCheck.step(T[bp, 2], I2, T[0.7, 0.5], 1, T(10))
        exact = (big(bp) + sqrt(big(bp)^2 + 4 * big(T(0.7))^2)) / 2
        @test abs(ws.shifts[1] - exact) <= 4 * eps(T) * exact
        _, _, ws = PRFOCheck.step(T[bp, 2], I2, T[0, 0.5], 1, T(10))
        @test iszero(ws.shifts[1])
    end
end

@testitem "prfo: shift near a pole" setup = [PRFOCheck] begin
    using Random: Xoshiro, rand
    rng = Xoshiro(13)
    for T in (Float64, Float32), Fmin in T[1.0e-2, 1.0e-3, 1.0e-4], trial in 1:3
        # Followed mode −2; minimized modes b_min = −1 with the tiny F_min, and a positive one.
        b = T[-2, -1, 3]
        F = T[0.5 + rand(rng, T), Fmin * (1 + rand(rng, T)), 0.4 + rand(rng, T)]
        h, _, ws = PRFOCheck.step(b, Matrix{T}(PRFOCheck.I, 3, 3), F, 1, T(1.0e6))
        ref, _ = PRFOCheck.reference(b, F, 1, big(T(1.0e6)))
        λn = ws.shifts[2]
        for i in 1:3
            bound = 16 * eps(T) * abs(λn) / max(abs(λn - b[i]), eps(T)) + 8 * eps(T)
            @test abs(h[i] - ref[i]) <= bound * abs(ref[i])
        end
        @test λn <= min(0, b[2])
    end
    # A pole closer than the rounding of λ_n: the offset keeps the step finite and the cap makes it the
    # trust radius; the step equals the capped BigFloat step to a few eps.
    for T in (Float64, Float32)
        b, F = T[-2, -1, 3], T[0.7, 1.0e-4, 0.5]
        F[2] = T === Float64 ? 1.0e-9 : T(3.0e-5)
        trust = T(0.5)
        h, _, ws = PRFOCheck.step(b, Matrix{T}(PRFOCheck.I, 3, 3), F, 1, trust)
        ref, uncapped = PRFOCheck.reference(b, F, 1, big(trust))
        @test all(isfinite, h)
        @test uncapped > 1000 * trust
        @test PRFOCheck.norm(h - ref) <= 16 * eps(T) * trust
    end
end

@testitem "prfo: zero gradient" setup = [PRFOCheck] begin
    for T in (Float64, Float32)
        c, s = T(0.6), T(0.8)
        V = T[-s c 0; c s 0; 0 0 1]
        # With the kick requested, the followed vector, its largest-magnitude component positive, is climbed by the trust
        # radius; without it no step is taken along the followed mode.
        @test iszero(PRFOCheck.step(T[1, 2, 3], V, zeros(T, 3), 1, T(0.25))[1])
        h, predicted, = PRFOCheck.step(T[1, 2, 3], V, zeros(T, 3), 1, T(0.25); kick = true)
        @test all(isfinite, h) && isfinite(predicted)
        @test abs(PRFOCheck.norm(h) - T(0.25)) <= 4 * eps(T)
        @test h ≈ T(0.25) .* T[s, -c, 0] atol = 4 * eps(T)
        # At an index-one point or an index-two point nothing moves without the kick.
        h, predicted, = PRFOCheck.step(T[-1, 2, 3], V, zeros(T, 3), 1, T(0.25))
        @test iszero(h) && iszero(predicted)
        @test iszero(PRFOCheck.step(T[-2, -1, 3], V, zeros(T, 3), 1, T(0.25))[1])
        # The force floor: a followed component of either sign within it counts as zero when `b_p ≥ -tau`, so the
        # followed mode takes no step and the other modes still do, with or without the kick; the sign of the noise
        # cannot decide the direction of a full trust step. A component above the floor follows the formula, and
        # so does any component of a followed mode with `b_p < -tau`.
        I3 = Matrix{T}(PRFOCheck.I, 3, 3)
        ff, tau = T(1.0e-3), T(1.0e-6)
        for kick in (false, true), f in (T(1.0e-7), T(0.9) * ff)
            hp = PRFOCheck.step(T[2, 2, 3], I3, T[f, 0.5, 0], 1, T(0.25); kick, force_floor = ff, tau)[1]
            hm = PRFOCheck.step(T[2, 2, 3], I3, T[-f, 0.5, 0], 1, T(0.25); kick, force_floor = ff, tau)[1]
            @test PRFOCheck.same(hp, hm)
            @test kick ? hp[1] > 0 : iszero(hp[1])
            @test hp[2] < 0
        end
        hp = PRFOCheck.step(T[2, 2, 3], I3, T[2 * ff, 0.5, 0], 1, T(0.25); force_floor = ff, tau)[1]
        hm = PRFOCheck.step(T[2, 2, 3], I3, T[-2 * ff, 0.5, 0], 1, T(0.25); force_floor = ff, tau)[1]
        @test hp[1] > 0 && hm[1] < 0
        @test abs(hp[1]) > T(0.01)
        # A followed mode with a negative curvature takes the formula's step however small the component is.
        h = PRFOCheck.step(T[-1, 2, 3], I3, T[T(1.0e-7), 0, 0], 1, T(0.25); force_floor = ff, tau)[1]
        @test h[1] ≈ T(1.0e-7) rtol = 4 * eps(T)^T(0.5)
        # A curvature within `tau` of zero is not negative.
        @test iszero(PRFOCheck.step(T[-T(1.0e-8), 2, 3], I3, T[T(1.0e-7), 0, 0], 1, T(0.25); force_floor = ff, tau)[1])
        # The kick component and the minimized components are scaled together to the trust radius: the minimized
        # shift of mode 2 is `λ = 1 - √1.25`, its step `-F/(b - λ)` against the kick `+trust`.
        h, = PRFOCheck.step(T[1, 2, 3], I3, T[0, 0.5, 0], 1, T(0.25); kick = true)
        c2 = -T(0.5) / (2 - (1 - sqrt(T(1.25))))
        @test PRFOCheck.norm(h) ≈ T(0.25) rtol = 4 * eps(T)
        @test h[1] > 0 && h[2] < 0 && iszero(h[3])
        @test h[2] / h[1] ≈ c2 / T(0.25) rtol = 16 * eps(T)
    end
end

@testitem "prfo: trust" setup = [PRFOCheck] begin
    using QuantumEngine.Geometry: _trust_update
    for T in (Float64, Float32)
        b, F = T[-1, 1], T[1, 1]
        h, predicted, = PRFOCheck.step(b, Matrix{T}(PRFOCheck.I, 2, 2), F, 1, T(0.5))
        @test abs(PRFOCheck.norm(h) - T(0.5)) <= 4 * eps(T)
        @test abs(predicted) <= 8 * eps(T)
        t = T(0.1)
        @test PRFOCheck.same(_trust_update(t, T(0.1), T(0.1)), t / 2)
        @test PRFOCheck.same(_trust_update(t, T(2.5), T(0.1)), t / 2)
        @test PRFOCheck.same(_trust_update(t, T(1), T(0.095)), 2t)
        @test PRFOCheck.same(_trust_update(T(0.2), T(1), T(0.2)), T(0.3))
        @test PRFOCheck.same(_trust_update(T(0.2), T(1), T(0.2); tmax = T(0.25)), T(0.25))
        @test PRFOCheck.same(_trust_update(t, T(1), T(0.05)), t)
        @test PRFOCheck.same(_trust_update(t, T(0.5), T(0.1)), t)
        @test PRFOCheck.same(_trust_update(t, T(1.5), T(0.1)), t)
        # The bounds themselves are inside the unchanged band.
        for ratio in (T(0.25), T(2), T(0.75), T(1.25))
            @test PRFOCheck.same(_trust_update(t, ratio, T(0.1)), t)
        end
    end
end

@testitem "prfo: errors" setup = [PRFOCheck] begin
    using QuantumEngine.Geometry: Geometry, PRFOWorkspace, prfo_step!, bofill_update!
    T = Float64
    ws = PRFOWorkspace{T}(2)
    V = Matrix{T}(PRFOCheck.I, 2, 2)
    @test_throws "geometry: the P-RFO workspace needs a dimension of at least 0" PRFOWorkspace{T}(-1)
    @test_throws "geometry: the followed mode must lie in 1:2, got 3" prfo_step!(zeros(T, 2), ws, T[-1, 1], V, ones(T, 2), 3, T(1))
    @test_throws "geometry: the trust radius must be positive" prfo_step!(zeros(T, 2), ws, T[-1, 1], V, ones(T, 2), 1, T(0))
    @test_throws "geometry: the P-RFO step needs h, b and g of length 2" prfo_step!(zeros(T, 3), ws, T[-1, 1], V, ones(T, 2), 1, T(1))
    @test_throws "geometry: the P-RFO gradient and eigenvectors must be finite" prfo_step!(zeros(T, 2), ws, T[-1, 1], V, T[NaN, 1], 1, T(1))
    @test_throws "geometry: the P-RFO gradient and eigenvectors must be finite" prfo_step!(zeros(T, 2), ws, T[-1, 1], V, T[Inf, 1], 1, T(1))
    @test_throws "geometry: the trust-radius ratio must be finite" Geometry._trust_update(T(0.1), T(NaN), T(0.1))
    @test_throws "geometry: the trust-radius ratio must be finite" Geometry._trust_update(T(0.1), T(Inf), T(0.1))
    @test_throws "geometry: the Bofill update needs H of size 2 × 2" bofill_update!(zeros(T, 3, 3), ws, ones(T, 2), ones(T, 2))
end

@testitem "bofill: secant and symmetry" setup = [PRFOCheck] begin
    using Random: Xoshiro, rand, randn
    using QuantumEngine.Geometry: PRFOWorkspace, bofill_update!
    rng = Xoshiro(11)
    for T in (Float64, Float32)
        n = 5
        ws = PRFOWorkspace{T}(n)
        A = randn(rng, T, n, n)
        H0 = A + A'
        s, y = randn(rng, T, n), randn(rng, T, n)
        H = copy(H0)
        @test bofill_update!(H, ws, s, y) === H
        @test PRFOCheck.norm(H * s - y) <= 32 * eps(T) * PRFOCheck.norm(y)
        @test PRFOCheck.same(H, H')
        # ξ ∥ s (φ = 1) is SR1.
        ξ = T(0.7) .* s
        H = copy(H0)
        bofill_update!(H, ws, s, H0 * s + ξ)
        @test PRFOCheck.norm(H - (H0 + ξ * ξ' / (ξ' * s))) <= 16 * eps(T) * PRFOCheck.norm(H0)
        # ξ ⊥ s (φ = 0) is PSB.
        r = randn(rng, T, n)
        ξ = r - (r' * s / (s' * s)) * s
        H = copy(H0)
        bofill_update!(H, ws, s, H0 * s + ξ)
        ss = s' * s
        psb = (ξ * s' + s * ξ') / ss - (s' * ξ) * (s * s') / ss^2
        @test PRFOCheck.norm(H - (H0 + psb)) <= 16 * eps(T) * PRFOCheck.norm(H0)
        # A pair with sᵀy < 0 makes the Hessian indefinite; a BFGS update could not.
        H = Matrix{T}(2PRFOCheck.I, 2, 2)
        bofill_update!(H, PRFOWorkspace{T}(2), T[1, 0], T[-1, 0])
        @test minimum(PRFOCheck.eigvals(PRFOCheck.Symmetric(H))) < 0
        # An exact secant pair or a zero step leaves H unchanged.
        H = T[2 0; 0 3]
        bofill_update!(H, PRFOWorkspace{T}(2), T[1, 1], T[2, 3])
        @test PRFOCheck.same(H, T[2 0; 0 3])
        bofill_update!(H, PRFOWorkspace{T}(2), zeros(T, 2), T[1, 1])
        @test PRFOCheck.same(H, T[2 0; 0 3])
    end
end

@testitem "prfo_step!: allocation-free" tags = [:checks] setup = [PRFOCheck] begin
    using StrictModeTest: @test_noalloc
    using Random: Xoshiro, randn
    using QuantumEngine.Geometry: PRFOWorkspace, prfo_step!
    rng = Xoshiro(3)
    for T in (Float64, Float32)
        n = 12
        b = sort(randn(rng, T, n))
        bpos = T(0.5) .+ T(0.1) .* collect(T, 1:n)
        V = PRFOCheck.orthogonal(rng, T, n)
        g, g0, h = randn(rng, T, n), zeros(T, n), zeros(T, n)
        ws = PRFOWorkspace{T}(n)
        trust = T(0.3)
        @test (@test_noalloc prfo_step!(h, ws, b, V, g, 1, trust))[1] === h
        # The kick branch: zero gradient and no negative eigenvalue.
        @test (@test_noalloc prfo_step!(h, ws, bpos, V, g0, 1, trust; kick = true))[1] === h
        @test (@test_noalloc prfo_step!(h, ws, b, V, g0, 1, trust))[1] === h
    end
end

@testitem "bofill_update!: allocation-free" tags = [:checks] setup = [PRFOCheck] begin
    using Random: Xoshiro, rand, randn
    using StrictModeTest: @test_noalloc
    using QuantumEngine.Geometry: PRFOWorkspace, bofill_update!
    rng = Xoshiro(5)
    for T in (Float64, Float32)
        n = 12
        A = randn(rng, T, n, n)
        H = A + A'
        s, y = randn(rng, T, n), randn(rng, T, n)
        ws = PRFOWorkspace{T}(n)
        @test (@test_noalloc bofill_update!(H, ws, s, y)) === H
    end
end
