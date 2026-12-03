# The oracle's Boys algorithm (test/reference/oracle_boys.jl): the variant against a BigFloat run
# of the same recurrences, its error against the Boys series, and the effect of passing it to the
# integrals in place of `boys!`. The last two items report estimates of the oracle's defect and
# assert only that they are finite.

# Class (b): three roundings per recurrence step, `u = eps/2` each, propagated through the
# recurrence's own gain, times 2. Upward: δ_m = (2m−1)·h·δ_{m−1} + 3u·((2m−1)|F_{m−1}| + e)·h with
# h = 0.5/t, e = e^{−t}, δ_0 = 0 (the same Float64 F_0). Downward from F = 0 at the start order:
# δ_{m−1} = 2t/(2m−1)·δ_m + 3u·(2t|F_m| + e)/(2m−1). The closed-form branches are `==` to the
# same expression.
@testitem "oracle boys: implements the algorithm" setup = [OracleBoys] begin
    using .OracleBoys: oracle_boys!, oracle_boys_start, oracle_boys_asymptotic
    using OffsetArrays: OffsetArray
    nmax = 8
    u = eps(Float64) / 2
    failures = String[]
    for t in (1.0e-10, 1.0e-4, 1.0e-3, 0.01, 0.1, 1.0, 14.9)
        F = oracle_boys!(zeros(nmax + 1), nmax, t)
        e, h = exp(-t), 0.5 / t
        G = setprecision(BigFloat, 512) do
            g = Vector{BigFloat}(undef, nmax + 1)
            g[1] = big(F[1])
            for m in 1:nmax
                g[m + 1] = ((2m - 1) * g[m] - big(e)) * big(h)
            end
            g
        end
        δ = 0.0
        for m in 1:nmax
            δ = (2m - 1) * h * δ + 3u * ((2m - 1) * abs(F[m]) + e) * h
            abs(F[m + 1] - G[m + 1]) <= 2δ || push!(failures, "up t = $t, m = $m: $(Float64(abs(F[m + 1] - G[m + 1]))) > $(2δ)")
        end
    end
    for t in (15.0, 30.0, 59.9, 60.0)
        F = oracle_boys!(zeros(nmax + 1), nmax, t)
        e = exp(-t)
        n0 = oracle_boys_start(nmax, t)
        setprecision(BigFloat, 512) do
            g = big(0.0)
            δ = 0.0
            for m in n0:-1:1
                δ = 2t / (2m - 1) * δ + 3u * (2t * abs(Float64(g)) + e) / (2m - 1)
                g = (2 * big(t) * g + big(e)) / (2m - 1)
                if m - 1 <= nmax
                    abs(F[m] - g) <= 2δ || push!(failures, "down t = $t, m = $(m - 1): $(Float64(abs(F[m] - g))) > $(2δ)")
                end
            end
        end
    end
    isempty(failures) || foreach(println, first(failures, 20))
    @test isempty(failures)
    for t in (0.0, 1.0e-11, 0.99e-10)
        @test oracle_boys!(zeros(nmax + 1), nmax, t) == [1.0 / (2.0 * m + 1.0) for m in 0:nmax]
    end
    for t in (60.1, 100.0, 250.0)
        @test oracle_boys!(zeros(nmax + 1), nmax, t) == [oracle_boys_asymptotic(m, t) for m in 0:nmax]
    end
    # The asymptotic term against Γ(m + 1/2) / (2 t^(m+1/2)), with Γ(m + 1/2) = (2m − 1)!! √π / 2^m
    # in BigFloat: a few roundings (√π, the power, the quotient) in the Float64 form.
    for t in (60.1, 100.0, 250.0), m in 0:nmax
        a = oracle_boys_asymptotic(m, t)
        ref = setprecision(BigFloat, 256) do
            Γ = prod(big(2k - 1) for k in 1:m; init = big(1)) * sqrt(big(π)) / big(2)^m
            Γ / (2 * big(t)^(m + big(1) / 2))
        end
        @test abs(a - ref) <= 4 * eps(a)
    end
    # Generic indexing: an OffsetArray and a view give the Array result in every branch.
    for t in (0.0, 1.0, 30.0, 100.0)
        F = oracle_boys!(zeros(nmax + 1), nmax, t)
        @test parent(oracle_boys!(OffsetArray(zeros(nmax + 1), -3:(nmax - 3)), nmax, t)) == F
        @test oracle_boys!(view(zeros(nmax + 3), 2:(nmax + 2)), nmax, t) == F
    end
    @test_throws "oracle_boys!: t = -1.0 is negative or not finite" oracle_boys!(zeros(2), 1, -1.0)
    @test_throws "oracle_boys!: nmax = -1 is negative" oracle_boys!(zeros(2), -1, 1.0)
    @test_throws "oracle_boys!: F has length 2, order 2 needs 3" oracle_boys!(zeros(2), 2, 1.0)
end

# Reported: relative errors of the variant against the Boys series at the (t, m) points where the
# upward branch loses accuracy, and the relative change of F_m per ulp of F_0 (the upward gain
# (2m−1)!!/(2t)^m applied to eps(F_0)), and the error of the computed F_0 in ulp.
@testitem "oracle boys: its own defects" setup = [OracleBoys, BoysReference] begin
    using .OracleBoys: oracle_boys!
    using .BoysReference: boys_big
    for (t, m) in ((1.0e-4, 2), (1.0e-4, 4), (1.0e-3, 4), (0.01, 6), (0.1, 8), (1.0, 8))
        F = oracle_boys!(zeros(m + 1), m, t)
        ref = boys_big(m, big(t))
        rel = Float64(abs(F[m + 1] - ref) / ref)
        gain = prod(Float64(2k - 1) for k in 1:m) / (2t)^m
        per_ulp = gain * eps(F[1]) / Float64(ref)
        f0_ulp = Float64((F[1] - boys_big(0, big(t))) / eps(F[1]))
        @info "oracle boys defect" t m rel per_ulp f0_ulp
        @test isfinite(rel) && isfinite(per_ulp) && isfinite(f0_ulp)
    end
end

# Reported: the largest absolute differences between `boys!` and `oracle_boys!` in V, the ERIs and
# J, K at a fixed random density (every screen off), and the relative changes of ½ tr(P J) and
# ½ tr(P K) at each arm's own core-Hamiltonian guess density (default thresholds), as the oracle
# gate's two arms form them, and at the `boys!` arm's density for both (`_fixed`).
# Run time 39 s, compilation included; it runs with QUANTUMENGINE_SLOW=1.
@testitem "oracle boys: effect on integrals" tags = [:slow] setup = [OracleBoys, Fixtures, JKRef] begin
    using .OracleBoys: oracle_boys!
    using .JKRef: OFF, eri_tensor, symmetric_random
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, jk!, OneElectronWorkspace, boys!, overlap, kinetic, nuclear_attraction!
    using QuantumEngine.System: nelectrons
    using LinearAlgebra: eigen, Symmetric
    using Random: MersenneTwister

    function core_guess(bs, mol, boys)
        V = zeros(bs.nao, bs.nao)
        nuclear_attraction!(V, bs, mol, OneElectronWorkspace(bs; boys))
        S = overlap(bs)
        ε, C = eigen(Symmetric(kinetic(bs) + V), Symmetric(S))
        nocc = nelectrons(mol) ÷ 2
        Co = C[:, 1:nocc]
        return 2 .* (Co * Co'), V, ε[nocc + 1] - ε[nocc]
    end

    jk(eng, P) = (J = zeros(size(P)); K = zeros(size(P)); jk!((J,), (K,), JKWorkspace(eng), eng, (P,)); (J, K))

    mol = Fixtures.water_eri()
    for name in ("6-31g", "6-31g*")
        bs = build_basis(mol, name)
        e0 = MDEngine(bs; thresholds = OFF)
        e1 = MDEngine(bs; thresholds = OFF, boys = oracle_boys!)
        _, V0, _ = core_guess(bs, mol, boys!)
        _, V1, _ = core_guess(bs, mol, oracle_boys!)
        G0, _ = eri_tensor(e0)
        G1, _ = eri_tensor(e1)
        P = symmetric_random(MersenneTwister(11), bs.nao)
        J0, K0 = jk(e0, P)
        J1, K1 = jk(e1, P)
        dV, dG, dJ, dK = maximum(abs, V1 - V0), maximum(abs, G1 - G0), maximum(abs, J1 - J0), maximum(abs, K1 - K0)
        @info "oracle boys: water/$name, random density" dV dG dJ dK
        @test all(isfinite, (dV, dG, dJ, dK))
    end

    for (label, mol) in (("water", Fixtures.water_eri()), ("benzene", Fixtures.benzene()))
        bs = build_basis(mol, "6-31g")
        P0, _, gap0 = core_guess(bs, mol, boys!)
        P1, _, gap1 = core_guess(bs, mol, oracle_boys!)
        J0, K0 = jk(MDEngine(bs), P0)
        J1, K1 = jk(MDEngine(bs; boys = oracle_boys!), P1)
        ej0, ek0 = sum(P0 .* J0) / 2, sum(P0 .* K0) / 2
        ej1, ek1 = sum(P1 .* J1) / 2, sum(P1 .* K1) / 2
        rJ, rK = abs(ej1 - ej0) / abs(ej0), abs(ek1 - ek0) / abs(ek0)
        J2, K2 = jk(MDEngine(bs; boys = oracle_boys!), P0)
        rJ_fixed = abs(sum(P0 .* J2) / 2 - ej0) / abs(ej0)
        rK_fixed = abs(sum(P0 .* K2) / 2 - ek0) / abs(ek0)
        @info "oracle boys: $label/6-31G, own core guess" ej0 ek0 rJ rK rJ_fixed rK_fixed gap0 gap1
        @test all(isfinite, (rJ, rK, rJ_fixed, rK_fixed, gap0, gap1))
    end
end
