# The be9ed6b oracle's Boys algorithm (test/reference/oracle_boys.jl): the variant against a
# BigFloat run of the same recurrences, its error against the Boys series, and the effect of passing
# it to the integrals in place of `boys!`. The last two items report estimates of the oracle's
# be9ed6b defect and assert only that they are finite.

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
    @test all(t -> oracle_boys!(zeros(nmax + 1), nmax, t) == [1.0 / (2.0 * m + 1.0) for m in 0:nmax], (0.0, 1.0e-11, 0.99e-10))
    @test all(t -> oracle_boys!(zeros(nmax + 1), nmax, t) == [oracle_boys_asymptotic(m, t) for m in 0:nmax], (60.1, 100.0, 250.0))
    # The asymptotic term against Γ(m + 1/2) / (2 t^(m+1/2)), with Γ(m + 1/2) = (2m − 1)!! √π / 2^m
    # in BigFloat: a few roundings (√π, the power, the quotient) in the Float64 form.
    bad_asymptotic = Tuple{Float64,Int}[]
    for t in (60.1, 100.0, 250.0), m in 0:nmax
        a = oracle_boys_asymptotic(m, t)
        ref = setprecision(BigFloat, 256) do
            Γ = prod(big(2k - 1) for k in 1:m; init = big(1)) * sqrt(big(π)) / big(2)^m
            Γ / (2 * big(t)^(m + big(1) / 2))
        end
        abs(a - ref) <= 4 * eps(a) || push!(bad_asymptotic, (t, m))
    end
    @test isempty(bad_asymptotic)
    # Generic indexing: an OffsetArray and a view give the Array result in every branch.
    ts = (0.0, 1.0, 30.0, 100.0)
    Fs = [oracle_boys!(zeros(nmax + 1), nmax, t) for t in ts]
    @test all(i -> parent(oracle_boys!(OffsetArray(zeros(nmax + 1), -3:(nmax - 3)), nmax, ts[i])) == Fs[i], eachindex(ts))
    @test all(i -> oracle_boys!(view(zeros(nmax + 3), 2:(nmax + 2)), nmax, ts[i]) == Fs[i], eachindex(ts))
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
    using LinearAlgebra: eigen, Symmetric
    using Random: MersenneTwister

    function core_guess(bs, mol, boys)
        V = zeros(bs.nao, bs.nao)
        nuclear_attraction!(V, bs, mol, OneElectronWorkspace(bs; boys))
        S = overlap(bs)
        ε, C = eigen(Symmetric(kinetic(bs) + V), Symmetric(S))
        nocc = sum(a.Z for a in mol.atoms) ÷ 2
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

# The call-site forms against the algorithm itself: a single order is `oracle_boys!` run with
# `nmax = m` (`==`, the same operations), and the ERI form picks `boys0`, single orders or one table
# by the total angular momentum. `boys0` is `1 − t/3` below 1e-10, unlike the table's `1`.
@testitem "oracle boys: call-site forms" setup = [OracleBoys] begin
    using .OracleBoys: oracle_boys!, oracle_boys_order, oracle_boys_per_order!, oracle_boys0, oracle_boys_eri!
    using QuantumEngine.Integrals.Special: erf
    ts = (0.0, 1.0e-12, 9.99e-11, 1.0e-10, 1.0e-4, 0.5, 3.0, 14.9, 15.0, 15.1, 27.3, 59.9, 60.0, 60.1, 200.0)
    bad_order = Tuple{Float64,Int}[]
    for t in ts, m in 0:20
        oracle_boys_order(m, t) === oracle_boys!(zeros(m + 1), m, t)[m + 1] || push!(bad_order, (t, m))
    end
    @test isempty(bad_order)
    bad_per_order = Tuple{Float64,Int}[]
    bad_eri = Tuple{Float64,Int}[]
    for t in ts, nmax in 0:8
        F = oracle_boys_per_order!(fill(NaN, nmax + 2), nmax, t)
        (F[1:(nmax + 1)] == [oracle_boys_order(m, t) for m in 0:nmax] && isnan(F[nmax + 2])) || push!(bad_per_order, (t, nmax))
        E = oracle_boys_eri!(fill(NaN, nmax + 1), nmax, t)
        if iszero(nmax)
            E == [oracle_boys0(t)] || push!(bad_eri, (t, nmax))
        elseif nmax == 1
            E == [oracle_boys_order(0, t), oracle_boys_order(1, t)] || push!(bad_eri, (t, nmax))
        else
            E == oracle_boys!(zeros(nmax + 1), nmax, t) || push!(bad_eri, (t, nmax))
        end
    end
    @test isempty(bad_per_order)
    @test isempty(bad_eri)
    @test oracle_boys0(1.0e-12) == 1.0 - 1.0e-12 / 3.0 && oracle_boys0(0.0) == 1.0
    @test oracle_boys0(1.0e-12) != oracle_boys!(zeros(1), 0, 1.0e-12)[1]
    @test oracle_boys0(2.0) == 0.5 * sqrt(π / 2.0) * erf(sqrt(2.0))
    # A per-order value differs from the table's where the downward start depends on nmax.
    @test oracle_boys_per_order!(zeros(9), 8, 27.3) != oracle_boys!(zeros(9), 8, 27.3)
    @test_throws ArgumentError oracle_boys_order(-1, 1.0)
    @test_throws ArgumentError oracle_boys_eri!(zeros(2), 1, -1.0)
    @test_throws DimensionMismatch oracle_boys_per_order!(zeros(2), 2, 1.0)
    @test_throws DimensionMismatch oracle_boys_eri!(zeros(1), 1, 1.0)
end

@testmodule DenseHF begin
    using QuantumEngine
    using QuantumEngine.Integrals: OneElectronWorkspace, overlap!, kinetic!, nuclear_attraction!, MDEngine,
        IntegralThresholds, eri_shell_quartet!
    using QuantumEngine.Basis: ncart
    using LinearAlgebra: Symmetric, Diagonal, eigen, dot, tr

    export dense_integrals, dense_uhf

    """
        dense_integrals(mol, basis, boys, boys_eri) -> (S, H, G, Vnn)

    S, the core Hamiltonian H (`boys` in the nuclear attraction) and the full ERI tensor G
    (`boys_eri`, every screen off), and the nuclear repulsion.
    """
    function dense_integrals(mol, basis, boys, boys_eri)
        bs = build_basis(mol, basis)
        n = bs.nao
        ow = OneElectronWorkspace(bs; boys)
        S, H, V = zeros(n, n), zeros(n, n), zeros(n, n)
        overlap!(S, bs, ow)
        kinetic!(H, bs, ow)
        nuclear_attraction!(V, bs, mol, ow)
        H .+= V
        th = IntegralThresholds{Float64}(
            schwarz = 0.0, density = 0.0, primitive = 0.0, prefactor = 0.0, exponent_cut = floatmax(Float64),
        )
        eng = MDEngine(bs; thresholds = th, boys = boys_eri)
        ws = eng.workspaces[1]
        sh = bs.shells
        G = zeros(n, n, n, n)
        for a in eachindex(sh), b in eachindex(sh), c in eachindex(sh), d in eachindex(sh)
            buf = zeros(ncart(sh[a].l), ncart(sh[b].l), ncart(sh[c].l), ncart(sh[d].l))
            eri_shell_quartet!(buf, ws, eng, a, b, c, d)
            o = (sh[a].ao_offset, sh[b].ao_offset, sh[c].ao_offset, sh[d].ao_offset)
            for I in CartesianIndices(buf)
                G[o[1] + I[1], o[2] + I[2], o[3] + I[3], o[4] + I[4]] = buf[I]
            end
        end
        return S, H, G, nuclear_repulsion(mol)
    end

    function _jk(G, P)
        n = size(P, 1)
        J, K = zeros(n, n), zeros(n, n)
        for s in 1:n, l in 1:n, ν in 1:n, μ in 1:n
            J[μ, ν] += G[μ, ν, l, s] * P[l, s]
            K[μ, ν] += G[μ, l, ν, s] * P[l, s]
        end
        return J, K
    end

    """
        dense_uhf(S, H, G, Vnn, na, nb) -> E

    The converged UHF energy (RHF when `na == nb`): the core guess for both spins with β column 1
    times 0.99 when `na ≠ nb`, Löwdin orthogonalization, Pulay DIIS on 8 pairs, stopped at
    |ΔE| < 1e-13 and max|ΔP| < 1e-11; the energy is recomputed at the final densities.
    """
    function dense_uhf(S, H, G, Vnn, na, nb)
        λ, U = eigen(Symmetric(S))
        X = U * Diagonal(1 ./ sqrt.(λ)) * U'
        solve(F) = X * eigen(Symmetric(X' * F * X)).vectors
        C = solve(H)
        Cb = copy(C)
        na != nb && (Cb[:, 1] .*= 0.99)
        dens(C, k) = C[:, 1:k] * C[:, 1:k]'
        Pa, Pb = dens(C, na), dens(Cb, nb)
        Fs, Es = Vector{Matrix{Float64}}[], Vector{Float64}[]
        Eold = 0.0
        for _ in 1:300
            J, _ = _jk(G, Pa + Pb)
            _, Ka = _jk(G, Pa)
            _, Kb = _jk(G, Pb)
            Fa, Fb = H + J - Ka, H + J - Kb
            E = 0.5 * (dot(H + Fa, Pa) + dot(H + Fb, Pb)) + Vnn
            push!(Fs, [Fa, Fb])
            push!(Es, vcat(vec(X' * (Fa * Pa * S - S * Pa * Fa) * X), vec(X' * (Fb * Pb * S - S * Pb * Fb) * X)))
            length(Fs) > 8 && (popfirst!(Fs); popfirst!(Es))
            m = length(Fs)
            if m >= 2
                B = zeros(m + 1, m + 1)
                for i in 1:m, j in 1:m
                    B[i, j] = dot(Es[i], Es[j])
                end
                B[m + 1, 1:m] .= -1
                B[1:m, m + 1] .= -1
                c = B \ [zeros(m); -1.0]
                Fa = sum(c[i] * Fs[i][1] for i in 1:m)
                Fb = sum(c[i] * Fs[i][2] for i in 1:m)
            end
            Pa2, Pb2 = dens(solve(Fa), na), dens(solve(Fb), nb)
            dP = max(maximum(abs, Pa2 - Pa), maximum(abs, Pb2 - Pb))
            dE, Eold = E - Eold, E
            Pa, Pb = Pa2, Pb2
            abs(dE) < 1.0e-13 && dP < 1.0e-11 && break
        end
        J, _ = _jk(G, Pa + Pb)
        _, Ka = _jk(G, Pa)
        _, Kb = _jk(G, Pb)
        return 0.5 * (dot(H + H + J - Ka, Pa) + dot(H + H + J - Kb, Pb)) + Vnn
    end
end

# The energy change from the oracle's Boys algorithm at its call sites, against `boys!`, in dense
# SCFs with every screen off: water RHF/6-31G −6.60e-9 Ha (test/reference/fermi/GAP.md, "Integrals:
# the cause") and O2 UHF/6-31G +1.219e-9 Ha (both converged to |ΔE| < 1e-13; the stated digits are
# the bound). Run time about 10 s, compilation included.
@testitem "oracle boys: call-site energies" setup = [OracleBoys, DenseHF, Fixtures] begin
    using .OracleBoys: oracle_boys_per_order!, oracle_boys_eri!
    using .DenseHF: dense_integrals, dense_uhf
    using QuantumEngine.Integrals: boys!
    energy(mol, boys, boys_eri) = dense_uhf(dense_integrals(mol, "6-31g", boys, boys_eri)..., nalpha(mol), nbeta(mol))
    for (mol, expected, digits) in ((Fixtures.water(), -6.6e-9, 0.005e-9), (Fixtures.o2_triplet(), 1.219e-9, 0.0005e-9))
        d = energy(mol, oracle_boys_per_order!, oracle_boys_eri!) - energy(mol, boys!, boys!)
        println("oracle boys: call-site energy change $(d) Ha, stated $(expected)")
        @test abs(d - expected) <= digits
    end
end

# The call-site forms against the oracle's algorithm at the points of test/reference/fermi/GAP.md:
# the per-order form is `oracle_boys!` run at `nmax = m` for each order m; the four-center form is
# the erf expression of `boys0` at `nmax = 0` (and `1 − t/3` below `t = 1e-10`), the per-order form
# at `nmax = 1`, and `oracle_boys!` at `nmax ≥ 2`. The per-order form allocates nothing.
@testitem "oracle boys: call sites" setup = [OracleBoys] begin
    using .OracleBoys: oracle_boys!, oracle_boys_per_order!, oracle_boys_eri!
    using QuantumEngine.Integrals.Special: erf
    nmax = 8
    bad_per_order = Float64[]
    bad_n0 = Float64[]
    bad_n1 = Float64[]
    bad_table = Tuple{Float64,Int}[]
    for t in (15.0, 30.0, 40.0, 50.0, 59.9, 1.0e-11, 1.0, 70.0)
        F = oracle_boys_per_order!(zeros(nmax + 1), nmax, t)
        F == [oracle_boys!(zeros(m + 1), m, t)[m + 1] for m in 0:nmax] || push!(bad_per_order, t)
        boys0 = t < 1.0e-10 ? 1.0 - t / 3.0 : 0.5 * sqrt(π / t) * erf(sqrt(t))
        oracle_boys_eri!(zeros(1), 0, t) == [boys0] || push!(bad_n0, t)
        oracle_boys_eri!(zeros(2), 1, t) == F[1:2] || push!(bad_n1, t)
        for m in 2:nmax
            oracle_boys_eri!(zeros(m + 1), m, t) == oracle_boys!(zeros(m + 1), m, t) || push!(bad_table, (t, m))
        end
    end
    @test isempty(bad_per_order)
    @test isempty(bad_n0)
    @test isempty(bad_n1)
    @test isempty(bad_table)
    allocs(F) = @allocated oracle_boys_per_order!(F, 8, 30.0)
    F = zeros(nmax + 1)
    allocs(F)
    @test allocs(F) == 0
end
