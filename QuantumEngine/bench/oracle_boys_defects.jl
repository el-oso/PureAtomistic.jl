# Estimates of the defect of the oracle's Boys algorithm (`oracle_boys!`, test/reference/oracle_boys.jl),
# the figures of "Boys function" in docs/src/integrals.md: its error against the BigFloat series at
# chosen (t, m), and the largest differences from `boys!` in V, the ERIs and J, K on water, and the relative
# changes of ½ tr(P J) and ½ tr(P K) at each arm's own core-Hamiltonian guess density and at the
# `boys!` arm's density (every screen off for the first, default thresholds for the second).
# Run with `julia --project=QuantumEngine/bench QuantumEngine/bench/oracle_boys_defects.jl`;
# it takes about 40 s, compilation included. The reference modules are the test modules, loaded
# with `@testmodule` as plain modules and `@testitem` dropped.

using QuantumEngine

macro testmodule(name, body)
    return esc(Expr(:module, true, name, body))
end
macro testitem(args...)
    return nothing
end

const TEST_DIR = joinpath(pkgdir(QuantumEngine), "test")
include(joinpath(TEST_DIR, "reference", "oracle_boys.jl"))
include(joinpath(TEST_DIR, "reference", "boys_bigfloat.jl"))
include(joinpath(TEST_DIR, "fixtures.jl"))
include(joinpath(TEST_DIR, "jk_tests.jl"))

module OracleBoysDefects

    using StrictMode: @strict_policy
    using QuantumEngine
    using QuantumEngine.Basis: build_basis
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, jk!, OneElectronWorkspace, boys!, overlap, kinetic, nuclear_attraction!
    using LinearAlgebra: eigen, Symmetric
    using Random: MersenneTwister
    using ..OracleBoys: oracle_boys!
    using ..BoysReference: boys_big
    using ..Fixtures: Fixtures
    using ..JKRef: OFF, eri_tensor, symmetric_random

    export report

    const Rows = Vector{Pair{String, Vector{Pair{String, Float64}}}}

    function row(rows::Rows, label::String, values::Vector{Pair{String, Float64}})
        push!(rows, label => values)
        return nothing
    end

    function boys_defects(rows::Rows)
        for (t, m) in [(1.0e-4, 2), (1.0e-4, 4), (1.0e-3, 4), (0.01, 6), (0.1, 8), (1.0, 8)]
            F = oracle_boys!(zeros(m + 1), m, t)
            ref = boys_big(m, big(t))
            rel = Float64(abs(F[m + 1] - ref) / ref)
            gain = prod(Float64(2k - 1) for k in 1:m) / (2t)^m
            per_ulp = gain * eps(F[1]) / Float64(ref)
            f0_ulp = Float64((F[1] - boys_big(0, big(t))) / eps(F[1]))
            row(rows, "oracle boys defect: t=$t m=$m", ["rel" => rel, "per_ulp" => per_ulp, "f0_ulp" => f0_ulp])
        end
        return nothing
    end

    function core_guess(bs, mol, boys)
        V = zeros(bs.nao, bs.nao)
        nuclear_attraction!(V, bs, mol, OneElectronWorkspace(bs; boys))
        S = overlap(bs)
        ε, C = eigen(Symmetric(kinetic(bs) + V), Symmetric(S))
        nocc = sum(a.Z for a in mol.atoms) ÷ 2
        Co = C[:, 1:nocc]
        return 2 .* (Co * Co'), V, ε[nocc + 1] - ε[nocc]
    end

    function jk(eng, P)
        J = zeros(size(P))
        K = zeros(size(P))
        jk!((J,), (K,), JKWorkspace(eng), eng, (P,))
        return J, K
    end

    function integral_effects(rows::Rows)
        mol = Fixtures.water_eri()
        for name in ["6-31g", "6-31g*"]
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
            row(rows, "oracle boys: water/$name, random density", ["dV" => dV, "dG" => dG, "dJ" => dJ, "dK" => dK])
        end
        for (label, mol) in [("water", Fixtures.water_eri()), ("benzene", Fixtures.benzene())]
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
            row(
                rows, "oracle boys: $label/6-31G, own core guess",
                ["ej0" => ej0, "ek0" => ek0, "rJ" => rJ, "rK" => rK, "rJ_fixed" => rJ_fixed, "rK_fixed" => rK_fixed, "gap0" => gap0, "gap1" => gap1],
            )
        end
        return nothing
    end

    function report()
        rows = Rows()
        boys_defects(rows)
        integral_effects(rows)
        return rows
    end

    @strict_policy (:typestable, :noboxing)

end

for (label, values) in OracleBoysDefects.report()
    println(label, join(" " .* first.(values) .* "=" .* string.(last.(values))))
end
