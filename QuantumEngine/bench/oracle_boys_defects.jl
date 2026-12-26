# Estimates of the defect of the oracle's Boys algorithm (`oracle_boys!`, test/reference/oracle_boys.jl),
# the figures of "The reference program's algorithm (parity runs)" in docs/src/reference-notes.md: its error against the BigFloat series at
# chosen (t, m), and the largest differences from `boys!` in V, the ERIs and J, K on water, and the relative
# changes of ½ tr(P J) and ½ tr(P K) at each arm's own core-Hamiltonian guess density and at the
# `boys!` arm's density (every screen off for the first, default thresholds for the second).
# Run with `julia --project=QuantumEngine/bench QuantumEngine/bench/oracle_boys_defects.jl`;
# it takes about 40 s, compilation included. The reference modules are the test modules, loaded
# with `@testmodule` as plain modules and `@testitem` dropped.
#
# The module `OracleBoysDefects` holds the reductions, under the package's StrictMode policy; with
# the argument `prove` the script proves them on their concrete signatures. The inputs come from
# the integral code, the BigFloat reference and the input files, which allocate and dispatch
# dynamically (`setprecision`, file reads), so they are computed outside the module.

using QuantumEngine
using QuantumEngine.Basis: build_basis
using QuantumEngine.Integrals: MDEngine, JKWorkspace, jk!, OneElectronWorkspace, boys!, overlap, kinetic, nuclear_attraction!
using LinearAlgebra: eigen, Symmetric
using Random: MersenneTwister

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

    export defect_values, water_values, guess_values, SIGNATURES

    const Values = Vector{Pair{String, Float64}}

    """
    The relative error `rel` of `F_m` against the series, the relative change of `F_m` per ulp of `F_0` (the
    upward gain `(2m - 1)!!/(2t)^m` applied to `eps(F0)`, relative to the series value `ref_m`) and the error
    `f0_ulp` of the computed `F_0` in ulp.
    """
    function defect_values(F0::Float64, ref_m::Float64, rel::Float64, f0_ulp::Float64, t::Float64, m::Int)
        double_factorial = 1.0
        for k in 1:m
            double_factorial *= Float64(2k - 1)
        end
        per_ulp = double_factorial / (2t)^m * eps(F0) / ref_m
        return Values(["t" => t, "m" => Float64(m), "rel" => rel, "per_ulp" => per_ulp, "f0_ulp" => f0_ulp])
    end

    "The largest differences of V, the ERIs, J and K between the arms `0` (`boys!`) and `1` (`oracle_boys!`)."
    function water_values(
            V0::Matrix{Float64}, V1::Matrix{Float64}, G0::Array{Float64, 4}, G1::Array{Float64, 4},
            J0::Matrix{Float64}, J1::Matrix{Float64}, K0::Matrix{Float64}, K1::Matrix{Float64},
        )
        return Values(
            [
                "dV" => maximum(abs, V1 - V0), "dG" => maximum(abs, G1 - G0),
                "dJ" => maximum(abs, J1 - J0), "dK" => maximum(abs, K1 - K0),
            ]
        )
    end

    """
    The relative changes of ½ tr(P J) and ½ tr(P K) from the arm `0` (density `P0`, J `J0`, K `K0`) to the arm `1`
    at its own density, and from `J0, K0` to the `oracle_boys!` J and K at the density `P0` (`J2`, `K2`).
    """
    function guess_values(
            P0::Matrix{Float64}, J0::Matrix{Float64}, K0::Matrix{Float64}, P1::Matrix{Float64}, J1::Matrix{Float64},
            K1::Matrix{Float64}, J2::Matrix{Float64}, K2::Matrix{Float64}, gap0::Float64, gap1::Float64,
        )
        ej0, ek0 = sum(P0 .* J0) / 2, sum(P0 .* K0) / 2
        ej1, ek1 = sum(P1 .* J1) / 2, sum(P1 .* K1) / 2
        return Values(
            [
                "ej0" => ej0, "ek0" => ek0,
                "rJ" => abs(ej1 - ej0) / abs(ej0), "rK" => abs(ek1 - ek0) / abs(ek0),
                "rJ_fixed" => abs(sum(P0 .* J2) / 2 - ej0) / abs(ej0), "rK_fixed" => abs(sum(P0 .* K2) / 2 - ek0) / abs(ek0),
                "gap0" => gap0, "gap1" => gap1,
            ]
        )
    end

    const M = Matrix{Float64}
    const SIGNATURES = Any[
        (defect_values, (Float64, Float64, Float64, Float64, Float64, Int)),
        (water_values, (M, M, Array{Float64, 4}, Array{Float64, 4}, M, M, M, M)),
        (guess_values, (M, M, M, M, M, M, M, M, Float64, Float64)),
    ]

    @strict_policy (:typestable, :noboxing)

end

using .OracleBoysDefects
using .OracleBoys: oracle_boys!
using .BoysReference: boys_big
using .JKRef: OFF, eri_tensor, symmetric_random

rows = Pair{String, Vector{Pair{String, Float64}}}[]

for (t, m) in [(1.0e-4, 2), (1.0e-4, 4), (1.0e-3, 4), (0.01, 6), (0.1, 8), (1.0, 8)]
    F = oracle_boys!(zeros(m + 1), m, t)
    ref_m, ref_0 = boys_big(m, big(t)), boys_big(0, big(t))
    rel = Float64(abs(F[m + 1] - ref_m) / ref_m)
    f0_ulp = Float64((F[1] - ref_0) / eps(F[1]))
    push!(rows, "oracle boys defect" => defect_values(F[1], Float64(ref_m), rel, f0_ulp, t, m))
end

# The core-Hamiltonian guess density, V and the HOMO-LUMO gap with the Boys function `boys`.
core_guess = (bs, mol, boys) -> begin
    V = zeros(bs.nao, bs.nao)
    nuclear_attraction!(V, bs, mol, OneElectronWorkspace(bs; boys))
    ε, C = eigen(Symmetric(kinetic(bs) + V), Symmetric(overlap(bs)))
    nocc = sum(a.Z for a in mol.atoms) ÷ 2
    Co = C[:, 1:nocc]
    return 2 .* (Co * Co'), V, ε[nocc + 1] - ε[nocc]
end
jk = (eng, P) -> begin
    J, K = zeros(size(P)), zeros(size(P))
    jk!((J,), (K,), JKWorkspace(eng), eng, (P,))
    return J, K
end

water = Fixtures.water_eri()
for name in ["6-31g", "6-31g*"]
    bs = build_basis(water, name)
    e0 = MDEngine(bs; thresholds = OFF)
    e1 = MDEngine(bs; thresholds = OFF, boys = oracle_boys!)
    _, V0, _ = core_guess(bs, water, boys!)
    _, V1, _ = core_guess(bs, water, oracle_boys!)
    G0, _ = eri_tensor(e0)
    G1, _ = eri_tensor(e1)
    P = symmetric_random(MersenneTwister(11), bs.nao)
    J0, K0 = jk(e0, P)
    J1, K1 = jk(e1, P)
    push!(rows, "oracle boys: water/$name, random density" => water_values(V0, V1, G0, G1, J0, J1, K0, K1))
end

for (label, mol) in [("water", water), ("benzene", Fixtures.benzene())]
    bs = build_basis(mol, "6-31g")
    P0, _, gap0 = core_guess(bs, mol, boys!)
    P1, _, gap1 = core_guess(bs, mol, oracle_boys!)
    J0, K0 = jk(MDEngine(bs), P0)
    J1, K1 = jk(MDEngine(bs; boys = oracle_boys!), P1)
    J2, K2 = jk(MDEngine(bs; boys = oracle_boys!), P0)
    push!(rows, "oracle boys: $label/6-31G, own core guess" => guess_values(P0, J0, K0, P1, J1, K1, J2, K2, gap0, gap1))
end

for (label, values) in rows
    println(label, join(" " .* first.(values) .* "=" .* string.(last.(values))))
end

if "prove" in ARGS
    using StrictModeTest: test_signatures
    test_signatures(OracleBoysDefects.SIGNATURES; guarantees = (:typestable, :noboxing))
    println("signatures proved")
end
