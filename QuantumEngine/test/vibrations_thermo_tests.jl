# RRHO thermochemistry: the formulas against an independent BigFloat evaluation, the rotor branches,
# imaginary modes, a single atom, the ordering of U, H and G, the errors, Float32, and parity with
# the oracle's printed thermochemistry when fed its printed frequencies.

@testmodule ThermoRef begin
    using QuantumEngine.Units: PLANCK_H, BOLTZMANN_K, GAS_CONSTANT_R, AVOGADRO_NA, AMU_TO_KG, BOHR_TO_METER,
        SPEED_OF_LIGHT, HARTREE_TO_JOULE

    """
    The thermochemistry formulas of `thermochemistry`, in BigFloat with the SI quantities formed
    directly: the frequencies `ν` (cm⁻¹), the masses `m` (amu), the principal moments `I` (amu bohr²,
    ascending) and the rotor `kind` (`:atom`, `:linear` or `:nonlinear`).
    """
    function thermo_big(ν, m, I, kind, multiplicity, E; temperature = 298.15, P_atm = 1.0, σ = 1.0)
        h, k, R, NA = big(PLANCK_H), big(BOLTZMANN_K), big(GAS_CONSTANT_R), big(AVOGADRO_NA)
        Eh, c = big(HARTREE_TO_JOULE), big(SPEED_OF_LIGHT)
        T, P = big(temperature), big(P_atm) * 101325
        M = sum(big, m) * big(AMU_TO_KG)
        Iskg = [big(i) * big(AMU_TO_KG) * big(BOHR_TO_METER)^2 for i in I]
        S_trans = R * (3 * log(2 * big(π) * M * k * T / h^2) / 2 + log(k * T / P) + big(5) / 2)
        U_trans = 3 * R * T / 2
        if kind === :atom
            S_rot, U_rot = big(0.0), big(0.0)
        elseif kind === :linear
            S_rot, U_rot = R * (log(8 * big(π)^2 * Iskg[3] * k * T / (big(σ) * h^2)) + 1), R * T
        else
            val = 8 * big(π)^2 * k * T / h^2
            S_rot = R * (log(big(π) * val^3 * prod(Iskg)) / 2 - log(big(σ)) + big(3) / 2)
            U_rot = 3 * R * T / 2
        end
        zpe = S_vib = U_vib = big(0.0)
        for f in ν
            f > 1 || continue
            hν = h * big(f) * c * 100
            θ = hν / k
            x = θ / T
            zpe += hν / 2 / Eh
            S_vib += R * (x / (exp(x) - 1) - log(1 - exp(-x)))
            U_vib += R * θ / (exp(x) - 1)
        end
        S_elec = R * log(big(multiplicity))
        S = S_trans + S_rot + S_vib + S_elec
        U = big(E) + zpe + (U_trans + U_rot + U_vib) / (NA * Eh)
        H = U + R * T / (NA * Eh)
        G = H - T * S / (NA * Eh)
        return (; zpe, U, H, G, S = (trans = S_trans, rot = S_rot, vib = S_vib, elec = S_elec, total = S))
    end

    """
    Every field of `th` against `ref` to `rtol` relative; the entropy parts relative to the total
    entropy, so that a part that is zero in exact arithmetic is compared at that scale.
    """
    function agrees(th, ref; rtol)
        T = typeof(th.G)
        ok = all(isapprox(getfield(th, f), T(getfield(ref, f)); rtol) for f in (:zpe, :U, :H, :G))
        return ok && all(isapprox(getfield(th.S, f), T(getfield(ref.S, f)); rtol, atol = rtol * T(ref.S.total)) for f in keys(th.S))
    end
end

@testitem "thermo: oracle formula in BigFloat" setup = [Fixtures, ThermoRef] begin
    using QuantumEngine.Vibrations: thermochemistry, masses, principal_moments
    # E = 0 as well: with a large E_elec the relative check on U, H and G would mostly test E.
    for (mol, E) in ((Fixtures.water(), -76.0), (Fixtures.water(), 0.0), (Fixtures.benzene(), -230.0), (Fixtures.benzene(), 0.0))
        n = 3 * length(mol.atoms) - 6
        ν = [500.0 + 100k for k in 1:n]
        m = masses(mol)
        th = thermochemistry(ν, mol, E; temperature = 310.0, P_atm = 2.0, symmetry_number = 2.0)
        ref = ThermoRef.thermo_big(ν, m, principal_moments(mol, m), :nonlinear, 1, E; temperature = 310.0, P_atm = 2.0, σ = 2.0)
        @test ThermoRef.agrees(th, ref; rtol = 16eps())
        @test isapprox(th.temperature, 310.0; rtol = 8eps()) && isapprox(th.pressure, 2 * 101325.0; rtol = 8eps())
    end
end

@testitem "thermo: rotor branches" setup = [ThermoRef, Fixtures] begin
    using QuantumEngine.Vibrations: thermochemistry, masses, principal_moments
    using QuantumEngine.System: Atom, Molecule
    r = 1.16 * 1.8897261246257702
    co2(angle) = Molecule([Atom("C", [0.0, 0.0, 0.0]), Atom("O", [0.0, 0.0, r]), Atom("O", [r * sind(angle), 0.0, r * cosd(angle)])])
    h2 = Molecule([Atom("H", [0.0, 0.0, -0.7]), Atom("H", [0.0, 0.0, 0.7])])
    for (mol, kind, ν) in (
            (h2, :linear, [4400.0]), (co2(180), :linear, [667.0, 667.0, 1333.0, 2349.0]),
            (co2(179), :nonlinear, [667.0, 1333.0, 2349.0]), (Fixtures.water(), :nonlinear, [1600.0, 3650.0, 3750.0]),
        )
        m = masses(mol)
        th = thermochemistry(ν, mol, -1.0; symmetry_number = 2.0)
        ref = ThermoRef.thermo_big(ν, m, principal_moments(mol, m), kind, 1, -1.0; σ = 2.0)
        @test ThermoRef.agrees(th, ref; rtol = 16eps())
    end
end

@testitem "thermo: imaginary skipped" setup = [Fixtures] begin
    using QuantumEngine.Vibrations: thermochemistry
    water = Fixtures.water()
    th = thermochemistry([1600.0, 3650.0, 3750.0], water, -76.0)
    # An imaginary mode (negative) and a residual rigid motion (below 1 cm⁻¹) add nothing.
    th2 = thermochemistry([-250.0, 0.5, 1600.0, 3650.0, 3750.0], water, -76.0)
    @test all(isapprox.((th2.zpe, th2.U, th2.H, th2.G, th2.S...), (th.zpe, th.U, th.H, th.G, th.S...); rtol = 8eps()))
    th3 = thermochemistry([1600.0, 3650.0, 3750.0], water, -76.0; min_frequency = 2000.0)
    @test th3.zpe < th.zpe
end

@testitem "thermo: one atom" setup = [ThermoRef] begin
    using QuantumEngine.Vibrations: thermochemistry, masses
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Units: GAS_CONSTANT_R
    h = Molecule([Atom("H", [0.0, 0.0, 0.0])]; multiplicity = 2)
    th = thermochemistry(Float64[], h, -0.5)
    @test iszero(th.S.rot) && iszero(th.S.vib) && iszero(th.zpe)
    @test th.S.elec ≈ GAS_CONSTANT_R * log(2) rtol = 4eps()
    @test th.S.total ≈ th.S.trans + GAS_CONSTANT_R * log(2) rtol = 4eps()
    ref = ThermoRef.thermo_big(Float64[], masses(h), [0.0, 0.0, 0.0], :atom, 2, -0.5)
    @test ThermoRef.agrees(th, ref; rtol = 16eps())
end

@testitem "thermo: monotone" setup = [Fixtures] begin
    using QuantumEngine.Vibrations: thermochemistry
    th = thermochemistry([1600.0, 3650.0, 3750.0], Fixtures.water(), -76.0)
    @test th.H > th.U && th.G < th.H && th.U > -76.0 + th.zpe
end

@testitem "thermo: errors" setup = [Fixtures] begin
    using QuantumEngine.Vibrations: thermochemistry, analyze
    using LinearAlgebra: Symmetric
    water = Fixtures.water()
    ν = [1600.0, 3650.0, 3750.0]
    @test_throws "vibrations: the temperature must be positive, got 0.0 K" thermochemistry(ν, water, -76.0; temperature = 0)
    @test_throws "vibrations: the pressure must be positive, got -1.0 atm" thermochemistry(ν, water, -76.0; P_atm = -1)
    @test_throws "vibrations: the symmetry number must be positive, got 0.0" thermochemistry(ν, water, -76.0; symmetry_number = 0)
    @test_throws "vibrations: the minimum frequency must not be negative, got -1.0 cm⁻¹" thermochemistry(ν, water, -76.0; min_frequency = -1)
    H = Matrix(Symmetric([1 / (i + 2j + 0.5) for i in 1:9, j in 1:9]))
    @test_throws "vibrations: the analysis has 9 modes for 3 atoms; thermochemistry needs the rigid motions projected out" thermochemistry(analyze(H, water; project = false), water, -76.0)
end

# The error messages of the Float32 paths print their values as Float64, as the Float64 paths do.
@testitem "vibrations: Float32 error messages" setup = [Fixtures] begin
    using QuantumEngine.Vibrations: thermochemistry, hessian
    using QuantumEngine.System: Atom, Molecule
    w32 = Molecule([Atom(a.symbol, Float32.(a.position)) for a in Fixtures.water().atoms])
    ν = Float32[1600, 3650, 3750]
    @test_throws ArgumentError("vibrations: the temperature must be positive, got 0.0 K") thermochemistry(ν, w32, -76.0f0; temperature = 0)
    @test_throws ArgumentError("vibrations: the pressure must be positive, got -1.0 atm") thermochemistry(ν, w32, -76.0f0; P_atm = -1)
    @test_throws ArgumentError("vibrations: the symmetry number must be positive, got 0.0") thermochemistry(ν, w32, -76.0f0; symmetry_number = 0)
    @test_throws ArgumentError("vibrations: the minimum frequency must not be negative, got -1.0 cm⁻¹") thermochemistry(ν, w32, -76.0f0; min_frequency = -1)
    pair = Molecule([Atom("H", Float32[0, 0, 0]), Atom("H", Float32[0, 0, 1.4])])
    skew(mol) = (zero(mol.atoms[1].position[1]), [mol.atoms[2].position[1] 0 0; 0 0 0; 0 0 0][:, 1:2])
    @test_throws "vibrations: the Hessian of the evaluator is not symmetric: |H − Hᵀ| = 1.0, 16 eps ‖H‖ = " hessian(skew, pair)
end

@testitem "thermo: Float32" setup = [Fixtures, ThermoRef] begin
    using QuantumEngine.Vibrations: thermochemistry, masses, principal_moments
    using QuantumEngine.System: Atom, Molecule
    water = Fixtures.water()
    w32 = Molecule([Atom(a.symbol, Float32.(a.position)) for a in water.atoms])
    ν = Float32[1600, 3650, 3750]
    th = thermochemistry(ν, w32, -76.0f0)
    @test th.G isa Float32 && th.S.total isa Float32
    m = masses(w32)
    ref = ThermoRef.thermo_big(ν, m, principal_moments(w32, m), :nonlinear, 1, -76.0f0)
    # Float32 throughout, against the BigFloat value of the same Float32 inputs. Measured: 2.0 eps on
    # S.total (relative to S.total, from S.trans), 0.36 eps on G; the pin is 4 times the largest.
    @test ThermoRef.agrees(th, ref; rtol = 8eps(Float32))
end

# The oracle's printed thermochemistry (captured/h2_rhf_sto3g_freq.log and
# water_rhf_sto3g_freq.log) from its printed frequencies and energy, with the oracle's masses (the
# standard atomic weights). Water's rotational entropy and the quantities that hold it are oracle
# defects and are not compared.
@testitem "thermo: oracle parity" setup = [OracleHarness] begin
    using QuantumEngine.Vibrations: thermochemistry
    using .OracleHarness: reference, reference_vector, tolerance, case_table
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    h2 = Molecule([Atom("H", [0.0, 0.0, -0.67300538]), Atom("H", [0.0, 0.0, 0.67300538])])
    water = Molecule(
        [
            Atom("O", [0.0, 0.0, 0.1501679646] .* ANGSTROM_TO_BOHR),
            Atom("H", [0.0, 0.7580805817, -0.4856339823] .* ANGSTROM_TO_BOHR),
            Atom("H", [0.0, -0.7580805817, -0.4856339823] .* ANGSTROM_TO_BOHR),
        ]
    )
    fields(th) = Dict(
        "zpe" => th.zpe, "internal_energy" => th.U, "enthalpy" => th.H, "gibbs" => th.G, "s_trans" => th.S.trans,
        "s_rot" => th.S.rot, "s_vib" => th.S.vib, "s_elec" => th.S.elec, "s_total" => th.S.total,
    )
    for (case, mol, E) in (("h2_rhf_sto3g_freq", h2, -1.1175058828), ("water_rhf_sto3g_freq", water, -74.965901217299))
        th = thermochemistry(reference_vector(case, "frequencies"), mol, E; average_masses = true, symmetry_number = 2.0)
        defects = keys(get(case_table(case), "defects", Dict{String, Any}()))
        for (k, v) in fields(th)
            k in defects && continue
            @test abs(v - reference(case, k)) <= tolerance(case, k)
        end
    end
end

# The StrictMode sweep reaches `thermochemistry` through the workload; this item proves both forms
# and the per-mode term in Float64 and Float32.
@testitem "thermochemistry: signatures" tags = [:checks] begin
    using QuantumEngine.Vibrations: VibrationalAnalysis, thermochemistry, _mode_thermo
    using QuantumEngine.System: Atom, Molecule
    using StrictModeTest: test_signatures
    sigs = Any[]
    for T in (Float64, Float32)
        MOL = typeof(Molecule([Atom("H", T[0, 0, 0])]))
        push!(
            sigs,
            (thermochemistry, (Vector{T}, MOL, T)),
            (thermochemistry, (VibrationalAnalysis{T}, MOL, T)),
            (_mode_thermo, (T, T)),
        )
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

@testitem "thermo: from an analysis" setup = [Fixtures] begin
    using QuantumEngine.Vibrations: thermochemistry, analyze
    using LinearAlgebra: Symmetric
    water = Fixtures.water()
    H = Matrix(Symmetric([1 / (i + 2j + 0.5) for i in 1:9, j in 1:9]))
    va = analyze(H, water)
    th = thermochemistry(va, water, -76.0; temperature = 310.0)
    ref = thermochemistry(va.frequencies_cm, water, -76.0; temperature = 310.0)
    @test all(isapprox.((th.zpe, th.U, th.H, th.G, th.S...), (ref.zpe, ref.U, ref.H, ref.G, ref.S...); rtol = 8eps()))
end
