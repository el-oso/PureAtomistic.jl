# The functional registry of `DFT`: the method words, their PureXC functionals and fractions, and
# the methods whose functionals PureXC does not have.

@testitem "registry: available" begin
    using QuantumEngine.DFT: XCSpec, resolve_functional, available_functionals
    using PureXC
    @test available_functionals() == [:lda, :pbe, :blyp, :b3lyp, :pbe0, :rpa, :rhf, :b2plyp, :dsd_pbep86, :mpw2plyp, :tpss]
    # Each word resolves, by `Val` and by `Symbol`, to the spec of its own name.
    bad_val = Tuple{DataType, Symbol}[]
    bad_symbol = Tuple{DataType, Symbol}[]
    for T in (Float64, Float32), m in available_functionals()
        resolve_functional(Val(m), T).name === m || push!(bad_val, (T, m))
        resolve_functional(s -> s.name, m, T) === m || push!(bad_symbol, (T, m))
    end
    @test isempty(bad_val)
    @test isempty(bad_symbol)
    expected = (
        lda = (XC(((1, lda_x()), (1, lda_c_vwn()))), :lda),
        pbe = (pbe(), :gga),
        blyp = (XC(((1, b88_x()), (1, lyp_c()))), :gga),
        b3lyp = (b3lyp(), :gga),
        pbe0 = (XC(((0.75, pbe_x()), (1, pbe_c())); exx = 0.25), :gga),
        rpa = (XC(((0.75, pbe_x()), (1, pbe_c())); exx = 0.25), :gga),
        rhf = (nothing, :none),
        b2plyp = (b2plyp(), :gga),
        dsd_pbep86 = (dsd_pbep86(), :gga),
        mpw2plyp = (mpw2plyp(), :gga),
        tpss = (tpss(), :mgga),
    )
    bad_functional = Symbol[]
    bad_family = Symbol[]
    for (m, (f, fam)) in pairs(expected)
        spec = resolve_functional(Val(m))
        spec.functional === f || push!(bad_functional, m)
        spec.family === fam || push!(bad_family, m)
    end
    @test isempty(bad_functional)
    @test isempty(bad_family)
    @test resolve_functional(Val(:pbe0), Float32).functional === XC(((0.75, pbe_x(Float32)), (1, pbe_c(Float32))); exx = 0.25)
end

@testitem "registry: pbe0 composite" begin
    using QuantumEngine.DFT: resolve_functional, exx, pt2
    using PureXC
    spec = resolve_functional(Val(:pbe0))
    f = spec.functional
    @test exx(spec) == 0.25
    @test pt2(spec) == (0, 0)
    for (ρ, σ) in ((0.1, 0.01), (1.0, 0.5), (1.0e-3, 1.0e-6), (10.0, 30.0), (0.02, 0.2))
        e = energy_density(f, ρ, σ)
        ref = 0.75 * energy_density(pbe_x(), ρ, σ) + energy_density(pbe_c(), ρ, σ)
        # Rounding bound: each side is one product and one sum of two terms of one sign, so
        # 2 roundings per side, 4 eps relative in all; 1e-15 is 4.5 eps.
        @test abs(e - ref) <= 1.0e-15 * abs(ref)
    end
end

@testitem "registry: hybrid fractions" begin
    using QuantumEngine.DFT: resolve_functional, exx, pt2
    @test exx(resolve_functional(Val(:b3lyp))) == 0.2
    @test exx(resolve_functional(Val(:b3lyp), Float32)) == 0.2f0
    for m in (:lda, :pbe, :blyp)
        @test iszero(exx(resolve_functional(Val(m))))
        @test pt2(resolve_functional(Val(m))) == (0, 0)
    end
    rhf = resolve_functional(Val(:rhf))
    @test isnothing(rhf.functional)
    @test rhf.family === :none
    @test iszero(exx(rhf))
    @test pt2(rhf) == (0, 0)
    @test exx(resolve_functional(Val(:b2plyp))) == 0.53
    @test pt2(resolve_functional(Val(:b2plyp))) == (0.27, 0.27)
    @test exx(resolve_functional(Val(:dsd_pbep86))) == 0.7
    @test pt2(resolve_functional(Val(:dsd_pbep86))) == (0.53, 0.25)
    @test iszero(exx(resolve_functional(Val(:tpss))))
    @test pt2(resolve_functional(Val(:tpss))) == (0, 0)
    @test exx(resolve_functional(Val(:mpw2plyp))) == 0.55
    @test pt2(resolve_functional(Val(:mpw2plyp))) == (0.25, 0.25)
end

@testitem "registry: unavailable" setup = [Throws] begin
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine: FunctionalUnavailable
    messages = (
        scan = "dft: method scan needs a registry entry (not scheduled in step 05)",
        m06l = "dft: method m06l needs a registry entry (not scheduled in step 05)",
        m062x = "dft: method m062x needs a registry entry (not scheduled in step 05)",
        b97x_d = "dft: method b97x_d needs range-separated exact exchange (not scheduled in step 05; Track B steps B10–B12)",
        wb97m_v = "dft: method wb97m_v needs range-separated exact exchange, the VV10 nonlocal term (not scheduled in step 05; Track B steps B10–B12)",
        pbe_vdw = "dft: method pbe_vdw needs the vdW-DF nonlocal term (not scheduled in step 05; Track B step B13)",
        b88_vdw = "dft: method b88_vdw needs the vdW-DF nonlocal term (not scheduled in step 05; Track B step B13)",
    )
    bad_type = Symbol[]
    bad_float32 = Symbol[]
    bad_identity = Symbol[]
    bad_text = Symbol[]
    for (m, msg) in pairs(messages)
        Throws.raises(FunctionalUnavailable, () -> resolve_functional(Val(m))) || push!(bad_type, m)
        Throws.raises(msg, () -> resolve_functional(Val(m), Float32)) || push!(bad_float32, m)
        Throws.raises(msg, () -> resolve_functional(identity, m)) || push!(bad_identity, m)
        err = try
            resolve_functional(Val(m))
        catch x
            x
        end
        sprint(showerror, err) == msg || push!(bad_text, m)
    end
    @test isempty(bad_type)
    @test isempty(bad_float32)
    @test isempty(bad_identity)
    @test isempty(bad_text)
    @test_throws ArgumentError("dft: unknown method foo") resolve_functional(identity, :foo)
    @test_throws ArgumentError("dft: unknown method foo") resolve_functional(Val(:foo))
    # The error holds its own list: changing it leaves the next error's message as it was.
    e = try
        resolve_functional(Val(:scan))
    catch err
        err
    end
    push!(e.missing, "x")
    @test_throws messages.scan resolve_functional(Val(:scan))
end

@testitem "registry: inferred" begin
    using QuantumEngine.DFT: resolve_functional, available_functionals, exx, pt2
    bad_concrete = Tuple{DataType, Symbol}[]
    bad_name = Tuple{DataType, Symbol}[]
    for T in (Float64, Float32), m in available_functionals()
        spec = @inferred resolve_functional(Val(m), T)
        isconcretetype(typeof(spec)) || push!(bad_concrete, (T, m))
        @inferred exx(spec)
        @inferred pt2(spec)
        (@inferred resolve_functional(s -> s.name, m, T)) === m || push!(bad_name, (T, m))
    end
    @test isempty(bad_concrete)
    @test isempty(bad_name)
end
