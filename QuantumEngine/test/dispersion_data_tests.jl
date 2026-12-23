# The reference data and the parameters of the D3(BJ) dispersion correction.

@testmodule D3Cases begin
    using QuantumEngine
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using QuantumEngine.Dispersion: D3BJ
    using TOML

    const DATA = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "reference", "d3", "values.toml"))["case"]
    entry(name) = only(c for c in DATA if c["name"] == name)

    # The molecule of an entry; the spin state is of no interest here.
    function molecule(c)
        s = c["unit"] == "angstrom" ? ANGSTROM_TO_BOHR : 1.0
        atoms = [Atom(x, s .* Float64.(p)) for (x, p) in zip(c["symbols"], c["positions"])]
        return Molecule(atoms; multiplicity = iseven(sum(a.Z for a in atoms)) ? 1 : 2)
    end
    parameters(c) = D3BJ(Float64.(c["parameters"])...)

    # C6 of every pair of atoms from the coordination numbers and weights a workspace holds after an energy.
    function c6_matrix(ws)
        n = length(ws.Z)
        return [QuantumEngine.Dispersion._pair_c6_value(ws, i, j) for i in 1:n, j in 1:n]
    end
end

@testitem "d3: table" tags = [:checks] begin
    using QuantumEngine.Dispersion: D3_COUNTS, D3_CN, D3_R4R2, D3_COVALENT_RADII, D3_C6_ROWS, _FIRST_REFERENCE, _reference_c6
    @test length(D3_COUNTS) == length(D3_R4R2) == length(D3_COVALENT_RADII) == 86
    @test sum(D3_COUNTS) == length(D3_CN) == length(D3_C6_ROWS) == 237
    @test length.(D3_C6_ROWS) == 1:237
    c6(Za, a, Zb, b) = _reference_c6(Float64, _FIRST_REFERENCE[Za] + a - 1, _FIRST_REFERENCE[Zb] + b - 1)
    references(Z) = D3_CN[_FIRST_REFERENCE[Z] .+ (0:(D3_COUNTS[Z] - 1))]
    # The values of the source for hydrogen, carbon, copper and zinc, by coordination number.
    for (Z, cn, same) in (
            (1, [0.9118, 0.0], [(1, 1) => 3.0267, (1, 2) => 4.7379, (2, 2) => 7.5916]),
            (
                6, [0.0, 0.9868, 1.9985, 2.9987, 3.9844],
                [(1, 1) => 49.113, (1, 2) => 46.0681, (2, 2) => 43.2452, (3, 3) => 29.3602, (4, 4) => 25.7809, (1, 5) => 29.283, (5, 5) => 18.2067],
            ),
            (29, [0.0, 0.9576], [(1, 1) => 337.1808, (1, 2) => 238.1207, (2, 2) => 174.9969]),
            (30, [0.0, 1.9419], [(1, 1) => 340.5213, (1, 2) => 223.6622, (2, 2) => 153.4528]),
        )
        @test references(Z) ≈ cn rtol = eps()
        for ((a, b), x) in same
            @test c6(Z, a, Z, b) ≈ x rtol = eps()
            @test c6(Z, b, Z, a) ≈ x rtol = eps()
        end
    end
    # Two elements, in either order: H (0.9118) with Li (0.9865).
    @test c6(1, 1, 3, 2) ≈ 14.3165 rtol = eps()
    @test c6(3, 2, 1, 1) ≈ 14.3165 rtol = eps()
end

# The table is what the generator writes from the published files. They are not in the repository: `QUANTUMENGINE_D3_DOWNLOADS` names a folder that holds them.
@testitem "d3: generator" tags = [:checks] begin
    folder = get(ENV, "QUANTUMENGINE_D3_DOWNLOADS", "")
    if isempty(folder)
        @test_skip "QUANTUMENGINE_D3_DOWNLOADS is not set"
    else
        root = pkgdir(QuantumEngine)
        mktempdir() do dir
            out = joinpath(dir, "d3_table.jl")
            run(`$(Base.julia_cmd()) --startup-file=no --project=$(joinpath(root, "gen")) $(joinpath(root, "gen", "d3_table.jl")) $folder $out`)
            @test read(out) == read(joinpath(root, "src", "dispersion", "d3_table.jl"))
        end
    end
end

@testitem "d3: parameters" begin
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.Dispersion: D3BJ, d3_parameters
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: DirectJK, HartreeFock, KohnSham, KohnShamWord, KOHN_SHAM_WORDS, SolvationOptions, WithSolvation
    published = (
        :hf => (1.0, 0.9171, 0.3385, 2.883), :pbe => (1.0, 0.7875, 0.4289, 4.4407), :pbe0 => (1.0, 1.2177, 0.4145, 4.8593), :blyp => (1.0, 2.6996, 0.4298, 4.2359),
        :b3lyp => (1.0, 1.9889, 0.3981, 4.4211), :tpss => (1.0, 1.9435, 0.4535, 4.4752), :b2plyp => (0.64, 0.9147, 0.3065, 5.057), :dsd_pbep86 => (0.418, 0.0, 0.0, 5.65),
        :mpw2plyp => (0.66, 0.6223, 0.4105, 5.0136),
    )
    for T in (Float64, Float32), (word, p) in published
        d3 = d3_parameters(word, T)
        @test d3 isa D3BJ{T}
        @test all(isapprox.((d3.s6, d3.s8, d3.a1, d3.a2), T.(p); rtol = eps(T)))
    end
    # A method without published parameters.
    for word in (:lda, :rpa, :mp2, :nonsense)
        @test_throws "dispersion: no D3(BJ) parameters are known for the method $(word)" d3_parameters(word)
    end
    @test D3BJ(1, 2.0f0, 0.5, 4) isa D3BJ{Float64}
    # An evaluator takes the parameters of its method, whatever form the method has, or those given.
    word = findfirst(==(Val(:pbe)), KOHN_SHAM_WORDS)
    parameters(m, d = true) = only(Evaluator(m, "sto-3g"; dispersion = d).dispersion)
    hf, given = HartreeFock(DirectJK()), D3BJ(1.0, 0.5, 0.4, 4.0)
    @test parameters(hf) === parameters(KohnSham(resolve_functional(Val(:rhf)), DirectJK())) === d3_parameters(:hf)
    @test parameters(KohnSham(resolve_functional(Val(:pbe)), DirectJK())) === parameters(KohnShamWord(word, DirectJK())) === d3_parameters(:pbe)
    @test parameters(WithSolvation(hf, SolvationOptions(; model = :cpcm))) === d3_parameters(:hf)
    @test parameters(hf, given) === given && isempty(Evaluator(hf, "sto-3g").dispersion)
    @test_throws "dispersion: the D3(BJ) parameters must be finite" D3BJ(1.0, NaN, 0.4, 4.0)
end
