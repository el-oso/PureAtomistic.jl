# Small methods the compiler folds into their callers, so that a run alone never executes them: the
# no-op park and Newton hooks, the element tables built at load time, and the Kohn–Sham state builder. Each is called through
# `invokelatest`, which runs the method itself.


@testitem "scf: builder park hooks" begin
    using QuantumEngine.SCF: SCF, AbstractFockBuilder
    struct PlainBuilder <: AbstractFockBuilder{Float64} end
    @test isnothing(Base.invokelatest(SCF.park!, PlainBuilder()))
    @test isnothing(Base.invokelatest(SCF.unpark!, PlainBuilder()))
end

@testitem "scf: Kohn-Sham state builder and tables" setup = [Fixtures] begin
    using QuantumEngine.SCF: SCF, KohnSham, RestrictedReference, run_scf, PackedJK
    using QuantumEngine.DFT: DFT, resolve_functional, grid_level_spec
    using QuantumEngine.Geometry: Geometry, RICOptimizer, AbstractOptimizer
    mol = Fixtures.h2()
    bs = build_basis(mol, "sto-3g")
    res = run_scf(RestrictedReference(), mol, bs, KohnSham(resolve_functional(Val(:lda)), PackedJK(); grid = grid_level_spec(1)))
    @test isfinite(res.energy) && res.energy < 0
    @test SCF._kohn_sham_words(DFT.AVAILABLE) == SCF.KOHN_SHAM_WORDS
    # The tables built at load time agree with a direct evaluation.
    @test DFT.BRAGG_SLATER == ntuple(DFT._bragg_slater, 36)
    @test DFT.BRAGG_SLATER[1] == DFT.BECKE_RADII[1]
    @test DFT.BRAGG_SLATER[36] == 2.079
    @test_throws "Slater (1964) lists no" DFT._bragg_slater(54)
    # The Hartree–Fock spec has no functional: no exact-exchange term of its own and no family.
    hf = resolve_functional(Val(:rhf))
    @test iszero(Base.invokelatest(DFT.exx, hf))
    @test Base.invokelatest(DFT._xc_family, nothing) === :none
    # `RICOptimizer` defaults to Float64, and any other optimizer is refused.
    @test RICOptimizer() isa RICOptimizer{Float64}
    struct OtherOptimizer <: AbstractOptimizer end
    @test_throws "geometry: optimize does not support a OtherOptimizer" Geometry._bind(OtherOptimizer(), nothing, mol, nothing, 1)
end
