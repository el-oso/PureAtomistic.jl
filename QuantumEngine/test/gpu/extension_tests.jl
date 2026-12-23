@testitem "gpu: extension loads" tags = [:gpu] setup = [GPUBackend, Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec, xc_device
    using QuantumEngine.Errors: NotImplemented
    @test Base.get_extension(QuantumEngine, :QuantumEngineGPUExt) isa Module
    mol = Fixtures.h2()
    bs = build_basis(mol, "sto-3g", Float32)
    grid = build_grid(mol, bs, grid_level_spec(0), Float32)
    # A value that is no backend still reaches the core's method.
    @test_throws "dft: a device needs a KernelAbstractions backend" xc_device("x", grid, bs)
    @test_throws NotImplemented xc_device(backend, grid, bs)
end

@testitem "gpu: public names only" tags = [:gpu] setup = [GPUBackend] begin
    using ExplicitImports
    ext = Base.get_extension(QuantumEngine, :QuantumEngineGPUExt)
    file = joinpath(pkgdir(QuantumEngine), "ext", "QuantumEngineGPUExt", "QuantumEngineGPUExt.jl")
    @test isnothing(check_all_qualified_accesses_are_public(ext, file; from = (QuantumEngine,), allow_internal_accesses = false))
    @test isnothing(check_all_explicit_imports_are_public(ext, file; from = (QuantumEngine,), allow_internal_imports = false))
    @test isnothing(check_no_stale_explicit_imports(ext, file))
end

@testitem "gpu: precision" tags = [:gpu] setup = [GPUBackend, Fixtures] begin
    using KernelAbstractions: supports_float64
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec, xc_device
    using StrictMode, StrictModeTest
    ext = Base.get_extension(QuantumEngine, :QuantumEngineGPUExt)
    mol = Fixtures.h2()
    bs = build_basis(mol, "sto-3g")
    grid = build_grid(mol, bs, grid_level_spec(0))
    # The error comes before any launch, so a backend with no device behind it shows it too.
    @test_throws "gpu: Single has no Float64; build the basis set in Float32" xc_device(SingleBackend(), grid, bs)
    supports_float64(backend) || @test_throws "has no Float64; build the basis set in Float32" xc_device(backend, grid, bs)
    @test isnothing(ext._check_precision(SingleBackend(), Float32))
    @test all(T -> isnothing(ext._check_precision(backend, T)), precisions)
    # The CPU backend answers `supports_float64` by starting its runtime, whose own code holds findings; a backend that
    # answers with a constant leaves the code of the extension to be judged.
    sigs = [(ext._check_precision, (SingleBackend, Type{Float32}))]
    @test iszero(StrictMode.nfailures(test_signatures(sigs; guarantees = (:typestable, :noboxing))))
end
