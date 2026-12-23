@testitem "gpu: extension loads" tags = [:gpu] setup = [GPUBackend, Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec, xc_device
    using QuantumEngine.Integrals: DeviceTask
    @test Base.get_extension(QuantumEngine, :QuantumEngineGPUExt) isa Module
    mol = Fixtures.h2()
    bs = build_basis(mol, "sto-3g", Float32)
    grid = build_grid(mol, bs, grid_level_spec(0), Float32)
    # A value that is no backend still reaches the core's method.
    @test_throws "dft: a device needs a KernelAbstractions backend" xc_device("x", grid, bs, Matrix{Float32}[])
    d = only(xc_device(backend, grid, bs, Matrix{Float32}[]))
    @test d isa DeviceTask{Float32}
    close(d)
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
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec, xc_device
    using QuantumEngine.Integrals: check_device
    using StrictMode, StrictModeTest
    ext = Base.get_extension(QuantumEngine, :QuantumEngineGPUExt)
    mol = Fixtures.h2()
    bs = build_basis(mol, "sto-3g")
    grid = build_grid(mol, bs, grid_level_spec(0))
    # The error comes before any launch, so a backend with no device behind it shows it too.
    @test_throws "gpu: Single has no Float64; build the basis set in Float32" xc_device(SingleBackend(), grid, bs, Matrix{Float64}[])
    Float64 in precisions || @test_throws "has no Float64; build the basis set in Float32" xc_device(backend, grid, bs, Matrix{Float64}[])
    @test !ext._has_float64(SingleBackend())
    @test ext._has_float64(backend) == (Float64 in precisions)
    # An error while a device is made keeps its type.
    @test_throws DomainError ext._start_device(() -> throw(DomainError(1)), Float32)
    @test isnothing(ext._check_precision(SingleBackend(), false, Float32))
    @test isnothing(ext._check_precision(backend, true, Float64))
    # The check of a run before its integrals.
    @test_throws "gpu: Single has no Float64; build the basis set in Float32" check_device(SingleBackend(), Float64)
    @test isnothing(check_device(SingleBackend(), Float32)) && isnothing(check_device(backend, last(precisions)))
    sigs = Any[(ext._check_precision, (typeof(backend), Bool, Type{T})) for T in (Float32, Float64)]
    # `check_device` asks the backend for Float64, which a proof would follow into its package; this backend has none.
    push!(sigs, (check_device, (SingleBackend, Type{Float32})))
    @test iszero(StrictMode.nfailures(test_signatures(sigs; guarantees = (:typestable, :noboxing))))
end
