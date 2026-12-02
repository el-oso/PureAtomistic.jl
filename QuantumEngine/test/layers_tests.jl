# The layer graph of the submodules. Each module lists every module beneath it that it may extend.
# The graph is judged in a fresh process: `test_layers` reads the method census of the session, and
# with YAML.jl loaded by an earlier item it attributes the methods of `QuantumEngineYAMLExt` to the
# declared modules (SM0205). The child requires the extension to be absent, so the gate judges the
# package alone whichever items ran before it.
@testitem "layer graph holds" tags = [:checks] begin
    code = """
    using QuantumEngine, StrictModeTest
    QE = QuantumEngine
    Base.get_extension(QE, :QuantumEngineYAMLExt) === nothing || error("the YAML extension is loaded")
    test_layers(
        QE => (QE.Errors, QE.Units, QE.System, QE.IO, QE.Input, QE.Basis, QE.Integrals, QE.Integrals.Special),
        QE.Errors => (),
        QE.Units => (),
        QE.System => (QE.Units,),
        QE.IO => (QE.System, QE.Units, QE.Errors),
        QE.Input => (QE.IO, QE.System, QE.Units, QE.Errors),
        QE.Basis => (QE.IO, QE.System, QE.Units, QE.Errors),
        QE.Integrals => (QE.Integrals.Special, QE.Basis, QE.System, QE.Errors),
        QE.Integrals.Special => (),
    )
    println("LAYERS OK")
    """
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $code`
    cmd = addenv(cmd, "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
    out = IOBuffer()
    ok = success(pipeline(ignorestatus(cmd); stdout = out, stderr = out))
    text = String(take!(out))
    ok || print(text)
    @test ok
    @test occursin(r"^LAYERS OK$"m, text)
end

# Package source may read only the `export`ed or `public` names of QuantumEngine's modules.
@testitem "submodules read only each other's public names" tags = [:checks] begin
    using ExplicitImports
    QE = QuantumEngine
    for M in (QE, QE.Errors, QE.Units, QE.System, QE.IO, QE.Input, QE.Basis, QE.Integrals, QE.Integrals.Special)
        @test isnothing(
            check_all_qualified_accesses_are_public(
                M, pathof(QE); from = (QE,), allow_internal_accesses = false
            )
        )
    end
end

# The calls of the StrictMode workload compile the entry points; no compiled signature of a
# submodule or of the YAML extension may then carry an unresolved call. The top module owns no
# functions and is not swept.
@testitem "test_calls sweep finds no unresolved call" tags = [:checks] begin
    using StrictModeTest
    include(joinpath(pkgdir(QuantumEngine), "test", "strict", "workload.jl"))
    run_workload()
    for M in (QuantumEngine.Errors, QuantumEngine.Units, QuantumEngine.System, QuantumEngine.IO, QuantumEngine.Input, QuantumEngine.Basis, QuantumEngine.Integrals, QuantumEngine.Integrals.Special, Base.get_extension(QuantumEngine, :QuantumEngineYAMLExt))
        @test length(test_calls(M)) > 0
    end
end

# Every exemption is still needed, has a compiled specialization, and states its reason. Atoms built
# from `String` symbols compile the keyword body of `Atom` that allocates nothing, which the
# exemption of `Atom` must not cover.
@testitem "every exemption is used and reasoned" tags = [:checks] begin
    using StrictMode, StrictModeTest
    include(joinpath(pkgdir(QuantumEngine), "test", "strict", "workload.jl"))
    for T in (Float64, Float32)
        Atom("O", T[0, 0, 0])
        Atom("H", T[0, 0, 1]; mass = 2)
        Atom("O@", T[0, 0, 2])
    end
    run_workload()
    for M in (QuantumEngine.Errors, QuantumEngine.Units, QuantumEngine.System, QuantumEngine.IO, QuantumEngine.Input, QuantumEngine.Basis, QuantumEngine.Integrals, QuantumEngine.Integrals.Special, Base.get_extension(QuantumEngine, :QuantumEngineYAMLExt))
        @test isempty(test_exemptions(M))
    end
    @test all(e -> !isempty(e.reason), StrictMode.exemptions())
end
