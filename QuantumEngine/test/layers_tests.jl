# The layer graph of the submodules. Each module lists every module beneath it that it may extend.
# The graph is judged in a fresh process, so that it reads the method census of the package alone
# whichever items ran before it.
@testitem "layer graph holds" tags = [:checks] begin
    code = """
    using QuantumEngine, StrictModeTest
    QE = QuantumEngine
    test_layers(
        QE => (QE.Errors, QE.Units, QE.System, QE.IO, QE.Input, QE.Basis, QE.Integrals, QE.Integrals.Special, QE.DFT, QE.SCF, QE.Correlation, QE.Gradients, QE.Geometry),
        QE.Errors => (),
        QE.Units => (),
        QE.System => (QE.Units,),
        QE.IO => (QE.System, QE.Units, QE.Errors),
        QE.Input => (QE.IO, QE.System, QE.Units, QE.Errors),
        QE.Basis => (QE.IO, QE.System, QE.Units, QE.Errors),
        QE.Integrals => (QE.Integrals.Special, QE.Basis, QE.System, QE.Errors),
        QE.Integrals.Special => (),
        QE.DFT => (QE.Integrals, QE.Basis, QE.System, QE.Units, QE.Errors),
        QE.SCF => (QE.Errors, QE.DFT, QE.Integrals),
        QE.Correlation => (QE.SCF, QE.DFT, QE.Integrals, QE.Basis, QE.System, QE.Errors),
        QE.Gradients => (QE.SCF, QE.DFT, QE.Integrals, QE.Basis, QE.System, QE.Errors),
        QE.Geometry => (QE.Gradients, QE.SCF, QE.Input, QE.IO, QE.System, QE.Units, QE.Errors),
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
    for M in (QE, QE.Errors, QE.Units, QE.System, QE.IO, QE.Input, QE.Basis, QE.Integrals, QE.Integrals.Special, QE.DFT, QE.SCF, QE.Correlation, QE.Gradients, QE.Geometry)
        @test isnothing(
            check_all_qualified_accesses_are_public(
                M, pathof(QE); from = (QE,), allow_internal_accesses = false
            )
        )
    end
end

# The StrictMode workload of `test/strict/workload.jl`, run once for the two sweeps below when the
# first of them loads this module, after atoms built from `String` symbols in Float64 and Float32.
@testmodule LayerWorkload begin
    using QuantumEngine
    include(joinpath(pkgdir(QuantumEngine), "test", "strict", "workload.jl"))
    for T in (Float64, Float32)
        Atom("O", T[0, 0, 0])
        Atom("H", T[0, 0, 1]; mass = 2)
        Atom("O@", T[0, 0, 2])
    end
    run_workload()
end

# The calls of the StrictMode workload compile the entry points; no compiled signature of a
# submodule may then carry an unresolved call. The top module owns no
# functions and is not swept.
@testitem "test_calls sweep finds no unresolved call" tags = [:checks] setup = [LayerWorkload] begin
    using StrictModeTest
    for M in (QuantumEngine.Errors, QuantumEngine.Units, QuantumEngine.System, QuantumEngine.IO, QuantumEngine.Input, QuantumEngine.Basis, QuantumEngine.Integrals, QuantumEngine.Integrals.Special, QuantumEngine.DFT, QuantumEngine.SCF, QuantumEngine.Correlation, QuantumEngine.Gradients, QuantumEngine.Geometry)
        @test length(test_calls(M)) > 0
    end
end

# Every exemption is still needed, has a compiled specialization, and states its reason.
@testitem "every exemption is used and reasoned" tags = [:checks] setup = [LayerWorkload] begin
    using StrictMode, StrictModeTest
    for M in (QuantumEngine.Errors, QuantumEngine.Units, QuantumEngine.System, QuantumEngine.IO, QuantumEngine.Input, QuantumEngine.Basis, QuantumEngine.Integrals, QuantumEngine.Integrals.Special, QuantumEngine.DFT, QuantumEngine.SCF, QuantumEngine.Correlation, QuantumEngine.Gradients, QuantumEngine.Geometry)
        @test isempty(test_exemptions(M))
    end
    @test all(e -> !isempty(e.reason), StrictMode.exemptions())
end
