# The layer graph of the submodules. Each module lists every module beneath it that it may extend.
# The graph is judged in a fresh process, so that it reads the method census of the package alone
# whichever items ran before it.
@testitem "layer graph holds" tags = [:checks] begin
    code = """
    using QuantumEngine, StrictModeTest
    QE = QuantumEngine
    test_layers(
        QE => (QE.Errors, QE.Units, QE.System, QE.IO, QE.Dispersion, QE.Input, QE.Basis, QE.Integrals, QE.Integrals.Special, QE.DFT, QE.Solvation, QE.SCF, QE.Correlation, QE.Gradients, QE.Geometry, QE.Vibrations, QE.Analysis, QE.Response, QE.Dynamics, QE.Embedding, QE.CLI),
        QE.Errors => (),
        QE.Units => (),
        QE.System => (QE.Units,),
        QE.IO => (QE.System, QE.Units, QE.Errors),
        QE.Dispersion => (QE.System, QE.Units, QE.Errors),
        QE.Input => (QE.IO, QE.System, QE.Units, QE.Errors),
        QE.Basis => (QE.IO, QE.System, QE.Units, QE.Errors),
        QE.Integrals => (QE.Integrals.Special, QE.Basis, QE.System, QE.Errors),
        QE.Integrals.Special => (),
        QE.DFT => (QE.Integrals, QE.Basis, QE.System, QE.Units, QE.Errors),
        QE.Solvation => (QE.DFT, QE.Integrals, QE.Basis, QE.System, QE.Units, QE.Errors),
        QE.SCF => (QE.Errors, QE.Solvation, QE.Dispersion, QE.DFT, QE.Integrals),
        QE.Correlation => (QE.Gradients, QE.SCF, QE.Dispersion, QE.DFT, QE.Integrals, QE.Basis, QE.Input, QE.IO, QE.System, QE.Errors),
        QE.Gradients => (QE.SCF, QE.Solvation, QE.Dispersion, QE.DFT, QE.Integrals, QE.Basis, QE.System, QE.Errors),
        QE.Geometry => (QE.Gradients, QE.SCF, QE.Input, QE.IO, QE.System, QE.Units, QE.Errors),
        QE.Vibrations => (QE.Geometry, QE.Gradients, QE.SCF, QE.Solvation, QE.Dispersion, QE.DFT, QE.Integrals, QE.Input, QE.IO, QE.System, QE.Units, QE.Errors),
        QE.Analysis => (QE.SCF, QE.DFT, QE.Integrals, QE.Basis, QE.Input, QE.IO, QE.System, QE.Units, QE.Errors),
        QE.Response => (QE.Vibrations, QE.Geometry, QE.Gradients, QE.SCF, QE.DFT, QE.Integrals, QE.Basis, QE.Input, QE.IO, QE.System, QE.Units, QE.Errors),
        QE.Dynamics => (QE.Vibrations, QE.Geometry, QE.Gradients, QE.SCF, QE.Input, QE.IO, QE.System, QE.Units, QE.Errors),
        QE.Embedding => (QE.Geometry, QE.Correlation, QE.Gradients, QE.SCF, QE.Basis, QE.Input, QE.IO, QE.System, QE.Units, QE.Errors),
        QE.CLI => (QE.Embedding, QE.Dynamics, QE.Response, QE.Analysis, QE.Vibrations, QE.Geometry, QE.Input, QE.IO, QE.Units, QE.Errors),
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

# Package source may read only the `export`ed or `public` names of QuantumEngine's modules. The check
# covers QuantumEngine and every submodule in one analysis of the source tree.
@testitem "submodules read only each other's public names" tags = [:checks] begin
    using ExplicitImports
    QE = QuantumEngine
    @test isnothing(check_all_qualified_accesses_are_public(QE, pathof(QE); from = (QE,), allow_internal_accesses = false))
end

# The sweeps of the compiled specializations (`test_calls`, `test_exemptions`) run in
# `test/strict/check.jl`, whose items are in `strict_tests.jl`.
