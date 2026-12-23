# The entry of the trimmed executable `quantum_engine` and its build with juliac --trim=safe.

@testitem "juliac entry" tags = [:checks] setup = [Fixtures] begin
    using TOML
    using StrictModeTest: test_signatures
    root = pkgdir(QuantumEngine)
    entry = joinpath(root, "juliac", "entry.jl")
    # The build project names no trigger of an extension of the package, so no extension can load in the program.
    project = TOML.parsefile(joinpath(root, "juliac", "Project.toml"))
    triggers = keys(TOML.parsefile(joinpath(root, "Project.toml"))["weakdeps"])
    @test isdisjoint(keys(project["deps"]), triggers)
    @test project["preferences"]["StrictMode"] == Dict("banner" => false)

    # The basis files beside the program are used unless the variable names others.
    program = Module(:Program)
    Base.include(program, entry)
    use_basis_files = program.Bundle.use_basis_files
    @test all(f -> f.status === :pass, test_signatures(Any[(use_basis_files, (String,))]; guarantees = (:typestable, :noboxing)))
    mktempdir() do dir
        bin = mkdir(joinpath(dir, "bin"))
        chosen(before) = withenv(() -> (use_basis_files(bin); get(ENV, "QUANTUM_ENGINE_BASIS_DIR", nothing)), "QUANTUM_ENGINE_BASIS_DIR" => before)
        @test isnothing(chosen(nothing))
        mkdir(joinpath(dir, "basis_sets"))
        @test chosen(nothing) == chosen("") == joinpath(bin, "..", "basis_sets")
        @test chosen("elsewhere") == "elsewhere"

        # As a script: the exit code is that of the command line.
        function script(words...)
            cmd = `$(Base.julia_cmd()) --code-coverage=none --startup-file=no --project=$(Base.active_project()) $entry $words`
            cmd = addenv(Cmd(cmd; dir), "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
            out, err = IOBuffer(), IOBuffer()
            code = run(pipeline(ignorestatus(cmd); stdout = out, stderr = err)).exitcode
            return code, String(take!(out)), String(take!(err))
        end
        write(joinpath(dir, "h2.inp"), Fixtures.oracle_input("examples/h2.inp"))
        code, out, _ = script("run", "h2.inp")
        @test iszero(code) && occursin("Total Energy", out) && endswith(out, read(joinpath(dir, "h2.log"), String))
        write(joinpath(dir, "coinc.inp"), "basis sto-3g\ngeometry\nH 0 0 0\nH 0 0 0\nend\n")
        code, _, err = script("coinc.inp")
        @test isone(code) && endswith(err, "system: atoms 1 and 2 coincide\n")
    end
end

# Builds the bundle, moves it to another directory and requires each run to equal that of the untrimmed `juliac/entry.jl`: the exit code,
# standard output, standard error and every file written, byte for byte, with 1 and with 2 threads. Both are compiled for the CPU target of
# this process, since the width of the vectors may change the last bits of a sum. Slow, so it runs only with
# QUANTUMENGINE_JULIAC_BUILD=1 (see test/runtests.jl).
@testitem "juliac --trim build of quantum_engine" tags = [:juliac] setup = [Fixtures] begin
    using QuantumEngine.IO: read_qchk, read_attribute
    root = pkgdir(QuantumEngine)
    juliac = joinpath(root, "juliac")
    # A TestItemRunner worker restricts JULIA_LOAD_PATH; the subprocesses need the default path (including @stdlib).
    env = ("JULIA_LOAD_PATH" => nothing, "JULIA_PROJECT" => nothing, "JULIA_BINDIR" => nothing, "QUANTUM_ENGINE_BASIS_DIR" => nothing, "JULIA_CPU_TARGET" => unsafe_string(Base.JLOptions().cpu_target))
    julia = `$(Base.julia_cmd()) --startup-file=no --project=$juliac`
    dir = mktempdir()

    # JuliaC copies the manifest of the project, where there is one; without it the copy has to resolve, as in a new checkout.
    rm(joinpath(juliac, "Manifest.toml"); force = true)
    # The trim verifier reports its findings as "Error #N: unresolved call ..." lines, so the log must have none.
    build_log = joinpath(dir, "build.log")
    @test success(pipeline(addenv(`$julia $(joinpath(juliac, "build.jl"))`, env...); stdout = build_log, stderr = build_log))
    print(stderr, read(build_log, String))
    @test isempty(filter(l -> occursin("unresolved call", l) || occursin("Error #", l), readlines(build_log)))
    bundle = joinpath(dir, "moved")
    mv(joinpath(juliac, "build"), bundle)
    exe = joinpath(bundle, "bin", "quantum_engine" * (Sys.iswindows() ? ".exe" : ""))
    @test isfile(exe)

    # JuliaC instantiated only its copy of the project; the untrimmed program runs in the project itself. No extension loads in it.
    @test success(addenv(`$julia -e "using Pkg; Pkg.instantiate(); Pkg.precompile(); using QuantumEngine; exit(isnothing(Base.get_extension(QuantumEngine, :QuantumEngineGPUExt)) ? 0 : 1)"`, env...))

    # The exit code (-1 after 10 minutes), standard output, standard error and the files of a run in a new directory that holds `inputs`.
    function result(program::Cmd, threads::Int, inputs, words)
        cwd = mktempdir(dir)
        foreach(((name, text),) -> write(joinpath(cwd, name), text), inputs)
        out, err = joinpath(dir, "out"), joinpath(dir, "err")
        cmd = addenv(Cmd(`$program $words`; dir = cwd), env..., "JULIA_NUM_THREADS" => string(threads))
        p = run(pipeline(ignorestatus(cmd); stdout = out, stderr = err); wait = false)
        ended = timedwait(() -> process_exited(p), 600) === :ok
        ended || kill(p, Base.SIGKILL)
        wait(p)
        return (code = ended ? p.exitcode : -1, out = read(out, String), err = read(err, String), files = Dict(f => read(joinpath(cwd, f)) for f in readdir(cwd)))
    end

    h2(settings) = "basis sto-3g\n$(settings)geometry angstrom\nH 0 0 0\nH 0 0 0.74\nend\n"
    water = Fixtures.oracle_input("examples/h2o_sp.inp") * "\ncheckpoint out.chk\n"
    for threads in (1, 2), (words, code, text) in (
                (["run", "a.inp"], 0, water),
                (["run", "a.inp"], 0, h2("method pbe\ncheckpoint out.chk\n")),
                (["run", "a.inp"], 0, h2("method hf\nrun opt\n")),
                (["run", "a.inp"], 0, h2("method hf\nrun freq\n")),
                (["aimext", "a.inp"], 0, h2("method hf\n")),
                (["md", "a.inp"], 0, h2("method hf\nmax_steps 5\nmd_seed 1\n")),
                (["version"], 0, ""),
                (String[], 1, ""),
                (["a.inp"], 1, "charge 0\n"),
                (["a.inp"], 1, "basis sto-3g\ngeometry\nH 0 0 0\nH 0 0 0\nend\n"),
                (["none.inp"], 1, ""),
                (["a.inp"], 2, h2("method hf\nmax_iterations 1\n")),
                (["a.inp"], 3, h2("method hf\nrun nmr\n")),
            )
        @testset "$(join(words, ' ')), code $code, $threads threads" begin
            inputs = isempty(text) ? () : ("a.inp" => text,)
            trimmed, untrimmed = result(`$exe`, threads, inputs, words), result(`$julia $(joinpath(juliac, "entry.jl"))`, threads, inputs, words)
            @test trimmed.code == untrimmed.code == code
            @test trimmed.err == untrimmed.err
            @test isempty(trimmed.err) == iszero(code)
            @test trimmed.out == untrimmed.out
            @test keys(trimmed.files) == keys(untrimmed.files)
            for f in intersect(keys(trimmed.files), keys(untrimmed.files))
                @test (f, trimmed.files[f] == untrimmed.files[f]) == (f, true)
            end
            occursin("checkpoint", text) && @test haskey(trimmed.files, "out.chk")
        end
    end

    # The program reads the basis files of its bundle: a name that exists nowhere else gives the energy of the file it copies.
    basis = joinpath(bundle, "basis_sets")
    cp(joinpath(basis, "sto-3g.gbs"), joinpath(basis, "bundled.gbs"))
    function energy(name)
        r = result(`$exe`, 1, ("a.inp" => replace(water, "sto-3g" => name),), ["a.inp"])
        @test iszero(r.code)
        return read_attribute(read_qchk(r.files["out.chk"]), "scf", "energy", Float64)
    end
    @test energy("bundled") === energy("sto-3g")
end
