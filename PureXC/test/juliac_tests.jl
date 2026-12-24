# Builds `xc_eval` with juliac --trim=safe (Julia 1.13); it evaluates `pbe()`, `b3lyp()`,
# `dsd_pbep86()` and `scan()` with `xc_evaluate!` at order 2 and the VV10 and vdW-DF1 terms with `nlc_evaluate!` at order 1, restricted and polarized, and its output file must
# equal that of the untrimmed `juliac/entry.jl` bit for bit. Slow, so it runs only with
# PUREXC_JULIAC_BUILD=1 (see test/runtests.jl).
@testitem "juliac --trim build of xc_eval" tags = [:juliac] begin
    using PureXC
    root = pkgdir(PureXC)
    exe = joinpath(root, "juliac", "build", "bin", "xc_eval" * (Sys.iswindows() ? ".exe" : ""))
    # A TestItemRunner worker restricts JULIA_LOAD_PATH; the juliac subprocess needs the default
    # path (including @stdlib).
    # The executable and the reference are compiled for the CPU target of this process, since the width of the vectors may change
    # the last bits of a sum.
    env = ("JULIA_LOAD_PATH" => nothing, "JULIA_PROJECT" => nothing, "JULIA_CPU_TARGET" => unsafe_string(Base.JLOptions().cpu_target))
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$root $(joinpath(root, "juliac", "build.jl"))`
    dir = mktempdir()
    # The trim verifier reports its findings as "Error #N: unresolved call ..." lines but still
    # writes the executable, so the build log is the only place a finding shows. It must have none.
    build_log = joinpath(dir, "build.log")
    @test withenv(() -> success(pipeline(cmd; stdout = build_log, stderr = build_log)), env...)
    print(stderr, read(build_log, String))
    @test isempty(filter(l -> occursin("unresolved call", l) || occursin("Error #", l), readlines(build_log)))
    @test isfile(exe)
    @test !isfile(joinpath(root, "LocalPreferences.toml"))

    ref, out = joinpath(dir, "ref.bin"), joinpath(dir, "bin.bin")
    entry = joinpath(root, "juliac", "entry.jl")
    # The reference runs with the executable's bounds-check setting: the vectorized pair sums of the VV10
    # term associate differently under `--check-bounds=yes`, which the nightly full-suite job passes to its workers.
    @test withenv(() -> success(`$(Base.julia_cmd()) --startup-file=no --check-bounds=auto --project=$root $entry $ref`), env...)
    errf, outf = joinpath(dir, "stderr.txt"), joinpath(dir, "stdout.txt")
    # 64 points: 6 restricted fields of one row and 21 polarized rows, in Float64, for each of `pbe()`,
    # `b3lyp()` and `dsd_pbep86()`, then 10 restricted fields of one row and 36 polarized rows for `scan()`, then 3 restricted fields of one row and 6 polarized rows for each of the VV10 and vdW-DF1 terms.
    @test filesize(ref) == (3 * 64 * (6 + 21) + 64 * (10 + 36) + 2 * 64 * (3 + 6)) * 8
    # The binary writes the same file with nothing on stdout or stderr, under the default load path
    # and under one whose load path and active project name StrictMode (the test environment),
    # which makes a StrictMode built with its banner on print it.
    testenv = joinpath(root, "test")
    strictmode_env = ("JULIA_LOAD_PATH" => string("@:", testenv, ":@stdlib"), "JULIA_PROJECT" => testenv)
    for e in (env, strictmode_env)
        rm(out; force = true)
        @test withenv(() -> success(pipeline(`$exe $out`; stdout = outf, stderr = errf)), e...)
        @test isempty(read(outf, String))
        @test isempty(read(errf, String))
        @test read(out) == read(ref)
    end
    # A wrong argument count exits 1 with the usage line.
    p = run(pipeline(ignorestatus(addenv(`$exe`, env...)); stderr = errf))
    @test p.exitcode == 1
    @test startswith(read(errf, String), "usage: xc_eval")
end
