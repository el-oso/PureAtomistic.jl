# The StrictMode policy: the end of each module's source declares `(:typestable, :noboxing)` for
# every function and `:noalloc` for the functions whose name ends in `!`, with no exemption, and
# `@strict_policy` checks the concrete signatures at precompile time. This item proves the policy
# for every specialization a fixed workload compiles. The workload runs in a fresh process, so the
# specializations judged are the package's own and none of a test fixture's.
@testitem "StrictMode policy holds in every module" tags = [:checks] begin
    script = joinpath(pkgdir(PureMLIP), "test", "strict", "check.jl")
    # Two threads, so that the workload's two-chunk ThreadedChunks starts its worker.
    cmd = `$(Base.julia_cmd()) --startup-file=no -t 2,0 --project=$(Base.active_project()) $script`
    out = withenv(() -> read(cmd, String), "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
    failures = filter(startswith("FAIL "), split(out, '\n'))
    isempty(failures) || foreach(println, failures)
    @test isempty(failures)
    @test occursin(r"^UNJUDGED 0$"m, out)
    declared = Dict(m[1] => m[2] for m in eachmatch(r"^POLICY (\w+) (\S+)$"m, out))
    checked = Dict(m[1] => parse.(Int, (m[2], m[3], m[4])) for m in eachmatch(r"^CHECKED (\w+) (\d+) (\d+) (\d+)$"m, out))
    for name in ("PureMLIP", "Checkpoint", "Equivariant", "Tensors", "Model")
        @test declared[name] == "typestable,noboxing"
        # Each module's sweeps judged something under every guarantee that applies to it.
        @test all(>(0), checked[name][1:2])
        # The top module and Checkpoint compile no function whose name ends in `!`.
        @test checked[name][3] > 0 || name in ("PureMLIP", "Checkpoint")
    end
end

# Each module ends with the two policy lines, and no source file exempts anything.
@testitem "every module declares the policy and exempts nothing" tags = [:checks] begin
    src = joinpath(pkgdir(PureMLIP), "src")
    modules = ["PureMLIP.jl", "checkpoint/Checkpoint.jl", "equivariant/Equivariant.jl", "tensors/Tensors.jl", "model/Model.jl"]
    for file in modules
        lines = filter(!isempty, strip.(readlines(joinpath(src, file))))
        @test lines[(end - 2):end] == ["@strict_policy (:typestable, :noboxing)", "@strict_policy :noalloc only = r\"!\$\"", "end"]
    end
    for (root, _, files) in walkdir(src), f in files
        endswith(f, ".jl") || continue
        @test !occursin("@strict_exempt", read(joinpath(root, f), String))
    end
end
