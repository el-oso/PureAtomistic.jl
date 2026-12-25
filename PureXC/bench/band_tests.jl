# The per-cell decision of `libxc_speed.jl` on macOS (`in_band`, `cell_plan`) and the record
# `summarize` writes from it, on a fake cache and fake rounds; no child is started.
#
#   julia --project=PureXC/bench PureXC/bench/band_tests.jl
ENV["PUREXC_SPEED_ONLY"] = "lda_x"
ENV["PUREXC_RUSTXC_LIB"] = "unused"
ENV["PUREXC_SPEED_ONCE_ABOVE"] = "3"
ENV["PUREXC_SPEED_ONE_ROUND_ABOVE"] = "60"
ENV["PUREXC_RUSTXC_COMMIT"] = "unused"
using Test
include(joinpath(@__DIR__, "libxc_speed.jl"))

@testset "band decision and record" begin
    entry(t) = Dict{String, Any}(
        "status" => "available", "seconds" => [t, t], "forms" => ["native", "native"],
        "source" => Dict("record" => "fake.json", "purexc_commit" => "0"),
    )
    keys12 = [cell_key(c.functional, c.spin, c.order, c.precision) for c in cells()]
    cache = Dict{String, Any}(
        "cells" => Dict{String, Any}(
            "libxc" => Dict{String, Any}(k => entry(2.1875) for k in keys12),
            "rustxc" => Dict{String, Any}(k => entry(100.0) for k in keys12),
        )
    )

    # Libxc threshold 1.25 × 1.75 = 2.1875: a speed-up exactly at it is outside the band.
    k = keys12[2]
    @test !in_band(cache, k, 1.0)
    @test in_band(cache, k, nextfloat(1.0))
    @test !in_band(cache, k, prevfloat(1.0))
    # rustxc threshold 1.25 × 1.05 = 1.3125, with Libxc far above its own.
    cache["cells"]["libxc"][k] = entry(100.0)
    cache["cells"]["rustxc"][k] = entry(1.3125)
    @test !in_band(cache, k, 1.0)
    @test in_band(cache, k, nextfloat(1.0))
    @test !in_band(cache, k, prevfloat(1.0))
    # A cell the cache lacks, or holds as not available, is not in the band; nor is any cell
    # without a cache.
    @test !in_band(cache, "lda_x polarized k=9 Float64", 10.0)
    cache["cells"]["rustxc"][k] = Dict{String, Any}("status" => "not available", "source" => Dict("record" => "fake.json", "purexc_commit" => "0"))
    @test !in_band(cache, k, 10.0)
    @test !in_band(nothing, k, 10.0)
    cache["cells"]["libxc"][k] = entry(2.1875)
    cache["cells"]["rustxc"][k] = entry(100.0)

    # A check cell is timed by both references in every round, in the band or not; off macOS
    # (`band = false`) a cell outside the plan is timed by no reference.
    chk = cell_key("lda_x", :restricted, 0, "Float64")
    plan = Dict("libxc" => Set([chk]), "rustxc" => Set([chk]))
    refs = ["libxc", "rustxc"]
    @test cell_plan(cache, plan, chk, 0.5, refs; band = true) == ("plan", refs)
    @test cell_plan(cache, plan, chk, 2.0, refs; band = true) == ("back to back", refs)
    @test cell_plan(cache, plan, k, 2.0, refs; band = false) == ("plan", String[])
    @test cell_plan(cache, plan, k, 2.0, refs; band = true) == ("back to back", refs)

    # Two fake rounds: cell `k` takes PureXC 2.0 s (in the band) in round 1 and 0.5 s in round 2;
    # every other cell takes 0.5 s. A reference that times a cell takes 1.5 s.
    rounds = map(1:2) do i
        arms = Dict(
            a => (;
                results = Dict{String, NTuple{3, Float64}}(), forms = Dict{String, String}(), samples = Dict{String, Int}(),
                pops = Dict{String, Vector{Int}}(), pkgs = Dict{String, String}(), modes = Dict{String, String}(),
                digests = Dict("lda_x restricted" => ("r64", "r32"), "lda_x polarized" => ("p64", "p32")),
            ) for a in ("purexc", "libxc", "rustxc")
        )
        for key in keys12
            tp = key == k && i == 1 ? 2.0 : 0.5
            arms["purexc"].results[key] = (tp, 0.0, 0.0)
            arms["purexc"].samples[key] = 1
            mode, timed = cell_plan(cache, plan, key, tp, refs; band = true)
            arms["purexc"].modes[key] = mode
            for a in timed
                arms[a].results[key] = (1.5, 0.0, 0.0)
                arms[a].samples[key] = 1
                arms[a].forms[key] = "native"
            end
        end
        (; round = i, purexc = arms["purexc"], libxc = arms["libxc"], rustxc = arms["rustxc"])
    end
    cellsum = Dict(cell_key(c.functional, c.spin, c.order, c.precision) => c for c in summarize(rounds, cache, plan, Set{String}()))
    c = cellsum[k]
    @test c.modes == ["back to back", "plan"]
    @test c.references["libxc"].back_to_back == [true, false]
    @test c.references["libxc"].speedups ≈ [1.5 / 2.0, 2.1875 / 0.5]
    @test c.references["rustxc"].speedups ≈ [1.5 / 2.0, 100.0 / 0.5]
    @test c.references["libxc"].forms == ["native", "cached"]
    other = cellsum[keys12[end]]
    @test other.modes == ["plan", "plan"]
    @test other.references["libxc"].back_to_back == [false, false]
    @test other.references["libxc"].speedups ≈ [2.1875 / 0.5, 2.1875 / 0.5]
    @test cellsum[chk].references["libxc"].reused == false && cellsum[chk].references["libxc"].points_digest == "r64"
    @test cellsum[chk].references["libxc"].speedups ≈ [1.5 / 0.5, 1.5 / 0.5]

    # Each cell says its points and how many rounds of each arm its times come from: one round of a reference in the cache is one.
    cache["cells"]["rustxc"][keys12[end]] = merge(entry(100.0), Dict{String, Any}("seconds" => [100.0], "forms" => ["native"]))
    other = last(summarize(rounds, cache, plan, Set{String}(); points = 1000))
    @test other.points == 1000 && other.rounds == Dict("purexc" => 2, "libxc" => 2, "rustxc" => 1)
    @test other.references["rustxc"].speedups ≈ [100.0 / 0.5, 100.0 / 0.5]
end

@testset "a reference's Float64 time serves the Float32 cell" begin
    @test shares_reference([100, 50, 50]) && shares_reference([100, 50, 45])
    @test !shares_reference([100, 50, 44])
    cs = Dict(cell_key(c.functional, c.spin, c.order, c.precision) => c for c in cells())
    k64, k32 = "lda_x polarized k=1 Float64", "lda_x polarized k=1 Float32"
    function results(pop)
        r = no_results()
        r.pops["lda_x polarized"] = pop
        r.results[k64], r.forms[k64], r.samples[k64] = (1.5, 0.1, 0.2), "native", [1.4, 1.5]
        return r
    end
    r = results([100, 50, 49])
    @test share_float64!(r, cs[k32])
    @test r.results[k32] == (1.5, 0.1, 0.2) && r.forms[k32] == "native" && r.samples[k32] == [1.4, 1.5]
    @test r.shared == Dict(k32 => k64)
    # A Float64 cell, a cell whose Float64 time the round lacks, and one with another population are timed.
    @test !share_float64!(r, cs[k64])
    @test !share_float64!(r, cs["lda_x polarized k=2 Float32"])
    r = results([100, 50, 10])
    @test !share_float64!(r, cs[k32]) && !haskey(r.results, k32) && isempty(r.shared)
end

@testset "the samples of a cell" begin
    # The first call is not among the samples, whose median is the time of the cell.
    calls = Float64[]
    run() = (t = time(); sleep(isempty(calls) ? 0.05 : 0.002); push!(calls, time() - t); nothing)
    t, cal0, cal1, samples = time_cell(run)
    @test length(calls) > length(samples) >= 1 && t == median(samples)
    @test maximum(samples) < 0.05 && cal0 > 0 && cal1 > 0
    # With outputs, which are zeroed first, a call above LONG_CALL is itself the one sample; a shorter one is not.
    empty!(calls)
    o = (; zk = ones(3))
    slow() = (push!(calls, sum(o.zk)); sleep(LONG_CALL + 0.05); nothing)
    t, cal0, cal1, samples = time_cell(slow, o)
    @test calls == [0.0] && samples == [t] && t > LONG_CALL && cal0 > 0 && cal1 > 0
    empty!(calls)
    t, _, _, samples = time_cell(run, o)
    @test length(calls) > length(samples) >= 1 && t == median(samples) && maximum(samples) < 0.05
end

@testset "a slow cell of a reference is timed once" begin
    @test ONCE_ABOVE == 3.0
    long = Dict("a" => [10.0, 5.0], "b" => [6.0])
    @test isone(rounds_to_keep(3, true, long)) && rounds_to_keep(3, false, long) == 3
    @test rounds_to_keep(3, true, Dict("a" => fill(1.9, 10))) == 3
    @test isone(rounds_to_keep(3, true, Dict("a" => [0.1], "b" => [3.1]))) && rounds_to_keep(3, true, Dict("a" => [3.0])) == 3
    k = "lda_x polarized k=1 Float64"
    round(t) = (r = no_results(); r.results[k] = (t, 0.1, 0.1); (; res = Dict("libxc" => r, "rustxc" => no_results())))
    @test !once_is_enough([], "libxc", k)
    @test !once_is_enough([round(3.0)], "libxc", k)
    @test once_is_enough([round(3.1)], "libxc", k) && !once_is_enough([round(3.1)], "rustxc", k)
end

@testset "the CPU of a cell and its siblings" begin
    r = no_results()
    @test !child_line!(r, "CPU\tlda_x\t2\t3\t0.25") && !child_line!(r, "CPU\tpbe_x\t2\t2\t")
    @test r.cpus["lda_x"] == (; before = 2, after = 3, siblings_busy = 0.25) && isnothing(r.cpus["pbe_x"].siblings_busy)
    @test cpu_list("2,10\n") == [2, 10] && cpu_list("0-1") == [0, 1]
    @test cpu_ticks("cpu  9 9 9 9 9 9 9 9 0 0\ncpu1 1 2 3 4 5 6 7 8 0 0\ncpu10 1 0 1 10 0 0 0 0 0 0\n", 1) == (27, 36)
end

@testset "a functional past its time limit" begin
    r = no_results()
    r.results["lda_x polarized k=1 Float64"] = (12.5, 0.1, 0.1)
    res = Dict{String, Any}("purexc" => r)
    @test !in_time(res)
    DEADLINE[] = time() - 1
    err = try
        in_time(res)
    catch e
        e
    end
    DEADLINE[] = Inf
    @test err isa TooSlow
    @test occursin("too slow, one round", sprint(showerror, err)) && occursin("purexc\tlda_x polarized k=1 Float64\t12.5", sprint(showerror, err))
end

@testset "the cache keeps the mark of a shared time and takes records without it" begin
    ref(mark) = merge(
        Dict{String, Any}("status" => "available", "seconds" => [2.0], "forms" => ["native"], "samples" => [[2.0]], "cache_update" => true),
        mark,
    )
    k64, k32 = "lda_x polarized k=1 Float64", "lda_x polarized k=1 Float32"
    cell(prec, mark) = Dict("functional" => "lda_x", "spin" => "polarized", "order" => 1, "precision" => prec, "references" => Dict("libxc" => ref(mark)))
    record(mark) = Dict(
        "complete" => true, "rounds" => [Dict("calibration_s" => Dict("libxc" => Dict(k64 => [0.1, 0.1], k32 => [0.1, 0.1])))], "rounds_requested" => 1,
        "hardware" => "band tests", "points" => 1, "seed" => 1, "population" => "grid", "libxc_version" => "0", "libxc_build" => "0",
        "rustxc_commit" => "0", "purexc_commit" => "0", "cells" => [cell("Float64", Dict()), cell("Float32", mark)],
    )
    path = reference_cache_path("band tests")
    isfile(path) && error(path, " exists")
    try
        mktempdir() do dir
            rec = joinpath(dir, "r.json")
            for (mark, want) in ((Dict("shared_with" => k64), k64), (Dict("shared_with" => nothing), nothing), (Dict{String, Any}(), nothing))
                write(rec, JSON.json(record(mark)))
                redirect_stdout(() -> update_reference_cache(rec), devnull)
                c = JSON.parsefile(path)["cells"]["libxc"]
                @test c[k32]["seconds"] == [2.0] && get(c[k32], "shared_with", nothing) == want && !haskey(c[k64], "shared_with")
            end
        end
    finally
        rm(path; force = true)
    end
end

@testset "a stored time is refused on other points" begin
    pop = [((0.1, 0.2), (0.3, 0.0, 0.1)), ((0.4, 0.2), (0.3, 0.0, 0.2))]
    @test points_digest(pop, 1) == points_digest(copy(pop), 1) && length(points_digest(pop, 1)) == 16
    @test allunique([points_digest(pop, 1), points_digest(pop, 2), points_digest(reverse(pop), 1), points_digest(pop[1:1], 1)])
    entry(more...) = Dict{String, Any}("status" => "available", "seconds" => [1.0], "source" => Dict("record" => "r", "purexc_commit" => "0"), more...)
    cs = Dict(cell_key(c.functional, c.spin, c.order, c.precision) => c for c in cells())
    k64, k32 = "lda_x polarized k=1 Float64", "lda_x polarized k=1 Float32"
    now = no_results()
    now.digests["lda_x polarized"] = ("a", "b")
    check(key, c, e) = check_cached_points(Dict("cells" => Dict("libxc" => Dict(key => e))), "libxc", c, now)
    @test isnothing(check(k64, cs[k64], entry("points_digest" => "a"))) && isnothing(check(k32, cs[k32], entry("points_digest" => "b")))
    @test_throws "time the reference again" check(k64, cs[k64], entry("points_digest" => "b"))
    # A shared time has the points of the Float64 cell.
    @test isnothing(check(k32, cs[k32], entry("points_digest" => "a", "shared_with" => k64)))
    @test_throws "time the reference again" check(k32, cs[k32], entry("points_digest" => "b", "shared_with" => k64))
    # Without a digest: a hand-written functional is taken, a generated one if its thresholds are those of the stored commit.
    @test isnothing(check(k64, cs[k64], entry()))
    function at(name, commit)
        now.digests[name * " polarized"] = ("a", "b")
        c = (; functional = name, spin = "polarized", order = 1, precision = "Float64")
        return check(name * " polarized k=1 Float64", c, entry("source" => Dict("record" => "r", "purexc_commit" => commit)))
    end
    @test isnothing(at("lm_c", git(@__DIR__, "rev-parse", "HEAD")))
    @test_throws "other density thresholds: lm_c 1e-12; time the reference again" at("lm_c", "0ca85c2dc~1")
    # A sum has the thresholds of its terms.
    @test_throws "gg99_x 5e-7" at("kgg99_x", "0ca85c2dc~1")
    @test isnothing(at("absp1_k", "0ca85c2dc~1"))
    @test_throws "is not in this repository" at("lm_c", "0000000000")
end

@testset "reap_children leaves no process" begin
    procs = Dict(i => open(`sleep 60`, "r+") for i in 1:2)
    @test all(process_running, values(procs))
    reap_children(procs)
    @test !any(process_running, values(procs))
end

@testset "reap_children forces a child that ignores the stop request" begin
    p = open(`sh -c 'trap "" TERM; exec sleep 60'`, "r+")
    sleep(0.2)
    t = @elapsed reap_children((p,); grace = 0.5)
    @test !process_running(p)
    @test t < 5
end
