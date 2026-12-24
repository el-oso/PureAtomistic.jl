# The per-cell decision of `libxc_speed.jl` on macOS (`in_band`, `cell_plan`) and the record
# `summarize` writes from it, on a fake cache and fake rounds; no child is started.
#
#   julia --project=PureXC/bench PureXC/bench/band_tests.jl
ENV["PUREXC_SPEED_ONLY"] = "lda_x"
ENV["PUREXC_RUSTXC_LIB"] = "unused"
ENV["PUREXC_SPEED_ONCE_ABOVE"] = "3"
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
    @test cellsum[chk].references["libxc"].reused == false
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

@testset "a slow cell of a reference is timed once" begin
    @test ONCE_ABOVE == 3.0
    k = "lda_x polarized k=1 Float64"
    round(t) = (r = no_results(); r.results[k] = (t, 0.1, 0.1); (; res = Dict("libxc" => r, "rustxc" => no_results())))
    @test !once_is_enough([], "libxc", k)
    @test !once_is_enough([round(3.0)], "libxc", k)
    @test once_is_enough([round(3.1)], "libxc", k) && !once_is_enough([round(3.1)], "rustxc", k)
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
