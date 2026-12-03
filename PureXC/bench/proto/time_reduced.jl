# Interleaved timing of polarized pbe_c, stock (five-variable series) against the reduced
# variables of reduced_pbe_c.jl, with Libxc's gga_c_pbe as the reference, on the points of
# libxc_speed.jl (same population, draw and seed as its pbe_c polarized cells), orders 0 to 2,
# Float64 and Float32 (Libxc timed in Float64 on the same points). Each arm runs in its own
# one-thread child; the arm order rotates from round to round. Prints per-round seconds and the
# min and median speed-ups, and writes them as JSON.
#
#   julia --project=PureXC/bench PureXC/bench/proto/time_reduced.jl [rounds] [points] [out.json]
include(joinpath(@__DIR__, "..", "libxc_speed.jl"))

const ARMS = ("stock", "reduced", "libxc")
const CELLS = [(k, p) for p in ("Float64", "Float32") for k in ORDERS]

function proto_child(arm, npoints)
    PX = Base.require(Main, :PureXC)
    include(joinpath(@__DIR__, "..", "..", "test", "libxc", "grid.jl"))
    arm == "reduced" && (include(joinpath(@__DIR__, "reduced_pbe_c.jl")); Core.eval(Main, :(install!())))
    LX = arm == "libxc" ? Base.require(Main, :Libxc) : nothing
    return Base.invokelatest(proto_cells, PX, LX, arm, npoints)
end

function proto_cells(PX, LX, arm, npoints)
    Threads.nthreads() == 1 || error("expected one thread")
    fi, si = findfirst(==("pbe_c"), FUNCTIONALS), 2
    pops = populations(PX, "pbe_c", :polarized)
    for (k, prec) in CELLS
        pop = prec == "Float64" ? pops.f64 : pops.f32
        seed = SEED + 100 * fi + 10 * si + (prec == "Float32")
        if arm == "libxc"
            x = draw(pop, npoints, Float64, :polarized, seed)
            g = LX.Functional(:gga_c_pbe; n_spin = 2)
            o = libxc_outputs(:polarized, true, k, npoints)
            r = time_cell(() -> LX.evaluate!(g; rho = x[1], sigma = x[2], o...))
        else
            T = prec == "Float64" ? Float64 : Float32
            x = draw(pop, npoints, T, :polarized, seed)
            f = PX.pbe_c(T)
            out = PX.xc_outputs(f, Val(k), x...)
            r = time_cell(() -> PX.xc_evaluate!(out, f, Val(k), x...))
        end
        println("RESULT\t$k $prec\t", join(r, '\t'))
        flush(stdout)
    end
    return
end

function proto_run(arm, npoints)
    cmd = setenv(`$(Base.julia_cmd()) -t 1 --heap-size-hint=6G --project=$(dirname(@__DIR__)) $(@__FILE__) --proto-child $arm $npoints`, merge(ENV, Dict("OMP_NUM_THREADS" => "1")))
    res = Dict{String, Float64}()
    for line in split(read(cmd, String), '\n')
        f = split(line, '\t')
        f[1] == "RESULT" && (res[f[2]] = parse(Float64, f[3]))
    end
    return res
end

function proto_driver(rounds, npoints, outpath)
    t = Dict(a => Dict(c => Float64[] for c in ("$k $p" for (k, p) in CELLS)) for a in ARMS)
    for r in 1:rounds
        order = circshift(collect(ARMS), r - 1)
        for a in order
            for (c, s) in proto_run(a, npoints)
                push!(t[a][c], s)
            end
        end
        println("round $r done (", join(order, ","), ")"); flush(stdout)
    end
    rows = []
    @printf("%-12s %9s %9s %9s | %-21s | %-21s | %-21s\n", "cell", "stock ns", "reduc ns", "libxc ns", "stock/reduced min med", "libxc/stock min med", "libxc/reduced min med")
    for (k, p) in CELLS
        c = "$k $p"
        s, rd, l = t["stock"][c], t["reduced"][c], t["libxc"][c]
        a1 = s ./ rd; a2 = l ./ s; a3 = l ./ rd
        @printf("%-12s %9.1f %9.1f %9.1f | %9.3f %9.3f   | %9.3f %9.3f   | %9.3f %9.3f\n", c, 1.0e9 * median(s) / npoints, 1.0e9 * median(rd) / npoints, 1.0e9 * median(l) / npoints, minimum(a1), median(a1), minimum(a2), median(a2), minimum(a3), median(a3))
        push!(rows, (; cell = c, stock_s = s, reduced_s = rd, libxc_s = l))
    end
    open(io -> JSON.json(io, (; points = npoints, rounds, commit = readchomp(`git -C $(@__DIR__) rev-parse --short=12 HEAD`), cells = rows); pretty = true), outpath, "w")
    return println("wrote ", outpath)
end

if abspath(PROGRAM_FILE) == @__FILE__
    if !isempty(ARGS) && ARGS[1] == "--proto-child"
        proto_child(ARGS[2], parse(Int, ARGS[3]))
    else
        rounds = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 7
        npoints = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 1_000_000
        out = length(ARGS) >= 3 ? ARGS[3] : joinpath(@__DIR__, "results", "time_reduced.json")
        mkpath(dirname(out))
        proto_driver(rounds, npoints, out)
    end
end
