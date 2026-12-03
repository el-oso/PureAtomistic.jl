# PureTaylor's `_INLINE_MAX` at several values: copies of PureTaylor and PureXC with only that
# constant changed are made under a temporary directory, precompiled (wall time recorded), and
# measured in one-thread children, one child per value per round, the order rotating from round to
# round. Each child reports, per configuration (N variables, order K, L coefficients):
#   - ns per operation (and first-call s) over a loop of 256 points of dense series: a*b, a/b, fast_exp, fast_log,
#     fast_sqrt, power_series (a^1.7) and compose;
#   - ns per point of the pbe_c core (ε_c of PW92 plus H, `_pw92_eps`, `_pbe_phi`, `_pbe_H`) with
#     n, ζ and σ dense series in N variables, the operations PureXC's pbe_c performs in its
#     intrinsic variables;
#   - the first-call time (inference and code generation) of the pbe_c core loop;
#   - from the LLVM IR of the core loop: the vector widths, the out-of-line Julia calls, boxing;
# and ns per point of `xc_evaluate!` of polarized pbe_c at orders 2 and 3 on the points of
# libxc_speed.jl, with its first-call time.
#
#   julia --project=PureXC/bench PureXC/bench/proto/inline_max.jl [rounds] [values] [out.txt] [first round]
#   (values: comma-separated, default 21,36,56,84,126)

using Printf, Statistics
using PureTaylor, PureXC, Chairmarks, InteractiveUtils, Random

const ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
const OPS = ("mul", "div", "exp", "log", "sqrt", "pow", "compose")
const CONFIGS = [(5, 2), (6, 2), (7, 2), (3, 3), (4, 3), (5, 3), (6, 3), (7, 3), (3, 4), (4, 4), (5, 4)]
const KERNEL_CONFIGS = [(3, 2), (5, 2), (6, 2), (7, 2), (3, 3), (5, 3), (6, 3), (3, 4), (4, 4)]
const NPTS = 256

# ---------------------------------------------------------------------------------------------
# Child
# ---------------------------------------------------------------------------------------------
child() = child_main()

function dense(::Val{N}, ::Val{K}, v, s, rng) where {N, K}
    x = variable(Val(N), Val(K), Val(1), v, s)
    for i in 2:N
        x += (0.3 * s * (rand(rng) - 0.5)) * variable(Val(N), Val(K), Val(i), 0.0)
    end
    return x
end

opfun(op) = op == "mul" ? ((a, b) -> a * b) :
    op == "div" ? ((a, b) -> a / b) :
    op == "exp" ? ((a, b) -> fast_exp(a)) :
    op == "log" ? ((a, b) -> fast_log(a)) :
    op == "sqrt" ? ((a, b) -> fast_sqrt(a)) :
    op == "pow" ? ((a, b) -> PureTaylor.power_series(a, 1.7, value(a)^1.7)) :
    ((a, b) -> PureTaylor.compose(a, ntuple(i -> 1.0 / i, Val(length(a.c) > 0 ? _order(a) + 1 : 1)), 0.5))
_order(::Taylor{N, K}) where {N, K} = K

function oploop!(out, A, B, g::F) where {F}
    for i in eachindex(out, A, B)
        out[i] = g(A[i], B[i])
    end
    return out
end

@inline function core(f, n, z, g)
    up, um = 1 + value(z), 1 - value(z)
    εζ = f.thresholds.zeta
    ε = PureXC._pw92_eps(f.pw, PureXC._seitz_radius(n), z, up, um, εζ)
    φ = PureXC._pbe_phi(z, up, um, εζ)
    return ε + PureXC._pbe_H(f, n, φ, g, ε)[1]
end

function coreloop!(out, f, n, z, g)
    for i in eachindex(out, n, z, g)
        out[i] = core(f, n[i], z[i], g[i])
    end
    return out
end

function ir_summary(fn, types)
    io = IOBuffer()
    code_llvm(io, fn, types; debuginfo = :none)
    ir = String(take!(io))
    widths = sort(unique(parse(Int, m.captures[1]) for m in eachmatch(r"<(\d+) x double>", ir)))
    calls = unique(m.captures[1] for m in eachmatch(r"call [^@]*@\"?(j_[A-Za-z_0-9#]+|julia_[A-Za-z_0-9#]+)", ir))
    boxed = occursin("jl_box", ir) || occursin("jl_apply_generic", ir)
    return (; lines = count(==('\n'), ir), widths, calls = join(sort(calls), ";"), boxed)
end

function report(tag, args...)
    println("R\t", tag, "\t", join(args, '\t'))
    return flush(stdout)
end

function child_main()
    imax = PureTaylor._INLINE_MAX
    report("inline_max", imax)
    rng = Xoshiro(11)
    for (N, K) in CONFIGS
        A = [dense(Val(N), Val(K), 0.5 + rand(rng), 0.2, rng) for _ in 1:NPTS]
        B = [dense(Val(N), Val(K), 0.5 + rand(rng), 0.2, rng) for _ in 1:NPTS]
        L = length(A[1].c)
        for op in OPS
            g = opfun(op)
            t1 = @elapsed (out = oploop!(similar(A, typeof(g(A[1], B[1]))), A, B, g))
            t = minimum(s.time for s in (@be oploop!(out, A, B, g) seconds = 0.15).samples) / NPTS
            report("op", N, K, L, op, 1.0e9 * t, t1)
        end
    end
    f = pbe_c(Float64)
    for (N, K) in KERNEL_CONFIGS
        n = [dense(Val(N), Val(K), exp10(-2 + 3 * rand(rng)), 0.1, rng) for _ in 1:NPTS]
        z = [dense(Val(N), Val(K), 0.8 * rand(rng) - 0.4, 0.1, rng) for _ in 1:NPTS]
        g = [dense(Val(N), Val(K), PureXC._pbe_t_scale(value(n[i]), 1.0) * exp10(-1 + 2 * rand(rng)), 0.1 * PureXC._pbe_t_scale(value(n[i]), 1.0), rng) for i in 1:NPTS]
        t1 = @elapsed (out = coreloop!(similar(n, typeof(core(f, n[1], z[1], g[1]))), f, n, z, g))
        t = minimum(s.time for s in (@be coreloop!(out, f, n, z, g) seconds = 0.3).samples) / NPTS
        s = ir_summary(coreloop!, typeof.((out, f, n, z, g)))
        report("core", N, K, length(n[1].c), 1.0e9 * t, t1, s.lines, join(s.widths, ','), s.calls, s.boxed)
    end
    # polarized pbe_c through the driver, on the libxc_speed.jl points
    PX = PureXC
    include(joinpath(dirname(@__DIR__), "libxc_speed.jl"))
    include(joinpath(dirname(@__DIR__), "..", "test", "libxc", "grid.jl"))
    return Base.invokelatest() do
        pop = Main.populations(PX, "pbe_c", :polarized).f64
        x = Main.draw(pop, 200_000, Float64, :polarized, 1)
        for k in (2, 3)
            o = PX.xc_outputs(f, Val(k), x...)
            t1 = @elapsed PX.xc_evaluate!(o, f, Val(k), x...)
            t = minimum(s.time for s in (@be PX.xc_evaluate!(o, f, Val(k), x...) evals = 1 samples = 5 seconds = 600).samples) / size(x[1], 2)
            report("pbe_c", k, 1.0e9 * t, t1)
        end
    end
end

# ---------------------------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------------------------
function make_variant(dir, imax)
    for pkg in ("PureTaylor", "PureXC")
        cp(joinpath(ROOT, pkg), joinpath(dir, pkg))
    end
    loops = joinpath(dir, "PureTaylor", "src", "loops.jl")
    src = read(loops, String)
    occursin("const _INLINE_MAX = 21\n", src) || error("_INLINE_MAX line not found")
    write(loops, replace(src, "const _INLINE_MAX = 21\n" => "const _INLINE_MAX = $imax\n") * "\n# variant of the inline_max.jl measurement\n")
    env = joinpath(dir, "PureXC", "bench")
    t = @elapsed run(pipeline(`$(Base.julia_cmd()) -t 1 --project=$env -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'`; stdout = devnull, stderr = devnull))
    tl = @elapsed run(`$(Base.julia_cmd()) -t 1 --project=$env -e 'using PureXC'`)
    return env, t, tl
end

function run_child(env)
    cmd = `$(Base.julia_cmd()) -t 1 --heap-size-hint=6G --project=$env $(joinpath(env, "proto", "inline_max.jl")) --child`
    return [split(l, '\t')[2:end] for l in split(read(cmd, String), '\n') if startswith(l, "R\t")]
end

# The variants are kept in INLINE_MAX_VARIANTS (default: a new temporary directory) with their
# precompile and load times, and the child rows are appended to `outpath.raw`, so that the rounds
# can be run in several invocations (`first_round`, the number of the first round, sets the
# rotation) and summarized from all of them.
function driver(rounds, values, outpath, first_round = 1)
    tmp = get(ENV, "INLINE_MAX_VARIANTS", "")
    isempty(tmp) && (tmp = mktempdir())
    envs = Dict{Int, String}()
    for v in values
        dir = joinpath(tmp, string(v))
        if !isdir(dir)
            mkpath(dir)
            env, t, tl = make_variant(dir, v)
            write(joinpath(dir, "times.txt"), "$t $tl")
            @printf("_INLINE_MAX=%d: precompile %.1f s (PureTaylor + PureXC, one thread), load PureXC %.2f s\n", v, t, tl)
            flush(stdout)
        end
        envs[v] = joinpath(dir, "PureXC", "bench")
    end
    for r in first_round:(first_round + rounds - 1)
        order = circshift(collect(values), r - 1)
        for v in order
            rows = run_child(envs[v])
            open(outpath * ".raw", "a") do io
                foreach(x -> println(io, v, "\t", r, "\t", join(x, '\t')), rows)
            end
        end
        println("round $r done (", join(order, ","), ")")
        flush(stdout)
    end
    pre = Dict(v => Tuple(parse.(Float64, split(read(joinpath(tmp, string(v), "times.txt"), String)))) for v in values)
    rows = Dict{Int, Vector{Vector{SubString{String}}}}(v => [] for v in values)
    nr = Set{Int}()
    for l in eachline(outpath * ".raw")
        x = split(l, '\t')
        v = parse(Int, x[1])
        v in values || continue
        push!(nr, parse(Int, x[2]))
        push!(rows[v], x[3:end])
    end
    return summarize(rows, values, pre, length(nr), outpath)
end

function summarize(rows, values, pre, rounds, outpath)
    med(v, key, col) = median([parse(Float64, r[col]) for r in rows[v] if length(r) >= length(key) && r[1:length(key)] == key])
    mn(v, key, col) = minimum([parse(Float64, r[col]) for r in rows[v] if length(r) >= length(key) && r[1:length(key)] == key])
    first_row(v, key) = first(r for r in rows[v] if length(r) >= length(key) && r[1:length(key)] == key)
    io = IOBuffer()
    println(io, "rounds = $rounds; ns are medians over rounds of each child's minimum; speed-up = time at 21 / time at the value")
    println(io, "\nprecompile (s) / load (s): ", join(["$v: $(round(pre[v][1]; digits = 1)) / $(round(pre[v][2]; digits = 2))" for v in values], ", "))
    println(io, "\n## Operations, ns per op (first call s) [speed-up vs 21]")
    for (N, K) in CONFIGS, op in OPS
        key = ["op", string(N), string(K)]
        L = first_row(values[1], key)[4]
        base = med(values[1], [key; L; op], 6)
        @printf(io, "N=%d K=%d L=%3s %-8s", N, K, L, op)
        for v in values
            m = med(v, [key; L; op], 6)
            @printf(io, " | %d: %8.1f (%5.2f s) [%4.2f]", v, m, med(v, [key; L; op], 7), base / m)
        end
        println(io)
    end
    println(io, "\n## pbe_c core in N variables, ns per point (first call s) [speed-up vs 21] {IR lines, vector widths, out-of-line calls, boxed}")
    for (N, K) in KERNEL_CONFIGS
        key = ["core", string(N), string(K)]
        rr = first_row(values[1], key)
        base = med(values[1], key, 5)
        @printf(io, "N=%d K=%d L=%3s", N, K, rr[4])
        for v in values
            x = first_row(v, key)
            @printf(io, " | %d: %8.1f (%5.2f s) [%4.2f] {%s, %s, %s, %s}", v, med(v, key, 5), med(v, key, 6), base / med(v, key, 5), x[7], x[8], x[9], x[10])
        end
        println(io)
    end
    println(io, "\n## polarized pbe_c xc_evaluate!, ns per point (first call s) [speed-up vs 21]")
    for k in (2, 3)
        key = ["pbe_c", string(k)]
        base = med(values[1], key, 3)
        @printf(io, "k=%d", k)
        for v in values
            @printf(io, " | %d: %7.1f min %7.1f (%5.2f s) [%4.2f]", v, med(v, key, 3), mn(v, key, 3), med(v, key, 4), base / med(v, key, 3))
        end
        println(io)
    end
    s = String(take!(io))
    print(s)
    write(outpath, s)
    return println("wrote ", outpath)
end

if abspath(PROGRAM_FILE) == @__FILE__
    if !isempty(ARGS) && ARGS[1] == "--child"
        child()
    else
        rounds = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 6
        values = length(ARGS) >= 2 ? parse.(Int, split(ARGS[2], ',')) : [21, 36, 56, 84, 126]
        out = length(ARGS) >= 3 ? ARGS[3] : joinpath(@__DIR__, "results", "inline_max.txt")
        first_round = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 1
        mkpath(dirname(out))
        driver(rounds, values, out, first_round)
    end
end
