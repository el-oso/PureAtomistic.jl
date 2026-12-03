# Interleaved timing of PureXC's `xc_evaluate!` against Libxc (`Libxc.evaluate!`) and, where
# PUREXC_RUSTXC_LIB names its shared library, against rustxc through Libxc's public C functions.
#
#   julia --project=PureXC/bench PureXC/bench/libxc_speed.jl
#
# Runs on macOS and Linux. Each arm runs in its own child process with one thread (`-t 1`,
# `OMP_NUM_THREADS=1`); a round runs one child of each arm, and the arm order rotates from kept
# round to kept round (a discarded round is run again in its own order) so that a steady drift of
# the machine does not favor one arm. A child builds the inputs, warms up each cell, then reports
# the median of three one-evaluation Chairmarks samples per cell. The speed-up of a round against a
# reference is the reference's time over the PureXC time, so a value above 1 means PureXC is faster.
#
# A cell is a functional (`lda_x`, `lda_c_pw`, `lda_c_pw_mod`, `lda_c_vwn`, `lda_c_vwn_rpa`,
# `pbe_x`, `pbe_c`, `pbe()`, `b88_x`, `lyp_c` and `b3lyp()`), a spin case, a derivative order
# k ∈ {0, 1, 2} (every arm computes every order 0 to k into preallocated outputs) and a precision of
# the PureXC arm. The PureXC arm includes its input validation. A reference evaluates a composite
# (`pbe()`, `b3lyp()`) in each of the forms it has, and its time is that of the faster form: as its
# component functionals with PureXC's Float64 weights, including the weighted sum into one set of
# outputs (`COMPONENTS`), and as one functional of its own where the reference has one (`b3lyp` as
# `hyb_gga_xc_b3lyp`, whose outputs are the semilocal part, as PureXC's). rustxc exports no call
# that returns orders 0 to 2 together, so its arm at k = 2 calls `xc_*_exc_vxc` and then
# `xc_*_fxc`.
#
# The inputs are POINTS points drawn with replacement (fixed seed) from the "above" population of
# the oracle grid (`PureXC/test/libxc/grid.jl`) of the functional and spin case. The Float64 cells
# draw from the points above the Float64 thresholds. The Float32 cells draw from the points that,
# rounded to Float32, are also above the Float32 thresholds and accepted by the Float32
# functional at order 2 (the Float32 ε_ζ is eps(Float32), and rounding a subnormal Float32 σ can
# push σαβ past its bound); the references are timed on the same points in Float64, and those times
# are the references of the Float32 speed-ups.
#
# Gate: in every cell, Float64 and Float32, the minimum speed-up over the kept rounds is at least
# LIBXC_TARGET against Libxc and at least RUSTXC_TARGET against rustxc; the bench marks a cell below
# either FAIL.
#
# A round is discarded, and run again, when swap usage grew while it ran, or when a fixed scalar
# calibration loop (independent of the libraries) shows the children ran at different speeds:
# the calibration medians of two children differ by more than CAL_PAIR_TOLERANCE, or one child's
# calibration varies by more than CAL_WITHIN_TOLERANCE. On Linux a round starts only when the
# 1-minute load average is at most PUREXC_SPEED_MAX_LOAD.
#
#   PUREXC_SPEED_OUT     JSON output path (default: a new file under the system temp directory,
#                        whose path is printed; pass PureXC/bench/results/... to keep a record)
#   PUREXC_SPEED_ROUNDS  kept rounds (default 7)
#   PUREXC_SPEED_POINTS  points per cell (default 1000000)
#   PUREXC_SPEED_ONLY    comma-separated functional names to run (default: all eleven)
#   PUREXC_SPEED_CAL_TOLERANCE  "<within>,<pair>" fractions (default "0.03,0.01")
#   PUREXC_RUSTXC_LIB    path of rustxc's shared library; without it the bench has no rustxc arm
#   PUREXC_RUSTXC_COMMIT the rustxc commit the library was built from, recorded in the JSON;
#                        required with PUREXC_RUSTXC_LIB
#   PUREXC_SPEED_MAX_LOAD  Linux: the largest 1-minute load average at which a round starts
#                        (default 4)
#   PUREXC_SPEED_COMMIT  the commit label of the record, for a copy of the tree without git
#   PUREXC_SPEED_POPULATION  "grid" (default: the oracle grid above) or "rule4": polarized pbe_x,
#                        pbe_c and pbe only, at fully polarized points (all of the density in one
#                        channel, alternating), where rule 4 of pbe_c replaces the factor of the
#                        empty channel: `RULE4_POINTS` points with log-uniform total densities in
#                        [1e4, 1e8] (Float64 cells) or [1e-4, 10] (Float32 cells) and
#                        σ_αα = σ_αβ = σ_ββ at a log-uniform t² in [0.5, 16], where pbe_c may take the
#                        split form of H (y ≤ 1, X > 1), which from order 3 the array layer
#                        evaluates again after its default pass.
using Chairmarks, JSON, Libdl, Pkg, Printf, Random, Statistics

const SAMPLES = 3
const WARMUP_EVALS = 2
const MAX_DISCARDS = 20
const CAL_REPEATS = 30
const SEED = 20261121
const LIBXC_TARGET = 2.0
const RUSTXC_TARGET = 1.05
const CAL_WITHIN_TOLERANCE, CAL_PAIR_TOLERANCE =
    parse.(Float64, split(get(ENV, "PUREXC_SPEED_CAL_TOLERANCE", "0.03,0.01"), ','))
const MAX_LOAD = parse(Float64, get(ENV, "PUREXC_SPEED_MAX_LOAD", "4"))
const RUSTXC_LIB = get(ENV, "PUREXC_RUSTXC_LIB", "")
const RUSTXC_COMMIT = get(ENV, "PUREXC_RUSTXC_COMMIT", "")
const ARMS = isempty(RUSTXC_LIB) ? ("purexc", "libxc") : ("purexc", "libxc", "rustxc")
const REFERENCES = Base.tail(ARMS)
const FUNCTIONALS = (
    "lda_x", "lda_c_pw", "lda_c_pw_mod", "lda_c_vwn", "lda_c_vwn_rpa", "pbe_x", "pbe_c", "pbe",
    "b88_x", "lyp_c", "b3lyp",
)
# The functionals of the references that a cell is timed with, in Libxc's names: one functional of
# the reference's own, where it has one.
const NATIVE_IDS = Dict(
    "lda_x" => :lda_x, "lda_c_pw" => :lda_c_pw, "lda_c_pw_mod" => :lda_c_pw_mod,
    "lda_c_vwn" => :lda_c_vwn, "lda_c_vwn_rpa" => :lda_c_vwn_rpa,
    "pbe_x" => :gga_x_pbe, "pbe_c" => :gga_c_pbe, "b88_x" => :gga_x_b88, "lyp_c" => :gga_c_lyp,
    "b3lyp" => :hyb_gga_xc_b3lyp,
)
# The components of a composite, in the order of the terms of PureXC's XC.
const COMPONENTS = Dict(
    "pbe" => (:gga_x_pbe, :gga_c_pbe),
    "b3lyp" => (:lda_x, :gga_x_b88, :lda_c_vwn_rpa, :gga_c_lyp),
)
const SPINS = (:restricted, :polarized)
const POPULATION = get(ENV, "PUREXC_SPEED_POPULATION", "grid")
POPULATION in ("grid", "rule4") || error("PUREXC_SPEED_POPULATION must be grid or rule4, got ", POPULATION)
const RULE4_POINTS = 10_000
spins() = POPULATION == "rule4" ? (:polarized,) : SPINS
const ORDERS = (0, 1, 2)

# On Linux, the swap of the bench's own control group (the driver and its children) where the
# kernel reports it, and of the whole host otherwise: other jobs on a shared host swap out idle
# pages of their own, which does not slow the bench.
function swap_used_mb()
    Sys.isapple() && return parse(Float64, match(r"used = ([0-9.]+)M", read(`sysctl -n vm.swapusage`, String))[1])
    m = match(r"^0::(.*)$"m, read("/proc/self/cgroup", String))
    file = m === nothing ? "" : joinpath("/sys/fs/cgroup" * m[1], "memory.swap.current")
    isfile(file) && return parse(Float64, readchomp(file)) / 2^20
    kb(key) = parse(Float64, match(Regex("^" * key * ":\\s+([0-9]+) kB", "m"), read("/proc/meminfo", String))[1])
    return (kb("SwapTotal") - kb("SwapFree")) / 1024
end

load1() = Sys.islinux() ? parse(Float64, split(read("/proc/loadavg", String))[1]) : NaN

function hardware()
    Sys.isapple() && return strip(read(`sysctl -n machdep.cpu.brand_string`, String))
    m = match(r"^model name\s*:\s*(.*)$"m, read("/proc/cpuinfo", String))
    return m === nothing ? string(Sys.CPU_NAME) : strip(m[1])
end

selected_functionals() = Tuple(split(get(ENV, "PUREXC_SPEED_ONLY", join(FUNCTIONALS, ",")), ','))

# ---------------------------------------------------------------------------------------------
# Child: measures every cell of one arm and prints `RESULT <cell> <seconds> <cal0> <cal1>` lines.
# ---------------------------------------------------------------------------------------------

# Time of a fixed scalar loop (minimum over repeats). It touches neither library, so it moves
# only with the speed of the core the process is on.
function calibrate()
    best = Inf
    for _ in 1:CAL_REPEATS
        t = time_ns()
        x = 1.0
        for i in 1:1_000_000
            x = muladd(x, 0.9999999, 1.0e-9 * i)
        end
        best = min(best, (time_ns() - t) / 1.0e9 + 0 * x)
    end
    return best
end

constructor(PX, name) = getfield(PX, Symbol(name))

# The two populations of a functional and spin case: points above the Float64 thresholds, and the
# subset of those that stay above, and accepted, in Float32.
function populations(PX, name, spin)
    POPULATION == "rule4" && return rule4_populations(PX, name)
    f64, f32 = constructor(PX, name)(Float64), constructor(PX, name)(Float32)
    pts = Main.grid_points(PX.family(f64), spin)
    above = filter(p -> Main.is_above(p, Main.thresholds_of(f64)), pts)
    to32(p) = map(x -> x isa Tuple ? Float32.(x) : Float32(x), p)
    function ok32(p)
        q = to32(p)
        Main.is_above(q, Main.thresholds_of(f32)) || return false
        try
            PX.xc_derivatives(f32, Val(2), q...)
        catch err
            err isa ArgumentError || rethrow()
            return false
        end
        return true
    end
    return (; f64 = above, f32 = filter(ok32, above), grid = length(pts))
end

# The "rule4" populations (see PUREXC_SPEED_POPULATION): the Float64 points and, separately drawn,
# the Float32 points, each accepted by the functional of its type at order 2.
function rule4_populations(PX, name)
    name in ("pbe_x", "pbe_c", "pbe") || error("the rule4 population is defined for pbe_x, pbe_c and pbe, not ", name)
    function draw_points(::Type{T}, lo, hi) where {T}
        rng = Xoshiro(SEED)
        f = constructor(PX, name)(T)
        pts = Tuple{NTuple{2, Float64}, NTuple{3, Float64}}[]
        for j in 1:RULE4_POINTS
            n = exp10(lo + (hi - lo) * rand(rng))
            t2 = exp10(1.5 * rand(rng) - 0.3)
            ρ = isodd(j) ? (n, 0.0) : (0.0, n)
            s = t2 * PX._pbe_t_scale(n, cbrt(0.5)) / 4
            q = (T.(ρ), (T(s), T(s), T(s)))
            try
                PX.xc_derivatives(f, Val(2), q...)
            catch err
                err isa ArgumentError || rethrow()
                continue
            end
            push!(pts, (Float64.(q[1]), Float64.(q[2])))
        end
        return pts
    end
    return (; f64 = draw_points(Float64, 4, 8), f32 = draw_points(Float32, -4, 1), grid = RULE4_POINTS)
end

# POINTS draws from `pop` as the arrays of the arm's inputs, in the type T.
function draw(pop, npoints, ::Type{T}, spin, seed) where {T}
    idx = rand(Xoshiro(seed), eachindex(pop), npoints)
    gga = length(first(pop)) == 2
    if spin === :restricted
        ρ = T[pop[i][1] for i in idx]
        return gga ? (ρ, T[pop[i][2] for i in idx]) : (ρ,)
    end
    ρ = Matrix{T}(undef, 2, npoints)
    σ = Matrix{T}(undef, 3, npoints)
    for (j, i) in pairs(idx)
        ρ[:, j] .= pop[i][1]
        gga && (σ[:, j] .= pop[i][2])
    end
    return gga ? (ρ, σ) : (ρ,)
end

cell_key(name, spin, k, prec) = "$name $spin k=$k $prec"

function libxc_outputs(spin, gga, k, npoints)
    pol = spin === :polarized
    o = Dict{Symbol, Array{Float64}}(:zk => zeros(npoints))
    if k >= 1
        o[:vrho] = zeros(pol ? 2 : 1, npoints)
        gga && (o[:vsigma] = zeros(pol ? 3 : 1, npoints))
    end
    if k >= 2
        o[:v2rho2] = zeros(pol ? 3 : 1, npoints)
        gga && (o[:v2rhosigma] = zeros(pol ? 6 : 1, npoints))
        gga && (o[:v2sigma2] = zeros(pol ? 6 : 1, npoints))
    end
    return (; o...)
end

function time_cell(run)
    for _ in 1:WARMUP_EVALS
        run()
    end
    cal0 = calibrate()
    t = median([s.time for s in (@be run() evals = 1 samples = SAMPLES seconds = 600).samples])
    cal1 = calibrate()
    return t, cal0, cal1
end


# rustxc through Libxc's public C functions, by the path of its shared library.
struct CLibrary
    alloc::Ptr{Cvoid}
    init::Ptr{Cvoid}
    number::Ptr{Cvoid}
    lda::NTuple{3, Ptr{Cvoid}}
    gga::NTuple{3, Ptr{Cvoid}}
end
function CLibrary(path)
    h = dlopen(path, RTLD_LOCAL | RTLD_NOW)
    s(x) = dlsym(h, x)
    return CLibrary(
        s(:xc_func_alloc), s(:xc_func_init), s(:xc_functional_get_number),
        (s(:xc_lda_exc), s(:xc_lda_exc_vxc), s(:xc_lda_fxc)), (s(:xc_gga_exc), s(:xc_gga_exc_vxc), s(:xc_gga_fxc)),
    )
end
function c_functional(L::CLibrary, id::Symbol, nspin)
    n = ccall(L.number, Cint, (Cstring,), string(id))
    n > 0 || error("rustxc does not know ", id)
    p = ccall(L.alloc, Ptr{Cvoid}, ())
    r = ccall(L.init, Cint, (Ptr{Cvoid}, Cint, Cint), p, n, nspin)
    r == 0 || error("rustxc: xc_func_init(", id, ", ", nspin, ") returned ", r)
    return p
end


function c_evaluate!(L::CLibrary, p, gga::Bool, k, rho, sigma, o)
    n = size(rho, ndims(rho))
    GC.@preserve rho sigma o begin
        if !gga
            if k == 0
                ccall(L.lda[1], Cvoid, (Ptr{Cvoid}, Csize_t, Ptr{Float64}, Ptr{Float64}), p, n, rho, o.zk)
            else
                ccall(L.lda[2], Cvoid, (Ptr{Cvoid}, Csize_t, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}), p, n, rho, o.zk, o.vrho)
            end
            k >= 2 && ccall(L.lda[3], Cvoid, (Ptr{Cvoid}, Csize_t, Ptr{Float64}, Ptr{Float64}), p, n, rho, o.v2rho2)
        else
            if k == 0
                ccall(L.gga[1], Cvoid, (Ptr{Cvoid}, Csize_t, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}), p, n, rho, sigma, o.zk)
            else
                ccall(
                    L.gga[2], Cvoid, (Ptr{Cvoid}, Csize_t, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}),
                    p, n, rho, sigma, o.zk, o.vrho, o.vsigma,
                )
            end
            k >= 2 && ccall(
                L.gga[3], Cvoid, (Ptr{Cvoid}, Csize_t, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}),
                p, n, rho, sigma, o.v2rho2, o.v2rhosigma, o.v2sigma2,
            )
        end
    end
    return nothing
end

is_lda(id::Symbol) = startswith(string(id), "lda_")

# a .= Σ ws[t]·os[t], entry by entry.
@noinline function weighted_sum!(a::Array{Float64, N}, ws::NTuple{M, Float64}, os::NTuple{M, Array{Float64, N}}) where {M, N}
    for j in eachindex(a, os...)
        s = ws[1] * os[1][j]
        for t in 2:M
            s += ws[t] * os[t][j]
        end
        a[j] = s
    end
    return nothing
end

# The weighted sum of the component outputs `outs` into `tot`, field by field; an LDA component
# has no σ field and adds nothing to one.
function sum_outputs!(tot, ws, outs)
    for name in keys(tot)
        idx = [i for i in eachindex(outs) if haskey(outs[i], name)]
        weighted_sum!(tot[name], Tuple(ws[idx]), Tuple(outs[i][name] for i in idx))
    end
    return nothing
end

# The forms in which a reference arm evaluates a functional: (label, run) pairs, where `run()`
# evaluates the cell at order k on the inputs x.
function reference_forms(PX, LX, L, arm, name, spin, k, x)
    nspin = spin === :restricted ? 1 : 2
    gga = length(x) == 2
    npoints = size(x[1], ndims(x[1]))
    function one(id)
        g = !is_lda(id)
        o = libxc_outputs(spin, g, k, npoints)
        if arm == "libxc"
            f = LX.Functional(id; n_spin = nspin)
            kw = g ? (; rho = x[1], sigma = x[2]) : (; rho = x[1])
            return o, () -> LX.evaluate!(f; kw..., o...)
        else
            p = c_functional(L, id, nspin)
            rho, sigma = x[1], g ? x[2] : nothing
            return o, () -> c_evaluate!(L, p, g, k, rho, sigma, o)
        end
    end
    forms = Tuple{String, Any}[]
    if haskey(NATIVE_IDS, name)
        _, run = one(NATIVE_IDS[name])
        push!(forms, ("native", run))
    end
    if haskey(COMPONENTS, name)
        parts = map(one, COMPONENTS[name])
        outs = map(first, parts)
        runs = map(last, parts)
        ws = Float64[Float64(t[1]) for t in constructor(PX, name)(Float64).terms]
        length(ws) == length(outs) || error("the weights of ", name, " do not match its components")
        tot = libxc_outputs(spin, gga, k, npoints)
        push!(forms, ("components", () -> (foreach(r -> r(), runs); sum_outputs!(tot, ws, outs))))
    end
    return forms
end

function child_main(PX, LX, arm, npoints)
    Threads.nthreads() == 1 || error("expected one thread, got ", Threads.nthreads())
    L = arm == "rustxc" ? CLibrary(RUSTXC_LIB) : nothing
    for (fi, name) in enumerate(selected_functionals()), (si, spin) in enumerate(spins())
        pops = populations(PX, name, spin)
        println("POPULATION\t", name, " ", spin, "\t", pops.grid, "\t", length(pops.f64), "\t", length(pops.f32))
        flush(stdout)
        for (prec, pop) in (("Float64", pops.f64), ("Float32", pops.f32))
            seed = SEED + 100 * fi + 10 * si + (prec == "Float32")
            T = prec == "Float64" ? Float64 : Float32
            if arm == "purexc"
                x = draw(pop, npoints, T, spin, seed)
                f = constructor(PX, name)(T)
                for k in ORDERS
                    out = PX.xc_outputs(f, Val(k), x...)
                    r = time_cell(() -> PX.xc_evaluate!(out, f, Val(k), x...))
                    println("RESULT\t", cell_key(name, spin, k, prec), "\t", join(r, '\t'), "\tpurexc")
                    flush(stdout)
                end
            else
                x = draw(pop, npoints, Float64, spin, seed)
                for k in ORDERS
                    timed = [(label, time_cell(run)) for (label, run) in reference_forms(PX, LX, L, arm, name, spin, k, x)]
                    label, r = timed[argmin([t[2][1] for t in timed])]
                    println("RESULT\t", cell_key(name, spin, k, prec), "\t", join(r, '\t'), "\t", label)
                    flush(stdout)
                end
            end
        end
    end
    println("PKG\t", join(("$(v.name)=$(v.version)" for (_, v) in Pkg.dependencies() if v.version !== nothing), ","))
    return
end

# ---------------------------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------------------------
git(dir, args...) = readchomp(`git -C $dir $args`)

function commit_label(dir)
    haskey(ENV, "PUREXC_SPEED_COMMIT") && return ENV["PUREXC_SPEED_COMMIT"]
    sha = git(dir, "rev-parse", "--short=12", "HEAD")
    return isempty(git(dir, "status", "--porcelain", "--untracked-files=no", "--", "PureXC", "PureTaylor")) ? sha : sha * "-dirty"
end

function run_child(arm, npoints)
    env = joinpath(@__DIR__)
    cmd = setenv(
        `$(Base.julia_cmd()) -t 1 --project=$env $(@__FILE__) --child $arm $npoints`,
        merge(ENV, Dict("OMP_NUM_THREADS" => "1")),
    )
    out = read(cmd, String)
    results = Dict{String, NTuple{3, Float64}}()
    forms = Dict{String, String}()
    pops = Dict{String, Vector{Int}}()
    pkgs = Dict{String, String}()
    for line in split(out, '\n')
        f = split(line, '\t')
        if f[1] == "RESULT"
            results[f[2]] = (parse(Float64, f[3]), parse(Float64, f[4]), parse(Float64, f[5]))
            forms[f[2]] = f[6]
        elseif f[1] == "POPULATION"
            pops[f[2]] = parse.(Int, f[3:5])
        elseif f[1] == "PKG"
            for kv in split(f[2], ',')
                name, ver = split(kv, '=')
                pkgs[name] = ver
            end
        end
    end
    return (; results, forms, pops, pkgs)
end

calibrations(r) = Dict(k => [v[2], v[3]] for (k, v) in r)

const ARM_NAMES = Dict("purexc" => "PureXC", "libxc" => "Libxc", "rustxc" => "rustxc")

function discard_reason(r, sw0, sw1)
    sw1 > sw0 + 1 && return "swap usage grew during the round"
    cals(x) = [c for v in values(x) for c in v[2:3]]
    c = Dict(arm => cals(r[arm].results) for arm in ARMS)
    for arm in ARMS
        spread = maximum(c[arm]) / minimum(c[arm]) - 1
        spread > CAL_WITHIN_TOLERANCE && return @sprintf("calibration varied by %.1f%% within the %s child", 100 * spread, ARM_NAMES[arm])
    end
    for a in ARMS, b in ARMS
        a < b || continue
        d = median(c[a]) / median(c[b]) - 1
        abs(d) > CAL_PAIR_TOLERANCE &&
            return @sprintf("calibration medians differ by %.1f%% between the %s and %s children", 100 * d, ARM_NAMES[a], ARM_NAMES[b])
    end
    return nothing
end

function cells()
    return [
        (; functional = n, spin = string(s), order = k, precision = p)
            for n in selected_functionals() for s in spins() for p in ("Float64", "Float32") for k in ORDERS
    ]
end

target(arm) = arm == "libxc" ? LIBXC_TARGET : RUSTXC_TARGET

function summarize(kept)
    return map(cells()) do c
        key = cell_key(c.functional, c.spin, c.order, c.precision)
        tp = [r.purexc.results[key][1] for r in kept]
        refs = map(REFERENCES) do arm
            t = [getfield(r, Symbol(arm)).results[key][1] for r in kept]
            s = t ./ tp
            arm => (;
                speedups = s, median = median(s), min = minimum(s), max = maximum(s), seconds = t,
                forms = [getfield(r, Symbol(arm)).forms[key] for r in kept], target = target(arm), pass = minimum(s) >= target(arm),
            )
        end
        (; c..., purexc_s = tp, references = Dict(refs), pass = all(last(x).pass for x in refs))
    end
end

function wait_for_load()
    Sys.islinux() || return nothing
    while (l = load1()) > MAX_LOAD
        @printf("load %.2f above %.2f, waiting\n", l, MAX_LOAD)
        flush(stdout)
        sleep(60)
    end
    return load1()
end

function driver_main()
    isempty(RUSTXC_LIB) || !isempty(RUSTXC_COMMIT) ||
        error("PUREXC_RUSTXC_LIB is set but PUREXC_RUSTXC_COMMIT is not: set it to the rustxc commit the library was built from")
    root = haskey(ENV, "PUREXC_SPEED_COMMIT") ? "" : git(@__DIR__, "rev-parse", "--show-toplevel")
    nrounds = parse(Int, get(ENV, "PUREXC_SPEED_ROUNDS", "7"))
    npoints = parse(Int, get(ENV, "PUREXC_SPEED_POINTS", "1000000"))
    out = get(ENV, "PUREXC_SPEED_OUT", tempname() * "_libxc_speed.json")
    head = commit_label(root)
    println("PureXC at ", head, ", ", npoints, " points, ", nrounds, " rounds, arms ", join(ARMS, ", "))
    flush(stdout)
    kept = Any[]
    discarded = Any[]
    last = Dict{String, Any}()
    sw_first = swap_used_mb()
    pkg(arm, name) = get(get(last, arm, (; pkgs = Dict())).pkgs, name, nothing)
    write_doc = function (sw_last)
        doc = (;
            schema = "purexc-libxc-speed-v2", population = POPULATION, hardware = hardware(), os = string(Sys.KERNEL),
            julia_version = string(VERSION), purexc_commit = head,
            purexc_version = pkg("purexc", "PureXC"), puretaylor_version = pkg("purexc", "PureTaylor"),
            libxc_jl_version = pkg("libxc", "Libxc"), libxc_jll_version = pkg("libxc", "Libxc_jll"),
            rustxc = isempty(RUSTXC_LIB) ? nothing : "shared library called through Libxc's public C functions",
            rustxc_commit = isempty(RUSTXC_LIB) ? nothing : RUSTXC_COMMIT,
            chairmarks_version = pkg("purexc", "Chairmarks"),
            threads = 1, omp_num_threads = 1, points = npoints, seed = SEED,
            samples_per_cell = SAMPLES, warmup_evaluations = WARMUP_EVALS,
            speedup = "reference time / PureXC time per round; above 1 means PureXC is faster",
            gate = "every cell: minimum speed-up over the kept rounds at least $LIBXC_TARGET against Libxc and at least $RUSTXC_TARGET against rustxc; Float32 cells against the references' Float64 time on the same points",
            composites = "a reference's time of pbe and b3lyp is that of its faster form: its own functional (native) or the component functionals with PureXC's Float64 weights, including the weighted sum (components)",
            order = "the arm order rotates by one from kept round to kept round",
            max_load = Sys.islinux() ? MAX_LOAD : nothing,
            calibration = "seconds of a fixed scalar loop before and after each cell; rounds are discarded when two children's medians differ by more than $(100 * CAL_PAIR_TOLERANCE)% or one child varies by more than $(100 * CAL_WITHIN_TOLERANCE)%",
            populations = get(last, "purexc", (; pops = Dict())).pops,
            populations_columns = ["grid points", "above (Float64 cells)", "above in Float32 too (Float32 cells)"],
            swap_first_start_mb = sw_first, swap_last_end_mb = sw_last,
            rounds = [
                (; r.round, r.order, r.load_at_start, r.swap_before_mb, r.swap_after_mb, calibration_s = Dict(arm => calibrations(getfield(r, Symbol(arm)).results) for arm in ARMS))
                    for r in kept
            ],
            discarded_rounds = discarded,
            cells = isempty(kept) ? [] : summarize(kept),
        )
        open(io -> (JSON.json(io, doc; pretty = true); println(io)), out, "w")
        return doc
    end
    attempt = 0
    while length(kept) < nrounds
        attempt += 1
        # The order follows the kept rounds, so a rerun of a discarded round keeps its order.
        order = circshift(collect(ARMS), length(kept))
        l = wait_for_load()
        sw0 = swap_used_mb()
        r = Dict{String, Any}()
        for arm in order
            r[arm] = run_child(arm, npoints)
        end
        for arm in ARMS
            last[arm] = r[arm]
        end
        sw1 = swap_used_mb()
        orderstr = join((ARM_NAMES[a] for a in order), ",")
        reason = discard_reason(r, sw0, sw1)
        if reason !== nothing
            println("round discarded: ", reason)
            flush(stdout)
            push!(
                discarded, (;
                    round = attempt, order = orderstr, reason, load_at_start = l, swap_before_mb = sw0, swap_after_mb = sw1,
                    seconds = Dict(arm => Dict(k => v[1] for (k, v) in r[arm].results) for arm in ARMS),
                    calibration_s = Dict(arm => calibrations(r[arm].results) for arm in ARMS),
                )
            )
            if length(discarded) >= MAX_DISCARDS
                write_doc(swap_used_mb())
                println("results written to ", out)
                error(length(discarded), " discards (swap growth or calibration): the machine is too busy")
            end
            continue
        end
        push!(kept, (; round = attempt, order = orderstr, load_at_start = l, swap_before_mb = sw0, swap_after_mb = sw1, (Symbol(arm) => r[arm] for arm in ARMS)...))
        @printf("round %d kept (%s)\n", length(kept), orderstr)
        flush(stdout)
        write_doc(swap_used_mb())
    end
    sw_last = swap_used_mb()
    doc = write_doc(sw_last)
    for c in doc.cells
        @printf("%-13s %-10s k=%d %-7s", c.functional, c.spin, c.order, c.precision)
        for arm in REFERENCES
            s = c.references[arm]
            @printf("  %s median %6.3f min %6.3f max %6.3f", ARM_NAMES[arm], s.median, s.min, s.max)
        end
        println(c.pass ? "" : "  FAIL")
    end
    @printf("%d rounds kept, %d discarded; swap at start %.2f MB, at end %.2f MB\n", length(kept), length(discarded), sw_first, sw_last)
    println("results written to ", out)
    return
end

# Included from another script (abspath(PROGRAM_FILE) differs), it only defines the functions.
if abspath(PROGRAM_FILE) != @__FILE__
elseif !isempty(ARGS) && ARGS[1] == "--child"
    # Loaded at top level, so that the code compiled after this sees their methods.
    const PX = Base.require(Main, :PureXC)
    include(joinpath(@__DIR__, "..", "test", "libxc", "grid.jl"))
    const LX = ARGS[2] == "libxc" ? Base.require(Main, :Libxc) : nothing
    Base.invokelatest(child_main, PX, LX, ARGS[2], parse(Int, ARGS[3]))
else
    driver_main()
end
