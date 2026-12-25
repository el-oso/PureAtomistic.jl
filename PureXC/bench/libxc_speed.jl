# Interleaved timing of PureXC's `xc_evaluate!` against Libxc (`Libxc.evaluate!`) and, where
# PUREXC_RUSTXC_LIB names its shared library, against rustxc through Libxc's public C functions.
# Where PUREXC_LIBXC_LIB names a Libxc shared library, the Libxc arm times that library through the
# same C functions instead of Libxc.jl. Both libraries are opened with RTLD_DEEPBIND on Linux, so
# they call the system libm.
#
#   julia --project=PureXC/bench PureXC/bench/libxc_speed.jl [--probes]
#
# Runs on macOS and Linux and throws on any other system. Each arm runs in its own child process
# with one thread (`-t 1`, `OMP_NUM_THREADS=1`) that lives for the whole run, every round inside it;
# each cell of the PureXC arm is first run once untimed (`warm_child!`), before the first round that
# includes it, which pays its compilation. A round times each cell by PureXC and then by the references back to back
# (`run_round`), so that the times of one cell come from the same machine state. The order of the references rotates from kept round
# to kept round (a discarded round is run again in its own order) so that a steady drift of the
# machine does not favor one of them; the number of kept rounds is a multiple of the number of
# arms. A child builds the inputs of a cell when the cell arrives, then times it after one untimed
# call (which pays its compilation and first-touch page faults) and reports the median of the
# Chairmarks samples (`@be` with a time budget of SECONDS; Chairmarks returns its warm-up call as the only sample when that call exceeds twice the budget).
# A reference call of more than LONG_CALL seconds is timed once, without the untimed call (`time_cell`).
# The speed-up of a round against a reference is the reference's time over the PureXC time, so a
# value above 1 means PureXC is faster.
#
# A cell is a functional (`lda_x`, `lda_c_pw`, `lda_c_pw_mod`, `lda_c_vwn`, `lda_c_vwn_rpa`,
# `pbe_x`, `pbe_c`, `pbe()`, `b88_x`, `lyp_c`, `b3lyp()`, `b2plyp()`, `lda_c_pz`, `p86_c`, `mpw91_x`,
# `dsd_pbep86()`, `mpw2plyp()`, `tpss_x`, `tpss_c`, `tpss()`, `scan_x`, `scan_c`, `scan()`, `m06l_x`,
# `m06l_c`, `m06l()`, `m062x_x`, `m062x_c`, `m062x()`, `wb97x_d`, `wb97m_v`, `pbe_vdw` and `b88_vdw`), a spin case, a derivative order
# k ∈ {0, 1, 2} (every arm computes every order 0 to k into preallocated outputs) and a precision of
# the PureXC arm. The PureXC arm includes its input validation. A reference evaluates a composite
# (`pbe()`, `b3lyp()`, `b2plyp()`, `dsd_pbep86()`, `mpw2plyp()`) in each of the forms it has, and its
# time is that of the faster form: as its
# component functionals with PureXC's Float64 weights, including the weighted sum into one set of
# outputs (`component_ids`, from the terms of PureXC's XC), and as one functional of its own where
# the reference has one (`b3lyp` as `hyb_gga_xc_b3lyp`, whose outputs are the semilocal part, as
# PureXC's). A potential without an energy (POTENTIALS) has the order k = 1 alone: PureXC calls `xc_potential!`,
# and the C functions are `xc_*_vxc`, without the energy. rustxc is called
# through `xclib.jl`; it has no call that returns orders 0 to 2 together, so its arm at k = 2 calls
# `xc_*_exc_vxc` and then `xc_*_fxc`. A rustxc form whose
# functionals the library does not evaluate at the order (`xclib_probe`: its name lookup,
# initialization result and capability flags) is not timed; a cell with no such form is "not
# available" against rustxc. A meta-GGA reference is called with a Laplacian input of zeros; the C
# functions also take a buffer for each Laplacian output of the order (`libxc_outputs`), which
# Libxc.jl does without.
#
# The inputs are POINTS points drawn with replacement (fixed seed) from the "above" population of
# the oracle grid (`PureXC/test/libxc/grid.jl`) of the functional and spin case. The Float64 cells
# draw from the points above the Float64 thresholds. The Float32 cells draw from the points that,
# rounded to Float32, are also above the Float32 thresholds and accepted by the Float32
# functional at order 2 (the Float32 ε_ζ is eps(Float32), and rounding a subnormal Float32 σ can
# push σαβ past its bound); the references are timed on the same points in Float64, and those times
# are the references of the Float32 speed-ups.
#
# Gate: in every cell, Float64 and Float32, the median speed-up over the kept rounds is at least
# LIBXC_TARGET against Libxc and at least RUSTXC_TARGET against rustxc; the bench prints FAIL after
# each reference a cell is below. The median against rustxc is also compared with RUSTXC_GOAL and
# reported per cell. A cell that is not available against rustxc is gated against Libxc only.
# Without PUREXC_RUSTXC_LIB the rustxc arm is "not configured" and the run is not a gate run.
#
# Before the rounds the driver runs self-checks (`selfcheck_main`), each in its own child process,
# and stops on any failure: rustxc's outputs of every order at three points of `lda_x`, `pbe_x` and
# `pbe_c`, each spin case, agree with Libxc's within SELFCHECK_RTOL relative to the largest
# magnitude of the output field at the point (a check of the arm's wiring, not a gate on rustxc);
# the probe reports `lda_c_1d_csc`, a Libxc functional the library does not know, as not
# available; the components arm of `pbe()` equals the sum of the outputs of `gga_x_pbe` and
# `gga_c_pbe` (`==`); the meta-GGA self-check points have the shapes of `arrays` and τ_σ ≥ τ^W_σ;
# at those points the Libxc arm leaves the Laplacian outputs of `mgga_x_tpss` and `mgga_c_tpss` at
# 0 (Libxc.jl passes none); and `remote_speed.sh` refuses to start with any of its environment
# variables unset, naming it. A reference child of the configured Libxc also checks, after timing
# each cell, that its Laplacian outputs are 0 (`check_lapl_zero`).
#
# The self-checks also run the probes of `passes.jl` (`selfcheck_passes`): on PASS_CHECK_POINTS
# points of each cell of PASS_CHECK_CELLS, the validation pass and the point loop add up to the full
# call within PASS_CHECK_TOLERANCE; the point loop of `lda_x` (restricted, order 0, Float64) has a
# vector type and that of `scalar_recurrence!` (a loop-carried recurrence) is scalar; and the
# per-pass probe throws when PureXC does not define the point loop.
#
# `--probes` runs, in a child of its own (`probes_main`), the probes of `passes.jl` on every cell, on
# the cell's PureXC points: the per-pass split, each pass and the full call timed in PASS_ROUNDS
# interleaved rounds (`interleaved_times`), and the vector width of the point loop. It runs no
# self-checks and no rounds, and writes a record of the probes only; the gate run does not probe.
#
# A round is discarded, and run again, when swap usage grew while it ran. A fixed scalar
# calibration loop (independent of the libraries) runs before and after each cell and its values are
# recorded; they discard nothing, and the reference-time cache drift rules use them. On Linux a round
# starts only when the 1-minute load average is at most PUREXC_SPEED_MAX_LOAD.
#
#   PUREXC_SPEED_OUT     JSON output path (default: a new file under the system temp directory,
#                        whose path is printed; pass PureXC/bench/results/... to keep a record).
#                        The record is written after every kept round and when too many rounds
#                        are discarded; `complete` is true only once every requested round is kept.
#   PUREXC_SPEED_ROUNDS  kept rounds, a multiple of the number of arms (default 9 with three arms,
#                        8 with two)
#   PUREXC_SPEED_POINTS  points per cell (default 1000000)
#   PUREXC_SPEED_ONLY    comma-separated functional names to run (default: all of FUNCTIONALS). A name of
#                        `MATH_FUNCTIONALS` that is not in FUNCTIONALS is the generated functional, timed
#                        against the functional that a reference has under its Libxc name.
#   PUREXC_SPEED_SPLIT   "1": run the functionals one after the other and write a complete record of each,
#                        `<name>.json` in the directory PUREXC_SPEED_OUT; those that have one are left out
#   PUREXC_SPEED_REFERENCES_ONLY  "1", with PUREXC_SPEED_SPLIT: time the references alone, on the cells the
#                        reference-time cache lacks (`time_references`); the Float64 time of a cell
#                        serves its Float32 cell, whose entry names it in `shared_with` (`shares_reference`); the records go into the cache by
#                        `update_reference_cache.jl` and are not speed records
#   PUREXC_SPEED_ONCE_ABOVE  with PUREXC_SPEED_REFERENCES_ONLY or PUREXC_SPEED_SCREEN, seconds: a reference whose first round of a cell
#                        takes longer is not timed on that cell in the further rounds (default: no limit)
#   PUREXC_SPEED_ONE_ROUND_ABOVE  seconds: a record of PureXC against stored reference times keeps its first round alone where
#                        all rounds would take longer (default: no limit), or where a sample is above PUREXC_SPEED_ONCE_ABOVE
#   PUREXC_SPEED_FUNCTIONAL_LIMIT  with PUREXC_SPEED_SCREEN, seconds (default: no limit): a functional that takes longer gets no
#                        further round, and where not even one round is complete, <name>.failed says so and holds what was measured
#   PUREXC_SPEED_SCREEN  "1", with PUREXC_SPEED_SPLIT: per functional the references (`time_references`) and then PureXC's rounds
#                        against them, with PureXC's compilation of PUREXC_SPEED_WORKERS (default 6) functionals at a time
#                        in as many children side by side, before any of them is timed (`time_screen`). It reads and
#                        writes no reference-time cache; the reference record is kept as <name>.refs.json
#   PUREXC_SPEED_CELLS   semicolon-separated cell keys ("pbe_x polarized k=1 Float64"): only these cells
#   PUREXC_SPEED_SELFCHECKS_PASSED  a note where the self-checks have passed before, for a further part of one run: they are
#                        left out and the record holds the note
#   PUREXC_SPEED_LIBXC_ROUNDS, PUREXC_SPEED_RUSTXC_ROUNDS  with PUREXC_SPEED_REFERENCES_ONLY or PUREXC_SPEED_SCREEN, the rounds in which
#                        the reference is timed, comma-separated (default: every round; "0": none)
#   PUREXC_SPEED_STOP_AFTER  with PUREXC_SPEED_SPLIT, the seconds after which no further functional starts
#   PUREXC_SPEED_RETIME  "1": ignore the reference-time cache and time every cell of every arm; the
#                        record then overwrites those cells of the cache when
#                        `update_reference_cache.jl` merges it
#   PUREXC_SPEED_CAL_TOLERANCE  "<check>,<calibration>" fractions (default "0.03,0.01"): the cache drift
#                        tolerances for a check cell's median and for an arm's median calibration
#   PUREXC_LIBXC_LIB     path of a Libxc shared library for the Libxc arm; without it the arm is
#                        Libxc.jl with Libxc_jll
#   PUREXC_LIBXC_BUILD   build label of that library, without spaces (for example "7.0.0_O3_march=native");
#                        required with PUREXC_LIBXC_LIB
#   PUREXC_RUSTXC_LIB    path of rustxc's shared library; without it the rustxc arm is not configured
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
#
# Reference-time cache: Libxc and rustxc are pinned, so their times are kept in
# `PureXC/bench/results/reference_times_<hw>.json` (see `update_reference_cache.jl`, which merges a
# complete record into it). A reference arm times only the cells the cache lacks and the CHECK_CELLS
# (those of them in the run); PureXC times every cell. The run stops with an error before any timing
# when the cache's points, seed, population, Libxc identity (the loaded library's version string and
# its build label) or rustxc commit differ from the
# run's. An arm drifts when its median calibration over the run's cells differs from the median of
# the cached cells' calibration by more than CAL_PAIR_TOLERANCE, or when the median over the kept
# rounds of a check cell differs from its cached median by more than CAL_WITHIN_TOLERANCE; a
# drifted arm is timed on every cell in a second pass over the rounds. The speed-up of
# a cached cell in round i is the cached median over PureXC's time of round i; its record entry has
# `reused = true` and `source`. On macOS a cached cell whose speed-up in round i is within
# BAND_MARGIN of a target is timed by the references too, back to back with PureXC, and its speed-up
# in that round is that of the round's own times: the entry's `back_to_back` marks those rounds,
# and the cell's `modes` holds "back to back" or "plan" per round. A record entry has `cache_update = true` for the cells that the
# updater writes into the cache.
using Chairmarks, JSON, Libdl, Pkg, Printf, Random, Statistics
include(joinpath(@__DIR__, "update_reference_cache.jl"))
include(joinpath(@__DIR__, "points.jl"))
include(joinpath(@__DIR__, "children.jl"))

# Time budget of `@be` per cell (the Chairmarks default): a case that takes over 0.2 s gets exactly one run.
const SECONDS = 0.1
const MAX_DISCARDS = 20
const LIBXC_TARGET = 1.75
const RUSTXC_TARGET = 1.05
const RUSTXC_GOAL = 2.0
const SELFCHECK_RTOL = 1.0e-6
const CAL_WITHIN_TOLERANCE, CAL_PAIR_TOLERANCE =
    parse.(Float64, split(get(ENV, "PUREXC_SPEED_CAL_TOLERANCE", "0.03,0.01"), ','))
const MAX_LOAD = parse(Float64, get(ENV, "PUREXC_SPEED_MAX_LOAD", "4"))
const LIBXC_LIB = get(ENV, "PUREXC_LIBXC_LIB", "")
const LIBXC_BUILD = get(ENV, "PUREXC_LIBXC_BUILD", "")
const RUSTXC_LIB = get(ENV, "PUREXC_RUSTXC_LIB", "")
const RUSTXC_COMMIT = get(ENV, "PUREXC_RUSTXC_COMMIT", "")
const ARMS = isempty(RUSTXC_LIB) ? ("purexc", "libxc") : ("purexc", "libxc", "rustxc")
const REFERENCES = Base.tail(ARMS)
# The functionals of the references that a cell is timed with, in Libxc's names: one functional of
# the reference's own, where it has one.
const NATIVE_IDS = Dict(
    "lda_x" => :lda_x, "lda_c_pw" => :lda_c_pw, "lda_c_pw_mod" => :lda_c_pw_mod,
    "lda_c_vwn" => :lda_c_vwn, "lda_c_vwn_rpa" => :lda_c_vwn_rpa,
    "pbe_x" => :gga_x_pbe, "pbe_c" => :gga_c_pbe, "b88_x" => :gga_x_b88, "lyp_c" => :gga_c_lyp,
    "b3lyp" => :hyb_gga_xc_b3lyp, "lda_c_pz" => :lda_c_pz, "p86_c" => :gga_c_p86, "mpw91_x" => :gga_x_mpw91,
    "tpss_x" => :mgga_x_tpss,
    "tpss_c" => :mgga_c_tpss,
    "scan_x" => :mgga_x_scan,
    "scan_c" => :mgga_c_scan,
    "m06l_x" => :mgga_x_m06_l,
    "m06l_c" => :mgga_c_m06_l,
    "m062x_x" => :hyb_mgga_x_m06_2x,
    "m062x_c" => :mgga_c_m06_2x,
    "wb97x_d" => :hyb_gga_xc_wb97x_d,
    "wb97m_v" => :hyb_mgga_xc_wb97m_v,
)
# The functionals that are composites (`XC`s) in PureXC; a reference times them through
# `component_ids` and, where NATIVE_IDS has one, its own functional.
const COMPOSITES = ("pbe", "b3lyp", "b2plyp", "dsd_pbep86", "mpw2plyp", "tpss", "scan", "m06l", "m062x", "pbe_vdw", "b88_vdw")
# The Libxc name of a functional with an entry in NATIVE_IDS, or of a generated one.
native_id(PX, name) = haskey(NATIVE_IDS, name) ? NATIVE_IDS[name] : Symbol(generated_row(PX, name).libxc)
const SPINS = (:restricted, :polarized)
const REFERENCES_ONLY = get(ENV, "PUREXC_SPEED_REFERENCES_ONLY", "") == "1"
const SPLIT = get(ENV, "PUREXC_SPEED_SPLIT", "") == "1"
# The rounds of `time_references` that time an arm; empty: every round.
const REFERENCE_ROUNDS = Dict(arm => parse.(Int, split(get(ENV, "PUREXC_SPEED_" * uppercase(arm) * "_ROUNDS", ""), ','; keepempty = false)) for arm in REFERENCES)
timed_in(arm, round) = isempty(REFERENCE_ROUNDS[arm]) || round in REFERENCE_ROUNDS[arm]
# A cell of a reference that took longer than this in the first round of `time_references` is not timed again.
const ONCE_ABOVE = parse(Float64, get(ENV, "PUREXC_SPEED_ONCE_ABOVE", "Inf"))
once_is_enough(rounds, arm, key) = any(r -> haskey(r.res[arm].results, key) && r.res[arm].results[key][1] > ONCE_ABOVE, rounds)
# The rounds to keep after a first round with the samples `samples` of PureXC; `stored`: every reference time is a stored one.
const ONE_ROUND_ABOVE = parse(Float64, get(ENV, "PUREXC_SPEED_ONE_ROUND_ABOVE", "Inf"))
rounds_to_keep(nrounds, stored, samples) = stored && (nrounds * sum(sum, values(samples)) > ONE_ROUND_ABOVE || any(s -> any(>(ONCE_ABOVE), s), values(samples))) ? 1 : nrounds
const SCREEN = get(ENV, "PUREXC_SPEED_SCREEN", "") == "1"
const WORKERS = parse(Int, get(ENV, "PUREXC_SPEED_WORKERS", "6"))
const ONLY_CELLS = Set(String.(split(get(ENV, "PUREXC_SPEED_CELLS", ""), ';'; keepempty = false)))
const SELFCHECKS_PASSED = get(ENV, "PUREXC_SPEED_SELFCHECKS_PASSED", "")
# The time at which the functional under way has used up its limit, and the exception that then ends its first round. It
# carries the results so far, per arm.
const FUNCTIONAL_LIMIT = parse(Float64, get(ENV, "PUREXC_SPEED_FUNCTIONAL_LIMIT", "Inf"))
const DEADLINE = Ref(Inf)
struct TooSlow <: Exception
    res::Dict{String, Any}
end
in_time(res) = time() > DEADLINE[] && throw(TooSlow(res))
function Base.showerror(io::IO, err::TooSlow)
    println(io, "too slow, one round: over ", FUNCTIONAL_LIMIT, " s before its end; measured, in seconds:")
    for arm in sort!(collect(keys(err.res))), key in sort!(collect(keys(err.res[arm].results)))
        println(io, arm, "\t", key, "\t", err.res[arm].results[key][1])
    end
    return
end
const STOP_AFTER = parse(Float64, get(ENV, "PUREXC_SPEED_STOP_AFTER", "Inf"))
const RETIME = get(ENV, "PUREXC_SPEED_RETIME", "") == "1"
const CHECK_CELLS = (("lda_x", :restricted, 0, "Float64"), ("pbe", :polarized, 1, "Float64"), ("b3lyp", :polarized, 2, "Float64"))
const POPULATION = get(ENV, "PUREXC_SPEED_POPULATION", "grid")
POPULATION in ("grid", "rule4") || error("PUREXC_SPEED_POPULATION must be grid or rule4, got ", POPULATION)
const RULE4_POINTS = 10_000
spins() = POPULATION == "rule4" ? (:polarized,) : SPINS
const ORDERS = (0, 1, 2)
orders(name) = name in POTENTIALS ? (1,) : ORDERS

# The host's swap in use: `sysctl vm.swapusage` on macOS, SwapTotal - SwapFree of /proc/meminfo on
# Linux.
function swap_used_mb()
    check_os()
    Sys.isapple() && return parse(Float64, match(r"used = ([0-9.]+)M", read(`sysctl -n vm.swapusage`, String))[1])
    kb(key) = parse(Float64, match(Regex("^" * key * ":\\s+([0-9]+) kB", "m"), read("/proc/meminfo", String))[1])
    return (kb("SwapTotal") - kb("SwapFree")) / 1024
end

load1() = Sys.islinux() ? parse(Float64, split(read("/proc/loadavg", String))[1]) : NaN

function hardware()
    check_os()
    Sys.isapple() && return strip(read(`sysctl -n machdep.cpu.brand_string`, String))
    m = match(r"^model name\s*:\s*(.*)$"m, read("/proc/cpuinfo", String))
    m === nothing && error("/proc/cpuinfo has no \"model name\" line")
    return strip(m[1])
end

check_os() = Sys.isapple() || Sys.islinux() || error("the speed bench runs on macOS and Linux, not ", Sys.KERNEL)

# The functional of the record being written, with PUREXC_SPEED_SPLIT; `nothing`: all of the run.
const CURRENT = Ref{Union{Nothing, String}}(nothing)
run_functionals() = Tuple(String.(split(get(ENV, "PUREXC_SPEED_ONLY", join(FUNCTIONALS, ",")), ',')))
selected_functionals() = isnothing(CURRENT[]) ? run_functionals() : (CURRENT[],)

# ---------------------------------------------------------------------------------------------
# Child: measures every cell of one arm and prints `RESULT <cell> <seconds> <cal0> <cal1>` lines.
# ---------------------------------------------------------------------------------------------

# Median time of a fixed scalar loop over the samples of a 0.02 s `@be` budget (about 25 samples). It touches neither
# library, so it moves only with the speed of the core the process is on. The loop is its own
# function and returns its result, so it cannot be folded away.
function scalar_loop(x, n)
    for i in 1:n
        x = muladd(x, 0.9999999, 1.0e-9 * i)
    end
    return x
end

# The seconds this child has spent per kind of work since its last answer, for the `SPENT` lines.
const SPENT = Dict{String, Float64}()
function spent(run, what)
    t = time()
    r = run()
    SPENT[what] = get(SPENT, what, 0.0) + time() - t
    return r
end

calibrate() = spent(() -> median(sample.time for sample in (@be scalar_loop(1.0, 1_000_000) seconds = 0.02).samples), "calibration")

constructor(PX, name) = T -> bench_functional(PX, name, T)

# The closure that evaluates `f` at order k on x into outputs allocated here.
function own_run(PX, f, k, x)
    if f isa PX.MathPotential
        v = zeros(eltype(first(x)), ndims(first(x)), size(first(x), ndims(first(x))))
        return () -> PX.xc_potential!(v, f, x...)
    end
    out = PX.xc_outputs(f, Val(k), x...)
    return () -> PX.xc_evaluate!(out, f, Val(k), x...)
end

# The two populations of a functional and spin case: the grid populations of `points.jl`, or the
# "rule4" populations.
populations(PX, name, spin) = POPULATION == "rule4" ? rule4_populations(PX, name) : grid_populations(PX, name, spin)

# The populations with the digests of the points their Float64 and Float32 cells draw.
function digested_populations(PX, name, spin)
    pops = populations(PX, name, spin)
    seed(prec) = cell_seed(functional_index(PX, name), findfirst(==(spin), spins()), prec)
    return (; pops..., digest64 = points_digest(pops.f64, seed("Float64")), digest32 = points_digest(pops.f32, seed("Float32")))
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

# The output arrays of orders 0 to k of a functional of the family `fam` (:lda, :gga or :mgga). A
# meta-GGA's Laplacian outputs are included with `lapl`: the C functions of `xclib.jl` take a
# pointer for every output of their order, whereas Libxc.jl evaluates without them. The arrays
# are zeroed once here; Libxc leaves the Laplacian outputs of a functional of τ only untouched, so
# no call zeroes them again.
function libxc_outputs(spin, fam, k, npoints; lapl = false)
    fam in (:lda, :gga, :mgga) || throw(ArgumentError("libxc_outputs: the family must be :lda, :gga or :mgga, got $fam"))
    pol = spin === :polarized
    gga, mgga = fam !== :lda, fam === :mgga
    lapl = lapl && mgga
    o = Dict{Symbol, Array{Float64}}(:zk => zeros(npoints))
    if k >= 1
        o[:vrho] = zeros(pol ? 2 : 1, npoints)
        gga && (o[:vsigma] = zeros(pol ? 3 : 1, npoints))
        lapl && (o[:vlapl] = zeros(pol ? 2 : 1, npoints))
        mgga && (o[:vtau] = zeros(pol ? 2 : 1, npoints))
    end
    if k >= 2
        o[:v2rho2] = zeros(pol ? 3 : 1, npoints)
        gga && (o[:v2rhosigma] = zeros(pol ? 6 : 1, npoints))
        lapl && (o[:v2rholapl] = zeros(pol ? 4 : 1, npoints))
        mgga && (o[:v2rhotau] = zeros(pol ? 4 : 1, npoints))
        gga && (o[:v2sigma2] = zeros(pol ? 6 : 1, npoints))
        lapl && (o[:v2sigmalapl] = zeros(pol ? 6 : 1, npoints))
        mgga && (o[:v2sigmatau] = zeros(pol ? 6 : 1, npoints))
        lapl && (o[:v2lapl2] = zeros(pol ? 3 : 1, npoints))
        lapl && (o[:v2lapltau] = zeros(pol ? 4 : 1, npoints))
        mgga && (o[:v2tau2] = zeros(pol ? 3 : 1, npoints))
    end
    return (; o...)
end

# The number of the CPU the calling thread runs on.
function current_cpu()
    Sys.islinux() && return Int(@ccall sched_getcpu()::Cint)
    n = Ref{Csize_t}(0)
    iszero(@ccall pthread_cpu_number_np(n::Ref{Csize_t})::Cint) || error("pthread_cpu_number_np failed")
    return Int(n[])
end

# The numbers of a CPU list of the kernel, such as "2,10" or "0-1".
cpu_list(s) = reduce(vcat, [(r = parse.(Int, split(p, '-')); first(r):last(r)) for p in split(strip(s), ',')]; init = Int[])

# The busy and all ticks of `cpu` in the text of /proc/stat (user, nice, system, idle, iowait, irq, softirq, steal).
function cpu_ticks(stat, cpu)
    t = parse.(Int, split(match(Regex("^cpu$cpu (.*)\$", "m"), stat)[1])[1:8])
    return sum(t) - t[4] - t[5], sum(t)
end

# The CPU, and the ticks of the other hardware threads of its core (Linux), at the start of a cell. A program on such a thread
# slows the cell, and the calibration loop, which waits for one result after the other, does not show it.
function cpu_state()
    cpu = current_cpu()
    Sys.islinux() || return (; cpu, siblings = Int[], ticks = Tuple{Int, Int}[])
    siblings = filter(!=(cpu), cpu_list(read("/sys/devices/system/cpu/cpu$cpu/topology/thread_siblings_list", String)))
    stat = read("/proc/stat", String)
    return (; cpu, siblings, ticks = [cpu_ticks(stat, s) for s in siblings])
end

# The line `CPU <cell> <CPU before> <CPU after> <busy share of the siblings of the first>`; the share is empty without siblings.
function print_cpu(key, before)
    after = current_cpu()
    share = ""
    if !isempty(before.siblings)
        stat = read("/proc/stat", String)
        now = [cpu_ticks(stat, s) for s in before.siblings]
        all_ticks = sum(last, now) - sum(last, before.ticks)
        share = iszero(all_ticks) ? "" : string(round((sum(first, now) - sum(first, before.ticks)) / all_ticks; digits = 3))
    end
    println("CPU\t", key, "\t", before.cpu, "\t", after, "\t", share)
    return
end

# (median time, calibration before, calibration after, the time of every Chairmarks sample) of `run`, after one untimed
# call. With the outputs `o` given, their memory is touched first, and a first call of more than LONG_CALL seconds is
# itself the sample: there is no code of the reference to compile, and a second call would only double the time.
const LONG_CALL = 1.0
function time_cell(run, o = nothing)
    isnothing(o) || foreach(a -> fill!(a, 0), values(o))
    cal0 = calibrate()
    first_call = @elapsed run()
    if !isnothing(o) && first_call > LONG_CALL
        return first_call, cal0, calibrate(), [first_call]
    end
    samples = (@be run() seconds = SECONDS).samples
    cal1 = calibrate()
    return median([s.time for s in samples]), cal0, cal1, [s.time for s in samples]
end

include(joinpath(@__DIR__, "xclib.jl"))
include(joinpath(@__DIR__, "passes.jl"))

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

# The Libxc names of the terms of the XC `xc`, in the order of its terms: each term is the
# PureXC functional of a single-functional entry of NATIVE_IDS that is identical to it in Float64.
function component_ids(PX, xc)
    singles = [(name, id) for (name, id) in NATIVE_IDS if !(name in COMPOSITES)]
    return map(xc.terms) do (_, f)
        i = findfirst(s -> constructor(PX, first(s))(Float64) === f, singles)
        i === nothing && error("no single functional of NATIVE_IDS is the term ", f)
        last(singles[i])
    end
end

# PureXC's weights of the terms of `xc`, in Float64.
component_weights(xc) = map(t -> Float64(t[1]), xc.terms)

# The closure that evaluates the Libxc functional `id` at order k on x into the outputs o, or
# nothing when the library `L` does not evaluate it at that order.
# A meta-GGA of (ρ, σ, τ) is called with a Laplacian input of zeros, allocated here, outside the timed call.
function reference_run(LX, L, id, nspin, k, x, o)
    fam = xclib_family(id)
    rho = x[1]
    # A functional without a gradient that the library has as a GGA (`op_xalpha_c`) is called with σ = 0.
    sigma = fam === :lda ? nothing : length(x) > 1 ? x[2] : zeros(eltype(rho), nspin == 1 ? size(rho) : (3, size(rho, 2)))
    tau = fam === :mgga ? last(x) : nothing
    lapl = fam === :mgga ? (length(x) == 4 ? x[3] : zero(tau)) : nothing
    if isnothing(L)
        f = LX.Functional(id; n_spin = nspin)
        kw = fam === :lda ? (; rho) : fam === :gga ? (; rho, sigma) : (; rho, sigma, lapl, tau)
        return () -> LX.evaluate!(f; kw..., o...)
    end
    xclib_probe(L, id, nspin, haskey(o, :zk) ? (0:k) : (1:1)) == "available" || return nothing
    f = xclib_init(L, id, nspin)
    haskey(o, :zk) || return () -> xclib_potential!(f, rho, sigma, lapl, tau, o)
    fam === :mgga && return () -> xclib_evaluate!(f, k, rho, sigma, lapl, tau, o)
    return () -> xclib_evaluate!(f, k, rho, sigma, o)
end

# The forms in which a reference arm evaluates a functional: (label, run, outputs) triples, where
# `run()` evaluates the cell at order k on the inputs x into `outputs`. A form with a functional
# that `xclib_probe` reports not available at order k is left out. `L` is the C-interface library
# of the arm, or nothing for Libxc.jl (`LX`).
function reference_forms(PX, LX, L, name, spin, k, x)
    nspin = spin === :restricted ? 1 : 2
    fam = (:lda, :gga, :mgga, :mgga)[length(x)]
    lapl = !isnothing(L) || length(x) == 4
    npoints = size(x[1], ndims(x[1]))
    function one(id)
        o = libxc_outputs(spin, xclib_family(id), k, npoints; lapl)
        # Without `zk` the call is that of the first derivatives alone.
        name in POTENTIALS && (o = Base.structdiff(o, NamedTuple{(:zk,)}))
        run = reference_run(LX, L, id, nspin, k, x, o)
        return isnothing(run) ? nothing : (o, run)
    end
    forms = Tuple{String, Any, Any}[]
    if haskey(NATIVE_IDS, name) || !(name in COMPOSITES)
        part = one(native_id(PX, name))
        part === nothing || push!(forms, ("native", last(part), first(part)))
    end
    if name in COMPOSITES
        xc = constructor(PX, name)(Float64)
        parts = map(one, component_ids(PX, xc))
        if !any(isnothing, parts)
            outs = map(first, parts)
            runs = map(last, parts)
            ws = collect(component_weights(xc))
            tot = libxc_outputs(spin, fam, k, npoints; lapl)
            push!(forms, ("components", () -> (foreach(r -> r(), runs); sum_outputs!(tot, ws, outs)), tot))
        end
    end
    return forms
end

# The C-interface library of an arm, or nothing for Libxc.jl.
arm_library(arm) = arm == "rustxc" ? XCLib(RUSTXC_LIB) : arm == "libxc" && !isempty(LIBXC_LIB) ? XCLib(LIBXC_LIB) : nothing

# The line `RESULT <cell> <median seconds> <calibration before> <calibration after> <samples, comma-separated> <form>`.
print_result(key, r, form) = println("RESULT\t", key, "\t", join(r[1:3], '\t'), "\t", join((@sprintf("%.6g", t) for t in r[4]), ','), "\t", form)

# A child serves the cells the driver sends on stdin, one `name<TAB>spin<TAB>k<TAB>precision` line
# each, in the order of `cells()`, and answers each with one RESULT line; `END` ends it. It prints
# READY once loaded, so that no child is still loading while another one times a cell. The inputs
# of a functional, spin case and precision are built when its first cell arrives.
function child_main(PX, LX, arm, npoints)
    Threads.nthreads() == 1 || error("expected one thread, got ", Threads.nthreads())
    L = arm_library(arm)
    pops_of = Dict{Tuple{String, Symbol}, Any}()
    inputs = Dict{Tuple{String, Symbol, String}, Any}()
    prepared = String[]
    println("READY")
    flush(stdout)
    for line in eachline(stdin)
        line == "END" && break
        if line == "PKG"
            print_packages()
            continue
        end
        if startswith(line, "PREP\t")
            prepared = String.(split(line[6:end], ','))
            filter!(kv -> first(first(kv)) in prepared, pops_of)
            for name in prepared, spin in spins()
                get!(() -> spent(() -> digested_populations(PX, name, spin), "populations"), pops_of, (name, spin))
            end
            println("WARMED\t", line)
            flush(stdout)
            continue
        end
        warm = startswith(line, "WARM\t")
        warm && (line = line[6:end])
        name, spin_s, k_s, prec = split(line, '\t')
        name, spin, k = String(name), Symbol(spin_s), parse(Int, k_s)
        # The cells of a functional arrive together, so the inputs of the previous one are dropped, and its populations
        # unless a PREP line names it.
        filter!(kv -> first(first(kv)) == name, inputs)
        filter!(kv -> first(first(kv)) == name || first(first(kv)) in prepared, pops_of)
        # The seed does not depend on the other functionals of the run (`functional_index`).
        fi = functional_index(PX, name)
        si = findfirst(==(spin), spins())
        pops = get!(() -> spent(() -> digested_populations(PX, name, spin), "populations"), pops_of, (name, spin))
        # Printed with every cell, so that each round's record has the populations.
        println("POPULATION\t", name, " ", spin, "\t", pops.grid, "\t", length(pops.f64), "\t", length(pops.f32), "\t", pops.digest64, "\t", pops.digest32)
        pop = prec == "Float64" ? pops.f64 : pops.f32
        key = cell_key(name, spin, k, prec)
        if arm == "purexc"
            x, f = get!(inputs, (name, spin, prec)) do
                T = prec == "Float64" ? Float64 : Float32
                draw(pop, npoints, T, spin, cell_seed(fi, si, prec)), constructor(PX, name)(T)
            end
            run = own_run(PX, f, k, x)
            if warm
                # Compiles the cell: from 1024 points on, the loops with Laplacian inputs take a second path. All points take a
                # slow functional minutes.
                few = draw(pop, min(npoints, 2048), typeof(first(first(x))), spin, cell_seed(fi, si, prec))
                own_run(PX, f, k, few)()
                println("WARMED\t", key)
            else
                cpu = cpu_state()
                r = time_cell(run)
                print_cpu(key, cpu)
                print_result(key, r, "purexc")
            end
        else
            x = get!(() -> spent(() -> draw(pop, npoints, Float64, spin, cell_seed(fi, si, prec)), "points"), inputs, (name, spin, prec))
            forms = spent(() -> reference_forms(PX, LX, L, name, spin, k, x), "outputs")
            if warm
                for (_, run, _) in forms
                    run()
                end
                println("WARMED\t", key)
            else
                if isempty(forms)
                    arm == "rustxc" || !(name in FUNCTIONALS) || error(ARM_NAMES[arm], " has no form of ", name)
                    # Not timed; the calibration still runs, so the calibration of this child is recorded.
                    label, r = "not available", (NaN, calibrate(), calibrate(), Float64[])
                else
                    cpu = cpu_state()
                    timed = [(label, spent(() -> time_cell(run, o), "cells")) for (label, run, o) in forms]
                    print_cpu(key, cpu)
                    length(x) == 4 || check_lapl_zero(arm, L, forms)
                    label, r = timed[argmin([t[2][1] for t in timed])]
                end
                foreach(((what, s),) -> println("SPENT\t", what, "\t", s), SPENT)
                empty!(SPENT)
                print_result(key, r, label)
            end
        end
        flush(stdout)
    end
    print_packages()
    return
end

# `PKG <name=version,...>`: the packages of the child's environment.
function print_packages()
    println("PKG\t", join(("$(v.name)=$(v.version)" for (_, v) in Pkg.dependencies() if !isnothing(v.version)), ","))
    flush(stdout)
    return
end

# The probes of `passes.jl` on every cell, on the points of the PureXC arm: `PROBE <cell> <json>`
# lines and one `HOST <json>` line.
function probes_main(PX, npoints)
    Threads.nthreads() == 1 || error("expected one thread, got ", Threads.nthreads())
    println("HOST\t", JSON.json(host_target()))
    for name in selected_functionals(), (si, spin) in enumerate(spins())
        # The seed does not depend on the other functionals of the run (`functional_index`).
        fi = functional_index(PX, name)
        pops = populations(PX, name, spin)
        for (prec, pop) in (("Float64", pops.f64), ("Float32", pops.f32))
            seed = cell_seed(fi, si, prec)
            T = prec == "Float64" ? Float64 : Float32
            x = draw(pop, npoints, T, spin, seed)
            f = constructor(PX, name)(T)
            for k in ORDERS
                out = PX.xc_outputs(f, Val(k), x...)
                t = pass_times(PX, interleaved_times, out, f, Val(k), x)
                passes = ("full", "validation", "raise test", "point loop")
                ns = Dict(p => (t[p] isa Real ? 1.0e9 * t[p] / npoints : t[p]) for p in passes)
                share = Dict(p => t[p] / t["full"] for p in passes if t[p] isa Real && p != "full")
                w = point_loop_width(PX, out, f, Val(k), x)
                rec = (;
                    ns_per_point = ns, share_of_full = share, raise_test_mode = t["raise test mode"],
                    validation_plus_loop_over_full = t["validation plus loop over full"], vector_width = w,
                )
                println("PROBE\t", cell_key(name, spin, k, prec), "\t", JSON.json(rec))
                flush(stdout)
            end
        end
    end
    return
end

# ---------------------------------------------------------------------------------------------
# Self-checks: each child prints `CHECK <key> <value>` lines, which the driver compares.
# ---------------------------------------------------------------------------------------------
const SELFCHECK_FUNCTIONALS = ("lda_x", "pbe_x", "pbe_c")
const SELFCHECK_ABSENT = :lda_c_1d_csc
const MGGA_SELFCHECK_IDS = (:mgga_x_tpss, :mgga_c_tpss, :mgga_c_scan, :mgga_c_m06_l, :mgga_c_m06_2x)
const PASS_ROUNDS = 9
const PASS_WARMUPS = 2
const PASS_CHECK_POINTS = 100_000
const PASS_CHECK_TOLERANCE = 0.15
const PASS_CHECK_CELLS = (("lda_x", :restricted, 0, Float64), ("pbe_x", :polarized, 1, Float32), ("lyp_c", :restricted, 2, Float64))

# A loop the vectorizer cannot vectorize: each iterate depends on the one before through a
# floating-point multiply-add, which it may not reassociate.
@noinline function scalar_recurrence!(y::Vector{Float64}, x::Vector{Float64})
    s = 0.0
    for i in eachindex(y, x)
        s = muladd(s, 0.5, x[i])
        y[i] = s
    end
    return nothing
end

# The probes of `passes.jl` against known answers: `CHECK` lines for `run_selfchecks`.
function selfcheck_passes(PX)
    for (name, spin, k, T) in PASS_CHECK_CELLS
        pops = populations(PX, name, spin)
        pop = T === Float64 ? pops.f64 : pops.f32
        x = draw(pop, PASS_CHECK_POINTS, T, spin, SEED)
        f = constructor(PX, name)(T)
        out = PX.xc_outputs(f, Val(k), x...)
        t = pass_times(PX, interleaved_times, out, f, Val(k), x)
        println("CHECK\tpasses ", cell_key(name, spin, k, T), "\t", repr(t["validation plus loop over full"]))
    end
    x = (rand(Xoshiro(SEED), 1000) .+ 0.1,)
    f = PX.lda_x(Float64)
    println("CHECK\twidth lda_x\t", point_loop_width(PX, PX.xc_outputs(f, Val(0), x...), f, Val(0), x).widest)
    println("CHECK\twidth scalar_recurrence!\t", vector_width(optimized_ir(scalar_recurrence!, Tuple{Vector{Float64}, Vector{Float64}})).widest)
    # A module without the point loop stands for a PureXC that does not define it.
    nopass = Module(:NoPointLoop)
    msg = try
        pass_functions(nopass)
        "no error"
    catch err
        sprint(showerror, err)
    end
    println("CHECK\tmissing point loop\t", msg)
    return
end
const REMOTE_VARIABLES = (
    "PUREXC_SPEED_HOST", "PUREXC_SPEED_DIR", "PUREXC_SPEED_LOCK", "PUREXC_RUSTXC_LIB",
    "PUREXC_RUSTXC_COMMIT",
)

# Three points of ordinary densities, ρ = 0.02, 0.3 and 4, at reduced gradients s = 0.5, 1 and 2
# (σ = 4 (3π²)^(2/3) s² ρ^(8/3)); polarized, ρ is split 0.6 : 0.4 with parallel gradients. A
# meta-GGA point adds τ = τ^W + α·τ^unif at α = 0.5, 1 and 2, with τ^W = σ/(8ρ) and
# τ^unif = (3/10)(3π²)^(2/3)·ρ^(5/3); polarized, each channel's τ_σ from its ρσ and σσσ, with
# (6π²)^(2/3).
selfcheck_points(PX, name, spin) = selfcheck_points(PX.family(constructor(PX, name)(Float64)), spin)
function selfcheck_points(fam::Symbol, spin)
    fam in (:lda, :gga, :mgga) || throw(ArgumentError("selfcheck_points: the family must be :lda, :gga or :mgga, got $fam"))
    ρ = [0.02, 0.3, 4.0]
    σ = @. 4 * cbrt(3 * pi^2)^2 * [0.5, 1.0, 2.0]^2 * ρ^(8 / 3)
    α = [0.5, 1.0, 2.0]
    tau(n, σσ, c) = @. σσ / (8n) + α * 3 / 10 * cbrt(c * pi^2)^2 * n^(5 / 3)
    if spin === :restricted
        fam === :lda && return (ρ,)
        fam === :gga && return (ρ, σ)
        return (ρ, σ, tau(ρ, σ, 3))
    end
    ρs = permutedims(hcat(0.6 .* ρ, 0.4 .* ρ))
    σs = permutedims(hcat(0.36 .* σ, 0.24 .* σ, 0.16 .* σ))
    fam === :lda && return (ρs,)
    fam === :gga && return (ρs, σs)
    return (ρs, σs, permutedims(hcat(tau(0.6 .* ρ, 0.36 .* σ, 6), tau(0.4 .* ρ, 0.16 .* σ, 6))))
end

# Whether the meta-GGA self-check points have the shapes of `arrays` and τ_σ ≥ τ^W_σ = σσσ/(8ρσ)
# in every channel.
function mgga_points_ok(spin)
    ρ, σ, τ = selfcheck_points(:mgga, spin)
    rows = spin === :restricted ? (1, 1, 1) : (2, 3, 2)
    shapes = all(((a, r),) -> (r == 1 ? size(a) == (3,) : size(a) == (r, 3)), zip((ρ, σ, τ), rows))
    ρm, σm, τm = (reshape(a, :, 3) for a in (ρ, σ, τ))
    channels = spin === :restricted ? ((1, 1),) : ((1, 1), (2, 3))
    bound = all(τm[c, j] >= σm[s, j] / (8 * ρm[c, j]) for (c, s) in channels for j in 1:3)
    return shapes && bound
end

# A Libxc build leaves the Laplacian outputs of a functional of τ only untouched, so the zeroed
# buffers of the C arm stay 0; a build that writes them throws. The rustxc arm writes them and is
# not checked.
function check_lapl_zero(arm, L, forms)
    (arm == "libxc" && !isnothing(L)) || return nothing
    for (label, _, o) in forms, f in keys(o)
        occursin("lapl", string(f)) || continue
        all(iszero, o[f]) || error("the configured Libxc wrote a nonzero Laplacian output ", f, " (form ", label, ")")
    end
    return nothing
end

# `arm` is "rustxc", "libxc" (the configured Libxc) or "libxcjl" (Libxc.jl).
function selfcheck_main(PX, LX, arm)
    L = arm == "libxcjl" ? nothing : arm_library(arm)
    k = last(ORDERS)
    for name in SELFCHECK_FUNCTIONALS, spin in SPINS
        x = selfcheck_points(PX, name, spin)
        forms = reference_forms(PX, LX, L, name, spin, k, x)
        i = findfirst(f -> f[1] == "native", forms)
        i === nothing && error(arm, " does not evaluate ", NATIVE_IDS[name], " at order ", k)
        _, run, o = forms[i]
        run()
        for field in keys(o), j in CartesianIndices(o[field])
            # The scale of an entry is the largest magnitude of its field at its point.
            scale = maximum(abs, selectdim(o[field], ndims(o[field]), last(Tuple(j))))
            println("CHECK\t", name, " ", spin, " ", field, " ", Tuple(j), "\t", repr(o[field][j]), " ", repr(scale))
        end
    end
    if arm == "rustxc"
        println("CHECK\tprobe ", SELFCHECK_ABSENT, "\t", xclib_probe(L, SELFCHECK_ABSENT, 1, 0))
    else
        # The components arm of pbe() against gga_x_pbe + gga_c_pbe, both evaluated by the same Libxc.
        for spin in SPINS
            x = selfcheck_points(PX, "pbe", spin)
            forms = reference_forms(PX, LX, L, "pbe", spin, k, x)
            _, run, tot = only(f for f in forms if f[1] == "components")
            run()
            ox = libxc_outputs(spin, :gga, k, size(x[1], ndims(x[1])))
            oc = libxc_outputs(spin, :gga, k, size(x[1], ndims(x[1])))
            nspin = spin === :restricted ? 1 : 2
            for (id, o) in ((:gga_x_pbe, ox), (:gga_c_pbe, oc))
                r = reference_run(LX, L, id, nspin, k, x, o)
                isnothing(r) && error("the Libxc arm has no form of ", id, " at order ", k)
                r()
            end
            ok = component_weights(constructor(PX, "pbe")(Float64)) == (1.0, 1.0) &&
                all(tot[f] == ox[f] .+ oc[f] for f in keys(tot))
            println("CHECK\tpbe components ", spin, "\t", ok ? "equal" : "different")
        end
        # The meta-GGA points, and the Laplacian outputs of the TPSS functionals there: "zero"
        # where the arm passes Laplacian buffers (the C arm), "none" where it passes none (Libxc.jl).
        for spin in SPINS
            println("CHECK\tmgga points ", spin, "\t", mgga_points_ok(spin) ? "ok" : "wrong")
            x = selfcheck_points(:mgga, spin)
            for id in MGGA_SELFCHECK_IDS
                o = libxc_outputs(spin, :mgga, k, size(x[1], ndims(x[1])); lapl = !isnothing(L))
                r = reference_run(LX, L, id, spin === :restricted ? 1 : 2, k, x, o)
                isnothing(r) && error("the Libxc arm has no form of ", id, " at order ", k)
                r()
                lapl = [f for f in keys(o) if occursin("lapl", string(f))]
                v = isempty(lapl) ? "none" : all(f -> all(iszero, o[f]), lapl) ? "zero" : "nonzero"
                println("CHECK\tmgga lapl ", id, " ", spin, "\t", v)
            end
        end
    end
    return
end

function selfcheck_child(arm)
    cmd = `$(Base.julia_cmd()) -t 1 --project=$(@__DIR__) $(@__FILE__) --selfcheck $arm`
    out = withenv(() -> read(cmd, String), "OMP_NUM_THREADS" => "1")
    return Dict(f[2] => f[3] for f in (split(l, '\t') for l in split(out, '\n')) if f[1] == "CHECK")
end

# remote_speed.sh, started with each of its environment variables unset in turn (the others set
# to placeholders), must exit with an error that names the unset variable.
function selfcheck_remote()
    script = joinpath(@__DIR__, "remote_speed.sh")
    failures = String[]
    for v in REMOTE_VARIABLES
        env = filter(kv -> !(first(kv) in REMOTE_VARIABLES), ENV)
        for w in REMOTE_VARIABLES
            w == v || (env[w] = "placeholder")
        end
        err = IOBuffer()
        p = run(pipeline(setenv(`sh $script start HEAD`, env); stdout = devnull, stderr = err); wait = false)
        wait(p)
        msg = String(take!(err))
        (success(p) || !occursin(v, msg)) && push!(failures, "$v unset: exit $(p.exitcode), message \"$(strip(msg))\"")
    end
    return failures
end

# Appends to `failures` each value of `b` that differs from the reference `a` by more than
# SELFCHECK_RTOL of the scale `a` holds; returns the number of values compared.
function compare_checks!(failures, a, b, aname, bname)
    entries = sort!([k for k in keys(a) if !startswith(k, "pbe components") && !startswith(k, "mgga ")])
    isempty(entries) && push!(failures, "$aname printed no values")
    for key in entries
        if !haskey(b, key)
            push!(failures, "$key: $bname printed no value")
            continue
        end
        (x, scale), y = parse.(Float64, split(a[key])), parse(Float64, first(split(b[key])))
        abs(y - x) <= SELFCHECK_RTOL * scale || push!(failures, "$key: $aname $x, $bname $y, scale $scale")
    end
    return length(entries)
end

function run_selfchecks()
    failures = selfcheck_remote()
    l = selfcheck_child("libxc")
    for spin in SPINS
        key = "pbe components $spin"
        get(l, key, "") == "equal" || push!(failures, "$key: the components arm differs from gga_x_pbe + gga_c_pbe")
        key = "mgga points $spin"
        get(l, key, "") == "ok" || push!(failures, "$key: the meta-GGA self-check points have the wrong shape or τ below τ^W")
        want = isempty(LIBXC_LIB) ? "none" : "zero"
        for id in MGGA_SELFCHECK_IDS
            key = "mgga lapl $id $spin"
            get(l, key, "") == want || push!(failures, "$key: the Laplacian outputs are \"$(get(l, key, "nothing"))\", not \"$want\"")
        end
    end
    if !isempty(LIBXC_LIB)
        j = selfcheck_child("libxcjl")
        n = compare_checks!(failures, j, l, "Libxc.jl", "configured Libxc")
        println("self-check: ", n, " values of the configured Libxc within ", SELFCHECK_RTOL, " of Libxc.jl's")
    end
    if "rustxc" in ARMS
        r = selfcheck_child("rustxc")
        key = "probe $SELFCHECK_ABSENT"
        get(r, key, "") == "not available" || push!(failures, "$key reported \"$(get(r, key, "nothing"))\"")
        n = compare_checks!(failures, l, r, "Libxc", "rustxc")
        println("self-check: ", n, " rustxc values within ", SELFCHECK_RTOL, " of Libxc's; ", key, " ", r[key])
    end
    p = selfcheck_child("passes")
    for (name, spin, k, T) in PASS_CHECK_CELLS
        key = "passes " * cell_key(name, spin, k, T)
        ratio = parse(Float64, get(p, key, "NaN"))
        abs(ratio - 1) <= PASS_CHECK_TOLERANCE ||
            push!(failures, "$key: validation and point loop add up to $ratio of the full call")
        @printf("self-check: %s: validation + point loop = %.3f of the full call\n", key, ratio)
    end
    w = get(p, "width lda_x", "nothing")
    occursin(r"^<\d+ x double>$", w) || push!(failures, "width lda_x: the probe reports \"$w\", not a vector of double")
    w = get(p, "width scalar_recurrence!", "nothing")
    w == "scalar" || push!(failures, "width scalar_recurrence!: the probe reports \"$w\", not scalar")
    msg = get(p, "missing point loop", "nothing")
    occursin("_evaluate_points!, which is not defined", msg) ||
        push!(failures, "missing point loop: the probe reported \"$msg\"")
    println("self-check: vector width of lda_x ", p["width lda_x"], ", of scalar_recurrence! ", p["width scalar_recurrence!"], "; a missing point loop throws")
    isempty(failures) || error("self-checks failed:\n  ", join(failures, "\n  "))
    println("self-checks passed")
    flush(stdout)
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

# Reads one line of a child into `res`; returns true for the line that ends the child's answer to a
# command: RESULT (a timed cell), WARMED (a warm-up call) or PKG.
function child_line!(res, line)
    f = split(line, '\t')
    if f[1] == "RESULT"
        res.results[f[2]] = (parse(Float64, f[3]), parse(Float64, f[4]), parse(Float64, f[5]))
        res.samples[f[2]] = parse.(Float64, split(f[6], ','; keepempty = false))
        res.forms[f[2]] = f[7]
        return true
    elseif f[1] == "WARMED"
        return true
    elseif f[1] == "SPENT"
        res.spent[f[2]] = get(res.spent, f[2], 0.0) + parse(Float64, f[3])
    elseif f[1] == "CPU"
        res.cpus[f[2]] = (; before = parse(Int, f[3]), after = parse(Int, f[4]), siblings_busy = tryparse(Float64, f[5]))
    elseif f[1] == "POPULATION"
        res.pops[f[2]] = parse.(Int, f[3:5])
        res.digests[f[2]] = (String(f[6]), String(f[7]))
    elseif f[1] == "PKG"
        for kv in split(f[2], ',')
            name, ver = split(kv, '=')
            res.pkgs[name] = ver
        end
        return true
    end
    return false
end

# Reads lines of child `p` of `arm` into `res` until the line that ends its answer (`until_result`) or its end.
function read_child!(res, p, arm, until_result)
    while !eof(p)
        child_line!(res, readline(p)) && until_result && return
    end
    until_result && error(ARM_NAMES[arm], " child ended before its result")
    return
end

# On macOS a cell whose speed-up from the cached reference times is within BAND_MARGIN of a target
# is timed against fresh references in the round. The Mac changes speed state within a run, for
# minutes to hours; in its slow state Libxc runs 15–20% slower and PureXC about 12% slower, so a
# speed-up against a time cached in another state is off by up to that swing, and the margin of 25%
# covers it. The Linux machine runs at a locked clock and uses the cache as it is.
const BAND_MARGIN = 1.25
const BAND = Sys.isapple()

# Whether PureXC's time `tp` of cell `key` is within BAND_MARGIN of a target against a cached time.
function in_band(cache, key, tp)
    isnothing(cache) && return false
    return any(("libxc", "rustxc")) do arm
        e = get(get(cache["cells"], arm, Dict{String, Any}()), key, nothing)
        !isnothing(e) && e["status"] == "available" && median(Float64.(e["seconds"])) / tp < BAND_MARGIN * target(arm)
    end
end

# The mode of cell `key` in a round and the references among `refs` that time it there, from
# PureXC's time `tp` of the round.
function cell_plan(cache, plan, key, tp, refs; band = BAND)
    b = band && in_band(cache, key, tp)
    return b ? "back to back" : "plan", [arm for arm in refs if b || key in plan[arm]]
end

# Starts the child of `arm` and waits for its READY line; `spawn_child` and `await_child` are the two halves.
function start_child(arm, npoints)
    p = spawn_child(arm, npoints)
    return await_child(p, arm)
end

spawn_child(arm, npoints) = open(addenv(`$(Base.julia_cmd()) -t 1 --project=$(@__DIR__) $(@__FILE__) --child $arm $npoints`, "OMP_NUM_THREADS" => "1"), "r+")

function await_child(p, arm)
    try
        ready = false
        while !ready && !eof(p)
            ready = readline(p) == "READY"
        end
        ready || error(ARM_NAMES[arm], " child ended before it was ready")
    catch
        reap_children((p,))
        rethrow()
    end
    return p
end

# Runs each cell of `keys` through child `p` of `arm` once, untimed, so that the compilation and
# first touch of the cell are paid before any round. `warmed[arm]` holds the cells already run.
function warm_child!(res, p, arm, warmed, keys)
    for c in cells()
        key = cell_key(c.functional, c.spin, c.order, c.precision)
        (key in keys && !(key in warmed[arm])) || continue
        println(p, "WARM\t", join((c.functional, c.spin, c.order, c.precision), '\t'))
        flush(p)
        read_child!(res, p, arm, true)
        push!(warmed[arm], key)
    end
    return
end

# What `read_child!` collects from a child in a round.
no_results() = (;
    results = Dict{String, NTuple{3, Float64}}(), forms = Dict{String, String}(), samples = Dict{String, Vector{Float64}}(),
    pops = Dict{String, Vector{Int}}(), pkgs = Dict{String, String}(), modes = Dict{String, String}(), spent = Dict{String, Float64}(), shared = Dict{String, String}(),
    digests = Dict{String, NTuple{2, String}}(), cpus = Dict{String, NamedTuple}(),
)

# The digest of the points of the cell `c` in the results `r`; of its Float64 cell where it takes that cell's time (`shared`).
points_of(r, c, shared) = r.digests[c.functional * " " * c.spin][c.precision == "Float64" || !isnothing(shared) ? 1 : 2]

# The names of functionals in the math files that `name` is made of, itself included: those in the file of `name`, in the files
# of these, and so on. A name in a file need not be used, so this may name too many.
function reached_names(name, texts)
    seen, todo = Set{String}(), [String(name)]
    while !isempty(todo)
        n = pop!(todo)
        n in seen && continue
        push!(seen, n)
        own = filter(t -> occursin(Regex("^name = \"$n\"|^\\[variant\\.$n\\]", "m"), t), texts)
        foreach(t -> append!(todo, String[m.match for m in eachmatch(r"[a-z][a-z0-9_]*_(?:xc|x|c|k)\b", t)]), own)
    end
    return seen
end

# The lines of `gen/density_thresholds.txt` at a PureXC commit, or in the working tree at `nothing`, for a generated functional
# and all it is made of: a sum has the thresholds of its terms. A commit without the file has 1e-15 for all.
function thresholds_at(name, commit)
    root = git(@__DIR__, "rev-parse", "--show-toplevel")
    file = "PureXC/gen/density_thresholds.txt"
    text = if isnothing(commit)
        read(joinpath(root, file), String)
    else
        success(pipeline(`git -C $root cat-file -e $(commit * "^{commit}")`; stderr = devnull)) || error("the commit ", commit, " of a stored reference of ", name, " is not in this repository")
        isempty(git(root, "ls-tree", "--name-only", commit, "--", file)) ? "" : git(root, "show", commit * ":" * file)
    end
    math = joinpath(root, "PureXC", "math")
    texts = [read(joinpath(d, f), String) for (d, _, fs) in walkdir(math) for f in fs if endswith(f, ".toml")]
    names = reached_names(name, texts)
    return sort!([l for l in split(text, '\n') if first(split(l, ' ')) in names])
end

# Refuses the stored time of the cell `c` by `arm` if it was measured on other points than those PureXC takes in the results
# `r`. An entry without a digest is refused if the threshold of a generated functional or of one it is made of, above which the
# points lie, has changed since its commit.
function check_cached_points(cache, arm, c, r)
    key = cell_key(c.functional, c.spin, c.order, c.precision)
    e = isnothing(cache) ? nothing : get(cache["cells"][arm], key, nothing)
    (isnothing(e) || e["status"] != "available") && return
    stored, now = get(e, "points_digest", nothing), points_of(r, c, get(e, "shared_with", nothing))
    again = "; time the reference again"
    if isnothing(stored)
        c.functional in FUNCTIONALS && return
        old, new = thresholds_at(c.functional, first(split(e["source"]["purexc_commit"], '-'))), thresholds_at(c.functional, nothing)
        old == new || error(key, ": the stored time of ", ARM_NAMES[arm], " is from points above other density thresholds: ", join(symdiff(old, new), ", "), again)
    else
        stored == now || error(key, ": the stored time of ", ARM_NAMES[arm], " is from the points ", stored, ", this run takes ", now, again)
    end
    return
end

# One round. The child of each arm (`procs`, started on first use and kept alive for all rounds)
# runs the round's cells; the arms of `order` are those timed. Each cell is timed by PureXC first,
# then by the references back to back in the round's order: a reference times the cells of its
# plan, and on macOS also every cell `in_band` of that round, so that a speed-up divides times from
# the same machine state. `modes[cell]` is "back to back" where the references were timed beside
# PureXC in the round because of the band, and "plan" otherwise. PureXC runs the cells once untimed
# (`warm_child!`) before the first round that includes them; a reference compiles nothing but the call.
function run_round(order, npoints, plan, cache, procs, warmed; limited = false)
    for arm in order
        haskey(procs, arm) || (procs[arm] = start_child(arm, npoints))
    end
    res = Dict(arm => no_results() for arm in order)
    t0 = time()
    allkeys = Set(cell_key(c.functional, c.spin, c.order, c.precision) for c in cells())
    warm_child!(res["purexc"], procs["purexc"], "purexc", warmed, allkeys)
    @printf("  PureXC warm-up %.1f s\n", time() - t0)
    t0 = time()
    refs = filter(!=("purexc"), order)
    for c in cells()
        limited && in_time(res)
        key = cell_key(c.functional, c.spin, c.order, c.precision)
        line = join((c.functional, c.spin, c.order, c.precision), '\t')
        println(procs["purexc"], line)
        flush(procs["purexc"])
        read_child!(res["purexc"], procs["purexc"], "purexc", true)
        foreach(arm -> key in plan[arm] || check_cached_points(cache, arm, c, res["purexc"]), REFERENCES)
        mode, arms = cell_plan(cache, plan, key, res["purexc"].results[key][1], refs)
        res["purexc"].modes[key] = mode
        for arm in arms
            println(procs[arm], line)
            flush(procs[arm])
            read_child!(res[arm], procs[arm], arm, true)
        end
    end
    @printf("  cells %.1f s\n", time() - t0)
    for arm in order
        println(procs[arm], "PKG")
        flush(procs[arm])
        read_child!(res[arm], procs[arm], arm, true)
    end
    return res
end

calibrations(r) = Dict(k => [v[2], v[3]] for (k, v) in r)

# The probes of every cell, from a child of their own: (; host, cells).
function run_probes(npoints)
    cmd = `$(Base.julia_cmd()) -t 1 --project=$(@__DIR__) $(@__FILE__) --probe-child $npoints`
    host = nothing
    cells = Dict{String, Any}()
    for line in split(withenv(() -> read(cmd, String), "OMP_NUM_THREADS" => "1"), '\n')
        f = split(line, '\t')
        f[1] == "HOST" && (host = JSON.parse(f[2]))
        f[1] == "PROBE" && (cells[f[2]] = JSON.parse(f[3]))
    end
    return (;
        method = "outside the rounds, in a child of its own with one thread, on each cell's PureXC points: each pass of xc_evaluate! and the full call the median over $PASS_ROUNDS interleaved rounds of one call each, the order rotating, after $PASS_WARMUPS warm-up calls of each; validation_plus_loop_over_full is the median over the rounds of the ratio; the vector width read from the optimized LLVM IR of _evaluate_points! (see PureXC/bench/passes.jl)",
        host, cells,
    )
end

function print_probes(probes)
    t = probes.host
    println("probes: CPU ", t["cpu_name"], ", ISA level ", t["isa_level"], ", --cpu-target ", t["cpu_target"])
    num(v) = v isa Real ? @sprintf("%7.3f", v) : lpad(v, 7)
    for key in sort!(collect(keys(probes.cells)))
        c = probes.cells[key]
        ns = c["ns_per_point"]
        @printf(
            "%-36s full %s  validation %s  raise %s (%s)  loop %s ns/pt  sum/full %.3f  widest %s, arithmetic %s\n",
            key, num(ns["full"]), num(ns["validation"]), num(ns["raise test"]), c["raise_test_mode"], num(ns["point loop"]),
            c["validation_plus_loop_over_full"], c["vector_width"]["widest"], c["vector_width"]["arithmetic"],
        )
    end
    return
end

# `--probes`: the probes alone, recorded without rounds.
function probes_driver()
    root = haskey(ENV, "PUREXC_SPEED_COMMIT") ? "" : git(@__DIR__, "rev-parse", "--show-toplevel")
    npoints = parse(Int, get(ENV, "PUREXC_SPEED_POINTS", "1000000"))
    out = get(ENV, "PUREXC_SPEED_OUT", tempname() * "_purexc_probes.json")
    head = commit_label(root)
    println("PureXC at ", head, ", ", npoints, " points, probes only")
    flush(stdout)
    probes = run_probes(npoints)
    doc = (;
        schema = "purexc-probes-v1", population = POPULATION, hardware = hardware(), os = string(Sys.KERNEL),
        julia_version = string(VERSION), purexc_commit = head, threads = 1, points = npoints, seed = SEED, probes,
    )
    open(io -> (JSON.json(io, doc; pretty = true); println(io)), out, "w")
    print_probes(probes)
    println("results written to ", out)
    return
end

const ARM_NAMES = Dict("purexc" => "PureXC", "libxc" => "Libxc", "rustxc" => "rustxc")

function discard_reason(sw0, sw1)
    sw1 > sw0 + 1 && return "swap usage grew during the round"
    return nothing
end

function cells()
    return [
        (; functional = n, spin = string(s), order = k, precision = p)
            for n in selected_functionals() for s in spins() for p in ("Float64", "Float32") for k in orders(n)
            if isempty(ONLY_CELLS) || cell_key(n, string(s), k, p) in ONLY_CELLS
    ]
end

target(arm) = arm == "libxc" ? LIBXC_TARGET : RUSTXC_TARGET

# Every cell is gated: against each reference that evaluates it, its median speed-up over the kept
# rounds must reach the reference's target. A cell that is not available against rustxc has no
# speed-up there and is gated against Libxc only.
function summarize(kept, cache, plan, retimed; points = nothing)
    cached(arm, key) = isnothing(cache) ? nothing : get(get(cache["cells"], arm, Dict{String, Any}()), key, nothing)
    # The speed-ups of one round each, from reference seconds `t` (one per round, or the cached
    # median repeated).
    function available(arm, s, t, forms)
        goal = arm == "rustxc" ? (; goal = RUSTXC_GOAL, meets_goal = median(s) >= RUSTXC_GOAL) : (;)
        return (;
            status = "available", speedups = s, median = median(s), min = minimum(s), max = maximum(s), seconds = t,
            forms, target = target(arm), pass = median(s) >= target(arm), goal...,
        )
    end
    return map(cells()) do c
        key = cell_key(c.functional, c.spin, c.order, c.precision)
        tp = [r.purexc.results[key][1] for r in kept]
        refs = map(REFERENCES) do arm
            e = cached(arm, key)
            if !(key in plan[arm])
                isnothing(e) && error(key, ": ", ARM_NAMES[arm], " is neither timed in this run nor in the cache")
                reuse = (; reused = true, source = e["source"]["record"] * " " * e["source"]["purexc_commit"], cache_update = false, shared_with = get(e, "shared_with", nothing))
                e["status"] == "not available" &&
                    return arm => (; status = "not available", forms = fill("not available", length(kept)), target = target(arm), pass = nothing, reuse...)
                t = Float64.(e["seconds"])
                # The rounds in which the cell was in the band divide the round's own reference time.
                fresh = [haskey(getfield(r, Symbol(arm)).results, key) for r in kept]
                any(fresh) || return arm => (; available(arm, median(t) ./ tp, t, String.(e["forms"]))..., back_to_back = fresh, reuse...)
                tr = [f ? getfield(r, Symbol(arm)).results[key][1] : median(t) for (f, r) in zip(fresh, kept)]
                forms = [f ? getfield(r, Symbol(arm)).forms[key] : "cached" for (f, r) in zip(fresh, kept)]
                return arm => (; available(arm, tr ./ tp, tr, forms)..., back_to_back = fresh, cached_seconds = t, reuse...)
            end
            timed = (; reused = false, cache_update = isnothing(e) || arm in retimed, samples = [getfield(r, Symbol(arm)).samples[key] for r in kept], points_digest = points_of(getfield(first(kept), Symbol(arm)), c, nothing))
            forms = [getfield(r, Symbol(arm)).forms[key] for r in kept]
            na = forms .== "not available"
            any(na) && !all(na) && error(key, ": ", ARM_NAMES[arm], " is not available in some rounds only")
            all(na) && return arm => (; status = "not available", forms, target = target(arm), pass = nothing, timed...)
            t = [getfield(r, Symbol(arm)).results[key][1] for r in kept]
            arm => (; available(arm, t ./ tp, t, forms)..., timed...)
        end
        rounds = Dict{String, Int}("purexc" => length(tp), (arm => r.status == "available" ? length(get(r, :cached_seconds, r.seconds)) : 0 for (arm, r) in refs)...)
        (; c..., points, rounds, gated = true, purexc_s = tp, purexc_samples = [r.purexc.samples[key] for r in kept], modes = [r.purexc.modes[key] for r in kept], references = Dict(refs), pass = all(last(x).pass !== false for x in refs))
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

function load_reference_cache(npoints, libxc)
    path = reference_cache_path(hardware())
    isfile(path) || return nothing
    cache = JSON.parsefile(path)
    check_cache_run(cache, path; points = npoints, seed = SEED, population = POPULATION, libxc = (libxc.version, libxc.build), rustxc = isempty(RUSTXC_LIB) ? nothing : RUSTXC_COMMIT)
    return cache
end

check_keys() = [k for k in (cell_key(c...) for c in CHECK_CELLS) if k in Set(cell_key(c.functional, c.spin, c.order, c.precision) for c in cells())]

# The cells each reference arm times: every cell when there is no cache or the arm is re-timed;
# otherwise the cells the cache lacks and the check cells the cache holds as available.
function reference_plan(cache, retimed)
    all_keys = [cell_key(c.functional, c.spin, c.order, c.precision) for c in cells()]
    return Dict(
        arm => begin
            cached = isnothing(cache) ? Dict{String, Any}() : get(cache["cells"], arm, Dict{String, Any}())
            full = isnothing(cache) || arm in retimed
            checks = Set(check_keys())
            Set(
                k for k in all_keys
                    if full || !haskey(cached, k) || (k in checks && cached[k]["status"] == "available")
            )
        end for arm in REFERENCES
    )
end

# The reference arms that drifted from the cache, by either rule (a re-timed arm is not checked):
# the median of the arm's calibration over this run's cells differs from the median of the cached
# cells' calibration by more than CAL_PAIR_TOLERANCE, or the median over the kept rounds of a check
# cell differs from its cached median by more than CAL_WITHIN_TOLERANCE. One line names the rule.
function drifted_arms(cache, retimed, kept)
    drifted = String[]
    isnothing(cache) && return drifted
    for arm in REFERENCES
        # At a tolerance of 1 or more the rule is off, and a run may time no reference cell.
        (arm in retimed || CAL_PAIR_TOLERANCE >= 1) && continue
        cells_of_arm = cache["cells"][arm]
        reason = nothing
        cached_cal = [Float64(e["calibration_s"]) for e in values(cells_of_arm) if haskey(e, "calibration_s")]
        if !isempty(cached_cal)
            cal = [c for r in kept for v in values(getfield(r, Symbol(arm)).results) for c in v[2:3]]
            isempty(cal) && error("$(ARM_NAMES[arm]) timed no cell, so its drift from the cache cannot be checked: PUREXC_SPEED_ONLY must include a functional of CHECK_CELLS ($(join(unique(first.(CHECK_CELLS)), ", "))) or a cell the cache lacks")
            now_cal = median(cal)
            d = now_cal / median(cached_cal) - 1
            abs(d) > CAL_PAIR_TOLERANCE &&
                (reason = @sprintf("calibration median %.6g s, cached %.6g s, differ by %.2f%% (tolerance %.0f%%)", now_cal, median(cached_cal), 100 * d, 100 * CAL_PAIR_TOLERANCE))
        end
        for key in check_keys()
            isnothing(reason) || break
            e = get(cells_of_arm, key, nothing)
            (isnothing(e) || e["status"] != "available") && continue
            t = median([getfield(r, Symbol(arm)).results[key][1] for r in kept])
            d = t / median(Float64.(e["seconds"])) - 1
            abs(d) > CAL_WITHIN_TOLERANCE &&
                (reason = @sprintf("check cell %s median %.6g s, cached %.6g s, differ by %.2f%% (tolerance %.0f%%)", key, t, median(Float64.(e["seconds"])), 100 * d, 100 * CAL_WITHIN_TOLERANCE))
        end
        isnothing(reason) && continue
        println(ARM_NAMES[arm], " drifted: ", reason, "; re-timing every ", ARM_NAMES[arm], " cell")
        flush(stdout)
        push!(drifted, arm)
    end
    return drifted
end

# The version string of the loaded Libxc library and its build label: the configured library's and
# PUREXC_LIBXC_BUILD, or Libxc_jll's and "Libxc_jll <version>".
function libxc_identity(deps)
    isempty(LIBXC_LIB) &&
        return (; version = xclib_version(XCLib(Base.require(Main, :Libxc_jll).libxc_path)), build = "Libxc_jll " * deps["Libxc_jll"])
    return (; version = xclib_version(XCLib(LIBXC_LIB)), build = LIBXC_BUILD)
end

# The children of the arms live from their first round to the end of the run; they are reaped
# on every way out.
function driver_main()
    procs = Dict{String, Base.Process}()
    try
        driver_run(procs)
    finally
        reap_children(procs)
    end
    return
end

function driver_run(procs)
    t0 = time()
    warmed = Dict(arm => Set{String}() for arm in ARMS)
    isempty(LIBXC_LIB) || !isempty(LIBXC_BUILD) ||
        error("PUREXC_LIBXC_LIB is set but PUREXC_LIBXC_BUILD is not: set it to the build label of the library, for example \"7.0.0_O3_march=native\"")
    occursin(r"\s", LIBXC_BUILD) && error("PUREXC_LIBXC_BUILD must not contain spaces (remote_speed.sh passes it as one word): ", repr(LIBXC_BUILD))
    isempty(RUSTXC_LIB) || !isempty(RUSTXC_COMMIT) ||
        error("PUREXC_RUSTXC_LIB is set but PUREXC_RUSTXC_COMMIT is not: set it to the rustxc commit the library was built from")
    root = haskey(ENV, "PUREXC_SPEED_COMMIT") ? "" : git(@__DIR__, "rev-parse", "--show-toplevel")
    nrounds = parse(Int, get(ENV, "PUREXC_SPEED_ROUNDS", string(length(ARMS) * cld(7, length(ARMS)))))
    REFERENCES_ONLY && !SPLIT && error("PUREXC_SPEED_REFERENCES_ONLY needs PUREXC_SPEED_SPLIT")
    SCREEN && (!SPLIT || REFERENCES_ONLY) && error("PUREXC_SPEED_SCREEN needs PUREXC_SPEED_SPLIT and excludes PUREXC_SPEED_REFERENCES_ONLY")
    nrounds > 0 && nrounds % length(ARMS) == 0 ||
        error("PUREXC_SPEED_ROUNDS must be a multiple of the number of arms (", length(ARMS), "), got ", nrounds)
    npoints = parse(Int, get(ENV, "PUREXC_SPEED_POINTS", "1000000"))
    out = get(ENV, "PUREXC_SPEED_OUT", tempname() * "_libxc_speed.json")
    head = commit_label(root)
    println("PureXC at ", head, ", ", npoints, " points, ", nrounds, " rounds, arms ", join(ARMS, ", "))
    isempty(RUSTXC_LIB) && println("rustxc: not configured (PUREXC_RUSTXC_LIB is unset); this is not a gate run")
    flush(stdout)
    deps = Dict(v.name => string(v.version) for (_, v) in Pkg.dependencies() if !isnothing(v.version))
    libxc = libxc_identity(deps)
    println("Libxc arm: ", isempty(LIBXC_LIB) ? "Libxc.jl with Libxc_jll" : LIBXC_LIB, ", version ", libxc.version, ", build ", libxc.build)
    cache = RETIME || SCREEN ? nothing : load_reference_cache(npoints, libxc)
    RETIME && println("reference-time cache ignored: every cell of every arm is timed")
    isnothing(cache) || println("reference-time cache: ", length(cache["cells"]["libxc"]), " Libxc and ", length(cache["cells"]["rustxc"]), " rustxc cells")
    isempty(SELFCHECKS_PASSED) ? run_selfchecks() : println("self-checks left out: ", SELFCHECKS_PASSED)
    @printf("self-checks done after %.1f s\n", time() - t0)
    setup = (; nrounds, npoints, head, deps, libxc, cache)
    SCREEN ? time_screen(out, t0, procs, warmed, setup) : SPLIT ? time_split(out, t0, procs, warmed, setup) : time_rounds(out, procs, warmed, setup)
    return
end

# With PUREXC_SPEED_SPLIT: a complete record per functional, `<name>.json` in the directory `out`. A functional that
# has one there is left out, so that a run that was stopped goes on where it ended. One that throws leaves
# `<name>.failed` with the error and ends the run; the next run leaves it out.
function time_split(out, t0, procs, warmed, setup)
    mkpath(out)
    recorded(name) = isfile(joinpath(out, name * ".json")) || isfile(joinpath(out, name * ".failed"))
    left = filter(!recorded, run_functionals())
    for (i, name) in enumerate(left)
        if time() - t0 > STOP_AFTER
            println("stopped after ", round(Int, time() - t0), " s; ", length(left) - i + 1, " functionals left")
            return
        end
        CURRENT[] = name
        t = time()
        part = joinpath(out, name * ".part")
        try
            REFERENCES_ONLY ? time_references(part, procs, setup) : time_rounds(part, procs, warmed, setup)
        catch err
            open(io -> showerror(io, err, catch_backtrace()), joinpath(out, name * ".failed"), "w")
            rethrow()
        end
        mv(part, joinpath(out, name * ".json"))
        @printf("functional %s took %.1f s\n", name, time() - t)
        flush(stdout)
    end
    println("nothing left")
    return
end

# With PUREXC_SPEED_SCREEN: the functionals in batches of WORKERS. PureXC's child of each functional of a batch compiles and
# runs its cells once, side by side with the others and with the references' populations; when all have answered, the
# functionals are timed one after the other, with the machine to themselves: the references first (`time_references`),
# then PureXC's rounds, whose speed-ups are against those times. Files and errors as in `time_split`.
function time_screen(out, t0, procs, warmed, setup)
    mkpath(out)
    recorded(name) = isfile(joinpath(out, name * ".json")) || isfile(joinpath(out, name * ".failed"))
    left = filter(!recorded, run_functionals())
    worker(j) = "purexc $j"
    done = 0
    for batch in Iterators.partition(left, WORKERS)
        if time() - t0 > STOP_AFTER
            println("stopped after ", round(Int, time() - t0), " s; ", length(left) - done, " functionals left")
            return
        end
        t = time()
        started = [worker(j) => "purexc" for j in eachindex(batch)]
        append!(started, arm => arm for arm in REFERENCES)
        filter!(s -> !haskey(procs, first(s)), started)
        for (key, arm) in started
            procs[key] = spawn_child(arm, setup.npoints)
        end
        foreach(((key, arm),) -> await_child(procs[key], arm), started)
        asked = map(enumerate(batch)) do (j, name)
            CURRENT[] = name
            keys = [cell_key(c.functional, c.spin, c.order, c.precision) for c in cells()]
            for c in cells()
                println(procs[worker(j)], "WARM\t", join((c.functional, c.spin, c.order, c.precision), '\t'))
            end
            flush(procs[worker(j)])
            keys
        end
        for arm in REFERENCES
            println(procs[arm], "PREP\t", join(batch, ','))
            flush(procs[arm])
        end
        for (j, keys) in enumerate(asked)
            res = no_results()
            foreach(_ -> read_child!(res, procs[worker(j)], "purexc", true), keys)
            union!(warmed["purexc"], keys)
        end
        foreach(arm -> read_child!(no_results(), procs[arm], arm, true), REFERENCES)
        @printf("prepared %s in %.1f s\n", join(batch, ", "), time() - t)
        for (j, name) in enumerate(batch)
            CURRENT[] = name
            t = time()
            procs["purexc"] = procs[worker(j)]
            part, refs = joinpath(out, name * ".part"), joinpath(out, name * ".refs.part")
            DEADLINE[] = t + FUNCTIONAL_LIMIT
            try
                time_references(refs, procs, setup)
                cache, _ = merged_cache(nothing, JSON.parsefile(refs))
                time_rounds(part, procs, warmed, merge(setup, (; cache)))
            catch err
                open(joinpath(out, name * ".failed"), "w") do io
                    err isa TooSlow ? showerror(io, err) : showerror(io, err, catch_backtrace())
                end
                err isa TooSlow || rethrow()
                isfile(refs) && mv(refs, joinpath(out, name * ".refs.json"))
                done += 1
                @printf("functional %s too slow, stopped after %.1f s\n", name, time() - t)
                flush(stdout)
                continue
            end
            mv(refs, joinpath(out, name * ".refs.json"))
            mv(part, joinpath(out, name * ".json"))
            done += 1
            @printf("functional %s took %.1f s\n", name, time() - t)
            flush(stdout)
        end
    end
    println("nothing left")
    return
end

# Whether a reference's Float64 time serves the Float32 cell too. A reference has no Float32 form: both cells call the same
# Float64 kernel, on draws from the two populations of the functional and spin case. `pop` is the numbers of points of the
# grid, the Float64 and the Float32 population; the times are taken apart where the Float32 population lacks more than a tenth of the
# other's points, because the remaining points could then take other branches.
shares_reference(pop) = 10 * pop[3] >= 9 * pop[2]

# Takes the results of the Float64 cell of `c` in `r` for its Float32 cell, if the populations allow it and `r` has them.
function share_float64!(r, c)
    c.precision == "Float32" || return false
    from = cell_key(c.functional, c.spin, c.order, "Float64")
    haskey(r.results, from) && shares_reference(r.pops[c.functional * " " * c.spin]) || return false
    key = cell_key(c.functional, c.spin, c.order, c.precision)
    for d in (r.results, r.forms, r.samples)
        d[key] = d[from]
    end
    r.shared[key] = from
    return true
end

# The references alone on the cells of the selected functionals that the cache lacks, back to back in `nrounds` rounds in
# an order that rotates; a round in which swap use grew is run again. The record at `out` has the fields that
# `update_reference_cache.jl` reads.
function time_references(out, procs, (; nrounds, npoints, head, libxc, cache))
    plan = reference_plan(cache, Set{String}())
    rounds = Any[]
    discards = 0
    while length(rounds) < nrounds
        order = filter(arm -> !isempty(plan[arm]) && timed_in(arm, length(rounds) + 1), circshift(collect(REFERENCES), length(rounds)))
        foreach(arm -> haskey(procs, arm) || (procs[arm] = start_child(arm, npoints)), order)
        l = wait_for_load()
        sw0 = swap_used_mb()
        res = Dict(arm => no_results() for arm in REFERENCES)
        for c in cells(), arm in order
            cell_key(c.functional, c.spin, c.order, c.precision) in plan[arm] || continue
            once_is_enough(rounds, arm, cell_key(c.functional, c.spin, c.order, c.precision)) && continue
            share_float64!(res[arm], c) && continue
            isempty(rounds) && in_time(res)
            println(procs[arm], join((c.functional, c.spin, c.order, c.precision), '\t'))
            flush(procs[arm])
            read_child!(res[arm], procs[arm], arm, true)
        end
        sw1 = swap_used_mb()
        if !isnothing(discard_reason(sw0, sw1))
            discards += 1
            println("round discarded: ", discard_reason(sw0, sw1))
            discards < MAX_DISCARDS || error(discards, " discards (swap growth): the machine is too busy")
            continue
        end
        push!(rounds, (; order = join(order, ','), load_at_start = l, swap_before_mb = sw0, swap_after_mb = sw1, res))
    end
    function reference(arm, key, c)
        timed = [r.res[arm] for r in rounds if haskey(r.res[arm].results, key)]
        forms = [r.forms[key] for r in timed]
        available = all(!=("not available"), forms)
        return (;
            status = available ? "available" : "not available", seconds = available ? [r.results[key][1] for r in timed] : Float64[],
            forms, samples = [r.samples[key] for r in timed], rounds = length(timed), reused = false, cache_update = true,
            shared_with = get(first(timed).shared, key, nothing), points_digest = points_of(first(timed), c, get(first(timed).shared, key, nothing)),
        )
    end
    doc = (;
        schema = "purexc-reference-run-v1", population = POPULATION, hardware = hardware(), os = string(Sys.KERNEL), julia_version = string(VERSION),
        purexc_commit = head, libxc_version = libxc.version, libxc_build = libxc.build, rustxc_commit = isempty(RUSTXC_LIB) ? nothing : RUSTXC_COMMIT,
        points = npoints, seed = SEED, seconds_per_cell = SECONDS, rounds_requested = nrounds, complete = true,
        rounds = [
            (; r.order, r.load_at_start, r.swap_before_mb, r.swap_after_mb, calibration_s = Dict(arm => calibrations(r.res[arm].results) for arm in REFERENCES), spent_s = Dict(arm => r.res[arm].spent for arm in REFERENCES), cpu = Dict(arm => r.res[arm].cpus for arm in REFERENCES))
                for r in rounds
        ],
        cells = map(cells()) do c
            key = cell_key(c.functional, c.spin, c.order, c.precision)
            (; c..., references = Dict(arm => reference(arm, key, c) for arm in REFERENCES if key in plan[arm] && any(i -> timed_in(arm, i), 1:nrounds)))
        end,
    )
    open(io -> (JSON.json(io, doc; pretty = true); println(io)), out, "w")
    return
end

# The kept rounds of the selected functionals and their record at `out`.
function time_rounds(out, procs, warmed, (; nrounds, npoints, head, deps, libxc, cache))
    kept = Any[]
    discarded = Any[]
    last = Dict{String, Any}()
    sw_first = swap_used_mb()
    pkg(arm, name) = get(get(last, arm, (; pkgs = Dict())).pkgs, name, nothing)
    retimed = Set{String}()
    plan = Dict{String, Set{String}}()
    write_doc = function (sw_last)
        doc = (;
            schema = "purexc-libxc-speed-v2", population = POPULATION, hardware = hardware(), os = string(Sys.KERNEL),
            julia_version = string(VERSION), purexc_commit = head,
            purexc_version = pkg("purexc", "PureXC"), puretaylor_version = pkg("purexc", "PureTaylor"),
            libxc_jl_version = deps["Libxc"], libxc_jll_version = deps["Libxc_jll"], libxc_version = libxc.version, libxc_build = libxc.build,
            libxc_arm = isempty(LIBXC_LIB) ? "Libxc.jl" : "shared library called through Libxc's public C functions",
            rustxc = isempty(RUSTXC_LIB) ? "not configured" : "shared library called through Libxc's public C functions",
            gate_run = !isempty(RUSTXC_LIB),
            rounds_requested = nrounds, rounds_kept = length(kept), complete = length(kept) == nrounds,
            self_checks = (isempty(SELFCHECKS_PASSED) ? "passed before the rounds: " : "left out in this part (" * SELFCHECKS_PASSED * "); they are: ") * (isempty(LIBXC_LIB) ? "" : "the configured Libxc's outputs at the same points within $SELFCHECK_RTOL of Libxc.jl's; ") * (isempty(RUSTXC_LIB) ? "" : "rustxc's outputs at three points of lda_x, pbe_x and pbe_c within $SELFCHECK_RTOL of Libxc's, relative to the largest magnitude of the output field at the point; the probe reports $SELFCHECK_ABSENT not available; ") * "the components arm of pbe equals gga_x_pbe + gga_c_pbe; the meta-GGA self-check points have τ ≥ τ^W and the Libxc arm leaves the Laplacian outputs of mgga_x_tpss and mgga_c_tpss at 0; remote_speed.sh refuses each unset variable; on $PASS_CHECK_POINTS points of three cells the validation pass and the point loop add up to the full call within $(100 * PASS_CHECK_TOLERANCE)%; the vector-width probe reports a vector of double for lda_x and scalar for a loop-carried recurrence; the per-pass probe throws without the point loop",
            rustxc_commit = isempty(RUSTXC_LIB) ? nothing : RUSTXC_COMMIT,
            chairmarks_version = pkg("purexc", "Chairmarks"),
            threads = 1, omp_num_threads = 1, points = npoints, seed = SEED,
            seconds_per_cell = SECONDS,
            samples_per_case = "per cell and arm, in `purexc_samples` and each reference's `samples` (one list per kept round; absent for a cached reference): the seconds of every Chairmarks sample of the median, one for a case taking over $(2 * SECONDS) s",
            speedup = "reference time / PureXC time per round; above 1 means PureXC is faster",
            gate = "every cell, Float64 and Float32: median speed-up over the kept rounds at least $LIBXC_TARGET against Libxc and at least $RUSTXC_TARGET against rustxc; the rustxc goal of $RUSTXC_GOAL is reported per cell; a cell not available against rustxc is gated against Libxc only; Float32 cells against the references' Float64 time on the same points" * (isempty(RUSTXC_LIB) ? "; rustxc not configured, so this is not a gate run" : ""),
            composites = "a reference's time of pbe, b3lyp, b2plyp, dsd_pbep86 and mpw2plyp is that of its faster form: its own functional (native) or the component functionals with PureXC's Float64 weights, including the weighted sum (components)",
            order = "the arm order rotates by one from kept round to kept round; the kept rounds are a multiple of the number of arms, so each arm runs first equally often",
            max_load = Sys.islinux() ? MAX_LOAD : nothing,
            calibration = "seconds of a fixed scalar loop before and after each cell; recorded, never a reason to discard a round",
            cpu = "per round, arm and cell: the number of the CPU before and after the timing, and the busy share of the other hardware threads of its core meanwhile (Linux); recorded, never a reason to discard a round",
            populations = get(last, "purexc", (; pops = Dict())).pops,
            populations_columns = ["grid points", "above (Float64 cells)", "above in Float32 too (Float32 cells)"],
            swap_first_start_mb = sw_first, swap_last_end_mb = sw_last,
            rounds = [
                (; r.round, r.order, r.load_at_start, r.swap_before_mb, r.swap_after_mb, calibration_s = Dict(arm => calibrations(getfield(r, Symbol(arm)).results) for arm in ARMS), cpu = Dict(arm => getfield(r, Symbol(arm)).cpus for arm in ARMS))
                    for r in kept
            ],
            discarded_rounds = discarded,
            reference_cache = (; used = !isnothing(cache), retime_override = RETIME, retimed_arms = sort!(collect(retimed)), check_cells = [cell_key(c...) for c in CHECK_CELLS]),
            cells = isempty(kept) ? [] : summarize(kept, cache, plan, retimed; points = npoints),
        )
        open(io -> (JSON.json(io, doc; pretty = true); println(io)), out, "w")
        return doc
    end
    attempt = 0
    while true
        plan = reference_plan(cache, retimed)
        for arm in REFERENCES
            println(ARM_NAMES[arm], ": timing ", length(plan[arm]), " of ", length(cells()), " cells", arm in retimed ? " (re-time)" : "")
        end
        while length(kept) < nrounds
            attempt += 1
            # The order follows the kept rounds, so a rerun of a discarded round keeps its order.
            order = [a for a in circshift(collect(ARMS), length(kept)) if a == "purexc" || BAND || !isempty(plan[a])]
            l = wait_for_load()
            sw0 = swap_used_mb()
            r = Dict{String, Any}(run_round(order, npoints, plan, cache, procs, warmed; limited = isempty(kept)))
            for arm in ARMS
                haskey(r, arm) ? (last[arm] = r[arm]) : (r[arm] = no_results())
            end
            sw1 = swap_used_mb()
            orderstr = join((ARM_NAMES[a] for a in order), ",")
            reason = discard_reason(sw0, sw1)
            if !isnothing(reason)
                println("round discarded: ", reason)
                flush(stdout)
                push!(
                    discarded, (;
                        round = attempt, order = orderstr, reason, load_at_start = l, swap_before_mb = sw0, swap_after_mb = sw1,
                        seconds = Dict(arm => Dict(k => (isnan(v[1]) ? nothing : v[1]) for (k, v) in r[arm].results) for arm in ARMS),
                        calibration_s = Dict(arm => calibrations(r[arm].results) for arm in ARMS),
                    )
                )
                if length(discarded) >= MAX_DISCARDS
                    write_doc(swap_used_mb())
                    println("results written to ", out)
                    error(length(discarded), " discards (swap growth): the machine is too busy")
                end
                continue
            end
            push!(kept, (; round = attempt, order = orderstr, load_at_start = l, swap_before_mb = sw0, swap_after_mb = sw1, (Symbol(arm) => r[arm] for arm in ARMS)...))
            isone(length(kept)) && (nrounds = rounds_to_keep(nrounds, all(isempty, values(plan)), r["purexc"].samples))
            time() > DEADLINE[] && (nrounds = length(kept))
            @printf("round %d kept (%s)\n", length(kept), orderstr)
            flush(stdout)
            write_doc(swap_used_mb())
        end
        drifted = drifted_arms(cache, retimed, kept)
        isempty(drifted) && break
        union!(retimed, drifted)
        empty!(kept)
    end
    sw_last = swap_used_mb()
    doc = write_doc(sw_last)
    for c in doc.cells
        @printf("%-13s %-10s k=%d %-7s", c.functional, c.spin, c.order, c.precision)
        for arm in REFERENCES
            s = c.references[arm]
            if s.status == "not available"
                @printf("  %s not available%s", ARM_NAMES[arm], s.reused ? " (cached)" : "")
                continue
            end
            @printf("  %s median %6.3f min %6.3f max %6.3f%s", ARM_NAMES[arm], s.median, s.min, s.max, !s.reused ? "" : any(s.back_to_back) ? @sprintf(" (cached, %d back to back)", count(s.back_to_back)) : " (cached)")
            s.pass || print(" FAIL")
            arm == "rustxc" && !s.meets_goal && print(" (below goal ", RUSTXC_GOAL, ")")
        end
        println()
    end
    nfail = count(c -> !c.pass, doc.cells)
    isempty(RUSTXC_LIB) && println("rustxc not configured: not a gate run")
    println(nfail, " of ", length(doc.cells), " cells below a target")
    @printf("%d rounds kept, %d discarded; swap at start %.2f MB, at end %.2f MB\n", length(kept), length(discarded), sw_first, sw_last)
    println("results written to ", out)
    return
end

# Included from another script (abspath(PROGRAM_FILE) differs), it only defines the functions.
if abspath(PROGRAM_FILE) != @__FILE__
elseif !isempty(ARGS) && ARGS[1] in ("--child", "--selfcheck", "--probe-child")
    # Loaded at top level, so that the code compiled after this sees their methods.
    const PX = Base.require(Main, :PureXC)
    include(joinpath(@__DIR__, "..", "test", "libxc", "grid.jl"))
    const LX = ARGS[1] != "--probe-child" && (ARGS[2] == "libxcjl" || ARGS[2] == "libxc" && isempty(LIBXC_LIB)) ? Base.require(Main, :Libxc) : nothing
    if ARGS[1] == "--child"
        Base.invokelatest(child_main, PX, LX, ARGS[2], parse(Int, ARGS[3]))
    elseif ARGS[1] == "--probe-child"
        Base.invokelatest(probes_main, PX, parse(Int, ARGS[2]))
    elseif ARGS[2] == "passes"
        Base.invokelatest(selfcheck_passes, PX)
    else
        Base.invokelatest(selfcheck_main, PX, LX, ARGS[2])
    end
elseif ARGS == ["--probes"]
    probes_driver()
else
    isempty(ARGS) || error("usage: libxc_speed.jl [--probes]")
    driver_main()
end
