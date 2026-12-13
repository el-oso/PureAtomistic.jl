# The disagreement of rustxc's meta-GGA outputs with Libxc's on the meta-GGA oracle grid
# (`test/libxc/grid.jl`), for mgga_x_tpss and mgga_c_tpss at orders 0 to 2. Not run by the test
# suite. A measured disagreement between the two libraries, not an error of either: which side is
# right is decided against the BigFloat evaluation of the specs.
#
#     PUREXC_RUSTXC_LIB=<path to librustxc> julia --project=PureXC/bench PureXC/test/scans/rustxc_mgga_disagreement.jl
#
# With PUREXC_SCAN_BIGFLOAT=1 it also checks both libraries against BigFloat for mgga_x_tpss
# (`bigfloat_check`, at the end).
#
# Libxc is evaluated through Libxc.jl, rustxc through the C functions of `bench/xclib.jl`, both by
# `reference_run` of `bench/libxc_speed.jl`, on every grid point above the thresholds n_thr = 1e-15,
# σ_thr² = 1.0000000000000052e-40, ε_ζ = 2.220446049250313e-16 and τ_thr = 1e-20 (`is_above`). An
# entry disagrees when it differs from Libxc's by more than 1e-6 of the largest |Libxc entry| of its
# field at the point. Printed: per functional and spin case, the count of points with a disagreeing
# entry, per field; the worst entry of each field; the largest |rustxc Laplacian output| (Libxc
# leaves those untouched, 0); and the outputs of both libraries at EXAMPLES.
#
# Measured with Libxc 7.0.0 and rustxc 7.1.2 on aarch64 (points above / count per field):
#
#   mgga_x_tpss restricted  64452  vrho/zk/vsigma/vtau 0; v2rho2 24156, v2rhosigma 37949,
#                                  v2rhotau 32062, v2sigma2 35939, v2sigmatau 35589, v2tau2 32245
#   mgga_x_tpss polarized  258593  vrho 878; v2rho2 112182, v2rhosigma 164620, v2rhotau 141770,
#                                  v2sigma2 157164, v2sigmatau 156202, v2tau2 142155
#   mgga_c_tpss restricted  64452  zk 1721, vrho 1682, vsigma 3079, vtau 3103; v2rho2 23340,
#                                  v2rhosigma 34293, v2rhotau 42443, v2sigma2 34507,
#                                  v2sigmatau 36137, v2tau2 32422
#   mgga_c_tpss polarized  258593  zk 6488, vrho 7362, vsigma 12274, vtau 11995; v2rho2 109177,
#                                  v2rhosigma 194457, v2rhotau 177346, v2sigma2 192472,
#                                  v2sigmatau 200614, v2tau2 132222
#
# mgga_x_tpss against BigFloat (`bigfloat_check`, Libxc 7.0.0 through Libxc.jl and rustxc as above,
# on x86-64 Linux; points where Libxc is off / rustxc is off / rustxc is off and Libxc is not):
#
#   restricted  every field of orders 0 and 1: 0 / 0 / 0; v2rho2 0 / 24156 / 24156, v2rhosigma
#               0 / 37949 / 37949, v2rhotau 0 / 32062 / 32062, v2sigma2 0 / 35939 / 35939,
#               v2sigmatau 0 / 35589 / 35589, v2tau2 0 / 32245 / 32245
#   polarized   zk, vsigma, vtau 0 / 0 / 0; vrho 878 / 0 / 0; v2rho2 878 / 112182 / 111304,
#               v2rhosigma 878 / 164620 / 163742, v2rhotau 878 / 141770 / 140892, v2sigma2
#               0 / 157164 / 157164, v2sigmatau 0 / 156202 / 156202, v2tau2 0 / 142155 / 142155
#
# rustxc is off at every point of the disagreement counts above, and Libxc is not, except at 878
# polarized points where Libxc is off in vrho and three order-2 fields and rustxc in the order-2
# fields only (section 7 of `mgga/mgga_x_tpss.md` describes Libxc's weak-channel error near full
# polarization; these points were not identified one by one).
#
# rustxc's Laplacian outputs at order 2 reach 8.1e2 (mgga_x_tpss restricted), 1.0e5 (polarized),
# 2.5e1 (mgga_c_tpss restricted) and 5.2e4 (polarized); at order 1, vlapl is 0.
#
# EXAMPLES, Libxc against rustxc:
#   mgga_c_tpss restricted (1e-10, 8.247848177605967e-32, 6.186917114226645e-19):
#     vtau −9.515520407309452e-4 against 0.0
#   mgga_c_tpss polarized ((9.75e-11, 2.5000000000000023e-12),
#     (7.721582163662096e-25, 5.8383055605571465e-27, 4.4143559047834706e-29),
#     (9.908878068545881e-16, 2.2092768371784978e-18)): zk −4.608949265981712e-6 against
#     −1.999074236020421e-5
#   mgga_c_tpss restricted (0.000630957344480193, 1.1211765131224433e-7, 2.234508366667771e-5):
#     v2tau2 6.007481619976159 against −21701.541965620938
#   mgga_c_tpss polarized ((1.1102230246251565e-13, 999.9999999999999),
#     (1.7302994430873503e-31, 3.2427063965815496e-10, 6.077066496460787e11),
#     (1.948260870420786e-19, 7.596788900563233e7)): vsigma_αα 2.2139483109533375e-15 against
#     −9.502412184388644e10

using PureXC, Libxc

const BENCH = joinpath(dirname(dirname(@__DIR__)), "bench")
include(joinpath(dirname(@__DIR__), "libxc", "grid.jl"))
module Bench
    const PX = Main.PureXC
    include(joinpath(Main.BENCH, "libxc_speed.jl"))
end

const RUSTXC = get(ENV, "PUREXC_RUSTXC_LIB", "")
isempty(RUSTXC) && error("set PUREXC_RUSTXC_LIB to rustxc's shared library")
const THRESHOLDS = (; thresholds = PureXC.default_thresholds(Float64, 1.0e-15, 1.0000000000000027e-20, eps(Float64)), tau = 1.0e-20)
const EXAMPLES = (
    (:mgga_c_tpss, (1.0e-10, 8.247848177605967e-32, 6.186917114226645e-19)),
    (
        :mgga_c_tpss, (
            (9.75e-11, 2.5000000000000023e-12), (7.721582163662096e-25, 5.8383055605571465e-27, 4.4143559047834706e-29),
            (9.908878068545881e-16, 2.2092768371784978e-18),
        ),
    ),
    (:mgga_c_tpss, (0.000630957344480193, 1.1211765131224433e-7, 2.234508366667771e-5)),
    (
        :mgga_c_tpss, (
            (1.1102230246251565e-13, 999.9999999999999), (1.7302994430873503e-31, 3.2427063965815496e-10, 6.077066496460787e11),
            (1.948260870420786e-19, 7.596788900563233e7),
        ),
    ),
)

spin_of(p) = p[1] isa Tuple ? :polarized : :restricted

# The outputs of orders 0 to 2 of Libxc (Libxc.jl) and rustxc at the points `pop`.
function outputs(id, spin, pop)
    x = Bench.arrays(pop, eachindex(pop), Float64, spin)
    nspin = spin === :restricted ? 1 : 2
    return map((nothing, Bench.XCLib(RUSTXC))) do L
        o = Bench.libxc_outputs(spin, :mgga, 2, length(pop); lapl = !isnothing(L))
        Bench.reference_run(Libxc, L, id, nspin, 2, x, o)()
        o
    end
end

columns(a) = ndims(a) == 1 ? reshape(a, 1, :) : a

for id in (:mgga_x_tpss, :mgga_c_tpss), spin in (:restricted, :polarized)
    pop = filter(p -> is_above(p, THRESHOLDS), grid_points(:mgga, spin))
    lx, rx = outputs(id, spin, pop)
    counts = Dict{Symbol, Int}()
    worst = Dict{Symbol, Any}()
    for f in keys(lx)
        a, b = columns(lx[f]), columns(rx[f])
        for j in axes(a, 2)
            m = maximum(abs, view(a, :, j))
            iszero(m) && continue
            e = maximum(abs.(view(a, :, j) .- view(b, :, j))) / m
            e > 1.0e-6 || continue
            counts[f] = get(counts, f, 0) + 1
            (!haskey(worst, f) || e > worst[f][1]) && (worst[f] = (e, pop[j], a[:, j], b[:, j]))
        end
    end
    println(id, " ", spin, ": ", length(pop), " points above; points with a disagreeing entry per field: ", [f => get(counts, f, 0) for f in keys(lx)])
    for f in keys(lx)
        haskey(worst, f) || continue
        e, p, a, b = worst[f]
        println("  ", f, ": worst ", e, " at ", p, "\n    Libxc  ", a, "\n    rustxc ", b)
    end
    lapl = [f for f in keys(rx) if occursin("lapl", string(f))]
    println("  largest |rustxc Laplacian output|: ", maximum(f -> maximum(abs, rx[f]), lapl))
end

println("\nEXAMPLES")
for (id, p) in EXAMPLES
    lx, rx = outputs(id, spin_of(p), [p])
    println(id, " ", p)
    for f in keys(lx)
        println("  ", f, "  Libxc ", vec(lx[f]), "  rustxc ", vec(rx[f]))
    end
end

# mgga_x_tpss against BigFloat: at every above point, each library's outputs of orders 0 to 2 against
# `tpss_x(BigFloat)` at 256 bits on the same inputs (the spec's (E1)–(E5) after its rules; zk against
# e/n; unchecked: σ_αβ at its bound in Float64 may exceed it in BigFloat by a rounding), field by
# field, relative to the largest |BigFloat entry| of the field at the point. Printed:
# per spin case and field, the count of points where each library is off by more than 1e-6, and the
# count where rustxc is off and Libxc is not.
function bigfloat_check(spin)
    pop = filter(p -> is_above(p, THRESHOLDS), grid_points(:mgga, spin))
    lx, rx = outputs(:mgga_x_tpss, spin, pop)
    f = tpss_x(BigFloat)
    off = Dict{Symbol, NTuple{3, Int}}()
    for (j, p) in pairs(pop)
        bp = map(x -> x isa Tuple ? big.(x) : big(x), p)
        r = setprecision(() -> PureXC._xc_derivatives_unchecked(f, Val(2), bp...), BigFloat, 256)
        n = p[1] isa Tuple ? big(p[1][1]) + big(p[1][2]) : big(p[1])
        for name in keys(lx)
            want = name === :zk ? [r.e / n] : collect(r[name] isa Tuple ? r[name] : (r[name],))
            m = maximum(abs, want)
            iszero(m) && continue
            el = maximum(abs.(big.(columns(lx[name])[:, j]) .- want)) / m > 1.0e-6
            er = maximum(abs.(big.(columns(rx[name])[:, j]) .- want)) / m > 1.0e-6
            c = get(off, name, (0, 0, 0))
            off[name] = (c[1] + el, c[2] + er, c[3] + (er & !el))
        end
    end
    println("mgga_x_tpss ", spin, " against BigFloat, ", length(pop), " points; per field (Libxc off, rustxc off, rustxc off where Libxc is not): ", [k => off[k] for k in keys(lx) if haskey(off, k)])
    return
end

get(ENV, "PUREXC_SCAN_BIGFLOAT", "") == "1" && foreach(bigfloat_check, (:restricted, :polarized))
