# The speed of the generated `slater_x` and `pbe_x` against the hand-written `lda_x` and `pbe_x`, in one process, after
# `calibrate_accuracy.jl` has passed:
#
#     julia --project=PureXC/bench PureXC/gen/calibrate_time.jl
#
# Prints, per spin case and order, the median time per point of the hand-written functional and the speed-up of the
# generated one, hand time over generated time: above 1 the generated functional is faster. The two are timed in turn,
# and the order is swapped every round, so that a drift of the clock meets both.
module CalibrateTime

    using PureXC, Chairmarks
    using Statistics: median
    using StrictMode: @strict_policy

    # The density over nine decades and s² from about 0.01 to 5, restricted (`Val(1)`) or with uneven spins (`Val(2)`).
    density(npoints::Int) = [exp(20 * j / npoints - 13) for j in 1:npoints]
    gradient(n::Vector{Float64}) = [cbrt(n[j])^8 * (0.4 + 200 * abs(sin(0.7 * j))) for j in eachindex(n)]
    inputs(n::Vector{Float64}, g::Vector{Float64}, ::Val{1}) = (n, g)
    inputs(n::Vector{Float64}, g::Vector{Float64}, ::Val{2}) = (permutedims([0.7 .* n 0.3 .* n]), permutedims([0.5 .* g 0.1 .* g 0.2 .* g]))

    # The median time in seconds of one call.
    function call_time(f, k::Val, x::Tuple, out::NamedTuple)
        samples = (@be xc_evaluate!(out, f, k, x...) seconds = 0.2).samples
        return median([s.time for s in samples])
    end

    # The medians over `rounds` of the median times of the two functionals.
    function cell(hand, generated, k::Val, x::Tuple, rounds::Int)
        out = xc_outputs(hand, k, x...)
        xc_evaluate!(out, hand, k, x...)
        xc_evaluate!(out, generated, k, x...)
        th, tg = Float64[], Float64[]
        for r in 1:rounds
            if isodd(r)
                push!(th, call_time(hand, k, x, out))
                push!(tg, call_time(generated, k, x, out))
            else
                push!(tg, call_time(generated, k, x, out))
                push!(th, call_time(hand, k, x, out))
            end
        end
        return median(th), median(tg)
    end

    @strict_policy (:typestable, :noboxing)

end

using PureXC

iszero(Base.JLOptions().check_bounds) || error("time with the default --check-bounds")
const NPOINTS = 4096
const ROUNDS = 9
let n = CalibrateTime.density(NPOINTS), g = CalibrateTime.gradient(CalibrateTime.density(NPOINTS))
    for (name, hand, m) in ((:slater_x, lda_x, 1), (:pbe_x, pbe_x, 2)), (spin, v) in (("restricted", Val(1)), ("polarized", Val(2))), k in 0:2
        th, tg = CalibrateTime.cell(hand(), math_functional(Val(name)), Val(k), CalibrateTime.inputs(n, g, v)[1:m], ROUNDS)
        println(rpad("$name $spin order $k", 32), round(1.0e9 * th / NPOINTS; digits = 2), " ns per point by hand, speed-up ", round(th / tg; digits = 3))
    end
end
