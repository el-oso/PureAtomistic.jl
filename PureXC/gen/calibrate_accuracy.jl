# The generated `slater_x` and `pbe_x` against the hand-written `lda_x` and `pbe_x`: accuracy where the best known
# code exists. In this order, on one free machine:
#
#     julia --project=PureXC/test PureXC/gen/convert.jl
#     julia --project=PureXC/test PureXC/gen/calibrate_accuracy.jl
#     julia --project=PureXC/bench PureXC/gen/calibrate_time.jl
#
# Proves the StrictMode signatures of both generated functionals, then prints the largest error of any field relative
# to its largest entry against BigFloat, for the generated and the hand-written functional, at orders 0 to 4. Exit
# status 1 where a signature fails, or where the generated error exceeds both 1e-12 and ten times that of the
# hand-written functional.
module CalibrateAccuracy

    using PureXC
    using StrictMode: @strict_policy

    entries(x::Real) = (x,)
    entries(x::Tuple) = x

    # The largest error of the outputs `a` against `b`, field by field relative to the largest entry of the field.
    function largest_error(a::NamedTuple{names}, b::NamedTuple{names}) where {names}
        return maximum(ntuple(i -> field_error(entries(getfield(a, i)), entries(getfield(b, i))), Val(length(names))))
    end
    function field_error(x::NTuple{N, Float64}, y::NTuple{N, BigFloat}) where {N}
        m, d = zero(BigFloat), zero(BigFloat)
        for i in 1:N
            m = max(m, abs(y[i]))
            d = max(d, abs(x[i] - y[i]))
        end
        return iszero(m) ? Float64(d) : Float64(d / m)
    end

    wide(x::Real) = big(x)
    wide(x::Tuple) = map(big, x)

    # The errors of the generated functional g and the hand-written h against `exact` over the inputs `points`.
    function errors(g, h, exact, k::Val, points::Vector{X}) where {X <: Tuple}
        eg = eh = 0.0
        for x in points
            b = xc_derivatives(exact, k, map(wide, x)...)
            eg = max(eg, largest_error(xc_derivatives(g, k, x...), b))
            eh = max(eh, largest_error(xc_derivatives(h, k, x...), b))
        end
        return eg, eh
    end

    @strict_policy (:typestable, :noboxing)

end

using PureXC, StrictModeTest

# Densities over ten decades and s² from 1e-6 to 1e4, restricted and with uneven spins.
const GRID = [(n, s2 * 4 * cbrt(3 * π^2)^2 * cbrt(n)^8) for n in (1.0e-6, 1.0e-3, 0.1, 3.0, 1.0e4) for s2 in (1.0e-6, 0.01, 1.0, 30.0, 1.0e4)]
const SHAPES = (
    ("restricted", (n, g) -> (n, g)),
    ("polarized", (n, g) -> ((0.8n, 0.2n), (0.5g, 0.1g, 0.05g))),
)

passed = true
for (name, hand, m) in ((:slater_x, lda_x, 1), (:pbe_x, pbe_x, 2))
    g, h, exact = math_functional(Val(name)), hand(), hand(BigFloat)
    points = [(shape, [f(n, s)[1:m] for (n, s) in GRID]) for (shape, f) in SHAPES]
    signatures = Tuple[(xc_derivatives, (typeof(g), Val{k}, map(typeof, x[1])...)) for (_, x) in points for k in 0:4]
    failures = StrictModeTest.StrictMode.nfailures(test_signatures(signatures; guarantees = (:typestable, :noboxing)))
    println(name, ": ", failures, " StrictMode failures in ", length(signatures), " signatures")
    global passed &= iszero(failures)
    for (shape, x) in points, k in 0:4
        eg, eh = CalibrateAccuracy.errors(g, h, exact, Val(k), x)
        good = eg <= max(1.0e-12, 10 * eh)
        println(rpad("$name $shape order $k", 32), "generated ", eg, "  hand ", eh, good ? "" : "  FAILS")
        global passed &= good
    end
end
exit(passed ? 0 : 1)
