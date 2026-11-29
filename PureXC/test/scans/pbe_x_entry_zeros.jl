# The zone around each zero of an entry of restricted `pbe_x()` (Float64) at orders 0 to 2 in
# which the entry exceeds 1e-6 relative against `exact_spec`. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/pbe_x_entry_zeros.jl
#
# Each entry is n^p·g(x) with x = μs²/κ, so its zeros are values of x alone. They are found by the
# sign changes of the exact entries at n = 1 over 401 values of x log-spaced over [1e-6, 1e4] and
# then by bisection in 512-bit BigFloat. At x = x₀·(1 + d) for d = ±1e-6 … ±1e-11, the error of
# `xc_derivatives` against `exact_spec` (512 bits) is measured at the densities n = 10^j,
# j = −4, −3, …, 4, with σ the Float64 value nearest the exact σ of that x; the printed value is
# the largest over n.

using PureXC, Printf

let ex = Meta.parseall(read(joinpath(dirname(@__DIR__), "per_entry_tests.jl"), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == :PerEntry, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end
using .PerEntry: PerEntry
const E = PerEntry

const F = pbe_x()
const NAMES = (:e, :vrho, :vsigma, :v2rho2, :v2rhosigma, :v2sigma2)

function main()
    return setprecision(BigFloat, 512) do
        g = E.exact_spec(F)
        c = 4 * cbrt(3 * big(π)^2)^2
        # The exact σ at which x = μs²/κ takes the value x at the density n.
        σ_at(n, x) = x * g.κ * c / g.μ * big(n)^(8 // 3)
        at_one(x) = (r = PureXC._derivatives_at(g, Val(2), big(1), σ_at(1, x)); map(nm -> getfield(r, nm), NAMES))
        xs = big.(exp10.(range(-6, 4; length = 401)))
        vals = map(at_one, xs)
        for (j, nm) in enumerate(NAMES), i in 1:(length(xs) - 1)
            sign(vals[i][j]) == sign(vals[i + 1][j]) && continue
            a, b = xs[i], xs[i + 1]
            for _ in 1:200
                m = (a + b) / 2
                sign(at_one(m)[j]) == sign(at_one(a)[j]) ? (a = m) : (b = m)
            end
            x0 = (a + b) / 2
            @printf("%s: zero at x = %.15g\n", nm, Float64(x0))
            for d in (1.0e-6, 1.0e-7, 1.0e-8, 3.0e-9, 1.0e-9, 5.0e-10, 3.0e-10, 2.0e-10, 1.0e-10, 1.0e-11), s in (1, -1)
                worst = 0.0
                for n in exp10.(-4:4)
                    σ = Float64(σ_at(n, x0 * (1 + s * d)))
                    want = getfield(E.exact_at(E.exact_spec, F, Val(2), (n, σ), 512), nm)
                    got = getfield(xc_derivatives(F, Val(2), n, σ), nm)
                    worst = max(worst, Float64(abs(big(got) - want) / abs(want)))
                end
                @printf("  d = %+.0e: %.2e%s\n", s * d, worst, worst > 1.0e-6 ? "  above 1e-6" : "")
            end
        end
    end
end

main()
