# The Boys function in BigFloat, the reference of the Boys tests and of the Obara–Saika reference.
@testmodule BoysReference begin
    export boys_big, ulp_error

    """
        boys_big(m::Int, t::BigFloat) -> BigFloat

    `F_m(t) = Σ_k (−t)^k / (k! (2m + 2k + 1))`, summed until a term is below `2^-1100` of the
    partial sum, at `max(1024, ceil(Int, 1.5 t log2(e)) + 1200)` bits. The series cancels about
    `t log2(e)` bits, so the working precision keeps at least 1,200 bits of the result. Throws an
    `ArgumentError` for `t > 5e4`, above the range the reference is checked on.
    """
    function boys_big(m::Int, t::BigFloat)
        t > 5.0e4 && throw(ArgumentError("boys_big: t = $(Float64(t)) is above the checked range t ≤ 5e4"))
        bits = max(1024, ceil(Int, 1.5 * Float64(t) * log2(ℯ)) + 1200)
        return setprecision(BigFloat, bits) do
            x = BigFloat(t)
            tol = BigFloat(2)^-1100
            term = one(BigFloat)
            s = term / (2m + 1)
            k = 0
            while true
                k += 1
                term *= -x / k
                c = term / (2m + 2k + 1)
                s += c
                abs(c) < tol * abs(s) && return s
            end
        end
    end

    "The error of `x` in units of the Float64 ulp of `ref`."
    ulp_error(x::Float64, ref::BigFloat) = Float64(abs(x - ref) / eps(Float64(ref)))
end
