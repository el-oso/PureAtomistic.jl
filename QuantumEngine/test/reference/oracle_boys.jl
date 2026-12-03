# The oracle's Boys algorithm with this package's erf, the test-only variant that the parity runs pass
# as `boys` to `MDEngine` and `OneElectronWorkspace`.
@testmodule OracleBoys begin
    using QuantumEngine.Integrals.Special: erf

    export oracle_boys!, ORACLE_BOYS_T_ZERO, ORACLE_BOYS_T_UP, ORACLE_BOYS_T_ASYMPTOTIC
    export oracle_boys_start, oracle_boys_asymptotic

    "Below this `t` every order is the `t = 0` value `1/(2m + 1)`."
    const ORACLE_BOYS_T_ZERO = 1.0e-10
    "Below this `t` (and at or above `ORACLE_BOYS_T_ZERO`) the recurrence runs upward from `F_0`."
    const ORACLE_BOYS_T_UP = 15.0
    "Above this `t` every order is the leading asymptotic term."
    const ORACLE_BOYS_T_ASYMPTOTIC = 60.0

    """
        oracle_boys_start(nmax, t) -> Int

    The order the downward recurrence starts from, at `F = 0`: `max(nmax + ⌊t⌋ + 45, 50)`.
    """
    oracle_boys_start(nmax::Int, t::Float64) = max(nmax + floor(Int, t) + 45, 50)

    """
        oracle_boys_asymptotic(m, t) -> Float64

    The leading asymptotic term `(2m − 1)!! √π / (2^(m+1) t^(m+1/2))`, with `(−1)!! = 1`.
    """
    function oracle_boys_asymptotic(m::Int, t::Float64)
        df = 1.0
        for i in 1:2:(2m - 1)
            df *= i
        end
        return (df * sqrt(π)) / (2.0^(m + 1) * t^(m + 0.5))
    end

    """
        oracle_boys!(F::AbstractVector{Float64}, nmax::Int, t::Float64) -> F

    `F[begin + m]` for `m = 0:nmax` by the oracle's algorithm, called as `boys!` is:

    - `t < 1e-10`: `1/(2m + 1)`;
    - `t > 60`: [`oracle_boys_asymptotic`](@ref);
    - `t < 15`: `F_0 = 0.5 * sqrt(π / t) * erf(sqrt(t))`, then upward
      `F_m = ((2m − 1) F_{m−1} − e^{−t}) * (0.5 / t)`;
    - otherwise downward `F_{m−1} = (2t F_m + e^{−t}) / (2m − 1)` from `F = 0` at
      [`oracle_boys_start`](@ref)`(nmax, t)`.

    The operations are evaluated in the order written. `erf` is this package's, so `F_0` and every
    upward value differ from the oracle's wherever its `erf` rounds differently. Throws an
    `ArgumentError` for a negative `nmax` and for a `t` that is negative or not finite, and a
    `DimensionMismatch` when `F` is shorter than `nmax + 1`.
    """
    function oracle_boys!(F::AbstractVector{Float64}, nmax::Int, t::Float64)
        nmax >= 0 || throw(ArgumentError("oracle_boys!: nmax = $nmax is negative"))
        (isfinite(t) && t >= 0) || throw(ArgumentError("oracle_boys!: t = $t is negative or not finite"))
        length(F) > nmax ||
            throw(DimensionMismatch("oracle_boys!: F has length $(length(F)), order $nmax needs $(nmax + 1)"))
        if t < ORACLE_BOYS_T_ZERO
            for m in 0:nmax
                F[begin + m] = 1.0 / (2.0 * m + 1.0)
            end
        elseif t > ORACLE_BOYS_T_ASYMPTOTIC
            for m in 0:nmax
                F[begin + m] = oracle_boys_asymptotic(m, t)
            end
        elseif t < ORACLE_BOYS_T_UP
            F[begin] = 0.5 * sqrt(π / t) * erf(sqrt(t))
            e = exp(-t)
            h = 0.5 / t
            for m in 1:nmax
                F[begin + m] = ((2.0 * m - 1.0) * F[begin + m - 1] - e) * h
            end
        else
            e = exp(-t)
            f = 0.0
            for m in oracle_boys_start(nmax, t):-1:1
                f = (2.0 * t * f + e) / (2.0 * m - 1.0)
                m - 1 <= nmax && (F[begin + m - 1] = f)
            end
        end
        return F
    end
end
