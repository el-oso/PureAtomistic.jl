# The Boys algorithm of the oracle at be9ed6b with this package's erf, and its call-site forms, the
# variants that the speed gate's SCF step kernels pass as `boys` to `OneElectronWorkspace`
# (`oracle_boys_per_order!`) and to `MDEngine` (`oracle_boys_eri!`), because their oracle timings
# stand at be9ed6b (`bench/oracle_gate.jl`, `step_inputs`). The oracle changed the algorithm at 8871d5f1.
@testmodule OracleBoys begin
    using QuantumEngine.Integrals.Special: erf

    export oracle_boys!, ORACLE_BOYS_T_ZERO, ORACLE_BOYS_T_UP, ORACLE_BOYS_T_ASYMPTOTIC
    export oracle_boys_start, oracle_boys_asymptotic
    export oracle_boys_order, oracle_boys_per_order!, oracle_boys0, oracle_boys_eri!, ORACLE_BOYS0_T_SMALL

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

    """
        oracle_boys_order(m::Int, t::Float64) -> Float64

    The oracle's single-order call `boys(m, t)`: `F_m` from the algorithm of [`oracle_boys!`](@ref)
    run with `nmax = m` (so the downward start is `oracle_boys_start(m, t)`), the same operations in
    the same order, without a buffer. Throws as `oracle_boys!` does.
    """
    function oracle_boys_order(m::Int, t::Float64)
        m >= 0 || throw(ArgumentError("oracle_boys_order: m = $m is negative"))
        (isfinite(t) && t >= 0) || throw(ArgumentError("oracle_boys_order: t = $t is negative or not finite"))
        t < ORACLE_BOYS_T_ZERO && return 1.0 / (2.0 * m + 1.0)
        t > ORACLE_BOYS_T_ASYMPTOTIC && return oracle_boys_asymptotic(m, t)
        if t < ORACLE_BOYS_T_UP
            f = 0.5 * sqrt(π / t) * erf(sqrt(t))
            e = exp(-t)
            h = 0.5 / t
            for k in 1:m
                f = ((2.0 * k - 1.0) * f - e) * h
            end
            return f
        end
        e = exp(-t)
        f = 0.0
        for k in oracle_boys_start(m, t):-1:(m + 1)
            f = (2.0 * t * f + e) / (2.0 * k - 1.0)
        end
        return f
    end

    """
        oracle_boys_per_order!(F::AbstractVector{Float64}, nmax::Int, t::Float64) -> F

    The oracle's nuclear attraction call site (`nuclear_attraction.rs`: `boys(m, t)` once per
    order): `F[begin + m] = oracle_boys_order(m, t)` for `m = 0:nmax`. Called as `boys!` is, for the
    `boys` keyword of `OneElectronWorkspace` (and of the RI integrals, whose oracle call sites take
    one order per call too). Throws as `oracle_boys!` does.
    """
    function oracle_boys_per_order!(F::AbstractVector{Float64}, nmax::Int, t::Float64)
        nmax >= 0 || throw(ArgumentError("oracle_boys_per_order!: nmax = $nmax is negative"))
        length(F) > nmax ||
            throw(DimensionMismatch("oracle_boys_per_order!: F has length $(length(F)), order $nmax needs $(nmax + 1)"))
        for m in 0:nmax
            F[begin + m] = oracle_boys_order(m, t)
        end
        return F
    end

    "Below this `t` the oracle's `boys0` is `1 − t/3`."
    const ORACLE_BOYS0_T_SMALL = 1.0e-10

    """
        oracle_boys0(t::Float64) -> Float64

    The oracle's `boys0` (`boys.rs`): `1 − t/3` for `t < 1e-10`, else `0.5 * sqrt(π / t) * erf(sqrt(t))`.
    """
    oracle_boys0(t::Float64) = t < ORACLE_BOYS0_T_SMALL ? 1.0 - t / 3.0 : 0.5 * sqrt(π / t) * erf(sqrt(t))

    """
        oracle_boys_eri!(F::AbstractVector{Float64}, nmax::Int, t::Float64) -> F

    The oracle's four-center ERI call sites, chosen by the total angular momentum `nmax` of the
    primitive quartet (`eri_contracted.rs`): `nmax = 0` (ssss, `eri_ssss.rs`) is
    [`oracle_boys0`](@ref); `nmax = 1` (psss, `eri_vrr.rs`) is `boys(0, t)` and `boys(1, t)`, one
    order per call ([`oracle_boys_order`](@ref)); `nmax ≥ 2` (McMurchie–Davidson,
    `eri_general_md.rs`) is one `boys_table(nmax, t)`, [`oracle_boys!`](@ref). Called as `boys!` is,
    for the `boys` keyword of `MDEngine`. Throws as `oracle_boys!` does.
    """
    function oracle_boys_eri!(F::AbstractVector{Float64}, nmax::Int, t::Float64)
        nmax >= 2 && return oracle_boys!(F, nmax, t)
        nmax >= 0 || throw(ArgumentError("oracle_boys_eri!: nmax = $nmax is negative"))
        (isfinite(t) && t >= 0) || throw(ArgumentError("oracle_boys_eri!: t = $t is negative or not finite"))
        length(F) > nmax ||
            throw(DimensionMismatch("oracle_boys_eri!: F has length $(length(F)), order $nmax needs $(nmax + 1)"))
        if nmax == 0
            F[begin] = oracle_boys0(t)
        else
            F[begin] = oracle_boys_order(0, t)
            F[begin + 1] = oracle_boys_order(1, t)
        end
        return F
    end
end
