# The per-entry sweep of every shipped functional, of the composites and of the array layer: each
# output entry against its own exact value, with the bound of `entries_ok` of PerEntry. Not run by
# the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/per_entry_sweep.jl run MODE W NW > out_MODE_W.txt
#     julia --project=PureXC/test PureXC/test/scans/per_entry_sweep.jl summary out_*.txt
#
# `run MODE W NW` evaluates the items of MODE whose index is W modulo NW (W = 0 … NW − 1), so NW
# processes cover every item once; `summary` merges the outputs and prints, per mode, functional,
# type, spin case and order, the points checked, skipped and rejected, the entries above their
# bound by class, and every failing entry. The modes:
#
# - `functional`: every shipped functional (`ALL_FUNCTIONALS`) in Float64 and Float32 at orders 0 to 4,
#   restricted and polarized, on the grid of `points` below;
# - `xc`: the sums `XC_SUMS` (`pbe()`, `b2plyp()`, `dsd_pbep86()`, `mpw2plyp()` and two two-term
#   sums) in Float64 and Float32 at orders 0 to 4, on the same grid;
# - `array`: `xc_evaluate!` of every functional and sum with `Array`, `view`, `OffsetArray` and
#   `reshape` outputs, each against `xc_derivatives` at every point of the call, with `==`;
# - `orders`: every functional at orders 5 to 10, and at order 11 (whose domain limits take the
#   order-10 value) at the densities and gradients next to those limits; a Float32 functional
#   above its `_float32_max_order` evaluates in Float64 and its bound is the widened form of
#   `float32_bound`;
# - `thresholds`: every functional with one threshold changed at a time: n_thr × 1e3, ε_ζ = eps(T)
#   (the floor `Thresholds` accepts) and, in Float64, ε_ζ = 1e-10 (the functionals with a ζ factor), the σ floor × 1e3 (the GGAs);
# - `gga_edges`: the σ floor and `pbe_c` rule 5 (the total σ below the floor), the densities and
#   gradients next to n_max, s²_max and t²_max (found by bisection on the input check at each
#   order), σαβ at ±(the largest |σαβ| the input check accepts, stepped down one ulp at a time from
#   √σαα·√σββ·(1 + 8 eps)), the cutoff of `_lyp_exp` (c·n^(−1/3) at D_X and at D_X + D), and the
#   `pbe_c` switches z = −ε_c/(γφ³) = 1 (`zlarge`) and y = A·t² = 1.
#
# Criterion: `entries_ok` of PerEntry. Each entry's error against `exact_spec` (512 bits, checked
# against 1024) is within 1e-6 relative in Float64 and within `float32_bound` (pure Float32 at an
# order at most `_float32_max_order`, widened above it) in Float32. An entry above its bound is
# classed:
# - `zero`: Float64, within 8·(K + 1)·κ_in·eps(Float64), κ_in the condition of `condition_in`: an
#   entry near its own zero (accuracy.md, "Entries near their own zeros");
# - `sum`: an `XC` entry whose cancellation ratio κ_sum = Σᵢ|wᵢ·eᵢ|/|Σᵢ wᵢ·eᵢ| over the exact
#   term entries is at least 1e9: the sum's own zero crossing, in either type (the Float32 bound
#   of an XC carries κ_sum, but an exact value below floatmin(Float32) is judged by the absolute
#   error against floatmin(Float32), which no bound widens);
# - `FAIL`: any other.
# Points where a rule decides differently in the evaluation type than exactly are skipped and
# counted: u± = 2n_σ/n_r of a functional with a ζ factor on different sides of ε_ζ, and the total
# σ of `pbe_c` on different sides of its σ floor (the known differences of accuracy.md).
#
# Independent oracle: module `Spec` below writes each functional from its spec, (E1)–(E5) and the
# PureXC rule of section 7, with the spec's decimal constants, in BigFloat (`ORACLE_BITS`), and
# differentiates it by nested ForwardDiff; it uses no PureXC code. At each point it is compared
# with `exact_spec`; a difference above `ORACLE_TOL` relative (after one retry at `retry_bits`)
# is reported as `ORACLE`, a finding of its own. Its order is min(K, 4) (`oracle_order`): nested
# ForwardDiff of depth above 4 takes minutes to compile per functional, and an extreme reduced
# gradient needs thousands of bits (`retry_bits`). In `orders` it runs at every
# `ORACLE_STRIDE`-th point and at the points next to the domain limits.

using PureXC, ForwardDiff, OffsetArrays, Printf

for (file, name) in (("per_entry_tests.jl", :PerEntry),)
    ex = Meta.parseall(read(joinpath(dirname(@__DIR__), file), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == name, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end
using .PerEntry: PerEntry
const E = PerEntry

"""
    Spec

Each shipped functional written from its spec in BigFloat, at the current precision, with no
PureXC code. `outputs(name, thr, K, x)` returns, for the inputs `x` = (ρ,) or (ρ, σ) taken
exactly and the thresholds `thr` = (n_thr, ε_ζ, σ_floor) as BigFloats, the vector of each output
field of order ≤ K, in the layout of `xc_derivatives`.
"""
module Spec
    using ForwardDiff

    d(s) = parse(BigFloat, s)
    third(k) = big(k) / 3

    # The nested derivative of g at x along the variables `dirs`.
    function nd(g, x::Tuple, dirs)
        isempty(dirs) && return g(x)
        i, rest = dirs[1], dirs[2:end]
        return ForwardDiff.derivative(t -> nd(g, ntuple(j -> j == i ? x[j] + t : x[j], length(x)), rest), zero(BigFloat))
    end

    # The derivative directions of each output field, in the order of `xc_derivatives`.
    ms(n, m) = m == 0 ? [()] : [(i, r...) for i in 1:n for r in ms(n, m - 1) if isempty(r) || r[1] >= i]
    function layout(nρ, nσ, K)
        out = [[Int[]]]
        for j in 1:K, a in j:-1:(nσ == 0 ? j : 0)
            push!(out, [Int[r..., (nρ .+ collect(s))...] for r in ms(nρ, a) for s in ms(nσ, j - a)])
        end
        return out
    end

    # A factor (u)^q of a ζ rule: replaced by the constant ε_ζ^q, with no series part, where u < ε_ζ.
    pz(u, q, keep, ez) = keep ? u^q : ez^q + 0 * u

    rs(n) = cbrt(3 / (4 * big(π) * n))

    # PW92, (E1)–(E4) of `lda/lda_c_pw.md` and `lda/lda_c_pw_mod.md`.
    pw_alpha() = (
        (d("0.21370"), d("7.5957"), d("3.5876"), d("1.6382"), d("0.49294")),
        (d("0.20548"), d("14.1189"), d("6.1977"), d("3.3662"), d("0.62517")),
        (d("0.11125"), d("10.357"), d("3.6231"), d("0.88026"), d("0.49671")),
    )
    pw_A(mod) = mod ? (d("0.0310907"), d("0.01554535"), d("0.0168869")) : (d("0.031091"), d("0.015545"), d("0.016887"))
    pw_fz(mod) = mod ? 4 / (9 * (cbrt(big(2)) - 1)) : d("1.709921")
    function pw_G(r, A, (a1, b1, b2, b3, b4))
        q = sqrt(r)
        return -2A * (1 + a1 * r) * log(1 + 1 / (2A * (b1 * q + b2 * r + b3 * r * q + b4 * r^2)))
    end
    fzeta(up, um, kp, km, ez) = (pz(up, third(4), kp, ez) + pz(um, third(4), km, ez) - 2) / (2 * cbrt(big(2)) - 2)
    function pw_eps(mod, n, ζ, up, um, kp, km, ez)
        r = rs(n)
        A, P = pw_A(mod), pw_alpha()
        e0, e1, ac = pw_G(r, A[1], P[1]), pw_G(r, A[2], P[2]), -pw_G(r, A[3], P[3])
        f = fzeta(up, um, kp, km, ez)
        return e0 + ac * f / pw_fz(mod) * (um * up * (1 + ζ^2)) + (e1 - e0) * f * ζ^4
    end
    pw_eps0(mod, n) = pw_G(rs(n), pw_A(mod)[1], pw_alpha()[1])

    # VWN and VWN-RPA, (E1)–(E5) of `lda/lda_c_vwn.md` and `lda/lda_c_vwn_rpa.md`.
    vwn_sets() = (
        (d("0.0310907"), d("-0.10498"), d("3.72744"), d("12.9352")),
        (d("0.01554535"), d("-0.32500"), d("7.06042"), d("18.0578")),
        (-1 / (6 * big(π)^2), d("-0.00475840"), d("1.13107"), d("13.0045")),
    )
    rpa_sets() = (
        (d("0.0310907"), d("-0.409286"), d("13.0720"), d("42.7198")),
        (d("0.01554535"), d("-0.743294"), d("20.1231"), d("101.578")),
    )
    function vwn_G(x, (A, x0, b, c))
        X(t) = t^2 + b * t + c
        Q = sqrt(4c - b^2)
        at = atan(Q / (2x + b))
        return A * (log(x^2 / X(x)) + 2b / Q * at - b * x0 / X(x0) * (log((x - x0)^2 / X(x)) + 2(b + 2x0) / Q * at))
    end
    function vwn_eps(rpa, n, ζ, up, um, kp, km, ez)
        x = sqrt(rs(n))
        S = rpa ? rpa_sets() : vwn_sets()
        eP, eF = vwn_G(x, S[1]), vwn_G(x, S[2])
        f = fzeta(up, um, kp, km, ez)
        rpa && return eP + (eF - eP) * f
        return eP + vwn_G(x, S[3]) * f / (4 / (9 * (cbrt(big(2)) - 1))) * (um * up * (1 + ζ^2)) + (eF - eP) * f * ζ^4
    end
    vwn_eps0(rpa, n) = vwn_G(sqrt(rs(n)), (rpa ? rpa_sets() : vwn_sets())[1])

    # PZ81, (E1)–(E4) of `lda/lda_c_pz.md`: (E1) for r_s ≥ 1 and (E2) below, on the exact r_s.
    pz_sets() = (
        (d("-0.1423"), d("1.0529"), d("0.3334"), d("0.0311"), d("-0.048"), d("0.0020"), d("-0.0116")),
        (d("-0.0843"), d("1.3981"), d("0.2611"), d("0.01555"), d("-0.0269"), d("0.0007"), d("-0.0048")),
    )
    function pz_G(r, (γ, β₁, β₂, A, B, C, D))
        r >= 1 && return γ / (1 + β₁ * sqrt(r) + β₂ * r)
        return A * log(r) + B + C * r * log(r) + D * r
    end
    function pz_eps(n, up, um, kp, km, ez)
        r = rs(n)
        eU, eP = pz_G(r, pz_sets()[1]), pz_G(r, pz_sets()[2])
        return eU + fzeta(up, um, kp, km, ez) * (eP - eU)
    end
    pz_eps0(n) = pz_G(rs(n), pz_sets()[1])

    # LDA exchange, (E2)–(E3) of `lda/lda_x.md`, one channel.
    ldax(n) = -(big(3) / 4) * cbrt(6 / big(π)) * n^third(4)

    # PBE exchange, (E2)–(E4) of `gga/gga_x_pbe.md`: the restricted e(n, σ); a channel is e(2n_σ, 4σ_σσ)/2.
    function pbex(n, σ)
        κ, μ = d("0.804"), d("0.2195149727645171")
        s2 = σ / (4 * cbrt(3 * big(π)^2)^2 * n^third(8))
        return -(big(3) / 4) * cbrt(3 / big(π)) * n^third(4) * (1 + μ * s2 / (1 + μ * s2 / κ))
    end

    # B88 exchange, (E1)–(E3) of `gga/gga_x_b88.md`, one channel: h(y) = asinh(√y)/√y, by its Maclaurin
    # series where y < 1e-3 (each term below the precision past the last one) and in closed form
    # above.
    function b88h(y)
        v = ForwardDiff.value(y)
        while v isa ForwardDiff.Dual
            v = ForwardDiff.value(v)
        end
        if v < big"1e-3"
            N = 10 + ceil(Int, (precision(BigFloat) + 64) / max(1.0, -log2(Float64(max(v, floatmin(Float64))))))
            s, a, p = one(y), big(1), one(y)
            for k in 1:N
                a = -a * (2k - 1)^2 / (2k * (2k + 1))
                p *= y
                s += a * p
            end
            return s
        end
        t = sqrt(y)
        return asinh(t) / t
    end
    function b88(n, s)
        β = d("0.0042")
        y = s / n^third(8)
        return -n^third(4) * ((big(3) / 4) * cbrt(6 / big(π)) + β * y / (1 + 6β * y * b88h(y)))
    end

    # PBE correlation, (E1)–(E5) of `gga/gga_c_pbe.md` on `lda_c_pw_mod`: ε_c + H.
    function pbec(n, ζ, up, um, σt, kp, km, ez)
        β, γ = d("0.06672455060314922"), (1 - log(big(2))) / big(π)^2
        ε = pw_eps(true, n, ζ, up, um, kp, km, ez)
        φ = (pz(up, third(2), kp, ez) + pz(um, third(2), km, ez)) / 2
        t2 = big(π) * σt / (16 * φ^2 * cbrt(3 * big(π)^2 * n) * n^2)
        A = (β / γ) / expm1(-ε / (γ * φ^3))
        y = A * t2
        return ε + γ * φ^3 * log1p((β / γ) * t2 * (1 + y) / (1 + y + y^2))
    end

    # LYP correlation, (E1) with the right-hand form of (E3) of `gga/gga_c_lyp.md`:
    # e = P0 + c_αα·σ_αα + c_αβ·σ_αβ + c_ββ·σ_ββ.
    function lyp(na, nb, saa, sab, sbb)
        a, b, c, dd = d("0.04918"), d("0.132"), d("0.2533"), d("0.349")
        n = na + nb
        m = cbrt(1 / n)
        ω = exp(-c * m) / (1 + dd * m) * n^(-third(11))
        δ = c * m + dd * m / (1 + dd * m)
        CF = 3 / big(10) * cbrt(3 * big(π)^2)^2
        P = na * nb
        P0 = -4a / (1 + dd * m) * P / n - a * b * ω * P * 2^third(11) * CF * (na^third(8) + nb^third(8))
        k1, k2, k3 = 47 / big(18) - 7δ / 18, 5 / big(2) - δ / 18, (δ - 11) / 9
        caa = P * (k1 - k2 - k3 * na / n) - nb^2
        cab = P * 2k1 - 4 * n^2 / 3
        cbb = P * (k1 - k2 - k3 * nb / n) - na^2
        return P0 - a * b * ω * (caa * saa + cab * sab + cbb * sbb)
    end

    const ZETA = (:lda_c_pw, :lda_c_pw_mod, :lda_c_vwn, :lda_c_vwn_rpa, :lda_c_pz, :pbe_c)
    const CHANNEL = (:lda_x, :pbe_x, :b88_x)
    const GGA = (:pbe_x, :pbe_c, :b88_x, :lyp_c)

    # The variables of the point, the function of them whose derivatives are the outputs, and the
    # energy output; nothing where rule 1 cuts the point off.
    function setup(name, thr, ρ::BigFloat, σ...)
        nt, ez, fl = thr
        gga = !isempty(σ)
        s = gga ? max(σ[1], fl) : nothing
        if name in CHANNEL
            (ρ < nt || ρ / 2 <= nt) && return nothing
            g = name === :lda_x ? (x -> 2 * ldax(x[1] / 2)) : name === :pbe_x ? (x -> pbex(x[1], x[2])) : (x -> 2 * b88(x[1] / 2, x[2] / 4))
        else
            ρ < nt && return nothing
            g = name in (:lda_c_pw, :lda_c_pw_mod) ? (x -> x[1] * pw_eps0(name === :lda_c_pw_mod, x[1])) :
                name in (:lda_c_vwn, :lda_c_vwn_rpa) ? (x -> x[1] * vwn_eps0(name === :lda_c_vwn_rpa, x[1])) :
                name === :lda_c_pz ? (x -> x[1] * pz_eps0(x[1])) :
                name === :pbe_c ? (x -> x[1] * pbec(x[1], zero(x[1]), one(x[1]), one(x[1]), x[2], true, true, ez)) :
                (x -> lyp(x[1] / 2, x[1] / 2, x[2] / 4, x[2] / 4, x[2] / 4))
        end
        x0 = gga ? (ρ, s) : (ρ,)
        return g, x0, g(x0)
    end

    function setup(name, thr, ρ::Tuple, σ...)
        nt, ez, fl = thr
        a0, b0 = ρ
        a0 + b0 < nt && return nothing
        gga = !isempty(σ)
        if name in CHANNEL
            keep = (a0 > nt, b0 > nt)
            if gga
                saa, sab, sbb = max(σ[1][1], fl), σ[1][2], max(σ[1][3], fl)
                ch = name === :pbe_x ? ((n, t) -> pbex(2n, 4t) / 2) : b88
                g = x -> (keep[1] ? ch(x[1], x[3]) : zero(x[1])) + (keep[2] ? ch(x[2], x[5]) : zero(x[2])) + 0 * x[4]
                x0 = (a0, b0, saa, sab, sbb)
            else
                g = x -> (keep[1] ? ldax(x[1]) : zero(x[1])) + (keep[2] ? ldax(x[2]) : zero(x[2]))
                x0 = (a0, b0)
            end
            return g, x0, g(x0)
        end
        a, b = max(a0, nt), max(b0, nt)
        nr = a + b
        kp, km = 2a / nr >= ez, 2b / nr >= ez
        parts(x) = (m = x[1] + x[2]; (m, (x[1] - x[2]) / m, 2x[1] / m, 2x[2] / m))
        if name in (:lda_c_pw, :lda_c_pw_mod, :lda_c_vwn, :lda_c_vwn_rpa)
            pw = name in (:lda_c_pw, :lda_c_pw_mod)
            g = x -> (
                (m, ζ, up, um) = parts(x);
                m * (pw ? pw_eps(name === :lda_c_pw_mod, m, ζ, up, um, kp, km, ez) : vwn_eps(name === :lda_c_vwn_rpa, m, ζ, up, um, kp, km, ez))
            )
            x0 = (a, b)
        elseif name === :lda_c_pz
            g = x -> ((m, ζ, up, um) = parts(x); m * pz_eps(m, up, um, kp, km, ez))
            x0 = (a, b)
        elseif name === :pbe_c
            saa, sab, sbb = max(σ[1][1], fl), σ[1][2], max(σ[1][3], fl)
            tot = saa + 2sab + sbb
            shift = tot < fl ? fl - tot : big(0)
            g = x -> ((m, ζ, up, um) = parts(x); m * pbec(m, ζ, up, um, x[3] + 2x[4] + x[5] + shift, kp, km, ez))
            x0 = (a, b, saa, sab, sbb)
        else
            g = x -> lyp(x[1], x[2], x[3], x[4], x[5])
            x0 = (a, b, max(σ[1][1], fl), σ[1][2], max(σ[1][3], fl))
        end
        return g, x0, (a0 + b0) / nr * g(x0)
    end

    """
        outputs(name, thr, K, x)

    The output fields of order ≤ K of the functional `name` at the inputs `x`, each a vector of
    BigFloats in the layout of `xc_derivatives`.
    """
    function outputs(name, thr, K, x)
        nρ = x[1] isa Tuple ? 2 : 1
        nσ = length(x) == 2 ? (nρ == 2 ? 3 : 1) : 0
        lay = layout(nρ, nσ, K)
        big_x = map(v -> v isa Tuple ? map(big, v) : big(v), x)
        st = setup(name, map(big, thr), big_x...)
        st === nothing && return [zeros(BigFloat, length(dirs)) for dirs in lay]
        g, x0, e0 = st
        return [j == 1 ? [e0] : [nd(g, x0, dir) for dir in dirs] for (j, dirs) in enumerate(lay)]
    end
end

const ALL_FUNCTIONALS = (:lda_x, :lda_c_pw, :lda_c_pw_mod, :lda_c_vwn, :lda_c_vwn_rpa, :lda_c_pz, :pbe_x, :pbe_c, :b88_x, :lyp_c)
# PER_ENTRY_ONLY, a comma-separated list of names of ALL_FUNCTIONALS, restricts the modes
# `functional`, `array`, `orders` and `thresholds` to those functionals (default: all).
const FUNCTIONALS = haskey(ENV, "PER_ENTRY_ONLY") ? Tuple(Symbol.(split(ENV["PER_ENTRY_ONLY"], ','))) : ALL_FUNCTIONALS
build(name, T) = getfield(PureXC, name)(T)
isgga(name::Symbol) = name in Spec.GGA

# The two-term sums of the `xc` mode, by name: `pbe()`, `b2plyp()`, `dsd_pbep86()`, `mpw2plyp()`
# and two XCs of two terms of one family with weights not 1.
const XC_SUMS = (:pbe, :b2plyp, :dsd_pbep86, :mpw2plyp, :blyp_sum, :lda_sum)
function build_xc(name, ::Type{T}) where {T}
    name === :pbe && return pbe(T)
    name === :b2plyp && return b2plyp(T)
    name === :dsd_pbep86 && return dsd_pbep86(T)
    name === :mpw2plyp && return mpw2plyp(T)
    name === :blyp_sum && return XC(((T(0.75), b88_x(T)), (T(0.81), lyp_c(T))))
    return XC(((T(1.5), lda_x(T)), (T(-0.25), lda_c_vwn(T))))
end
xc_isgga(name) = name !== :lda_sum

# ------------------------------------------------------------------------------------------------
# The oracle check.

const ORACLE_BITS = 768
const ORACLE_TOL = 1.0e-12
const ORACLE_STRIDE = 7

flatfields(nt) = [collect(E.flat(v)) for v in values(nt)]

# The largest relative difference between the oracle and `want` (the exact_spec outputs of order
# ≤ Ko), each entry against max(|want|, 1e-30·(largest |want| of its field)).
function oracle_gap(name, f, Ko, x, want, bits)
    o = setprecision(() -> Spec.outputs(name, f_thresholds(f), Ko, x), BigFloat, bits)
    w = flatfields(want)
    gap = 0.0
    for j in eachindex(o)
        sc = maximum(abs, w[j])
        for i in eachindex(o[j])
            den = max(abs(w[j][i]), 1.0e-30 * sc)
            r = iszero(den) ? (iszero(o[j][i]) ? 0.0 : Inf) : Float64(abs(o[j][i] - w[j][i]) / den)
            gap = max(gap, r)
        end
    end
    return gap
end
f_thresholds(f) = (f.thresholds.density, f.thresholds.zeta, f.thresholds.sigma_floor)

# The precision of the retry: twice `ORACLE_BITS` plus (Ko + 2) bits per binade of the largest
# input magnitude ratio, since the dual-number quotients of nested ForwardDiff at large reduced
# gradients lose about that many bits per order.
function retry_bits(Ko, x)
    v = [abs(Float64(log2(abs(big(t))))) for t in Iterators.flatten(map(p -> p isa Tuple ? p : (p,), x)) if !iszero(t)]
    return 2 * ORACLE_BITS + (Ko + 2) * ceil(Int, 2 * maximum(v; init = 0.0))
end


# The oracle against `exact_spec` at order Ko: the gap, retried once at `retry_bits`.
function oracle_check(name, f, Ko, x)
    want = E.exact_at(E.exact_spec, f, Val(Ko), x, 512)
    gap = oracle_gap(name, f, Ko, x, want, ORACLE_BITS)
    gap > ORACLE_TOL && (gap = oracle_gap(name, f, Ko, x, want, retry_bits(Ko, x)))
    return gap
end

# ------------------------------------------------------------------------------------------------
# The per-entry judgement.

const ZETA_TYPES = Union{PureXC.PW92Correlation, PureXC.VWNCorrelation, PureXC.VWNRPACorrelation, PureXC.PZ81Correlation, PureXC.PBECorrelation}

# Whether u± of the raised channels, formed in S as `_zeta_parts` forms it and exactly, lie on
# different sides of ε_ζ.
function zeta_straddles(f, ::Type{S}, ρ::Tuple) where {S}
    f isa ZETA_TYPES || return false
    t = f.thresholds
    a, b = max(S(ρ[1]), S(t.density)), max(S(ρ[2]), S(t.density))
    ez = S(t.zeta)
    ab, bb = big(a), big(b)
    for (u, ue) in ((2 * a / (a + b), 2ab / (ab + bb)), (2 * b / (a + b), 2bb / (ab + bb)))
        (u < ez) != (ue < big(ez)) && return true
    end
    return false
end
zeta_straddles(f, S, ρ) = false

# Whether σ_tot of polarized `pbe_c`, formed in S and exactly, lies on different sides of σ_floor.
function sigma_straddles(f::PureXC.PBECorrelation, ::Type{S}, σ::Tuple) where {S}
    fl = S(f.thresholds.sigma_floor)
    a, b = max(S(σ[1]), fl), max(S(σ[3]), fl)
    return (E.float_sigma_total(a, S(σ[2]), b) < fl) != (big(a) + 2 * big(σ[2]) + big(b) < big(fl))
end
sigma_straddles(f, S, σ) = false

terms_of(f) = f isa PureXC.XC ? map(last, f.terms) : (f,)

function straddles(f, k::Val, x)
    T = typeof(f.thresholds.density)
    for g in terms_of(f)
        S = PureXC._evaluation_type(g, T, k)
        x[1] isa Tuple && zeta_straddles(g, S, x[1]) && return true
        length(x) == 2 && x[2] isa Tuple && sigma_straddles(g, S, x[2]) && return true
    end
    return false
end
# For an XC, the evaluation type is that of the sum (a Float32 XC above its own max order widens
# every term).
function straddles(f::PureXC.XC, k::Val{K}, x) where {K}
    T = typeof(f.terms[1][2].thresholds.density)
    S = PureXC._evaluation_type(f, T, k)
    for g in terms_of(f)
        x[1] isa Tuple && zeta_straddles(g, S, x[1]) && return true
        length(x) == 2 && x[2] isa Tuple && sigma_straddles(g, S, x[2]) && return true
    end
    return false
end

# κ_sum of each entry of an XC at order K: Σᵢ|wᵢ·eᵢ|/|Σᵢ wᵢ·eᵢ| over the exact term entries.
function kappa_sum(xc::PureXC.XC, k::Val, x)
    parts = map(xc.terms) do (w, f)
        reduce(vcat, flatfields(E.exact_at(E.exact_spec, f, k, x, 512))) .* big(w)
    end
    s = sum(parts)
    return [iszero(s[j]) ? Inf : Float64(sum(p -> abs(p[j]), parts) / abs(s[j])) for j in eachindex(s)]
end

"""
    judge(f, Val(K), x; got)

The entries of `got` above their bound: a vector of (field, index, error, bound, exact, class),
with class `zero`, `sum` or `FAIL` as in the header. The Float32 bound is formed only when some
entry's error exceeds the smallest bound its form allows (8·(K + 1)·eps(Float32) pure, eps/2
widened), since κ ≥ 1.
"""
function judge(f, k::Val{K}, x; got) where {K}
    T = typeof(got.e)
    err, want = E.errors_and_exact(f, k, x, got)
    names = collect(keys(err))
    errs = [collect(E.flat(err[n])) for n in names]
    if T === Float64
        bounds = [fill(1.0e-6, length(v)) for v in errs]
    else
        pure = K <= PureXC._float32_max_order(typeof(f))
        least = (pure ? 8 * (K + 1) : 0.5) * eps(Float32)
        within(e, b) = iszero(e) || (isfinite(e) && e <= b)
        all(e -> within(e, least), Iterators.flatten(errs)) && return Any[], want
        # `float32_bound` with κ = 1, which it is at least: the shift of the stored (or widened)
        # parameters is cheap, κ is not.
        if !(f isa PureXC.XC)
            shift = pure ? E.param_shift(f, k, x...) : E.widened_shift(f, k, x...)
            lower = [collect(E.flat(shift[n])) for n in names]
            fixed = pure ? 8 * (K + 1) : 1 / 2 + 8 * (K + 1) * eps(Float64) / eps(Float32)
            all(within(errs[j][i], (fixed + lower[j][i] / eps(Float32)) * eps(Float32)) for j in eachindex(errs) for i in eachindex(errs[j])) &&
                return Any[], want
        end
        b = E.float32_bound(f, k, x...)
        bounds = [collect(E.flat(b[n])) .* eps(Float32) for n in names]
    end
    bad = Any[]
    flat_index = 0
    κin = nothing
    κs = nothing
    for (j, n) in enumerate(names), i in eachindex(errs[j])
        flat_index += 1
        e, bnd = errs[j][i], bounds[j][i]
        (iszero(e) || (isfinite(e) && e <= bnd)) && continue
        class = "FAIL"
        if f isa PureXC.XC
            κs === nothing && (κs = kappa_sum(f, k, x))
            κs[flat_index] >= 1.0e9 && (class = "sum")
        end
        if T === Float64 && isfinite(e)
            if class == "FAIL"
                κin === nothing && (κin = reduce(vcat, [collect(E.flat(v)) for v in values(E.condition_in(f, k, x...))]))
                e <= 8 * (K + 1) * κin[flat_index] * eps(Float64) && (class = "zero")
            end
        end
        push!(bad, (n, i, e, bnd, Float64(E.flat(want[n])[i]), class))
    end
    return bad, want
end

# ------------------------------------------------------------------------------------------------
# Points.

# Restricted densities: around n_thr (and 2n_thr for the per-channel functionals), and powers of
# two from below n_thr to the top of the type in steps of `step`.
function densities(f, ::Type{T}, step) where {T}
    t = T(f.thresholds.density)
    out = T[t / 2, prevfloat(t), t, nextfloat(t), T(1.0005) * t, 2t, prevfloat(2t), nextfloat(2t), T(2.001) * t]
    lo = floor(Int, log2(Float64(t))) - 1
    hi = T === Float64 ? 1023 : 127
    append!(out, [ldexp(one(T), p) for p in lo:step:hi])
    append!(out, T[0.3, 1, 3.7])
    return sort!(unique!(out))
end

# Polarized splits of the density n, as in `xc_float32_order.jl`: one channel empty, equal and
# 3:1 channels, a second channel at n_thr (and one ulp either side) or of 1e-6·n beside n in
# either order, the ratios near ε_ζ in either order and log-spaced ratios.
function splits(f, n::T) where {T}
    t = T(f.thresholds.density)
    part(r) = (T(n / (1 + r)), T(r * n / (1 + r)))
    out = Tuple{T, T}[(n, zero(T)), (zero(T), n), (n / 2, n / 2), (n / 4 * 3, n / 4)]
    for x in (t, prevfloat(t), nextfloat(t), T(1.0e-6) * n)
        push!(out, (n, x), (x, n))
    end
    ez = Float64(f isa PureXC.XC ? eps(T) : f.thresholds.zeta)
    for r in (ez / 4, ez / 2, 2ez)
        a, b = part(r)
        push!(out, (a, b), (b, a))
    end
    append!(out, part(r) for r in exp10.(range(-12, -1; length = 4)))
    return out
end

# The splits of the orders mode at a GGA: one channel empty, equal channels, a second channel of
# 1e-6·n and one at n_thr.
few_splits(f, n::T) where {T} = ((n, zero(T)), (n / 2, n / 2), (n, T(1.0e-6) * n), (n, T(f.thresholds.density)))

# σ = s²·c·n^(8/3), c = 4·(3π²)^(2/3), rounded to T; s² over `s2`.
sigma_of(n, s2, ::Type{T}) where {T} = T(big(s2) * 4 * cbrt(3 * big(π)^2)^2 * big(n)^(big(8) / 3))
const S2 = (0.0, 1.0e-20, 1.0e-6, 0.1, 1.0, 8.0, 1.0e3, 1.0e8, 1.0e20, 1.0e60)
const S2_POLARIZED = (0.0, 1.0e-6, 1.0, 1.0e3, 1.0e20)

# The polarized σ's at the channels ρ: σ_cc from s² in each channel (0 in an empty one) and
# σαβ = +c, 0, −c and c/2, c = √σαα·√σββ rounded.
function polarized_sigmas(ρ::Tuple{T, T}, s2) where {T}
    a = iszero(ρ[1]) ? zero(T) : sigma_of(2 * big(ρ[1]), s2, T) / 4
    b = iszero(ρ[2]) ? zero(T) : sigma_of(2 * big(ρ[2]), s2, T) / 4
    c = T(sqrt(big(a)) * sqrt(big(b)))
    return c > 0 ? ((a, c, b), (a, zero(T), b), (a, -c, b), (a, c / 2, b)) : ((a, zero(T), b),)
end

# Every point of a functional (or XC) of the given family at type T: `dstep` the step of the
# density powers, `pstep` that of the polarized ones.
function points(f, gga, ::Type{T}; dstep, pstep, s2 = S2, s2p = S2_POLARIZED, few = false) where {T}
    pts = Any[]
    ns = densities(f, T, dstep)
    for n in ns
        if gga
            for s in s2
                push!(pts, (n, sigma_of(n, s, T)))
            end
        else
            push!(pts, (n,))
        end
    end
    np = densities(f, T, pstep)
    for n in np, ρ in (few && gga ? few_splits(f, n) : splits(f, n))
        if gga
            for s in s2p, σ in polarized_sigmas(ρ, s)
                push!(pts, (ρ, σ))
            end
        else
            push!(pts, (ρ,))
        end
    end
    return pts
end

# ------------------------------------------------------------------------------------------------
# Evaluation of one item.

calls(f, k, x) = try
    xc_derivatives(f, k, x...)
catch err
    err isa ArgumentError || rethrow()
    nothing
end

spin(x) = x[1] isa Tuple ? "pol" : "res"

# One line per (point, order): mode, functional, type, spin, K, status, point, then the failing
# entries.
function record(io, mode, name, T, x, K, status, bad = Any[])
    print(io, mode, '\t', name, '\t', T, '\t', spin(x), '\t', K, '\t', status, '\t', repr(x))
    for (n, i, e, b, w, c) in bad
        @printf(io, "\t%s %s[%d] err=%.3e bound=%.3e exact=%.6e", c, n, i, e, b, w)
    end
    println(io)
    return nothing
end

# Evaluates f at x at each order of `orders`, judges every entry, and checks the oracle at order
# `oracle_K` (none when nothing).
function evaluate_point(io, mode, name, f, T, x, orders; oracle_K = maximum(orders), oracle_name = name)
    for K in orders
        k = Val(K)
        got = calls(f, k, x)
        got === nothing && (record(io, mode, name, T, x, K, "reject"); continue)
        straddles(f, k, x) && (record(io, mode, name, T, x, K, "straddle"); continue)
        bad, _ = judge(f, k, x; got)
        status = isempty(bad) ? "ok" : any(b -> b[6] == "FAIL", bad) ? "FAIL" : any(b -> b[6] == "sum", bad) ? "sum" : "zero"
        record(io, mode, name, T, x, K, status, bad)
    end
    if oracle_K !== nothing && oracle_name !== nothing && calls(f, Val(oracle_K), x) !== nothing
        gap = oracle_check(oracle_name, f, oracle_K, x)
        gap > ORACLE_TOL && @printf(io, "%s\t%s\t%s\t%s\t%d\tORACLE\t%s\tgap=%.3e\n", mode, name, T, spin(x), oracle_K, repr(x), gap)
    end
    return nothing
end

# The oracle of an XC: the weighted sum of its terms' oracles.
function oracle_check(name, f::PureXC.XC, Ko, x)
    want = E.exact_at(E.exact_spec, f, Val(Ko), x, 512)
    w = flatfields(want)
    function gap_at(bits)
        o = setprecision(BigFloat, bits) do
            sum(map(t -> big(t[1]) .* Spec.outputs(term_name(t[2]), f_thresholds(t[2]), Ko, x), f.terms))
        end
        gap = 0.0
        for j in eachindex(o)
            sc = maximum(abs, w[j])
            for i in eachindex(o[j])
                den = max(abs(w[j][i]), 1.0e-30 * sc)
                gap = max(gap, iszero(den) ? (iszero(o[j][i]) ? 0.0 : Inf) : Float64(abs(o[j][i] - w[j][i]) / den))
            end
        end
        return gap
    end
    gap = gap_at(ORACLE_BITS)
    gap > ORACLE_TOL && (gap = gap_at(retry_bits(Ko, x)))
    return gap
end

# The name in `ALL_FUNCTIONALS` of a functional built by its default constructor.
function term_name(f)
    T = typeof(f.thresholds.density)
    for name in ALL_FUNCTIONALS
        g = build(name, T)
        typeof(g) == typeof(f) && E.parameters(g) == E.parameters(f) && return name
    end
    error("no default functional matches $f")
end

# The functional f with the thresholds `t` (a `Thresholds` of its type); `pbe_c` passes them to
# its PW92 part as well.
with_thr(f::PureXC.LDAExchange{T}, t) where {T} = PureXC.LDAExchange{T}(t)
with_thr(f::PureXC.PW92Correlation{T}, t) where {T} = PureXC.PW92Correlation{T}(f.params, f.fz20, t)
with_thr(f::PureXC.VWNCorrelation{T}, t) where {T} = PureXC.VWNCorrelation{T}(f.sets, f.fz20, t)
with_thr(f::PureXC.VWNRPACorrelation{T}, t) where {T} = PureXC.VWNRPACorrelation{T}(f.sets, t)
with_thr(f::PureXC.PZ81Correlation{T}, t) where {T} = PureXC.PZ81Correlation{T}(f.U, f.P, t)
with_thr(f::PureXC.PBEExchange{T}, t) where {T} = PureXC.PBEExchange{T}(f.κ, f.μ, t)
with_thr(f::PureXC.PBECorrelation{T}, t) where {T} = PureXC.PBECorrelation{T}(f.β, f.γ, f.B, with_thr(f.pw, t), t)
with_thr(f::PureXC.B88Exchange{T}, t) where {T} = PureXC.B88Exchange{T}(f.β, f.γ, t)
with_thr(f::PureXC.LYPCorrelation{T}, t) where {T} = PureXC.LYPCorrelation{T}(f.a, f.b, f.c, f.d, t)

# The threshold variants of the `thresholds` mode: (label, thresholds) of f.
function threshold_variants(name, f)
    t = f.thresholds
    T = typeof(t.density)
    out = Any[("nthr*1e3", PureXC.Thresholds{T}(t.density * T(1.0e3), t.sigma, t.zeta, t.sigma_floor))]
    if name in Spec.ZETA
        push!(out, ("ezeta=eps", PureXC.Thresholds{T}(t.density, t.sigma, eps(T), t.sigma_floor)))
        T(1.0e-10) >= eps(T) && push!(out, ("ezeta=1e-10", PureXC.Thresholds{T}(t.density, t.sigma, T(1.0e-10), t.sigma_floor)))
    end
    isgga(name) && push!(out, ("sfloor*1e3", PureXC.Thresholds{T}(t.density, t.sigma, t.zeta, t.sigma_floor * T(1.0e3))))
    return out
end

# The largest v in [lo, hi] (positive, of one type) with accept(v), for accept monotone (true below
# a limit, false above), with accept(lo) true; by bisection on the bit patterns.
function largest_accepted(accept, lo::T, hi::T) where {T <: AbstractFloat}
    accept(hi) && return hi
    U = T === Float64 ? UInt64 : UInt32
    a, b = reinterpret(U, lo), reinterpret(U, hi)
    while b - a > 1
        m = a + ((b - a) >> 1)
        accept(reinterpret(T, m)) ? (a = m) : (b = m)
    end
    return reinterpret(T, a)
end

accepts(f, K, x) = calls(f, Val(K), x) !== nothing

# The largest |σαβ| the input check accepts at σαα and σββ: from √σαα·√σββ·(1 + 8 eps) down by
# one ulp at a time.
function sigma_ab_edge(f, K, ρ, a::T, b::T) where {T}
    s = T(sqrt(big(a)) * sqrt(big(b)) * (1 + 8 * big(eps(T))))
    while !accepts(f, K, (ρ, (a, s, b)))
        s = prevfloat(s)
    end
    return s
end

# ------------------------------------------------------------------------------------------------
# The items of each mode: each a closure that evaluates its points and writes their records.

const TYPES = (Float64, Float32)

oracle_order(x, K) = min(K, 4)

function items_functional()
    items = Any[]
    for name in FUNCTIONALS, T in TYPES
        f = build(name, T)
        for x in points(f, isgga(name), T; dstep = T === Float64 ? 8 : 4, pstep = T === Float64 ? 64 : 16)
            push!(items, io -> evaluate_point(io, "functional", name, f, T, x, 0:4))
        end
    end
    return items
end

function items_xc()
    items = Any[]
    for name in XC_SUMS, T in TYPES
        f = build_xc(name, T)
        g = f.terms[1][2]
        for x in points(g, xc_isgga(name), T; dstep = T === Float64 ? 16 : 4, pstep = T === Float64 ? 64 : 16)
            push!(items, io -> evaluate_point(io, "xc", name, f, T, x, 0:4))
        end
    end
    return items
end

function items_orders()
    items = Any[]
    for name in FUNCTIONALS, T in TYPES
        f = build(name, T)
        pts = points(f, isgga(name), T; dstep = T === Float64 ? 64 : 16, pstep = T === Float64 ? 256 : 64, s2 = (0.0, 1.0, 1.0e3), s2p = (0.0, 1.0), few = true)
        for (i, x) in enumerate(pts)
            ok = i % ORACLE_STRIDE == 0
            push!(items, io -> evaluate_point(io, "orders", name, f, T, x, 5:10; oracle_K = ok ? oracle_order(x, 10) : nothing))
        end
        # Order 11 takes the order-10 domain limits: the points next to n_max and s²_max of order 10.
        for x in limit_points(name, f, T, 10)
            push!(items, io -> evaluate_point(io, "orders", name, f, T, x, 10:11; oracle_K = 4))
        end
    end
    return items
end

function items_thresholds()
    items = Any[]
    for name in FUNCTIONALS, T in TYPES
        f0 = build(name, T)
        for (label, t) in threshold_variants(name, f0)
            f = with_thr(f0, t)
            pts = points(f, isgga(name), T; dstep = T === Float64 ? 16 : 8, pstep = T === Float64 ? 128 : 32, s2 = (0.0, 1.0e-20, 1.0, 1.0e3), s2p = (0.0, 1.0, 1.0e3))
            if isgga(name)
                fl = t.sigma_floor
                for n in (2.001 * t.density, T(1.0e-6), one(T)), σ in (zero(T), fl / 2, prevfloat(fl), fl, nextfloat(fl), 2fl)
                    push!(pts, (T(n), σ), ((T(n) / 2, T(n) / 2), (σ / 4, zero(T), σ / 4)))
                end
            end
            for x in pts
                push!(items, io -> evaluate_point(io, "thresholds", "$name[$label]", f, T, x, 0:4; oracle_name = name))
            end
        end
    end
    return items
end

# The points next to the domain limits of f at order K: the largest accepted density (restricted,
# one channel, equal channels) and, for a GGA, the largest accepted σ at n ∈ {1e-6, 1, 1e6}
# (restricted, and polarized at equal channels and at a split of 1e-6 with σαβ = 0), each with
# the value one ulp below it.
function limit_points(name, f, ::Type{T}, K) where {T}
    gga = isgga(name)
    z = zero(T)
    pts = Any[]
    both(v, mk) = (push!(pts, mk(v)); push!(pts, mk(prevfloat(v))))
    lo = 2 * T(f.thresholds.density) + one(T)
    for mk in (gga ? (n -> (n, z)) : (n -> (n,)), gga ? (n -> ((n, z), (z, z, z))) : (n -> ((n, z),)), gga ? (n -> ((n, n), (z, z, z))) : (n -> ((n, n),)))
        both(largest_accepted(n -> accepts(f, K, mk(n)), lo, floatmax(T)), mk)
    end
    if gga
        for n in T.((1.0e-6, 1.0, 1.0e6))
            both(largest_accepted(s -> accepts(f, K, (n, s)), z, floatmax(T)), s -> (n, s))
            for ρ in ((n / 2, n / 2), (T(n / (1 + 1.0e-6)), T(1.0e-6 * n / (1 + 1.0e-6))))
                mk = s -> (ρ, (s, z, s))
                both(largest_accepted(s -> accepts(f, K, mk(s)), z, floatmax(T)), mk)
            end
        end
    end
    return pts
end

# n with −ε_c(n, ζ = 0) = γ of `pbe_c` (z = 1, the `zlarge` switch), by bisection in BigFloat.
function pbe_c_z1()
    return setprecision(BigFloat, 256) do
        γ = (1 - log(big(2))) / big(π)^2
        lo, hi = big(-40.0), big(100.0)
        for _ in 1:300
            m = (lo + hi) / 2
            -Spec.pw_eps0(true, exp(m)) < γ ? (lo = m) : (hi = m)
        end
        exp(lo)
    end
end

# The restricted total σ of `pbe_c` with y = A·t² = 1 at the density n (φ = 1), in BigFloat.
function pbe_c_y1(n)
    return setprecision(BigFloat, 256) do
        β, γ = Spec.d("0.06672455060314922"), (1 - log(big(2))) / big(π)^2
        A = (β / γ) / expm1(-Spec.pw_eps0(true, big(n)) / γ)
        16 * cbrt(3 * big(π)^2 * big(n)) * big(n)^2 / (big(π) * A)
    end
end

# `steps` values on either side of v, one ulp apart.
around(v::T, steps = 3) where {T} = (
    x = T[v]; for _ in 1:steps
        push!(x, prevfloat(x[1]), nextfloat(x[end])); x = sort!(x)
    end; unique!(x)
)

function items_edges()
    items = Any[]
    for name in filter(isgga, FUNCTIONALS), T in TYPES
        f = build(name, T)
        z = zero(T)
        push_points(xs, orders) = for x in xs
            push!(items, io -> evaluate_point(io, "gga_edges", name, f, T, x, orders; oracle_K = min(maximum(orders), 4)))
        end
        # Next to n_max and s²_max (t²_max) of each order.
        for K in 0:10
            push_points(limit_points(name, f, T, K), K:K)
        end
        # The σ floor, restricted and polarized, and pbe_c rule 5.
        fl = f.thresholds.sigma_floor
        pts = Any[]
        for n in T.((2.001 * f.thresholds.density, 1.0e-6, 1.0, 1.0e10)), σ in (z, fl / 2, prevfloat(fl), fl, nextfloat(fl), 2fl)
            push!(pts, (n, σ), ((n / 2, n / 2), (σ, z, σ)), ((n, z), (σ, z, z)))
        end
        # σαβ at ± its largest accepted value, n ∈ {1, 1e30} (Float32: 1e13), equal channels and a
        # split of 1e-6; the total σ cancels to rounding at −.
        for n in (one(T), T(T === Float64 ? 1.0e30 : 1.0e13)), ρ in ((n / 2, n / 2), (T(n / (1 + 1.0e-6)), T(1.0e-6 * n / (1 + 1.0e-6))))
            for s in (1.0, 1.0e-3)
                a, _, b = first(polarized_sigmas(ρ, s))
                c = sigma_ab_edge(f, 0, ρ, a, b)
                push!(pts, (ρ, (a, c, b)), (ρ, (a, -c, b)))
            end
        end
        if name === :lyp_c
            # c·m at D_X and at D_X + D (the cutoff of `_lyp_exp`), m = n^(−1/3), for each bound.
            c = big(f.c)
            for D in (700, 42.5, 85.0), w in (1, 2)
                n = T(clamp((c / (w * D))^3, floatmin(T), floatmax(T)))
                for v in around(n), x in ((v, T(1.0e-30)), ((v / 2, v / 2), (T(1.0e-30), z, T(1.0e-30))), ((v, z), (T(1.0e-30), z, z)))
                    push!(pts, x)
                end
            end
        end
        if name === :pbe_c
            n1 = T(pbe_c_z1())
            for v in around(n1), s in (z, T(1.0e-3), one(T))
                push!(pts, (v, s), ((v / 2, v / 2), (s / 4, s / 4, s / 4)))
            end
            for n in T.((1.0e-6, 1.0, 1.0e3)), s in around(T(pbe_c_y1(n)))
                push!(pts, (n, s), ((n / 2, n / 2), (s / 4, s / 4, s / 4)))
            end
        end
        push_points(pts, 0:4)
    end
    return items
end

# The array layer at the points `pts` (all restricted or all polarized) at order K: `xc_evaluate!`
# into `Array`, `view`, `OffsetArray` and `reshape` outputs, each entry against `xc_derivatives`
# with `==`.
function array_check(io, name, f, ::Type{T}, gga, pts, K) where {T}
    k = Val(K)
    pts = filter(x -> accepts(f, K, x), pts)
    isempty(pts) && return
    pol = pts[1][1] isa Tuple
    n = length(pts)
    ρ = pol ? [pts[j][1][i] for i in 1:2, j in 1:n] : [pts[j][1] for j in 1:n]
    args = gga ? (ρ, pol ? [pts[j][2][i] for i in 1:3, j in 1:n] : [pts[j][2] for j in 1:n]) : (ρ,)
    ref = [xc_derivatives(f, k, x...) for x in pts]
    for kind in (:array, :view, :offset, :reshape)
        base = xc_outputs(f, k, args...)
        out = kind === :array ? base : kind === :view ? map(a -> view(a, :, :), base) :
            kind === :offset ? map(a -> OffsetArray(a, 3, -2), base) : map(a -> reshape(view(vec(a), :), size(a)), base)
        xin = kind === :offset ? map(a -> ndims(a) == 1 ? OffsetArray(a, -2) : OffsetArray(a, 3, -2), args) : args
        xc_evaluate!(out, f, k, xin...)
        bad = 0
        for nm in keys(out), (j, c) in enumerate(axes(out[nm], 2)), (r, row) in enumerate(axes(out[nm], 1))
            out[nm][row, c] == E.flat(ref[j][nm])[r] || (bad += 1)
        end
        @printf(io, "array\t%s\t%s\t%s\t%d\t%s\t%s points=%d mismatches=%d\n", name, T, pol ? "pol" : "res", K, bad == 0 ? "ok" : "FAIL", kind, n, bad)
    end
    return nothing
end

function items_array()
    items = Any[]
    specs = Any[
        [(name, build(name, T), T, isgga(name)) for name in FUNCTIONALS, T in TYPES]...,
        [(name, build_xc(name, T), T, xc_isgga(name)) for name in XC_SUMS, T in TYPES]...,
    ]
    for (name, f, T, gga) in specs
        g = f isa PureXC.XC ? f.terms[1][2] : f
        pts = points(g, gga, T; dstep = 32, pstep = 64, s2 = (0.0, 1.0, 1.0e3), s2p = (0.0, 1.0))
        res = filter(x -> !(x[1] isa Tuple), pts)
        pol = filter(x -> x[1] isa Tuple, pts)
        top = T === Float32 ? min(10, PureXC._float32_max_order(typeof(f)) + 1) : 4
        for K in unique([0:4; top]), set in (res, pol)
            push!(items, io -> array_check(io, name, f, T, gga, set, K))
        end
    end
    return items
end

# ------------------------------------------------------------------------------------------------
# Driver.

const MODES = Dict(
    "functional" => items_functional, "xc" => items_xc, "array" => items_array,
    "orders" => items_orders, "thresholds" => items_thresholds, "gga_edges" => items_edges
)

function summary(files)
    counts = Dict{NTuple{5, String}, Dict{String, Int}}()
    fails = String[]
    for file in files, line in eachline(file)
        r = split(line, '\t')
        length(r) >= 6 || continue
        key = (r[1], r[2], r[3], r[4], r[5])
        c = get!(() -> Dict{String, Int}(), counts, key)
        st = r[1] == "array" ? r[6] : r[6]
        c[st] = get(c, st, 0) + 1
        st in ("FAIL", "ORACLE", "sum", "zero") && push!(fails, line)
    end
    println("mode\tfunctional\ttype\tspin\tK\tok\tzero\tsum\tFAIL\tORACLE\tstraddle\treject")
    for key in sort!(collect(keys(counts)))
        c = counts[key]
        println(join((key..., (get(c, s, 0) for s in ("ok", "zero", "sum", "FAIL", "ORACLE", "straddle", "reject"))...), '\t'))
    end
    println("\nentries above their bound, and oracle differences:")
    foreach(println, fails)
    return nothing
end

function main(args)
    if args[1] == "run"
        items = MODES[args[2]]()
        W, NW = parse(Int, args[3]), parse(Int, args[4])
        for (i, item) in enumerate(items)
            (i - 1) % NW == W || continue
            item(stdout)
            flush(stdout)
        end
    elseif args[1] == "count"
        println(args[2], ": ", length(MODES[args[2]]()), " items")
    elseif args[1] == "summary"
        summary(args[2:end])
    end
    return nothing
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
