# The reference rows of the VV10 term: constants, pointwise ingredients and kernel values, and the
# three-point grid G3 (sums, energy, energy density, vrho, vsigma), evaluated in 256-bit BigFloat
# from the closed forms (V2)–(V10) of `docs/superpowers/specs/2026-12-05-purexc-vv10.md` and
# rounded to the nearest Float64. Every printed row is compared with the value that spec's
# section 11 and the tests carry. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/vv10_reference.jl

module VV10Reference

using StrictMode: @strict_policy

setprecision(BigFloat, 256)

const B = BigFloat
const PI = big(pi)

# The inputs are the decimals the Float64 values print as, as the spec rows were evaluated.
D(x) = parse(BigFloat, string(x))

kk() = 3 * PI / 2 * (9 * PI)^(-B(1) / 6)
beta(b) = (3 / D(b)^2)^B("0.75") / 32
kappa(n, b) = kk() * D(b) * sqrt(cbrt(D(n)))
omega0(n, g, C) = sqrt(D(C) * (D(g) / D(n)^2)^2 + 4 * PI * D(n) / 3)
dkappa(n, b) = kappa(n, b) / (6 * D(n))
domega_dn(n, g, C) = (4 * PI / 3 - 4 * D(C) * (D(g) / D(n)^2)^2 / D(n)) / (2 * omega0(n, g, C))
domega_dg(n, g, C) = D(C) * (D(g) / D(n)^2) / (D(n)^2 * omega0(n, g, C))

kernel(R2, k1, w1, k2, w2) = (g1 = w1 * R2 + k1; g2 = w2 * R2 + k2; -3 / (2 * g1 * g2 * (g1 + g2)))

# (V10) on a grid: returns E, e, vrho, vsigma, A, U, W.
function grid(r, w, n, g, b, C)
    N = length(w)
    k = [kappa(n[i], b) for i in 1:N]
    om = [omega0(n[i], g[i], C) for i in 1:N]
    A, U, W = (zeros(B, N) for _ in 1:3)
    for i in 1:N, j in 1:N
        R2 = sum((D(r[d, i]) - D(r[d, j]))^2 for d in 1:3)
        gi, gj = om[i] * R2 + k[i], om[j] * R2 + k[j]
        phi = -3 / (2 * gi * gj * (gi + gj))
        q = D(w[j]) * D(n[j])
        A[i] += q * phi
        U[i] -= q * phi * (1 / gi + 1 / (gi + gj))
        W[i] -= q * R2 * phi * (1 / gi + 1 / (gi + gj))
    end
    be = beta(b)
    e = [D(n[i]) * (be + A[i] / 2) for i in 1:N]
    vrho = [be + A[i] + D(n[i]) * (dkappa(n[i], b) * U[i] + domega_dn(n[i], g[i], C) * W[i]) for i in 1:N]
    vsigma = [D(n[i]) * domega_dg(n[i], g[i], C) * W[i] for i in 1:N]
    return sum(D(w[i]) * e[i] for i in 1:N), e, vrho, vsigma, A, U, W
end

bad = Ref(0)
function check(label, got, want)
    ok = Float64.(got) == want
    ok || (bad[] += 1)
    println(rpad(label, 34), ok ? "ok      " : "DIFFERS ", Float64.(got))
    return ok
end

check("K_kappa", kk(), 2.6998671913905574)
check("beta(5.9)", beta(5.9), 0.0049706472663956095)
check("beta(6)", beta(6), 0.0048469003078234355)
check("beta(6.3)", beta(6.3), 0.004504847965694437)

points = (
    (0.1, 0.01, 11.036388630025076, 0.6548885557700936, 18.393981050041795, 2.8926984380808833, 1.5269773630783399),
    (0.3, 0.2, 13.254006957481373, 1.1428122231956133, 7.363337198600762, 1.544590580647971, 0.21605787480683064),
    (0.001, 1.0e-6, 5.122637822853543, 0.11911670833592738, 853.7729704755906, -150.3198430157275, 83951.27887347648),
    (10.0, 0.0, 23.777178517199484, 6.472086375185664, 0.39628630861999137, 0.3236043187592832, 0.0),
    (1.0e-13, 4.0e-26, 0.11036388630025076, 0.4000000000005236, 1.8393981050041794e11, -7.999999999984292e12, 9.99999999998691e24),
)
for (n, g, k, om, dk, dw, dwg) in points
    check("kappa n=$n", kappa(n, 6), k)
    check("omega0 n=$n g=$g", omega0(n, g, 0.01), om)
    check("dkappa/dn", dkappa(n, 6), dk)
    check("domega0/dn", domega_dn(n, g, 0.01), dw)
    check("domega0/dg", domega_dg(n, g, 0.01), dwg)
end

# Kernel between (0.3, 0.2) and (0.05, 1e-3) at b = 6, C = 0.01.
k1, w1, k2, w2 = kappa(0.3, 6), omega0(0.3, 0.2, 0.01), kappa(0.05, 6), omega0(0.05, 1.0e-3, 0.01)
check("Phi(R2 = 4)", kernel(B(4), k1, w1, k2, w2), -0.00024447779805277474)
check("Phi(R = 0)", kernel(B(0), k1, w1, k2, w2), -0.0004985792449208345)
check("diagonal -3/(4 kappa^3)", -3 / (4 * k1^3), -0.0003221214762097866)
for (R, want) in ((10, -1.150461183359445), (1000, -1.7831853096628005), (10^6, -1.783269851257671))
    check("R^6 Phi, R = $R", D(R)^6 * kernel(D(R)^2, k1, w1, k2, w2), want)
end
check("asymptote limit", -3 / (2 * w1 * w2 * (w1 + w2)), -1.7832698513422154)

# G3.
r = [0.0 1.5 0.0; 0.0 0.0 2.0; 0.0 0.0 1.0]
w = [0.5, 1.25, 2.0]
n = [0.3, 0.05, 0.001]
g = [0.2, 1.0e-3, 1.0e-7]
E, e, vrho, vsigma, A, U, W = grid(r, w, n, g, 6, 0.01)
check("G3 b=6 E", E, 0.0010311061998762576)
check("G3 b=6 e", e, [0.0014435801992120627, 0.0002398323340270656, 4.762841368197157e-6])
check("G3 b=6 vrho", vrho, [0.0047962363132515035, 0.004773190394207888, 0.004718276651400755])
check("G3 b=6 vsigma", vsigma, [3.3592144882151334e-7, 2.8416176422905915e-6, 0.003269041209942151])
check("G3 b=6 A", A, [-6.993262089978663e-5, -0.00010050725456424686, -0.00016811787925255747])
check("G3 b=6 U", U, [7.63563883121407e-6, 1.4152126939123004e-5, 3.9004944316391794e-5])
check("G3 b=6 W", W, [5.182584359581868e-6, 1.6317647181177647e-5, 0.00021408576767319352])
E, e, vrho, vsigma = grid(r, w, n, g, 5.9, 0.0093)
check("G3 b=5.9 E", E, 0.0010572307312221034)
check("G3 b=5.9 e", e, [0.0014801837082038382, 0.0002458982973322747, 4.883002727420424e-6])
check("G3 b=5.9 vrho", vrho, [0.004917520411066821, 0.004893414991432259, 0.00483663935143266])
check("G3 b=5.9 vsigma", vsigma, [3.315078880018257e-7, 2.8029963682087623e-6, 0.003219062978456392])
E, e, vrho, vsigma = grid(r, w, n, zeros(3), 6, 0.01)
check("G3 gamma=0 E", E, 0.0010310870503150223)
check("G3 gamma=0 e", e, [0.0014435614474464324, 0.00023982547057889463, 4.762244184093934e-6])
check("G3 gamma=0 vrho", vrho, [0.00479668220973431, 0.004773133544157642, 0.004718140710515918])
check("G3 gamma=0 vsigma", vsigma, [0.0, 0.0, 0.0])
E, e, vrho, vsigma = grid(r[:, 1:2], w[1:2], n[1:2], g[1:2], 6, 0.01)
check("two points E", E, 0.0010217374764038558)
check("two points e", e, [0.0014437584673011752, 0.00023988659420261452])
check("two points vrho", vrho, [0.004796920916328126, 0.004774451475707333])
check("two points vsigma", vsigma, [2.9984202064279005e-7, 2.4873736525842412e-6])
E, e = grid(r[:, 1:1], w[1:1], n[1:1], g[1:1], 6, 0.01)
check("one point e", e, [0.0014468223591323104])

println(iszero(bad[]) ? "all rows agree" : "$(bad[]) rows differ")

@strict_policy (:typestable, :noboxing)

end
