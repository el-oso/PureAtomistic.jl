# The vdW-DF kernel φ(d, d′) of [D04] Eqs. (14)-(16) (Dion et al., Phys. Rev. Lett. 92, 246401 (2004);
# arXiv:cond-mat/0402105, and its erratum) in any floating-point type, and the committed reference rows
# of `specs/nlc/vdw_df.md` section 11. Not run by the test suite; `test/vdw_kernel_tests.jl` includes the
# module.
#
#     julia --project=PureXC/test PureXC/test/scans/vdw_kernel_reference.jl rows > PureXC/test/scans/data/vdw_kernel_rows_raw.txt
#     julia --project=PureXC/test PureXC/test/scans/vdw_kernel_reference.jl sumrule
#
# Evaluation. With ν(y) = y²/(2h(y/d)), ν′ likewise, h(t) = 1 − exp(−4πt²/9), T of Eq. (15) is the
# frequency integral
#
#     T(w, x, y, z) = (1/4π) ∫_{−∞}^{∞} du [ 1/((w+iu)(y−iu)(x−iu)(z+iu)) + 1/((w+iu)(y+iu)(x−iu)(z−iu)) ]
#
# (a residue sum, checked against T in the tests), and W of Eq. (16) is
# a²b²W(a,b) = 2 Σ_k ᾱ_k(a) β̄_k(b) with
#
#     ᾱ = ((3−a²) sin a/a, sin a/a, cos a, −3 cos a),   β̄ = (cos b − sin b/b, b sin b, (3−b²) sin b/b, cos b).
#
# Both factors depend on one of a, b, so with F₁(a) = 1/((ν+iu)(ν′−iu)), F₂(a) = 1/((ν+iu)(ν′+iu)) and
# the four integrals B_m(u) = ∫₀^∞ g_m(a) F(a, u) da, g = (sin a/a, a sin a, cos a, cos a − sin a/a),
#
#     φ = (2/π³) ∫₀^∞ du Σ_j Re[(3B₁−B₂) B̄₄ + B₁ B̄₂ + B₃ conj(3B₁−B₂) − 3 |B₃|²]_j .
#
# Each B_m is a quadrature on [0, A] plus the asymptotic series of the integral from A to ∞, where
# ν = ν′ = a²/2 to the working precision. The variable of the outer integral is s = √u.

module VdWKernelReference

    using StrictMode: @strict_policy
    using PureTaylor: Taylor, value

    # The plain number of `x`: `x` itself, or the value of a Taylor number.
    plain(x::AbstractFloat) = x
    plain(x::Taylor) = value(x)

    """
        Config(rule, n, h, panel, digits, ratio, smax)

    The quadrature of `kernel_phi`: `rule` is `:gl` (Gauss-Legendre with `n` nodes per panel) or `:ts`
    (tanh-sinh with step `h` per panel); `panel` is the length of the uniform a-panels (panels grow
    geometrically by `ratio` from the origin up to it, and over all s); `digits` is the number of decimal
    digits sought; `smax` the upper limit of s.
    """
    struct Config
        rule::Symbol
        n::Int
        h::Float64
        panel::Float64
        digits::Int
        ratio::Float64
        smax::Float64
    end

    # Gauss-Legendre nodes and weights on [-1, 1]: Newton's iteration on the Legendre polynomial from
    # the Chebyshev guess.
    function gauss_legendre(::Type{T}, n::Int) where {T <: AbstractFloat}
        x = Vector{T}(undef, n)
        w = Vector{T}(undef, n)
        for i in 1:((n + 1) ÷ 2)
            z = T(cos(π * (i - 0.25) / (n + 0.5)))
            pp = zero(T)
            for _ in 1:30
                p1 = one(T)
                p2 = zero(T)
                for j in 1:n
                    p3 = p2
                    p2 = p1
                    p1 = ((2j - 1) * z * p2 - (j - 1) * p3) / j
                end
                pp = n * (z * p1 - p2) / (z^2 - 1)
                dz = p1 / pp
                z -= dz
                abs(dz) <= 2 * eps(T) * abs(z) && break
            end
            x[i] = -z
            x[n + 1 - i] = z
            w[i] = 2 / ((1 - z^2) * pp^2)
            w[n + 1 - i] = w[i]
        end
        return x, w
    end

    # Nodes and weights of the rule of `cfg` on every panel between consecutive `edges`.
    function panel_nodes(edges::Vector{T}, cfg::Config) where {T <: AbstractFloat}
        xs = T[]
        ws = T[]
        if cfg.rule === :gl
            gx, gw = gauss_legendre(T, cfg.n)
            for p in 1:(length(edges) - 1)
                lo = edges[p]
                len = edges[p + 1] - lo
                for i in eachindex(gx)
                    push!(xs, lo + len * (1 + gx[i]) / 2)
                    push!(ws, len * gw[i] / 2)
                end
            end
        else
            h = T(cfg.h)
            tmax = T(asinh(2 * log(10.0) * (cfg.digits + 4) / π))
            jmax = ceil(Int, tmax / h)
            for p in 1:(length(edges) - 1)
                lo = edges[p]
                len = edges[p + 1] - lo
                for j in (-jmax):jmax
                    t = j * h
                    v = T(π) / 2 * sinh(t)
                    frac = inv(1 + exp(-2v))
                    push!(xs, lo + len * frac)
                    push!(ws, len * h * T(π) * cosh(t) * frac * (1 - frac))
                end
            end
        end
        return xs, ws
    end

    # Panel edges 0, e0, e0·ratio, e0·ratio², … below `switch`, then multiples of `len` up to `top`.
    function graded_edges(top::T, e0::T, ratio::T, switch::T, len::T) where {T <: AbstractFloat}
        edges = T[zero(T)]
        x = e0
        while x < min(switch, top)
            push!(edges, x)
            x *= ratio
        end
        k = floor(Int, edges[end] / len) + 1
        while k * len < top
            push!(edges, k * len)
            k += 1
        end
        push!(edges, top)
        return edges
    end

    # cos a − sin a / a without cancellation at small a.
    function cos_minus_sinc(a::T) where {T <: AbstractFloat}
        a >= T(1) / 2 && return cos(a) - sin(a) / a
        a2 = a * a
        term = -a2 / 3
        s = term
        for k in 2:40
            term *= -a2 / ((2k) * (2k + 1)) * (2k) / (2k - 2)
            s += term
            abs(term) <= eps(T) * abs(s) / 8 && break
        end
        return s
    end

    # ν(a) = a²/(2h(a/d)) with h(t) = 1 − exp(−4πt²/9), and ν of the limit d → 0 for d = 0.
    @inline function nu_of(a::T, d::Real, γ::T) where {T <: AbstractFloat}
        iszero(d) && return a * a / 2
        return a * a / (2 * (-expm1(-γ * (a / d)^2)))
    end

    # Taylor coefficients about `A` of 4/p(t), p(t) = Σ p[m+1] t^m of degree 4, to `K` terms.
    function inverse_series(p::NTuple{5, Complex{T}}, K::Int) where {T <: AbstractFloat}
        c = Vector{Complex{T}}(undef, K)
        c[1] = 4 / p[1]
        for m in 2:K
            s = zero(Complex{T})
            for l in 1:min(m - 1, 4)
                s += p[l + 1] * c[m - l]
            end
            c[m] = -s / p[1]
        end
        return c
    end

    # ∫_A^∞ e^{iσa} G(a) da for G with Taylor coefficients `g` about A: −e^{iσA} Σ (−1)^m m! g_m/(iσ)^{m+1}.
    function exp_tail(σ::Int, g::Vector{Complex{T}}, eA::Complex{T}) where {T <: AbstractFloat}
        iσ = Complex{T}(0, σ)
        s = zero(Complex{T})
        f = one(T)
        pw = inv(iσ)
        for m in eachindex(g)
            s += (isodd(m - 1) ? -f : f) * g[m] * pw
            f *= m
            pw /= iσ
        end
        return -eA * s
    end

    # (∫ sin a G, ∫ cos a G) over [A, ∞).
    function sin_cos_tail(g::Vector{Complex{T}}, cA::T, sA::T) where {T <: AbstractFloat}
        tp = exp_tail(1, g, Complex{T}(cA, sA))
        tm = exp_tail(-1, g, Complex{T}(cA, -sA))
        return (tp - tm) / Complex{T}(0, 2), (tp + tm) / 2
    end

    # The four integrals B₁…B₄ of F₁ (j = 1) or F₂ (j = 2) over [A, ∞) at u.
    function tail_sums(j::Int, A::T, u::T, K::Int, cA::T, sA::T) where {T <: AbstractFloat}
        if j == 1
            p = (A^4 + 4u^2, 4A^3, 6A^2, 4A, one(T))
            pc = map(x -> Complex{T}(x), p)
        else
            q0 = Complex{T}(A^2, 2u)
            q1 = Complex{T}(2A)
            pc = (q0 * q0, 2 * q0 * q1, q1 * q1 + 2 * q0, 2 * q1, Complex{T}(1))
        end
        f = inverse_series(pc, K)
        finv = Vector{Complex{T}}(undef, K)
        af = Vector{Complex{T}}(undef, K)
        finv[1] = f[1] / A
        af[1] = A * f[1]
        for m in 2:K
            finv[m] = (f[m] - finv[m - 1]) / A
            af[m] = A * f[m] + f[m - 1]
        end
        m1, _ = sin_cos_tail(finv, cA, sA)
        m2, _ = sin_cos_tail(af, cA, sA)
        _, m3 = sin_cos_tail(f, cA, sA)
        return (m1, m2, m3, m3 - m1)
    end

    # Σ_k Re P_k conj(Q_k) with P = (3B₁−B₂, B₁, B₃, −3B₃), Q = (B₄, B₂, 3B₁−B₂, B₃).
    @inline function pair_form(B::NTuple{4, Complex{T}}) where {T <: Real}
        t = 3 * B[1] - B[2]
        return real(t * conj(B[4]) + B[1] * conj(B[2]) + B[3] * conj(t) - 3 * B[3] * conj(B[3]))
    end

    """
        kernel_phi(d, dp, cfg)

    φ(d, d′) by the frequency form of the header, in the type of `d` and `dp` (a `PureTaylor.Taylor` argument
    gives the derivative with respect to it through the weights of the quadrature). A zero argument is
    the limit d → 0 (ν = a²/2).
    """
    function kernel_phi(d::Real, dp::Real, cfg::Config)
        T = promote_type(typeof(plain(d)), typeof(plain(dp)))
        γ = 4 * T(π) / 9
        D = cfg.digits
        dmax = max(plain(d), plain(dp))
        dmin = min(plain(d), plain(dp))
        L = T(cfg.panel)
        A = ceil(max(T(4D), sqrt(T(2.4D) / γ) * dmax) / L) * L
        K = ceil(Int, 1.8D)
        pos = iszero(dmin) ? dmax : dmin
        scale = iszero(pos) ? one(T) : min(pos, one(T))
        e0 = scale / 20
        r = T(cfg.ratio)
        a, wa = panel_nodes(graded_edges(A, e0, r, 2 * L, L), cfg)
        na = length(a)
        νa = [nu_of(x, d, γ) for x in a]
        νpa = [nu_of(x, dp, γ) for x in a]
        return phi_sum(νa, νpa, a, wa, A, K, scale, cfg)
    end

    # The sum of the header over the nodes `a` (weights `wa`) of the inner integral and the frequency
    # nodes of `cfg`, for the values `νa`, `νpa` of ν and ν′ at `a`; they may be automatic-differentiation
    # numbers, in which case so is the result.
    function phi_sum(νa::AbstractVector, νpa::AbstractVector, a::Vector{T}, wa::Vector{T}, A::T, K::Int, scale::T, cfg::Config) where {T <: AbstractFloat}
        S = promote_type(eltype(νa), eltype(νpa))
        r = T(cfg.ratio)
        na = length(a)
        g1 = [sin(x) / x for x in a]
        g2 = [x * sin(x) for x in a]
        g3 = [cos(x) for x in a]
        g4 = [cos_minus_sinc(x) for x in a]
        for i in 1:na
            g1[i] *= wa[i]
            g2[i] *= wa[i]
            g3[i] *= wa[i]
            g4[i] *= wa[i]
        end
        cA = cos(A)
        sA = sin(A)
        smax = T(cfg.smax)
        s, ws = panel_nodes(graded_edges(smax, scale / 20, r, smax, smax), cfg)
        total = zero(S)
        for q in eachindex(s)
            u = s[q]^2
            R = zero(S)
            for j in 1:2
                tl = tail_sums(j, A, u, K, cA, sA)
                b1 = Complex{S}(tl[1])
                b2 = Complex{S}(tl[2])
                b3 = Complex{S}(tl[3])
                b4 = Complex{S}(tl[4])
                for i in 1:na
                    x = complex(νa[i], u)
                    y = j == 1 ? complex(νpa[i], -u) : complex(νpa[i], u)
                    F = inv(x * y)
                    b1 += g1[i] * F
                    b2 += g2[i] * F
                    b3 += g3[i] * F
                    b4 += g4[i] * F
                end
                R += pair_form((b1, b2, b3, b4))
            end
            total += 2 * s[q] * ws[q] * R
        end
        return 2 * total / T(π)^3
    end

    # The committed reference points: 24 log-spaced values of d from 1e-3 to 40, every pair d <= d′.
    function reference_points()
        vals = exp.(range(log(1.0e-3), log(40.0); length = 24))
        return [(vals[i], vals[j]) for i in 1:24 for j in i:24]
    end

    # One output line per point: d, d′, then φ by Gauss-Legendre (two configurations) and tanh-sinh,
    # 192-bit BigFloat, each to 40 digits.
    function rows(io::IO)
        pts = reference_points()
        lk = ReentrantLock()
        cg1 = Config(:gl, 24, 0.0, 3.0, 36, 1.5, 1.0e9)
        cg2 = Config(:gl, 32, 0.0, 2.0, 36, 1.3, 1.0e10)
        ct = Config(:ts, 0, 0.05, 3.0, 36, 1.5, 1.0e9)
        Threads.@threads :dynamic for p in eachindex(pts)
            setprecision(BigFloat, 192) do
                d = BigFloat(pts[p][1])
                dp = BigFloat(pts[p][2])
                v1 = kernel_phi(d, dp, cg1)
                v2 = kernel_phi(d, dp, cg2)
                v3 = kernel_phi(d, dp, ct)
                lock(lk) do
                    println(io, p, ' ', Float64(d), ' ', Float64(dp), ' ', string(v1), ' ', string(v2), ' ', string(v3))
                    flush(io)
                end
            end
        end
        return nothing
    end

    # Float64 and 192-bit BigFloat configurations: tolerance in decimal digits 12 and 36.
    default_config(::Type{Float64}) = Config(:gl, 16, 0.0, 3.0, 14, 1.5, 1.0e4)
    default_config(::Type{BigFloat}) = Config(:gl, 32, 0.0, 3.0, 36, 1.5, 1.0e9)

    # The uniform-gas sum rule of [D04]: ∫ 4π D² φ(D, D) dD over (0, ∞) vanishes. Gauss-Legendre of `n`
    # nodes on `npanel` log-spaced panels over [1e-2, dmax] and one panel on [0, 1e-2], plus the integral
    # of the asymptote -C/(2D⁶) beyond dmax. Returns (integral below dmax, tail, total).
    function sum_rule(; n::Int = 16, npanel::Int = 40, dmax::Float64 = 40.0)
        gx, gw = gauss_legendre(Float64, n)
        cfg = default_config(Float64)
        edges = vcat(0.0, exp.(range(log(1.0e-2), log(dmax); length = npanel + 1)))
        total = 0.0
        for p in 1:(length(edges) - 1)
            lo = edges[p]
            hi = edges[p + 1]
            for i in eachindex(gx)
                D = lo + (hi - lo) * (1 + gx[i]) / 2
                total += (hi - lo) / 2 * gw[i] * 4π * D^2 * kernel_phi(D, D, cfg)
            end
        end
        tail = -2π * 12 * (4π / 9)^3 / (3 * dmax^3)
        return total, tail, total + tail
    end

    @strict_policy (:typestable, :noboxing)

end

if abspath(PROGRAM_FILE) == (@__FILE__)
    get(ARGS, 1, "") == "rows" && VdWKernelReference.rows(stdout)
    get(ARGS, 1, "") == "sumrule" && println(VdWKernelReference.sum_rule())
end
