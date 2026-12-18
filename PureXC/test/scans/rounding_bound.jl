# A first-order bound on the rounding error of the order-1 nonlocal outputs `e`, `vrho` and `vsigma` of a
# grid, for any `_nlc_pair` term and number type. Not run by the test suite; `test/rounding_bound_tests.jl`
# includes the module.
#
# Model. Every arithmetic operation z = f(x, y) returns z (1 + ε) with |ε| ≤ u, u = eps(T)/2, and log, exp
# and log1p with |ε| ≤ 2u (at most 1 ulp). Converting a Float64 constant to T is one operation of the same
# kind when T is Float32. The sensitivities ∂y/∂ε_k of a pair term y to every ε_k are exact first-order
# derivatives, taken by PureTaylor with the noise variables of `G` operations at a time; the rounding error of
# the term is bounded by Σ_k u_k |∂y/∂ε_k|, which keeps the cancellations among the paths of one operation
# (a sum of absolute path products would not). The row sums add the bounds of the terms, plus (K − 1) u times
# the sum of the absolute terms for the additions in any order, and the finishing arithmetic of
# `_nlc_finish` is propagated exactly to first order. The positions, weights and the point data `p`, `dn`
# and `dg` enter as given: the rounding of the q0 stage that computes them is not bounded, and a comparison
# with exact outputs relies on the slack of its tolerance for it.
module RoundingBound

    using PureXC, PureTaylor
    using StrictMode: @strict_policy

    # Noise variables per pass over a pair evaluation.
    const G = 24
    const FULL = foldl(+, ntuple(k -> variable(Val(G), Val(1), Val(k), 0.0), Val(G)))
    const TF = typeof(FULL)
    const NOISE = TF[variable(Val(G), Val(1), Val(k), 0.0) + FULL * 0.0 for k in 1:G]
    const ONES = ntuple(_ -> 1.0, Val(G))

    # State of the current pass: operations seen so far, the first noise index of the group, whether the
    # conversion of a Float64 constant rounds, and the unit-roundoff factor of each operation (filled by the
    # counting pass, which runs on plain Float64 values).
    const COUNT = Ref(0)
    const FIRST = Ref(1)
    const CONVERT_ROUNDS = Ref(false)
    const FACTORS = Float64[]

    # A number carrying its value (`Tt = Float64`, counting pass) or the first-order Taylor polynomial of the
    # value in the noise variables (`Tt = TF`).
    struct Noisy{Tt} <: Real
        t::Tt
        Noisy{Tt}(t, ::Val{:raw}) where {Tt} = new{Tt}(t)
    end
    @inline raw(t::Tt) where {Tt} = Noisy{Tt}(t, Val(:raw))

    @inline constant(::Type{Float64}, x::Real) = Float64(x)
    @inline constant(::Type{TF}, x::Real) = FULL * 0.0 + Float64(x)
    @inline val(x::Noisy{Float64}) = x.t
    @inline val(x::Noisy{TF}) = value(x.t)

    function tick(z::Noisy{Float64}, f::Float64)
        COUNT[] += 1
        length(FACTORS) < COUNT[] && push!(FACTORS, f)
        return z
    end
    @inline function tick(z::Noisy{TF}, ::Float64)
        COUNT[] += 1
        k = COUNT[] - FIRST[]
        return 0 <= k < G ? raw(z.t + value(z.t) * NOISE[k + 1]) : z
    end

    Base.:+(a::Noisy{Tt}, b::Noisy{Tt}) where {Tt} = tick(raw(a.t + b.t), 1.0)
    Base.:-(a::Noisy{Tt}, b::Noisy{Tt}) where {Tt} = tick(raw(a.t - b.t), 1.0)
    Base.:*(a::Noisy{Tt}, b::Noisy{Tt}) where {Tt} = tick(raw(a.t * b.t), 1.0)
    Base.:/(a::Noisy{Tt}, b::Noisy{Tt}) where {Tt} = tick(raw(a.t / b.t), 1.0)
    Base.:-(a::Noisy{Tt}) where {Tt} = raw(-a.t)
    Base.sqrt(a::Noisy{Tt}) where {Tt} = tick(raw(sqrt(a.t)), 1.0)
    Base.log(a::Noisy{Tt}) where {Tt} = tick(raw(log(a.t)), 2.0)
    Base.log1p(a::Noisy{Tt}) where {Tt} = tick(raw(log1p(a.t)), 2.0)
    Base.exp(a::Noisy{Tt}) where {Tt} = tick(raw(exp(a.t)), 2.0)
    Base.floor(::Type{I}, a::Noisy) where {I <: Integer} = floor(I, val(a))
    Base.:<(a::Noisy, b::Noisy) = val(a) < val(b)
    Base.:<=(a::Noisy, b::Noisy) = val(a) <= val(b)
    Base.isless(a::Noisy, b::Noisy) = val(a) < val(b)
    Base.isfinite(a::Noisy) = isfinite(val(a))
    Base.:(==)(a::Noisy, b::Noisy) = val(a) == val(b)
    Base.max(a::Noisy{Tt}, b::Noisy{Tt}) where {Tt} = val(a) >= val(b) ? a : b
    Base.min(a::Noisy{Tt}, b::Noisy{Tt}) where {Tt} = val(a) <= val(b) ? a : b
    Base.zero(::Type{Noisy{Tt}}) where {Tt} = raw(constant(Tt, 0.0))
    Base.zero(::Noisy{Tt}) where {Tt} = raw(constant(Tt, 0.0))
    Base.one(::Type{Noisy{Tt}}) where {Tt} = raw(constant(Tt, 1.0))
    Base.promote_rule(::Type{Noisy{Tt}}, ::Type{<:Real}) where {Tt} = Noisy{Tt}
    Base.convert(::Type{Noisy{Tt}}, x::Real) where {Tt} = raw(constant(Tt, x))
    Base.convert(::Type{Noisy{Tt}}, x::Noisy{Tt}) where {Tt} = x
    function Noisy{Tt}(x::Real) where {Tt}
        z = raw(constant(Tt, x))
        return CONVERT_ROUNDS[] && !(x isa Integer) ? tick(z, 1.0) : z
    end

    # One pair term of the order-1 row sums: `qj φ` and `qj dφ` of `_nlc_pair`, the arithmetic of `_nlc_row` from
    # the coordinates on.
    function pair_terms(term, ::Type{Tt}, xi::NTuple{3, T}, xj::NTuple{3, T}, pi0::T, pj0::T, qj::T) where {Tt, T}
        c(x) = raw(constant(Tt, x))
        dx = c(xi[1]) - c(xj[1])
        dy = c(xi[2]) - c(xj[2])
        dz = c(xi[3]) - c(xj[3])
        R2 = dx * dx + dy * dy + dz * dz
        v = PureXC._nlc_pair(term, Val(1), R2, (c(pi0),), (c(pj0),))
        q = c(qj)
        return q * v.phi, q * v.dphi[1]
    end

    # The values of the two terms and the bounds Σ u_k |∂term/∂ε_k| on their rounding errors.
    function pair_bounds(term, xi::NTuple{3, T}, xj::NTuple{3, T}, pi0::T, pj0::T, qj::T) where {T}
        u = Float64(eps(T)) / 2
        CONVERT_ROUNDS[] = T === Float32
        COUNT[] = 0
        empty!(FACTORS)
        pair_terms(term, Float64, xi, xj, pi0, pj0, qj)
        nops = COUNT[]
        vphi = 0.0
        vd = 0.0
        bphi = 0.0
        bd = 0.0
        first = 1
        while first <= nops
            FIRST[] = first
            COUNT[] = 0
            a, b = pair_terms(term, TF, xi, xj, pi0, pj0, qj)
            da = derivatives(a.t, ONES)
            db = derivatives(b.t, ONES)
            vphi = da[1]
            vd = db[1]
            for m in 1:min(G, nops - first + 1)
                f = u * FACTORS[first + m - 1]
                bphi += f * abs(da[m + 1])
                bd += f * abs(db[m + 1])
            end
            first += G
        end
        return vphi, vd, bphi, bd
    end

    """
        entry_bounds(term, ws) -> (; e, vrho, vsigma)

    The first-order bounds on the rounding error of the order-1 outputs of every kept point of the prepared
    workspace `ws`, for the point data and positions it holds.
    """
    function entry_bounds(term, ws::PureXC.NLCWorkspace{T, 1}) where {T}
        K = ws.nkept
        u = Float64(eps(T)) / 2
        beta = Float64(PureXC._nlc_beta(term))
        scale = Float64(PureXC._nlc_scale(term))
        be = zeros(Float64, K)
        bvrho = zeros(Float64, K)
        bvsigma = zeros(Float64, K)
        for s in 1:K
            row = PureXC._nlc_row(term, Val(1), ws, s)
            dA = 0.0
            dB = 0.0
            sA = 0.0
            sB = 0.0
            for j in 1:K
                j == s && continue
                xi = (ws.x[s], ws.y[s], ws.z[s])
                xj = (ws.x[j], ws.y[j], ws.z[j])
                phi_t, d_t, bphi, bd = pair_bounds(term, xi, xj, ws.p[1][s], ws.p[1][j], ws.q[j])
                dA += bphi
                dB += bd
                sA += abs(phi_t)
                sB += abs(d_t)
            end
            A = scale * Float64(row.A)
            B = scale * Float64(row.B[1])
            δA = abs(scale) * (dA + (K - 1) * u * sA) + u * abs(A)
            δB = abs(scale) * (dB + (K - 1) * u * sB) + u * abs(B)
            n = Float64(ws.n[s])
            dn = Float64(ws.dn[1][s])
            dg = Float64(ws.dg[1][s])
            t2 = beta + A / 2
            e = n * t2
            vrho = beta + A + n * dn * B
            vsigma = n * dg * B
            be[s] = abs(n) * (δA / 2 + u * abs(t2)) + u * abs(e)
            bvrho[s] = δA + u * (abs(beta + A) + 2 * abs(n * dn * B) + abs(vrho)) + abs(n * dn) * δB
            bvsigma[s] = abs(n * dg) * δB + 2 * u * abs(vsigma)
        end
        return (; e = be, vrho = bvrho, vsigma = bvsigma)
    end

    @strict_policy (:typestable, :noboxing)

end
