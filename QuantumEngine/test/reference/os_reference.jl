# An Obara–Saika reference for the one-electron and electron-repulsion integrals, in 256-bit
# BigFloat: the recurrences of Obara & Saika, J. Chem. Phys. 84, 3963 (1986), and the horizontal
# recurrence of Head-Gordon & Pople, J. Chem. Phys. 89, 5777 (1988).
#
# Every function evaluates the recurrences twice in step: once with the signed terms, giving the
# integral, and once with the absolute value of every term, giving `S_abs`, the sum of the
# absolute values of the terms that make up each entry. `S_abs` scales the rounding error of any
# code that sums the same mathematical terms; it is zero only for an entry whose every term is
# exactly zero.
#
# An item that uses this module lists `BoysReference` before `OSReference` in its `setup`: the
# setup modules are evaluated in that order, and this module imports `boys_big` from its sibling.
@testmodule OSReference begin
    using ..BoysReference: boys_big
    using QuantumEngine.Basis: ncart, cartesian_component, primitive_norm

    export overlap_ref, kinetic_ref, nuclear_ref, eri_ref, normalized_error

    const PRECISION = 256

    """
        normalized_error(x, ref, S_abs) -> Float64

    `|x − ref| / S_abs`. An entry with `S_abs == 0` has only exactly-zero terms, so its reference
    is exactly zero; the error is then 0 when `x` is zero and `Inf` otherwise.
    """
    function normalized_error(x, ref, S_abs)
        iszero(S_abs) && return iszero(x) ? 0.0 : Inf
        return setprecision(BigFloat, PRECISION) do
            Float64(abs(big(x) - ref) / S_abs)
        end
    end

    const Comp = NTuple{3, Int}
    # A value and its absolute term sum.
    const VA = Tuple{BigFloat, BigFloat}

    lower(a::Comp, i) = Base.setindex(a, a[i] - 1, i)
    raise(a::Comp, i) = Base.setindex(a, a[i] + 1, i)
    # The axis a recurrence lowers: the first with a nonzero exponent.
    axis(a::Comp) = a[1] > 0 ? 1 : a[2] > 0 ? 2 : 3
    total(a::Comp) = a[1] + a[2] + a[3]

    # Accumulates `c · x` into the value/absolute pair `acc`.
    axpy(acc::VA, c, x::VA) = (acc[1] + c * x[1], acc[2] + abs(c) * x[2])

    zeroVA() = (zero(BigFloat), zero(BigFloat))

    # The shell's center, exponents and coefficients in BigFloat, and, for each primitive k and
    # component i, the factor `coefficient_k · primitive_norm(α_k, component_i)`.
    function shell_data(s)
        C = big.(collect(s.center))
        α = big.(s.exponents)
        comps = [cartesian_component(s.l, i) for i in 1:ncart(s.l)]
        w = [big(s.coefficients[k]) * primitive_norm(α[k], c...) for k in eachindex(α), c in comps]
        return C, α, comps, w
    end

    # ---- overlap and kinetic energy ----

    # The 1D overlap table `s[i+1, j+1]` (value, absolute sum) for i ≤ imax, j ≤ jmax: Obara–Saika
    # `s_{i+1,j} = PA s_{ij} + (i s_{i−1,j} + j s_{i,j−1}) / 2p`, and the same with PB on j.
    function overlap_1d(imax, jmax, PA, PB, p, s00)
        s = fill(zeroVA(), imax + 1, jmax + 1)
        s[1, 1] = (s00, abs(s00))
        h = 1 / (2p)
        for j in 0:jmax, i in 0:imax
            (i == 0 && j == 0) && continue
            acc = zeroVA()
            if j == 0
                acc = axpy(acc, PA, s[i, 1])
                i >= 2 && (acc = axpy(acc, (i - 1) * h, s[i - 1, 1]))
            else
                acc = axpy(acc, PB, s[i + 1, j])
                i >= 1 && (acc = axpy(acc, i * h, s[i, j]))
                j >= 2 && (acc = axpy(acc, (j - 1) * h, s[i + 1, j - 1]))
            end
            s[i + 1, j + 1] = acc
        end
        return s
    end

    # The overlap and kinetic-energy integrals of one primitive pair, for every component pair.
    struct PrimPair
        s::NTuple{3, Matrix{VA}}
        α::BigFloat
        β::BigFloat
        ξ::BigFloat
        p::BigFloat
        PA::Vector{BigFloat}
        PB::Vector{BigFloat}
        AB2::BigFloat
    end

    function PrimPair(A, α, B, β, la, lb)
        p = α + β
        ξ = α * β / p
        P = (α .* A .+ β .* B) ./ p
        PA, PB = P .- A, P .- B
        s = ntuple(3) do x
            s00 = sqrt(big(π) / p) * exp(-ξ * (A[x] - B[x])^2)
            overlap_1d(la + 1, lb + 1, PA[x], PB[x], p, s00)
        end
        return PrimPair(s, α, β, ξ, p, PA, PB, sum(abs2, A .- B))
    end

    function overlap3(pp::PrimPair, a::Comp, b::Comp)
        (minimum(a) < 0 || minimum(b) < 0) && return zeroVA()
        v = one(BigFloat)
        w = one(BigFloat)
        for x in 1:3
            e = pp.s[x][a[x] + 1, b[x] + 1]
            v *= e[1]
            w *= e[2]
        end
        return (v, w)
    end

    # Obara–Saika kinetic-energy recurrence:
    # (a+1ᵢ|T|b) = PAᵢ (a|T|b) + [Nᵢ(a) (a−1ᵢ|T|b) + Nᵢ(b) (a|T|b−1ᵢ)] / 2p
    #              + 2ξ [(a+1ᵢ|b) − Nᵢ(a)/(2α) (a−1ᵢ|b)],
    # the same on b with PB and β, and (0|T|0) = ξ (3 − 2ξ |AB|²) (0|0).
    function kinetic3(pp::PrimPair, a::Comp, b::Comp, memo)
        (minimum(a) < 0 || minimum(b) < 0) && return zeroVA()
        key = (a, b)
        haskey(memo, key) && return memo[key]
        h = 1 / (2 * pp.p)
        if total(a) == 0 && total(b) == 0
            s = overlap3(pp, a, b)
            r = (pp.ξ * (3 - 2 * pp.ξ * pp.AB2) * s[1], (3 * pp.ξ + 2 * pp.ξ^2 * pp.AB2) * s[2])
        elseif total(b) > 0
            i = axis(b)
            b1 = lower(b, i)
            r = axpy(zeroVA(), pp.PB[i], kinetic3(pp, a, b1, memo))
            a[i] > 0 && (r = axpy(r, a[i] * h, kinetic3(pp, lower(a, i), b1, memo)))
            b1[i] > 0 && (r = axpy(r, b1[i] * h, kinetic3(pp, a, lower(b1, i), memo)))
            r = axpy(r, 2 * pp.ξ, overlap3(pp, a, b))
            b1[i] > 0 && (r = axpy(r, -2 * pp.ξ * b1[i] / (2 * pp.β), overlap3(pp, a, lower(b1, i))))
        else
            i = axis(a)
            a1 = lower(a, i)
            r = axpy(zeroVA(), pp.PA[i], kinetic3(pp, a1, b, memo))
            a1[i] > 0 && (r = axpy(r, a1[i] * h, kinetic3(pp, lower(a1, i), b, memo)))
            r = axpy(r, 2 * pp.ξ, overlap3(pp, a, b))
            a1[i] > 0 && (r = axpy(r, -2 * pp.ξ * a1[i] / (2 * pp.α), overlap3(pp, lower(a1, i), b)))
        end
        memo[key] = r
        return r
    end

    # Contracts `prim(pp, ca, cb)` over the primitive pairs of shells `a` and `b`.
    function one_electron(prim, shells, a, b)
        return setprecision(BigFloat, PRECISION) do
            A, αs, ca, wa = shell_data(shells[a])
            B, βs, cb, wb = shell_data(shells[b])
            V = zeros(BigFloat, length(ca), length(cb))
            S = zeros(BigFloat, length(ca), length(cb))
            for k in eachindex(αs), l in eachindex(βs)
                pp = PrimPair(A, αs[k], B, βs[l], shells[a].l, shells[b].l)
                memo = Dict{Tuple{Comp, Comp}, VA}()
                for j in eachindex(cb), i in eachindex(ca)
                    v, s = prim(pp, ca[i], cb[j], memo)
                    w = wa[k, i] * wb[l, j]
                    V[i, j] += w * v
                    S[i, j] += abs(w) * s
                end
            end
            (V, S)
        end
    end

    """
        overlap_ref(shells, a, b) -> (V, S_abs)

    The overlap block `⟨a_i|b_j⟩` of shells `a` and `b` of `shells` (a `Vector{Shell}`), each
    function the contraction `Σ_k c_k primitive_norm(α_k, component) x^lx y^ly z^lz e^{−α_k r²}`,
    and the absolute term sum of each entry. Both `Matrix{BigFloat}` at 256 bits, indexed by the
    components in `cartesian_component` order.
    """
    overlap_ref(shells, a, b) = one_electron((pp, x, y, memo) -> overlap3(pp, x, y), shells, a, b)

    """
        kinetic_ref(shells, a, b) -> (V, S_abs)

    The kinetic-energy block `⟨a_i|−½∇²|b_j⟩`, as [`overlap_ref`](@ref).
    """
    kinetic_ref(shells, a, b) = one_electron(kinetic3, shells, a, b)

    # ---- nuclear attraction ----

    # Obara–Saika nuclear-attraction recurrence for one center C, auxiliary order m:
    # (a+1ᵢ|b)^m = PAᵢ (a|b)^m − PCᵢ (a|b)^{m+1}
    #              + Nᵢ(a)/2p [(a−1ᵢ|b)^m − (a−1ᵢ|b)^{m+1}] + Nᵢ(b)/2p [(a|b−1ᵢ)^m − (a|b−1ᵢ)^{m+1}],
    # the same on b with PB, and (0|0)^m = (2π/p) K_AB F_m(p |PC|²).
    function nuclear3(a::Comp, b::Comp, m, g, memo)
        (minimum(a) < 0 || minimum(b) < 0) && return zeroVA()
        key = (a, b, m)
        haskey(memo, key) && return memo[key]
        if total(a) == 0 && total(b) == 0
            v = g.pref * g.F[m + 1]
            r = (v, abs(v))
        else
            onb = total(b) > 0
            i = onb ? axis(b) : axis(a)
            a1, b1 = onb ? (a, lower(b, i)) : (lower(a, i), b)
            r = axpy(zeroVA(), (onb ? g.PB : g.PA)[i], nuclear3(a1, b1, m, g, memo))
            r = axpy(r, -g.PC[i], nuclear3(a1, b1, m + 1, g, memo))
            for (n, a2, b2) in ((a1[i], lower(a1, i), b1), (b1[i], a1, lower(b1, i)))
                n > 0 || continue
                r = axpy(r, n * g.h, nuclear3(a2, b2, m, g, memo))
                r = axpy(r, -n * g.h, nuclear3(a2, b2, m + 1, g, memo))
            end
        end
        memo[key] = r
        return r
    end

    # F_m(t) for m = 0:mmax from `boys_big`, cached by (m, t) across the centers and pairs of
    # one call.
    boys_vec(mmax, t, cache) = [get!(() -> boys_big(m, t), cache, (m, t)) for m in 0:mmax]

    """
        nuclear_ref(shells, mol, a, b) -> (V, S_abs)

    The nuclear-attraction block `−Σ_C Z_C ⟨a_i|1/|r − C||b_j⟩` over the atoms of `mol` (a
    ghost has `Z = 0`) and its point charges, as [`overlap_ref`](@ref), with the Boys values from
    `BoysReference.boys_big`.
    """
    function nuclear_ref(shells, mol, a, b)
        return setprecision(BigFloat, PRECISION) do
            charges = Tuple{BigFloat, Vector{BigFloat}}[]
            for at in mol.atoms
                at.Z == 0 || push!(charges, (big(at.Z), big.(collect(at.position))))
            end
            for q in mol.point_charges
                push!(charges, (big(q.charge), big.(collect(q.position))))
            end
            A, αs, ca, wa = shell_data(shells[a])
            B, βs, cb, wb = shell_data(shells[b])
            L = shells[a].l + shells[b].l
            V = zeros(BigFloat, length(ca), length(cb))
            S = zeros(BigFloat, length(ca), length(cb))
            cache = Dict{Tuple{Int, BigFloat}, BigFloat}()
            for k in eachindex(αs), l in eachindex(βs)
                α, β = αs[k], βs[l]
                p = α + β
                P = (α .* A .+ β .* B) ./ p
                KAB = exp(-α * β / p * sum(abs2, A .- B))
                for (Z, C) in charges
                    F = boys_vec(L, p * sum(abs2, P .- C), cache)
                    g = (; pref = 2 * big(π) / p * KAB, F, PA = P .- A, PB = P .- B, PC = P .- C, h = 1 / (2p))
                    memo = Dict{Tuple{Comp, Comp, Int}, VA}()
                    for j in eachindex(cb), i in eachindex(ca)
                        v, s = nuclear3(ca[i], cb[j], 0, g, memo)
                        w = wa[k, i] * wb[l, j]
                        V[i, j] -= Z * w * v
                        S[i, j] += abs(Z * w) * s
                    end
                end
            end
            (V, S)
        end
    end

    # ---- electron repulsion ----

    # Obara–Saika vertical recurrence for (a0|c0)^m:
    # (a+1ᵢ 0|c0)^m = PAᵢ (a0|c0)^m + WPᵢ (a0|c0)^{m+1}
    #                 + Nᵢ(a)/2ζ [(a−1ᵢ 0|c0)^m − ρ/ζ (a−1ᵢ 0|c0)^{m+1}] + Nᵢ(c)/2(ζ+η) (a0|c−1ᵢ 0)^{m+1},
    # the same on c with QC, WQ and η, and (00|00)^m = 2π^{5/2}/(ζη√(ζ+η)) K_AB K_CD F_m(ρ |PQ|²).
    function vrr(a::Comp, c::Comp, m, g, memo)
        (minimum(a) < 0 || minimum(c) < 0) && return zeroVA()
        key = (a, c, m)
        haskey(memo, key) && return memo[key]
        if total(a) == 0 && total(c) == 0
            v = g.pref * g.F[m + 1]
            r = (v, abs(v))
        else
            ona = total(a) > 0
            i = ona ? axis(a) : axis(c)
            a1, c1 = ona ? (lower(a, i), c) : (a, lower(c, i))
            own, other = ona ? (a1[i], c1[i]) : (c1[i], a1[i])
            ζ = ona ? g.ζ : g.η
            r = axpy(zeroVA(), (ona ? g.PA : g.QC)[i], vrr(a1, c1, m, g, memo))
            r = axpy(r, (ona ? g.WP : g.WQ)[i], vrr(a1, c1, m + 1, g, memo))
            if own > 0
                a2, c2 = ona ? (lower(a1, i), c1) : (a1, lower(c1, i))
                r = axpy(r, own / (2ζ), vrr(a2, c2, m, g, memo))
                r = axpy(r, -own / (2ζ) * g.ρ / ζ, vrr(a2, c2, m + 1, g, memo))
            end
            if other > 0
                a2, c2 = ona ? (a1, lower(c1, i)) : (lower(a1, i), c1)
                r = axpy(r, other / (2 * (g.ζ + g.η)), vrr(a2, c2, m + 1, g, memo))
            end
        end
        memo[key] = r
        return r
    end

    # Head-Gordon–Pople horizontal recurrence, bra then ket:
    # (a, b+1ᵢ|cd) = (a+1ᵢ, b|cd) + ABᵢ (ab|cd) and (a0|c, d+1ᵢ) = (a0|c+1ᵢ, d) + CDᵢ (a0|cd).
    function hrr(a::Comp, b::Comp, c::Comp, d::Comp, g, memo, vmemo)
        key = (a, b, c, d)
        haskey(memo, key) && return memo[key]
        if total(b) > 0
            i = axis(b)
            b1 = lower(b, i)
            r = axpy(zeroVA(), 1, hrr(raise(a, i), b1, c, d, g, memo, vmemo))
            r = axpy(r, g.AB[i], hrr(a, b1, c, d, g, memo, vmemo))
        elseif total(d) > 0
            i = axis(d)
            d1 = lower(d, i)
            r = axpy(zeroVA(), 1, hrr(a, b, raise(c, i), d1, g, memo, vmemo))
            r = axpy(r, g.CD[i], hrr(a, b, c, d1, g, memo, vmemo))
        else
            r = vrr(a, c, 0, g, vmemo)
        end
        memo[key] = r
        return r
    end

    """
        eri_ref(shells, a, b, c, d) -> (V, S_abs)

    The electron-repulsion block `(a_i b_j|c_k d_l)` of shells `a`, `b`, `c`, `d` of `shells`
    (chemists' notation), each function normalized as in [`overlap_ref`](@ref), and the absolute
    term sum of each entry: `Array{BigFloat,4}` at 256 bits, indexed by the components in
    `cartesian_component` order. The Boys values come from `BoysReference.boys_big`.
    """
    function eri_ref(shells, a, b, c, d)
        return setprecision(BigFloat, PRECISION) do
            A, αa, ca, wa = shell_data(shells[a])
            B, αb, cb, wb = shell_data(shells[b])
            C, αc, cc, wc = shell_data(shells[c])
            D, αd, cd, wd = shell_data(shells[d])
            L = shells[a].l + shells[b].l + shells[c].l + shells[d].l
            dims = (length(ca), length(cb), length(cc), length(cd))
            V = zeros(BigFloat, dims)
            S = zeros(BigFloat, dims)
            cache = Dict{Tuple{Int, BigFloat}, BigFloat}()
            for ka in eachindex(αa), kb in eachindex(αb), kc in eachindex(αc), kd in eachindex(αd)
                α, β, γ, δ = αa[ka], αb[kb], αc[kc], αd[kd]
                ζ, η = α + β, γ + δ
                P = (α .* A .+ β .* B) ./ ζ
                Q = (γ .* C .+ δ .* D) ./ η
                W = (ζ .* P .+ η .* Q) ./ (ζ + η)
                ρ = ζ * η / (ζ + η)
                KAB = exp(-α * β / ζ * sum(abs2, A .- B))
                KCD = exp(-γ * δ / η * sum(abs2, C .- D))
                F = boys_vec(L, ρ * sum(abs2, P .- Q), cache)
                g = (;
                    pref = 2 * big(π)^(big(5) / 2) / (ζ * η * sqrt(ζ + η)) * KAB * KCD, F, ζ, η, ρ,
                    PA = P .- A, WP = W .- P, QC = Q .- C, WQ = W .- Q, AB = A .- B, CD = C .- D,
                )
                memo = Dict{NTuple{4, Comp}, VA}()
                vmemo = Dict{Tuple{Comp, Comp, Int}, VA}()
                for l in eachindex(cd), k in eachindex(cc), j in eachindex(cb), i in eachindex(ca)
                    v, s = hrr(ca[i], cb[j], cc[k], cd[l], g, memo, vmemo)
                    w = wa[ka, i] * wb[kb, j] * wc[kc, k] * wd[kd, l]
                    V[i, j, k, l] += w * v
                    S[i, j, k, l] += abs(w) * s
                end
            end
            (V, S)
        end
    end
end
