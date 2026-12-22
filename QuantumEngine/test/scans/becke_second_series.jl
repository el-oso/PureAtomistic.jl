# The Becke weight and its first and second derivatives with respect to the nuclear coordinates, the
# point held, from each pair factor as a second-order Taylor number in the six coordinates of its two
# nuclei (PureTaylor). The reference of `DFT._becke_second!`, which differentiates each pair factor in
# the one variable μ and applies the chain rule.
module BeckeSecondSeries

using LinearAlgebra: mul!
using PureTaylor: Taylor, value, coefficient
using StrictMode: @strict_policy
using QuantumEngine.Errors: @msg
using QuantumEngine.DFT: BeckeWorkspace, BECKE_SAME_SITE, BECKE_MIN_SUM

const _Taylor6B{T} = Taylor{6, 2, 63, T, 28}

# The buffers of one point: the Becke workspace, the pair factors `pt` with their first (`pg`) and
# second (`ph`) derivatives in the coordinates of the pair, the cell products, the gradients `L` of
# their logarithms, and the results `dw` (first derivatives of the host's weight) and `S2` (second).
struct Work{T <: AbstractFloat}
    bw::BeckeWorkspace{T}
    pt::Matrix{T}
    pg::Array{T, 3}
    ph::Array{T, 4}
    cellP::Vector{T}
    L::Matrix{T}
    PL::Matrix{T}
    dS::Vector{T}
    dw::Vector{T}
    S2::Matrix{T}
    P2H::Matrix{T}
end

function Work{T}(bw::BeckeWorkspace{T}) where {T}
    n = bw.natoms
    n3 = 3n
    return Work{T}(bw, zeros(T, n, n), zeros(T, 6, n, n), zeros(T, 6, 6, n, n), zeros(T, n), zeros(T, n, n3), zeros(T, n, n3), zeros(T, n3), zeros(T, n3), zeros(T, n3, n3), zeros(T, n3, n3))
end

# A full-mask second-order Taylor number in six variables: `x` plus variable `i`.
_var6(::Type{S}, x::T, i::Int) where {T, S <: _Taylor6B{T}} =
    S(ntuple(j -> j == 1 ? x : (j == 1 + i ? one(T) : zero(T)), Val(28)))

# `μ_AB = (d_A − d_B)/R_AB` at the point of `bw` as a second-order Taylor number in the coordinates of
# A (variables 1:3) and B (4:6).
function mu_series(bw::BeckeWorkspace{T}, A::Int, B::Int) where {T}
    S = _Taylor6B{T}
    xa1, xa2, xa3 = _var6(S, bw.pos[1, A], 1), _var6(S, bw.pos[2, A], 2), _var6(S, bw.pos[3, A], 3)
    xb1, xb2, xb3 = _var6(S, bw.pos[1, B], 4), _var6(S, bw.pos[2, B], 5), _var6(S, bw.pos[3, B], 6)
    ua1, ua2, ua3 = bw.pt[1] - xa1, bw.pt[2] - xa2, bw.pt[3] - xa3
    ub1, ub2, ub3 = bw.pt[1] - xb1, bw.pt[2] - xb2, bw.pt[3] - xb3
    e1, e2, e3 = xa1 - xb1, xa2 - xb2, xa3 - xb3
    da = sqrt(ua1 * ua1 + ua2 * ua2 + ua3 * ua3)
    db = sqrt(ub1 * ub1 + ub2 * ub2 + ub3 * ub3)
    R = sqrt(e1 * e1 + e2 * e2 + e3 * e3)
    return (da - db) / R
end

# The first (`g`) and second (`H`) derivatives of a second-order series in six variables.
function series_derivatives!(g::AbstractVector{T}, H::AbstractMatrix{T}, t::_Taylor6B{T}) where {T}
    for i in 1:6
        g[i] = coefficient(t, ntuple(v -> Int(v == i), Val(6)))
    end
    for j in 1:6, i in 1:6
        H[i, j] = (i == j ? 2 : 1) * coefficient(t, ntuple(v -> Int(v == i) + Int(v == j), Val(6)))
    end
    return nothing
end

# The Becke factor `t_AB` (`A < B`) at the fixed point of `w.bw` as a second-order Taylor number in the
# coordinates of A (variables 1:3) and B (4:6), with smoothing 3 and the size adjustment, as the grid
# weights: its value in `w.pt[A, B]` (and `t_BA = (1 + s)/2` in `w.pt[B, A]`), its first derivatives
# in `w.pg[:, A, B]` and its second in `w.ph[:, :, A, B]`.
function _becke_pair_series!(w::Work{T}, A::Int, B::Int) where {T}
    bw = w.bw
    μ = mu_series(bw, A, B)
    s = μ + bw.a[A, B] * (1 - μ * μ)
    for _ in 1:3
        s = s * (3 - s * s) / 2
    end
    t = (1 - s) / 2
    w.pt[A, B] = value(t)
    w.pt[B, A] = (1 + value(s)) / 2
    series_derivatives!(view(w.pg, :, A, B), view(w.ph, :, :, A, B), t)
    return nothing
end

# The factor `t_CB` of atom C against B and its derivatives: `_gc` with respect to `X_C`, `_gb` to
# `X_B`, `_hcc`, `_hcb`, `_hbb` the second, from the pair data of `min(C, B)` (`t_BA = 1 − t_AB`).
_tcb(w::Work, C::Int, B::Int) = w.pt[C, B]
_gc(w::Work, C::Int, B::Int, q::Int) = C < B ? w.pg[q, C, B] : -w.pg[3 + q, B, C]
_gb(w::Work, C::Int, B::Int, q::Int) = C < B ? w.pg[3 + q, C, B] : -w.pg[q, B, C]
_hcc(w::Work, C::Int, B::Int, q::Int, r::Int) = C < B ? w.ph[q, r, C, B] : -w.ph[3 + q, 3 + r, B, C]
_hcb(w::Work, C::Int, B::Int, q::Int, r::Int) = C < B ? w.ph[q, 3 + r, C, B] : -w.ph[3 + q, r, B, C]
_hbb(w::Work, C::Int, B::Int, q::Int, r::Int) = C < B ? w.ph[3 + q, 3 + r, C, B] : -w.ph[q, r, B, C]

# `M += c Σ_B ∂²(ln t_CB)` in the coordinates of C and B: the blocks (C, C), (C, B), (B, C), (B, B) of
# `(h/t − g gᵀ/t²)` for each factor of C.
function _add_log_second!(M::Matrix{T}, w::Work{T}, C::Int, c::T) where {T}
    bw = w.bw
    for B in 1:bw.natoms
        (B == C || bw.R[C, B] < T(BECKE_SAME_SITE)) && continue
        it = inv(_tcb(w, C, B))
        for r in 1:3, q in 1:3
            gcq, gbq = _gc(w, C, B, q), _gb(w, C, B, q)
            gcr, gbr = _gc(w, C, B, r), _gb(w, C, B, r)
            M[3(C - 1) + q, 3(C - 1) + r] += c * (_hcc(w, C, B, q, r) - gcq * gcr * it) * it
            v = c * (_hcb(w, C, B, q, r) - gcq * gbr * it) * it
            M[3(C - 1) + q, 3(B - 1) + r] += v
            M[3(B - 1) + r, 3(C - 1) + q] += v
            M[3(B - 1) + q, 3(B - 1) + r] += c * (_hbb(w, C, B, q, r) - gbq * gbr * it) * it
        end
    end
    return nothing
end

# The Becke weight of the host `H` at the fixed point of `w.bw` (loaded by `_becke_load_point!` after
# `_becke_point!`) and its first (`w.dw`) and second (`w.S2`) derivatives with respect to every
# nuclear coordinate, the point held. Each cell product `P_C = Π_B t_CB` has
# `∂P_C = P_C L_C` and `∂²P_C = P_C (L_C L_Cᵀ + ∂L_C)`, `L_C = Σ_B ∂ln t_CB`, from the pair factors in
# Taylor form; with `S = Σ_C P_C`, `w = P_H/S` gives `∂²w = (∂²P_H − w ∂²S − ∂w ∂Sᵀ − ∂S ∂wᵀ)/S`. A
# cell product with a factor that is exactly 0 is 0 with its derivatives: the factor's contact with
# 0 is of order 8 (three smoothing steps), so where it rounds to 0 its derivatives are below the
# rounding of the others. Returns the weight; 0 (with zero derivatives) where `S` is below the
# normalization floor.
function weight_second!(w::Work{T}, H::Int) where {T}
    bw = w.bw
    n = bw.natoms
    n3 = 3n
    for A in 1:n
        if iszero(bw.d[A])
            throw(ArgumentError(@msg("dft: a grid point lies on nucleus $A, where the Becke weight has no second derivative")))
        end
    end
    for A in 1:(n - 1), B in (A + 1):n
        bw.R[A, B] < T(BECKE_SAME_SITE) && continue
        _becke_pair_series!(w, A, B)
    end
    fill!(w.L, zero(T))
    fill!(w.dS, zero(T))
    fill!(w.P2H, zero(T))
    total = zero(T)
    PH = zero(T)
    for C in 1:n
        PC = one(T)
        for B in 1:n
            (B == C || bw.R[C, B] < T(BECKE_SAME_SITE)) && continue
            PC *= _tcb(w, C, B)
        end
        w.cellP[C] = PC
        iszero(PC) && continue
        total += PC
        for B in 1:n
            (B == C || bw.R[C, B] < T(BECKE_SAME_SITE)) && continue
            it = inv(_tcb(w, C, B))
            for q in 1:3
                w.L[C, 3(C - 1) + q] += _gc(w, C, B, q) * it
                w.L[C, 3(B - 1) + q] = _gb(w, C, B, q) * it
            end
        end
        for x in 1:n3
            w.dS[x] += PC * w.L[C, x]
        end
        if C == H
            PH = PC
            for y in 1:n3, x in 1:n3
                w.P2H[x, y] = PC * w.L[C, x] * w.L[C, y]
            end
            _add_log_second!(w.P2H, w, C, PC)
        end
    end
    if total < T(BECKE_MIN_SUM)
        fill!(w.dw, zero(T))
        fill!(w.S2, zero(T))
        return zero(T)
    end
    for x in 1:n3, C in 1:n
        w.PL[C, x] = w.cellP[C] * w.L[C, x]
    end
    mul!(w.S2, transpose(w.L), w.PL)
    for C in 1:n
        iszero(w.cellP[C]) || _add_log_second!(w.S2, w, C, w.cellP[C])
    end
    wH = PH / total
    is = inv(total)
    for x in 1:n3
        w.dw[x] = (PH * w.L[H, x] - wH * w.dS[x]) * is
    end
    for y in 1:n3, x in 1:n3
        w.S2[x, y] = (w.P2H[x, y] - wH * w.S2[x, y] - w.dw[x] * w.dS[y] - w.dS[x] * w.dw[y]) * is
    end
    return wH
end

@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
