# The Becke (1988) partition of unity of the molecular grid: the cell function, the size
# adjustment of each atom pair and the nuclear derivative of the weights.

# Pairs closer than this are one site and contribute a factor 1.
const BECKE_SAME_SITE = 1.0e-10
# A normalization sum below this gives a weight of 0.
const BECKE_MIN_SUM = 1.0e-14

"""
    BeckeWorkspace{T}(natoms)
    BeckeWorkspace(mol)

The buffers of the Becke partition of a molecule of `natoms` atoms in type `T`: the pair tables,
and the per-point cell products, which hold the weights of the last evaluated point. One
workspace serves one task at a time; `mol` and its nuclei enter each call of
[`becke_weights!`](@ref), [`becke_weight_gradient!`](@ref) and
[`becke_weight_gradient_contract!`](@ref), which refresh the pair tables.
"""
struct BeckeWorkspace{T <: Real}
    natoms::Int
    pt::Vector{T}
    pos::Matrix{T}
    radius::Vector{T}
    R::Matrix{T}
    a::Matrix{T}
    d::Vector{T}
    t::Matrix{T}
    g::Matrix{T}
    P::Vector{T}
    w::Vector{T}
    pre::Vector{T}
    suf::Vector{T}
    dP::Array{T, 3}
    u::Matrix{T}
    dc::Array{T, 3}
    iR::Matrix{T}
    function BeckeWorkspace{T}(natoms) where {T}
        n = Int(natoms)
        n >= 1 || throw(ArgumentError(@msg("dft: a Becke workspace needs at least 1 atom, got $n")))
        z(dims...) = zeros(T, dims...)
        return new{T}(
            n, z(3), z(3, n), z(n), z(n, n), z(n, n), z(n), z(n, n), z(n, n), z(n), z(n), z(n + 1), z(n + 2), z(3, n, n),
            z(3, n), z(3, n, 2), z(n, n)
        )
    end
end

BeckeWorkspace(mol::Molecule{T}) where {T} = BeckeWorkspace{float(T)}(length(mol.atoms))

# Load the nuclei of `mol` into the pair tables: positions, radii, distances and the size
# adjustment `a_AB`, which is odd in (A, B).
function _becke_refresh!(ws::BeckeWorkspace{T}, mol::Molecule) where {T}
    n = ws.natoms
    length(mol.atoms) == n ||
        throw(DimensionMismatch(@msg("dft: the Becke workspace is for $n atoms but the molecule has $(length(mol.atoms))")))
    for (A, atom) in enumerate(mol.atoms)
        Z = basis_element(atom)
        1 <= Z <= length(BRAGG_SLATER) ||
            throw(ArgumentError(@msg("dft: atom $A has Z = $Z; the Becke partition has radii for Z = 1 to $(length(BRAGG_SLATER))")))
        ws.radius[A] = T(BRAGG_SLATER[Z])
        for q in 1:3
            ws.pos[q, A] = T(atom.position[q])
        end
    end
    for A in 1:n
        ws.R[A, A] = zero(T)
        ws.a[A, A] = zero(T)
        for B in (A + 1):n
            dx = ws.pos[1, A] - ws.pos[1, B]
            dy = ws.pos[2, A] - ws.pos[2, B]
            dz = ws.pos[3, A] - ws.pos[3, B]
            ws.R[A, B] = ws.R[B, A] = sqrt(dx * dx + dy * dy + dz * dz)
            chi = ws.radius[A] / ws.radius[B]
            u = (chi - 1) / (chi + 1)
            adj = clamp(u / (u * u - 1), -T(1) / 2, T(1) / 2)
            ws.a[A, B] = adj
            ws.a[B, A] = -adj
        end
    end
    return ws
end

# `ws.iR[A, B]` ← `1 / R_AB` for the derivative kernels; pairs on one site are never read.
function _becke_inverse_distances!(ws::BeckeWorkspace{T}) where {T}
    for A in 1:ws.natoms, B in 1:ws.natoms
        ws.iR[A, B] = A == B ? zero(T) : inv(ws.R[A, B])
    end
    return nothing
end

# The smoothing function `s ← ½ s (3 − s²)` applied `k` times to `ν`, with the derivative of the
# composition.
function _becke_cell(ν::T, k::Int) where {T}
    s = ν
    ds = one(T)
    for _ in 1:k
        ds *= T(3) / 2 * (1 - s * s)
        s = T(1) / 2 * s * (3 - s * s)
    end
    return s, ds
end

# The weights of every atom at the point in `ws.pt`, in `ws.w`; `ws.t[A, B]` is the factor of A
# against B, `ws.g[A, B]` its derivative with respect to ν_AB, and `ws.P` the cell products.
# Returns the normalization sum.
function _becke_point!(ws::BeckeWorkspace{T}, k::Int, adjust::Bool) where {T}
    n = ws.natoms
    for A in 1:n
        dx = ws.pt[1] - ws.pos[1, A]
        dy = ws.pt[2] - ws.pos[2, A]
        dz = ws.pt[3] - ws.pos[3, A]
        ws.d[A] = sqrt(dx * dx + dy * dy + dz * dz)
        ws.P[A] = one(T)
        ws.t[A, A] = one(T)
        ws.g[A, A] = zero(T)
    end
    for A in 1:(n - 1), B in (A + 1):n
        Rab = ws.R[A, B]
        if Rab < T(BECKE_SAME_SITE)
            ws.t[A, B] = ws.t[B, A] = one(T)
            ws.g[A, B] = ws.g[B, A] = zero(T)
        else
            μ = (ws.d[A] - ws.d[B]) / Rab
            ν = adjust ? μ + ws.a[A, B] * (1 - μ * μ) : μ
            s, ds = _becke_cell(ν, k)
            tab = T(1) / 2 * (1 - s)
            tba = T(1) / 2 * (1 + s)
            ws.t[A, B] = tab
            ws.t[B, A] = tba
            ws.g[A, B] = ws.g[B, A] = -ds / 2
            ws.P[A] *= tab
            ws.P[B] *= tba
        end
    end
    total = zero(T)
    for A in 1:n
        total += ws.P[A]
    end
    for A in 1:n
        ws.w[A] = total < T(BECKE_MIN_SUM) ? zero(T) : ws.P[A] / total
    end
    return total
end

function _becke_check(points, k)
    axes(points, 1) == Base.OneTo(3) ||
        throw(DimensionMismatch(@msg("dft: points must have 3 rows indexed from 1, but its first axis is $(string(axes(points, 1)))")))
    k >= 0 || throw(ArgumentError(@msg("dft: the number of smoothing iterations must be ≥ 0, got $k")))
    return nothing
end

function _becke_load_point!(ws::BeckeWorkspace{T}, points, p) where {T}
    ws.pt[1] = T(points[1, p])
    ws.pt[2] = T(points[2, p])
    ws.pt[3] = T(points[3, p])
    return nothing
end

"""
    becke_weights!(w, mol, points, ws; smoothing = 3, size_adjust = true) -> w

Fill `w[A, p]` with the Becke weight of atom `A` of `mol` at `points[:, p]` (bohr), for the
`natoms × npoints` matrix `w` and the `3 × npoints` matrix `points`: a partition of unity,
`Σ_A w[A, p] = 1`, except at a point where the normalization sum is below 1e-14, whose weights
are 0. The cell function is `smoothing` iterations of `s ← ½ s (3 − s²)`; with `size_adjust` the
ratio of the Bragg–Slater radii of each pair shifts its boundary by `a = u/(u² − 1)`,
`u = (χ − 1)/(χ + 1)`, clamped to ±½. `ws` is a [`BeckeWorkspace`](@ref) for `mol`. The cost per
point is O(natoms²), and the call allocates nothing. The columns of `w` carry the axes of `points`.
"""
function becke_weights!(
        w::AbstractMatrix, mol::Molecule, points::AbstractMatrix, ws::BeckeWorkspace;
        smoothing::Integer = 3, size_adjust::Bool = true
    )
    _becke_check(points, smoothing)
    n = ws.natoms
    axes(w, 1) == Base.OneTo(n) && axes(w, 2) == axes(points, 2) ||
        throw(DimensionMismatch(@msg("dft: w must be $n × npoints with the axes of the points, but its axes are $(string(axes(w)))")))
    _becke_refresh!(ws, mol)
    for p in axes(points, 2)
        _becke_load_point!(ws, points, p)
        _becke_point!(ws, Int(smoothing), size_adjust)
        for A in 1:n
            w[A, p] = ws.w[A]
        end
    end
    return w
end

"""
    becke_weight_gradient!(dw, mol, points, ws; smoothing = 3, size_adjust = true) -> dw

Fill `dw[c, D, A, p]` with `∂w_A(r_p)/∂X_{D,c}`, the derivative of the Becke weight of atom `A`
at `points[:, p]` with respect to coordinate `c` of the nucleus `D`, for the
`3 × natoms × natoms × npoints` array `dw`; the arguments are those of [`becke_weights!`](@ref).
The distance to a nucleus has no derivative at the nucleus: at a point on nucleus `D` the
direction from `D` is taken as zero. A point whose weights are 0 has a zero derivative.
Allocation-free.
"""
function becke_weight_gradient!(
        dw::AbstractArray{<:Any, 4}, mol::Molecule, points::AbstractMatrix, ws::BeckeWorkspace{T};
        smoothing::Integer = 3, size_adjust::Bool = true
    ) where {T}
    _becke_check(points, smoothing)
    n = ws.natoms
    axes(dw)[1:3] == (Base.OneTo(3), Base.OneTo(n), Base.OneTo(n)) && axes(dw, 4) == axes(points, 2) ||
        throw(DimensionMismatch(@msg("dft: dw must be 3 × $n × $n × npoints with the axes of the points, but its axes are $(string(axes(dw)))")))
    _becke_refresh!(ws, mol)
    _becke_inverse_distances!(ws)
    for p in axes(points, 2)
        _becke_load_point!(ws, points, p)
        total = _becke_point!(ws, Int(smoothing), size_adjust)
        fill!(ws.dP, zero(T))
        if total >= T(BECKE_MIN_SUM)
            _becke_pair_derivatives!(ws, size_adjust)
        end
        for A in 1:n, D in 1:n, q in 1:3
            dS = zero(T)
            for C in 1:n
                dS += ws.dP[q, D, C]
            end
            dw[q, D, A, p] = total < T(BECKE_MIN_SUM) ? zero(T) : (ws.dP[q, D, A] - ws.w[A] * dS) / total
        end
    end
    return dw
end

# `ws.dP[q, D, A]` ← ∂P_A/∂X_{D,q} at the point of the last `_becke_point!`. Only the pair's own
# nuclei move its factor, so each pair adds to two entries.
function _becke_pair_derivatives!(ws::BeckeWorkspace{T}, adjust::Bool) where {T}
    n = ws.natoms
    _becke_directions!(ws)
    _becke_pair_coefficients!(ws, adjust)
    for A in 1:n, B in 1:n
        Rab = ws.R[A, B]
        (B == A || Rab < T(BECKE_SAME_SITE)) && continue
        μ = (ws.d[A] - ws.d[B]) / Rab
        c = ws.g[A, B]
        for q in 1:3
            e = (ws.pos[q, A] - ws.pos[q, B]) / Rab
            ws.dP[q, A, A] += c * (-ws.u[q, A] - μ * e)
            ws.dP[q, B, A] += c * (ws.u[q, B] + μ * e)
        end
    end
    return nothing
end

# `ws.u[:, A]` ← the unit vector from nucleus A to the point of the last `_becke_point!`, or zero
# at the nucleus, where the distance has no derivative.
function _becke_directions!(ws::BeckeWorkspace{T}) where {T}
    for A in 1:ws.natoms, q in 1:3
        ws.u[q, A] = ws.d[A] > 0 ? (ws.pt[q] - ws.pos[q, A]) * inv(ws.d[A]) : zero(T)
    end
    return nothing
end

# `ws.g[A, B]` ← `∂P_A/∂μ_AB / R_AB` at the point of the last `_becke_point!`, which left the
# derivative of the factor of A against B with respect to ν_AB in `ws.g[A, B]` and the cell
# products in `ws.P`; 0 for a pair on one site. The product of the other factors of A is
# `P_A / t_AB`; where `t_AB` is 0 it comes from running prefix and suffix products, which stay exact
# there. (Where `P_A` underflows, the quotient is at most the smallest normal number over the
# smallest nonzero factor, far below the normalization floor of the weights.) Row A is read and
# written in the same pass, so the rows still to come keep the values of `_becke_point!`.
function _becke_pair_coefficients!(ws::BeckeWorkspace{T}, adjust::Bool) where {T}
    n = ws.natoms
    for A in 1:n
        exact = false
        for B in 1:n
            Rab = ws.R[A, B]
            if B == A || Rab < T(BECKE_SAME_SITE)
                ws.g[A, B] = zero(T)
                continue
            end
            tab = ws.t[A, B]
            if iszero(tab) && !exact
                _becke_exclusive_products!(ws, A)
                exact = true
            end
            others = iszero(tab) ? ws.pre[B] * ws.suf[B + 1] : ws.P[A] / tab
            iR = ws.iR[A, B]
            μ = (ws.d[A] - ws.d[B]) * iR
            adj = adjust ? ws.a[A, B] : zero(T)
            ws.g[A, B] = ws.g[A, B] * (1 - 2 * adj * μ) * others * iR
        end
    end
    return nothing
end

# `ws.pre[B] * ws.suf[B + 1]` ← the product of the factors of A against every atom but A and B.
function _becke_exclusive_products!(ws::BeckeWorkspace{T}, A::Int) where {T}
    n = ws.natoms
    ws.pre[1] = one(T)
    for C in 1:n
        ws.pre[C + 1] = ws.pre[C] * (C == A ? one(T) : ws.t[A, C])
    end
    ws.suf[n + 1] = one(T)
    for C in n:-1:1
        ws.suf[C] = ws.suf[C + 1] * (C == A ? one(T) : ws.t[A, C])
    end
    return nothing
end

# `ws.dc[:, D, 1]` ← ∂(Σ_A P_A)/∂X_D and, for D ≠ H, `ws.dc[:, D, 2]` ← ∂P_H/∂X_D at the point of
# the last `_becke_point!`, which left the derivative of each pair's factor with respect to ν_AB in
# `ws.g[A, B] = ws.g[B, A]` and the cell products in `ws.P`. The factor of A against B moves with X_A
# through `μ_AB` along `v_AB = R_AB ∂μ_AB/∂X_A = −u_A − μ_AB e_AB`, `e_AB = (X_A − X_B)/R_AB`, and
# with X_B along `R_AB ∂μ_AB/∂X_B = −v_BA`, `v_BA = −u_B − μ_AB e_AB`. With
# `c_AB = ∂P_A/∂μ_AB / R_AB`, each unordered pair adds `(c_AB − c_BA) v_AB` to the sum's derivative
# at A and `(c_BA − c_AB) v_BA` at B, and a pair of the host H adds `−c_HB v_BH` at the partner; the
# caller gives the host the negative sum of the other rows. `c_AB` and `c_BA` share the factor
# `∂t/∂ν (1 − 2 a_AB μ_AB) / R_AB`, since `a_BA μ_BA = a_AB μ_AB`.
function _becke_contract_point!(ws::BeckeWorkspace{T}, H::Int, adjust::Bool) where {T}
    checkbounds(ws.w, H)
    n = ws.natoms
    _becke_directions!(ws)
    R, iRt, d, a, g, t, P, pos, u, dc = ws.R, ws.iR, ws.d, ws.a, ws.g, ws.t, ws.P, ws.pos, ws.u, ws.dc
    fill!(dc, zero(T))
    for A in 1:n
        s1 = dc[1, A, 1]
        s2 = dc[2, A, 1]
        s3 = dc[3, A, 1]
        for B in (A + 1):n
            R[A, B] < T(BECKE_SAME_SITE) && continue
            iR = iRt[A, B]
            μ = (d[A] - d[B]) * iR
            adj = adjust ? a[A, B] : zero(T)
            K = g[A, B] * (1 - 2 * adj * μ) * iR
            tab = t[A, B]
            tba = t[B, A]
            cab = K * (iszero(tab) ? _becke_others(ws, A, B) : P[A] / tab)
            cba = K * (iszero(tba) ? _becke_others(ws, B, A) : P[B] / tba)
            k = cab - cba
            m = μ * iR
            e1 = m * (pos[1, A] - pos[1, B])
            e2 = m * (pos[2, A] - pos[2, B])
            e3 = m * (pos[3, A] - pos[3, B])
            s1 -= k * (u[1, A] + e1)
            s2 -= k * (u[2, A] + e2)
            s3 -= k * (u[3, A] + e3)
            dc[1, B, 1] += k * (u[1, B] + e1)
            dc[2, B, 1] += k * (u[2, B] + e2)
            dc[3, B, 1] += k * (u[3, B] + e3)
            if A == H
                dc[1, B, 2] = cab * (u[1, B] + e1)
                dc[2, B, 2] = cab * (u[2, B] + e2)
                dc[3, B, 2] = cab * (u[3, B] + e3)
            elseif B == H
                dc[1, A, 2] = cba * (u[1, A] + e1)
                dc[2, A, 2] = cba * (u[2, A] + e2)
                dc[3, A, 2] = cba * (u[3, A] + e3)
            end
        end
        dc[1, A, 1] = s1
        dc[2, A, 1] = s2
        dc[3, A, 1] = s3
    end
    return nothing
end

# The product of the factors of A against every atom but A and B: `P_A / t_AB`, or where `t_AB` is
# 0 the product itself, which stays exact there. (Where `P_A` underflows, the quotient is at most
# the smallest normal number over the smallest nonzero factor, far below the normalization floor of
# the weights.)
function _becke_others(ws::BeckeWorkspace{T}, A::Int, B::Int) where {T}
    tab = ws.t[A, B]
    iszero(tab) || return ws.P[A] / tab
    p = one(T)
    for C in 1:ws.natoms
        (C == A || C == B) && continue
        p *= ws.t[A, C]
    end
    return p
end

"""
    becke_weight_gradient_contract!(G, mol, points, hosts, c, ws; smoothing = 3, size_adjust = true) -> G

Add to the `natoms × 3` matrix `G` (indexed through its axes, one row per atom of `mol`) the
nuclear derivative of `Σ_p q_p w_H(r_p)`, `H = hosts[p]`, where `q_p = c[p] / w_H(r_p)` is held
fixed, each point `points[:, p]` moves with its host nucleus `H`, and `w_H` is the Becke weight of `H`
([`becke_weights!`](@ref), with the same `smoothing` and `size_adjust`): for every nucleus
`D ≠ H`, `G[D, k] += c[p] ∂w_H(r_p)/∂X_{D,k} / w_H(r_p)` at the fixed point, and the host takes the
negative of their sum, since moving every nucleus and the point together leaves `w_H` unchanged.
So `Σ_D G[D, k]` gains nothing but rounding. With `c[p] = w_p e_p`, `w_p` the grid weight of the
point (which holds the factor `w_H`), this is the Becke weight term of the derivative of
`Σ_p w_p e_p`.

`hosts` and `c` are vectors with the axes of the columns of `points`. Each point costs one
evaluation of the weights and the derivatives of every cell product, `O(natoms²)`. The scratch in
`ws` is `O(natoms²)`, an inverse-distance table and per-atom vectors of 87 KB at 100 atoms and
8 MB at 1000; the `3 × natoms × natoms × npoints` array of [`becke_weight_gradient!`](@ref) is
not formed. A point with `c[p] = 0` is skipped. Allocation-free.

The derivative is written out rather than taken by differentiating [`becke_weights!`](@ref) with
PureTaylor: forward differentiation carries `3 natoms` partials through every cell product, so a
point costs `O(natoms³)` instead of `O(natoms²)`, and a PureTaylor number holds at most 63
variables (21 atoms). The tests compare the two on small molecules.

Throws an `ArgumentError` for a host outside `1:natoms`, or for a point with `c[p] ≠ 0` whose host
weight is 0 (the term `c[p] / w_H` is undefined there; a grid drops such points), and a
`DimensionMismatch` for a `G` that is not `natoms × 3` or a `hosts` or `c` without the axes of the
points.
"""
function becke_weight_gradient_contract!(
        G::AbstractMatrix, mol::Molecule, points::AbstractMatrix, hosts::AbstractVector{<:Integer}, c::AbstractVector,
        ws::BeckeWorkspace{T}; smoothing::Integer = 3, size_adjust::Bool = true
    ) where {T}
    _becke_check(points, smoothing)
    n = ws.natoms
    size(G) == (n, 3) ||
        throw(DimensionMismatch(@msg("dft: G must be $n × 3, but its size is $(string(size(G)))")))
    axes(hosts, 1) == axes(points, 2) && axes(c, 1) == axes(points, 2) ||
        throw(DimensionMismatch(@msg("dft: hosts and c must have the axes of the points' columns, but they have $(string(axes(hosts))) and $(string(axes(c)))")))
    _becke_refresh!(ws, mol)
    _becke_inverse_distances!(ws)
    o1, o2 = firstindex(G, 1) - 1, firstindex(G, 2) - 1
    for p in axes(points, 2)
        H = Int(hosts[p])
        1 <= H <= n || throw(ArgumentError(@msg("dft: point $p has host $H; hosts must be in 1:$n")))
        cp = T(c[p])
        iszero(cp) && continue
        _becke_load_point!(ws, points, p)
        total = _becke_point!(ws, Int(smoothing), size_adjust)
        wH = ws.w[H]
        iszero(wH) && throw(ArgumentError(@msg("dft: point $p has a nonzero c but the Becke weight of its host $H is 0")))
        _becke_contract_point!(ws, H, size_adjust)
        # ∂w_H/∂X_D = (∂P_H/∂X_D − w_H ∂(Σ_A P_A)/∂X_D) / Σ_A P_A.
        r = cp / wH / total
        for D in 1:n
            D == H && continue
            for q in 1:3
                dw = r * (ws.dc[q, D, 2] - wH * ws.dc[q, D, 1])
                G[o1 + D, o2 + q] += dw
                G[o1 + H, o2 + q] -= dw
            end
        end
    end
    return G
end
