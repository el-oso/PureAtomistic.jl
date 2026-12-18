# The Becke (1988) partition of unity of the molecular grid: the cell function, the size
# adjustment of each atom pair and the nuclear derivative of the weights.

# Pairs closer than this are one site and contribute a factor 1.
const BECKE_SAME_SITE = 1.0e-10
# A normalization sum below this gives a weight of 0.
const BECKE_MIN_SUM = 1.0e-14
# A radius ratio within this of 1 needs no size adjustment.
const BECKE_RATIO_TOL = 1.0e-5

"""
    BeckeWorkspace{T}(natoms)
    BeckeWorkspace(mol)

The buffers of the Becke partition of a molecule of `natoms` atoms in type `T`: the pair tables,
and the per-point cell products, which hold the weights of the last evaluated point. One
workspace serves one task at a time; `mol` and its nuclei enter each call of
[`becke_weights!`](@ref) and [`becke_weight_gradient!`](@ref), which refresh the pair tables.
"""
struct BeckeWorkspace{T <: AbstractFloat}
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
    function BeckeWorkspace{T}(natoms) where {T}
        n = Int(natoms)
        n >= 1 || throw(ArgumentError(@msg("dft: a Becke workspace needs at least 1 atom, got $n")))
        z(dims...) = zeros(T, dims...)
        return new{T}(n, z(3), z(3, n), z(n), z(n, n), z(n, n), z(n), z(n, n), z(n, n), z(n), z(n), z(n + 1), z(n + 2), z(3, n, n))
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
            adj = zero(T)
            if abs(chi - 1) > T(BECKE_RATIO_TOL)
                u = (chi - 1) / (chi + 1)
                adj = clamp(u / (u * u - 1), -T(1) / 2, T(1) / 2)
            end
            ws.a[A, B] = adj
            ws.a[B, A] = -adj
        end
    end
    return ws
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
function becke_weights!(w::AbstractMatrix, mol::Molecule, points::AbstractMatrix, ws::BeckeWorkspace;
        smoothing::Integer = 3, size_adjust::Bool = true)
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
function becke_weight_gradient!(dw::AbstractArray{<:Any, 4}, mol::Molecule, points::AbstractMatrix, ws::BeckeWorkspace{T};
        smoothing::Integer = 3, size_adjust::Bool = true) where {T}
    _becke_check(points, smoothing)
    n = ws.natoms
    axes(dw)[1:3] == (Base.OneTo(3), Base.OneTo(n), Base.OneTo(n)) && axes(dw, 4) == axes(points, 2) ||
        throw(DimensionMismatch(@msg("dft: dw must be 3 × $n × $n × npoints with the axes of the points, but its axes are $(string(axes(dw)))")))
    _becke_refresh!(ws, mol)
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
# nuclei move its factor, so each pair adds to two entries; the product of the other factors of A
# comes from running prefix and suffix products, which stay exact where a factor is 0.
function _becke_pair_derivatives!(ws::BeckeWorkspace{T}, adjust::Bool) where {T}
    n = ws.natoms
    for A in 1:n
        ws.pre[1] = one(T)
        for C in 1:n
            ws.pre[C + 1] = ws.pre[C] * (C == A ? one(T) : ws.t[A, C])
        end
        ws.suf[n + 1] = one(T)
        for C in n:-1:1
            ws.suf[C] = ws.suf[C + 1] * (C == A ? one(T) : ws.t[A, C])
        end
        for B in 1:n
            Rab = ws.R[A, B]
            (B == A || Rab < T(BECKE_SAME_SITE)) && continue
            μ = (ws.d[A] - ws.d[B]) / Rab
            adj = adjust ? ws.a[A, B] : zero(T)
            c = ws.g[A, B] * (1 - 2 * adj * μ) * ws.pre[B] * ws.suf[B + 1] / Rab
            for q in 1:3
                uA = ws.d[A] > 0 ? (ws.pt[q] - ws.pos[q, A]) / ws.d[A] : zero(T)
                uB = ws.d[B] > 0 ? (ws.pt[q] - ws.pos[q, B]) / ws.d[B] : zero(T)
                e = (ws.pos[q, A] - ws.pos[q, B]) / Rab
                ws.dP[q, A, A] += c * (-uA - μ * e)
                ws.dP[q, B, A] += c * (uB + μ * e)
            end
        end
    end
    return nothing
end
