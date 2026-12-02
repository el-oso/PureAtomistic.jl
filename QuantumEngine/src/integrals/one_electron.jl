# McMurchie–Davidson after Helgaker, Jørgensen & Olsen (2000), §9.3, §9.7–9.9.

"""
    OneElectronWorkspace{T<:AbstractFloat,F}
    OneElectronWorkspace(bs::BasisSet{T}; boys = boys!) -> OneElectronWorkspace{T,typeof(boys)}

Scratch for [`overlap!`](@ref), [`kinetic!`](@ref) and [`nuclear_attraction!`](@ref) on a basis set
whose shells have `l ≤ lmax`, the largest `l` of `bs`: the Hermite tables ([`hermite_E!`](@ref)) of
every angular-momentum pair `(la, lb)` with `la ≤ lmax` and `lb ≤ lmax + 2`, one per Cartesian axis;
the Hermite Coulomb table ([`hermite_R!`](@ref)), its Boys scratch and the table of the summed
centers for orders up to `L = 2 lmax + 2`; a shell-pair block; and the Cartesian components and
their scale `primitive_norm(1, lx, ly, lz) / primitive_norm(1, l, 0, 0)` for each `l ≤ lmax`. The
Boys function `boys` is called as `boys(F, m, t)`, as `boys!` is.

A workspace serves any basis set with `l ≤ lmax`. Throws an `ArgumentError` for a shell with
`l > 5` (checked first).
"""
struct OneElectronWorkspace{T <: AbstractFloat, F}
    lmax::Int
    E::Vector{Array{T, 3}}
    R::Vector{T}
    Fm::Vector{T}
    W::Vector{T}
    block::Matrix{T}
    comp::Vector{NTuple{3, Int}}
    scale::Vector{T}
    boys::F
    OneElectronWorkspace{T, F}(lmax, E, R, Fm, W, block, comp, scale, boys) where {T, F} =
        new{T, F}(lmax, E, R, Fm, W, block, comp, scale, boys)
end

function OneElectronWorkspace(bs::BasisSet{T}; boys::F = boys!) where {T <: AbstractFloat, F}
    lmax = _check_lmax(bs)
    E = Array{T, 3}[]
    for la in 0:lmax, lb in 0:(lmax + 2), _ in 1:3
        push!(E, zeros(T, la + 1, lb + 1, la + lb + 1))
    end
    L = 2lmax + 2
    R = zeros(T, hermite_R_length(L))
    Fm = zeros(T, L + 1)
    W = zeros(T, (L + 1) * (L + 2) * (L + 3) ÷ 6)
    n = ncart(lmax)
    block = zeros(T, n, n)
    comp = NTuple{3, Int}[]
    scale = T[]
    for l in 0:lmax, c in 1:ncart(l)
        lx, ly, lz = cartesian_component(l, c)
        push!(comp, (lx, ly, lz))
        push!(scale, primitive_norm(one(T), lx, ly, lz) / primitive_norm(one(T), l, 0, 0))
    end
    return OneElectronWorkspace{T, typeof(boys)}(lmax, E, R, Fm, W, block, comp, scale, boys)
end

# The largest l of `bs`, after the check that every shell has l ≤ 5.
function _check_lmax(bs::BasisSet)
    lmax = 0
    for s in bs.shells
        s.l <= 5 || throw(ArgumentError(lazy"integrals: l = $(s.l) is above the supported l ≤ 5"))
        lmax = max(lmax, s.l)
    end
    return lmax
end

# The Hermite tables of axis `ax` for the angular momenta `(la, lb)`.
_etab(ws::OneElectronWorkspace, la::Int, lb::Int, ax::Int) = ws.E[(la * (ws.lmax + 3) + lb) * 3 + ax]

# The position of the first component of angular momentum `l` in `ws.comp` and `ws.scale`, less one.
_comp_offset(l::Int) = l * (l + 1) * (l + 2) ÷ 6

# Throws unless `M` is nao × nao and every shell of `bs` is within the workspace.
function _check_one_electron(M::AbstractMatrix, name::String, bs::BasisSet, ws::OneElectronWorkspace)
    m, n = size(M)
    (m == bs.nao && n == bs.nao) ||
        throw(DimensionMismatch(lazy"integrals: $(name) is $(m)×$(n), the basis has $(bs.nao) functions"))
    for s in bs.shells
        s.l <= ws.lmax ||
            throw(ArgumentError(lazy"integrals: the workspace holds l ≤ $(ws.lmax), the basis has a shell with l = $(s.l)"))
    end
    return nothing
end

# Writes the block of shells `(i, j)`, `i ≥ j`, times the component scales, into `M` and its mirror;
# within a diagonal block only the entries with row ≥ column are read.
function _store_block!(M::AbstractMatrix{T}, ws::OneElectronWorkspace{T}, sa, sb, same::Bool) where {T}
    o1 = firstindex(M, 1) - 1
    o2 = firstindex(M, 2) - 1
    ca = _comp_offset(sa.l)
    cb = _comp_offset(sb.l)
    for ib in 1:ncart(sb.l), ia in 1:ncart(sa.l)
        same && ia < ib && continue
        μ = sa.ao_offset + ia
        ν = sb.ao_offset + ib
        v = ws.block[ia, ib] * ws.scale[ca + ia] * ws.scale[cb + ib]
        M[o1 + μ, o2 + ν] = v
        M[o1 + ν, o2 + μ] = v
    end
    return M
end

# Fills the Hermite tables of the three axes for the angular momenta (la, lb) with E00 = 1.
function _fill_E!(ws::OneElectronWorkspace{T}, la::Int, lb::Int, α::T, β::T, AB) where {T}
    for ax in 1:3
        hermite_E!(_etab(ws, la, lb, ax), la, lb, α, β, AB[ax], one(T))
    end
    return ws
end

# Runs `kernel!(ws, sa, sb, α, β, p, Kab, AB, args...)` for each primitive pair of the shells `sa`
# (on `A`) and `sb` (on `B`). `AB = A − B` and `Kab` is
# `exp(−αβ/p · |AB|²) c_α c_β primitive_norm(α, l_a, 0, 0) primitive_norm(β, l_b, 0, 0)`.
function _primitive_pairs!(kernel!::K, ws::OneElectronWorkspace{T}, sa, sb, args::Vararg{Any, N}) where {K, T, N}
    AB = sa.center - sb.center
    R2 = AB[1] * AB[1] + AB[2] * AB[2] + AB[3] * AB[3]
    for pa in eachindex(sa.exponents)
        α = sa.exponents[pa]
        wa = sa.coefficients[pa] * primitive_norm(α, sa.l, 0, 0)
        for pb in eachindex(sb.exponents)
            β = sb.exponents[pb]
            p = α + β
            Kab = exp(-(α * β / p) * R2) * wa * sb.coefficients[pb] * primitive_norm(β, sb.l, 0, 0)
            kernel!(ws, sa, sb, α, β, p, Kab, AB, args...)
        end
    end
    return ws
end

# Runs the kernel over the primitive pairs of each shell pair `(i, j)`, `i ≥ j`, accumulating into
# `ws.block`, and stores each block.
function _one_electron!(kernel!::K, M::AbstractMatrix{T}, bs::BasisSet{T}, ws::OneElectronWorkspace{T}, args::Vararg{Any, N}) where {K, T, N}
    shells = bs.shells
    for (i, j) in shell_pairs(bs)
        sa, sb = shells[i], shells[j]
        fill!(view(ws.block, 1:ncart(sa.l), 1:ncart(sb.l)), zero(T))
        _primitive_pairs!(kernel!, ws, sa, sb, args...)
        _store_block!(M, ws, sa, sb, i == j)
    end
    return M
end

function _overlap_kernel!(ws::OneElectronWorkspace{T}, sa, sb, α::T, β::T, p::T, Kab::T, AB) where {T}
    la, lb = sa.l, sb.l
    _fill_E!(ws, la, lb, α, β, AB)
    Ex, Ey, Ez = _etab(ws, la, lb, 1), _etab(ws, la, lb, 2), _etab(ws, la, lb, 3)
    s = T(π) / p
    pref = Kab * s * sqrt(s)
    ca, cb = _comp_offset(la), _comp_offset(lb)
    for ib in 1:ncart(lb), ia in 1:ncart(la)
        ax, ay, az = ws.comp[ca + ia]
        bx, by, bz = ws.comp[cb + ib]
        ws.block[ia, ib] += pref * Ex[ax + 1, bx + 1, 1] * Ey[ay + 1, by + 1, 1] * Ez[az + 1, bz + 1, 1]
    end
    return ws
end

# The kinetic factor of one axis, `b(2j+1) S_{i,j} − 2b² S_{i,j+2} − ½ j(j−1) S_{i,j−2}`, from the
# E_0 coefficients of the table built with `lb + 2`.
function _kinetic_axis(E::Array{T, 3}, i::Int, j::Int, b::T) where {T}
    t = b * (2j + 1) * E[i + 1, j + 1, 1] - 2 * b * b * E[i + 1, j + 3, 1]
    j >= 2 && (t -= (j * (j - 1) ÷ 2) * E[i + 1, j - 1, 1])
    return t
end

function _kinetic_kernel!(ws::OneElectronWorkspace{T}, sa, sb, α::T, β::T, p::T, Kab::T, AB) where {T}
    la, lb = sa.l, sb.l
    _fill_E!(ws, la, lb + 2, α, β, AB)
    Ex, Ey, Ez = _etab(ws, la, lb + 2, 1), _etab(ws, la, lb + 2, 2), _etab(ws, la, lb + 2, 3)
    s = T(π) / p
    pref = Kab * s * sqrt(s)
    ca, cb = _comp_offset(la), _comp_offset(lb)
    for ib in 1:ncart(lb), ia in 1:ncart(la)
        ax, ay, az = ws.comp[ca + ia]
        bx, by, bz = ws.comp[cb + ib]
        sx, sy, sz = Ex[ax + 1, bx + 1, 1], Ey[ay + 1, by + 1, 1], Ez[az + 1, bz + 1, 1]
        tx = _kinetic_axis(Ex, ax, bx, β)
        ty = _kinetic_axis(Ey, ay, by, β)
        tz = _kinetic_axis(Ez, az, bz, β)
        ws.block[ia, ib] += pref * (tx * sy * sz + sx * ty * sz + sx * sy * tz)
    end
    return ws
end

function _nuclear_kernel!(ws::OneElectronWorkspace{T}, sa, sb, α::T, β::T, p::T, Kab::T, AB, mol::Molecule) where {T}
    la, lb = sa.l, sb.l
    L = la + lb
    nL = (L + 1) * (L + 2) * (L + 3) ÷ 6
    P = (α * sa.center + β * sb.center) / p
    W = ws.W
    fill!(view(W, 1:nL), zero(T))
    for a in mol.atoms
        (a.ghost || a.Z <= 0) && continue
        _add_center!(ws, L, nL, p, P, SVector{3, T}(a.position), T(a.Z))
    end
    for c in mol.point_charges
        _add_center!(ws, L, nL, p, P, SVector{3, T}(c.position), T(c.charge))
    end
    return _contract_W!(ws, la, lb, α, β, p, Kab, AB)
end

# Adds `Kab · 2π/p · Σ_{tuv} E^x_t E^y_u E^z_v W_{tuv}` to `ws.block` for each component pair of
# the angular momenta `(la, lb)`, with the summed Hermite Coulomb table `W = ws.W`.
function _contract_W!(ws::OneElectronWorkspace{T}, la::Int, lb::Int, α::T, β::T, p::T, Kab::T, AB) where {T}
    W = ws.W
    _fill_E!(ws, la, lb, α, β, AB)
    Ex, Ey, Ez = _etab(ws, la, lb, 1), _etab(ws, la, lb, 2), _etab(ws, la, lb, 3)
    pref = Kab * 2 * T(π) / p
    ca, cb = _comp_offset(la), _comp_offset(lb)
    for ib in 1:ncart(lb), ia in 1:ncart(la)
        ax, ay, az = ws.comp[ca + ia]
        bx, by, bz = ws.comp[cb + ib]
        acc = zero(T)
        for t in 0:(ax + bx)
            et = Ex[ax + 1, bx + 1, t + 1]
            for u in 0:(ay + by)
                eu = et * Ey[ay + 1, by + 1, u + 1]
                for v in 0:(az + bz)
                    acc += eu * Ez[az + 1, bz + 1, v + 1] * W[hermite_index(t, u, v)]
                end
            end
        end
        ws.block[ia, ib] += pref * acc
    end
    return ws
end

# Adds −q R^0_{tuv}(p, P − C) for t + u + v ≤ L to the first nL entries of `ws.W`.
function _add_center!(ws::OneElectronWorkspace{T}, L::Int, nL::Int, p::T, P::SVector{3, T}, C::SVector{3, T}, q::T) where {T}
    hermite_R!(ws.R, ws.Fm, L, p, P - C, ws.boys)
    for k in 1:nL
        ws.W[k] -= q * ws.R[k]
    end
    return ws
end

"""
    overlap!(S::AbstractMatrix{T}, bs::BasisSet{T}, ws::OneElectronWorkspace{T}) -> S

The overlap matrix `S_μν = ⟨μ|ν⟩` of the basis functions of `bs`, written into `S` (indexed through
its own axes) and returned; `overlap` builds the workspace and the matrix. The entries with
`μ ≥ ν` are computed and mirrored, so `S` is exactly symmetric. Per primitive pair,
`S_ab = Kab · E^x_0 E^y_0 E^z_0 · (π/p)^{3/2}`, and each AO pair is multiplied by the scales of its
two Cartesian components.

Throws a `DimensionMismatch` unless `S` is `nao × nao`, and an `ArgumentError` for a shell above the
workspace's `lmax`.
"""
function overlap!(S::AbstractMatrix{T}, bs::BasisSet{T}, ws::OneElectronWorkspace{T}) where {T <: AbstractFloat}
    _check_one_electron(S, "S", bs, ws)
    return _one_electron!(_overlap_kernel!, S, bs, ws)
end

"""
    overlap(bs::BasisSet{T}) -> Matrix{T}

The overlap matrix of `bs` in a new `nao × nao` matrix, computed with a new workspace by
[`overlap!`](@ref).
"""
overlap(bs::BasisSet{T}) where {T <: AbstractFloat} =
    overlap!(Matrix{T}(undef, bs.nao, bs.nao), bs, OneElectronWorkspace(bs))

"""
    kinetic!(T::AbstractMatrix, bs::BasisSet, ws::OneElectronWorkspace) -> T

The kinetic-energy matrix `T_μν = ⟨μ|−½∇²|ν⟩`, written into `T` (indexed through its own axes) and
returned; `kinetic` builds the workspace and the matrix. Per axis,
`T_ij = b(2j+1) S_{i,j} − 2b² S_{i,j+2} − ½ j(j−1) S_{i,j−2}` with the exponent `b` of the
ket, and `T = T_x S_y S_z + S_x T_y S_z + S_x S_y T_z`. Filled, mirrored and checked as
[`overlap!`](@ref).
"""
function kinetic!(Tm::AbstractMatrix{T}, bs::BasisSet{T}, ws::OneElectronWorkspace{T}) where {T <: AbstractFloat}
    _check_one_electron(Tm, "T", bs, ws)
    return _one_electron!(_kinetic_kernel!, Tm, bs, ws)
end

"""
    kinetic(bs::BasisSet{T}) -> Matrix{T}

The kinetic-energy matrix of `bs` in a new `nao × nao` matrix, computed with a new workspace by
[`kinetic!`](@ref).
"""
kinetic(bs::BasisSet{T}) where {T <: AbstractFloat} =
    kinetic!(Matrix{T}(undef, bs.nao, bs.nao), bs, OneElectronWorkspace(bs))

"""
    nuclear_attraction!(V::AbstractMatrix, bs::BasisSet, mol::Molecule, ws::OneElectronWorkspace) -> V

The nuclear-attraction matrix `V_μν = −Σ_C q_C ⟨μ|1/|r − C||ν⟩` over the atoms of `mol` with
`Z > 0` (charge `Z`; ghosts are skipped) and every point charge of `mol` (charge `q`), written into
`V` (indexed through its own axes) and returned; `nuclear_attraction` builds the workspace and the
matrix. Per primitive pair, `−Σ_C q_C · Kab · 2π/p · Σ_{tuv} E^x_t E^y_u E^z_v R^0_{tuv}(p, P − C)`,
with `R` from [`hermite_R!`](@ref) called with the workspace's Boys function; the centers are summed
into one table before it is contracted with `E`. Filled, mirrored and checked as
[`overlap!`](@ref).
"""
function nuclear_attraction!(V::AbstractMatrix{T}, bs::BasisSet{T}, mol::Molecule, ws::OneElectronWorkspace{T}) where {T <: AbstractFloat}
    _check_one_electron(V, "V", bs, ws)
    return _one_electron!(_nuclear_kernel!, V, bs, ws, mol)
end

"""
    nuclear_attraction(bs::BasisSet{T}, mol::Molecule) -> Matrix{T}

The nuclear-attraction matrix of `bs` and `mol` in a new `nao × nao` matrix, computed with a new
workspace by [`nuclear_attraction!`](@ref).
"""
nuclear_attraction(bs::BasisSet{T}, mol::Molecule) where {T <: AbstractFloat} =
    nuclear_attraction!(Matrix{T}(undef, bs.nao, bs.nao), bs, mol, OneElectronWorkspace(bs))

"""
    core_hamiltonian(bs::BasisSet{T}, mol::Molecule) -> Matrix{T}

The core Hamiltonian `T + V`, the [`kinetic`](@ref) and [`nuclear_attraction`](@ref) matrices of
`bs` and `mol`. Effective-core-potential terms are absent: ECP integrals are not implemented
(14-embedding §ECP).
"""
function core_hamiltonian(bs::BasisSet{T}, mol::Molecule) where {T <: AbstractFloat}
    ws = OneElectronWorkspace(bs)
    H = kinetic!(Matrix{T}(undef, bs.nao, bs.nao), bs, ws)
    V = nuclear_attraction!(Matrix{T}(undef, bs.nao, bs.nao), bs, mol, ws)
    H .+= V
    return H
end
