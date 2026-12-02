# McMurchie–Davidson after Helgaker, Jørgensen & Olsen (2000), §9.3, §9.5 and §9.7–9.9.

# Runs the kernel over the primitive pairs of every ordered shell pair `(i, j)`, accumulating into
# `blocks`, and writes each block, times the scales of its two Cartesian components, into the
# matching matrix of `Ms` (one-based, `nao × nao`). The kernel is called as
# `kernel!(ws, sa, sb, α, β, p, Kab, AB, blocks, args...)`.
function _ordered_pairs!(
        kernel!::K, Ms::NTuple{N, Matrix{T}}, blocks::NTuple{N, Matrix{T}}, bs::BasisSet{T},
        ws::OneElectronWorkspace{T}, args::Vararg{Any, NA}
    ) where {K, N, T, NA}
    shells = bs.shells
    for j in eachindex(shells), i in eachindex(shells)
        sa, sb = shells[i], shells[j]
        na, nb = ncart(sa.l), ncart(sb.l)
        for B in blocks
            fill!(view(B, 1:na, 1:nb), zero(T))
        end
        _primitive_pairs!(kernel!, ws, sa, sb, blocks, args...)
        ca, cb = _comp_offset(sa.l), _comp_offset(sb.l)
        for k in 1:N
            M, B = Ms[k], blocks[k]
            for ib in 1:nb, ia in 1:na
                M[sa.ao_offset + ia, sb.ao_offset + ib] = B[ia, ib] * ws.scale[ca + ia] * ws.scale[cb + ib]
            end
        end
    end
    return Ms
end

# The one-axis factors of a component pair `(i, j)` from the E_0 coefficients of the table built
# with `lb + 1`: the overlap `S_ij`, the multipole `⟨i|x − O|j⟩ = S_{i,j+1} + (B − O) S_ij` with
# `BO = B − O`, and the derivative `⟨i|∂_x|j⟩ = j S_{i,j−1} − 2b S_{i,j+1}` with the ket exponent `b`;
# each without the factor `√(π/p)`.
function _axis_factors(E::Array{T, 3}, i::Int, j::Int, BO::T, b::T) where {T}
    s = E[i + 1, j + 1, 1]
    s1 = E[i + 1, j + 2, 1]
    m = s1 + BO * s
    d = -2 * b * s1
    j >= 1 && (d += j * E[i + 1, j, 1])
    return s, m, d
end

function _dipole_kernel!(
        ws::OneElectronWorkspace{T}, sa, sb, α::T, β::T, p::T, Kab::T, AB, blocks, origin::SVector{3, T}
    ) where {T}
    la, lb = sa.l, sb.l
    _fill_E!(ws, la, lb + 1, α, β, AB)
    Ex, Ey, Ez = _etab(ws, la, lb + 1, 1), _etab(ws, la, lb + 1, 2), _etab(ws, la, lb + 1, 3)
    # The ket center relative to the origin C: x − C = (x − B) + (B − C).
    BC = sb.center - origin
    s = T(π) / p
    pref = Kab * s * sqrt(s)
    Dx, Dy, Dz = blocks
    ca, cb = _comp_offset(la), _comp_offset(lb)
    for ib in 1:ncart(lb), ia in 1:ncart(la)
        ax, ay, az = ws.comp[ca + ia]
        bx, by, bz = ws.comp[cb + ib]
        sx, mx, _ = _axis_factors(Ex, ax, bx, BC[1], β)
        sy, my, _ = _axis_factors(Ey, ay, by, BC[2], β)
        sz, mz, _ = _axis_factors(Ez, az, bz, BC[3], β)
        Dx[ia, ib] += pref * mx * sy * sz
        Dy[ia, ib] += pref * sx * my * sz
        Dz[ia, ib] += pref * sx * sy * mz
    end
    return ws
end

function _angular_kernel!(
        ws::OneElectronWorkspace{T}, sa, sb, α::T, β::T, p::T, Kab::T, AB, blocks, origin::SVector{3, T}
    ) where {T}
    la, lb = sa.l, sb.l
    _fill_E!(ws, la, lb + 1, α, β, AB)
    Ex, Ey, Ez = _etab(ws, la, lb + 1, 1), _etab(ws, la, lb + 1, 2), _etab(ws, la, lb + 1, 3)
    BO = sb.center - origin
    s = T(π) / p
    pref = Kab * s * sqrt(s)
    Lx, Ly, Lz = blocks
    ca, cb = _comp_offset(la), _comp_offset(lb)
    for ib in 1:ncart(lb), ia in 1:ncart(la)
        ax, ay, az = ws.comp[ca + ia]
        bx, by, bz = ws.comp[cb + ib]
        sx, mx, dx = _axis_factors(Ex, ax, bx, BO[1], β)
        sy, my, dy = _axis_factors(Ey, ay, by, BO[2], β)
        sz, mz, dz = _axis_factors(Ez, az, bz, BO[3], β)
        Lx[ia, ib] += pref * sx * (my * dz - mz * dy)
        Ly[ia, ib] += pref * sy * (mz * dx - mx * dz)
        Lz[ia, ib] += pref * sz * (mx * dy - my * dx)
    end
    return ws
end

function _esp_kernel!(ws::OneElectronWorkspace{T}, sa, sb, α::T, β::T, p::T, Kab::T, AB, r::SVector{3, T}) where {T}
    la, lb = sa.l, sb.l
    L = la + lb
    nL = (L + 1) * (L + 2) * (L + 3) ÷ 6
    P = (α * sa.center + β * sb.center) / p
    fill!(view(ws.W, 1:nL), zero(T))
    # A charge of −1 at r: `_add_center!` adds −q R, so the table holds +R.
    _add_center!(ws, L, nL, p, P, r, -one(T))
    return _contract_W!(ws, la, lb, α, β, p, Kab, AB)
end

# Three new nao × nao matrices and three blocks of the workspace's largest shell pair.
function _three(bs::BasisSet{T}, ws::OneElectronWorkspace{T}) where {T}
    n = ncart(ws.lmax)
    Ms = (Matrix{T}(undef, bs.nao, bs.nao), Matrix{T}(undef, bs.nao, bs.nao), Matrix{T}(undef, bs.nao, bs.nao))
    blocks = (zeros(T, n, n), zeros(T, n, n), zeros(T, n, n))
    return Ms, blocks
end

"""
    dipole(bs::BasisSet{T}; origin = zero(SVector{3,T})) -> NTuple{3,Matrix{T}}

The dipole matrices `(D_x, D_y, D_z)`, `D_k[μ,ν] = ⟨μ|r_k − origin_k|ν⟩`, of the basis functions of
`bs`, each a new `nao × nao` matrix; `origin` (bohr) is converted to `SVector{3,T}`. Every entry
`D_k[μ,ν]` is computed by moving the ket's center, `x − O = (x − B) + (B − O)`, which per axis gives
`S_{i,j+1} + (B − O) S_ij` from the Hermite table built with `l_b + 1`; the matrix returned is the
symmetrized `½(D_k + D_kᵀ)`, so it is exactly symmetric. Throws an `ArgumentError` for a shell with
`l > 5`.
"""
function dipole(bs::BasisSet{T}; origin::SVector{3} = zero(SVector{3, T})) where {T <: AbstractFloat}
    ws = OneElectronWorkspace(bs)
    Ms, blocks = _three(bs, ws)
    _ordered_pairs!(_dipole_kernel!, Ms, blocks, bs, ws, SVector{3, T}(origin))
    for D in Ms, ν in axes(D, 2), μ in axes(D, 1)
        μ < ν || continue
        v = (D[μ, ν] + D[ν, μ]) / 2
        D[μ, ν] = v
        D[ν, μ] = v
    end
    return Ms
end

"""
    angular_momentum(bs::BasisSet{T}; origin::SVector{3}) -> NTuple{3,Matrix{T}}

The real angular-momentum matrices `(L_x, L_y, L_z)`, `L_k[μ,ν] = ⟨μ|((r − O) × ∇)_k|ν⟩` with
the gauge origin `O = origin` (bohr, converted to `SVector{3,T}`), of the basis functions of `bs`,
each a new `nao × nao` matrix: `L_z = (x − O_x)∂_y − (y − O_y)∂_x` and cyclically. This is the
oracle's convention; the angular-momentum operator is `−i` times it. On real functions the operator
is anti-Hermitian, so `L_k = −L_kᵀ` up to rounding; every entry is computed, none mirrored. Per
axis, `⟨i|x − O|j⟩ = S_{i,j+1} + (B − O) S_ij` and `⟨i|∂_x|j⟩ = j S_{i,j−1} − 2b S_{i,j+1}`, from
the Hermite table built with `l_b + 1`. Throws an `ArgumentError` for a shell with `l > 5`.
"""
function angular_momentum(bs::BasisSet{T}; origin::SVector{3}) where {T <: AbstractFloat}
    ws = OneElectronWorkspace(bs)
    Ms, blocks = _three(bs, ws)
    return _ordered_pairs!(_angular_kernel!, Ms, blocks, bs, ws, SVector{3, T}(origin))
end

"""
    esp_matrix(bs::BasisSet{T}, r::SVector{3}; boys = boys!) -> Matrix{T}

The electrostatic-potential matrix `E_μν = +⟨μ|1/|r_e − r||ν⟩` at the point `r` (bohr, converted to
`SVector{3,T}`), the oracle's convention, in a new `nao × nao` matrix: the potential of the density
`P` at `r` from the electrons is `−Σ P_μν E_μν`, and `E` is the negative of the
[`nuclear_attraction`](@ref) matrix of a unit point charge at `r`. Computed as that matrix is, with
the Boys function `boys` called as `boys(F, m, t)`. Throws an `ArgumentError` for a shell with
`l > 5`.
"""
function esp_matrix(bs::BasisSet{T}, r::SVector{3}; boys::F = boys!) where {T <: AbstractFloat, F}
    ws = OneElectronWorkspace(bs; boys)
    return _one_electron!(_esp_kernel!, Matrix{T}(undef, bs.nao, bs.nao), bs, ws, 1, 1, SVector{3, T}(r))
end
