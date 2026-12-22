# First-derivative integrals by the Gaussian shift relation, after Helgaker, Jørgensen & Olsen
# (2000), §9.2 (eq. 9.2.11) and §9.5–9.9 for the McMurchie–Davidson forms they enter.

# The shift relation `∂/∂A_k φ(l) = −l_k φ(l − 1_k) + 2a φ(l + 1_k)` for one coefficient: `up` and
# `down` are the coefficients of `l + 1_k` and `l − 1_k` (any finite value when `l_k = 0`), and
# `a2 = 2a`.
@inline _shift(up, down, l::Int, a2) = a2 * up - l * down

# The coefficient of `j − 1` read from a Hermite table `E[i + 1, j + 1, t + 1]`, zero for `j = 0`.
@inline _below(E::Array{T, 3}, i::Int, j::Int, t::Int) where {T} = j > 0 ? E[i + 1, j, t + 1] : zero(T)

# Throws unless each of the three matrices is nao × nao and every shell is within the workspace.
function _check_gradient(dX::NTuple{3, AbstractMatrix}, name::String, bs::BasisSet, ws::OneElectronWorkspace, atom::Int)
    _check_one_electron(dX[1], name, bs, ws)
    _check_one_electron(dX[2], name, bs, ws)
    _check_one_electron(dX[3], name, bs, ws)
    atom >= 1 || throw(ArgumentError(@msg("integrals: atom must be ≥ 1, got $(atom)")))
    return nothing
end

# The derivative matrices of every shell pair `(i, j)`, `i ≥ j`, for which `keep(sa, sb)` holds:
# `kernel!` adds the unscaled entries of each primitive pair into `M1, M2, M3` (zeroed first), and
# each block is then scaled by its component scales and mirrored. In a diagonal block only the
# entries with row ≥ column are kept.
function _one_gradient!(
        kernel!::K, keep::P, M1::AbstractMatrix{T}, M2::AbstractMatrix{T}, M3::AbstractMatrix{T}, bs::BasisSet{T},
        ws::OneElectronWorkspace{T}, args::Vararg{Any, N}
    ) where {K, P, T, N}
    fill!(M1, zero(T))
    fill!(M2, zero(T))
    fill!(M3, zero(T))
    shells = bs.shells
    for (i, j) in shell_pairs(bs)
        sa, sb = shells[i], shells[j]
        keep(sa, sb) || continue
        _primitive_pairs!(kernel!, ws, sa, sb, M1, M2, M3, args...)
        _scale_mirror!(M1, ws, sa, sb, i == j)
        _scale_mirror!(M2, ws, sa, sb, i == j)
        _scale_mirror!(M3, ws, sa, sb, i == j)
    end
    return nothing
end

function _scale_mirror!(M::AbstractMatrix{T}, ws::OneElectronWorkspace{T}, sa, sb, same::Bool) where {T}
    o1 = firstindex(M, 1) - 1
    o2 = firstindex(M, 2) - 1
    ca, cb = _comp_offset(sa.l), _comp_offset(sb.l)
    for ib in 1:ncart(sb.l), ia in 1:ncart(sa.l)
        same && ia < ib && continue
        μ = sa.ao_offset + ia
        ν = sb.ao_offset + ib
        v = M[o1 + μ, o2 + ν] * ws.scale[ca + ia] * ws.scale[cb + ib]
        M[o1 + μ, o2 + ν] = v
        M[o1 + ν, o2 + μ] = v
    end
    return M
end

@inline function _add3!(M1::AbstractMatrix, M2::AbstractMatrix, M3::AbstractMatrix, μ::Int, ν::Int, x, y, z)
    M1[firstindex(M1, 1) - 1 + μ, firstindex(M1, 2) - 1 + ν] += x
    M2[firstindex(M2, 1) - 1 + μ, firstindex(M2, 2) - 1 + ν] += y
    M3[firstindex(M3, 1) - 1 + μ, firstindex(M3, 2) - 1 + ν] += z
    return nothing
end

# Shell pairs with exactly one shell on `atom`: for an operator that does not depend on the nuclei,
# translating both centers changes nothing, so `∂/∂A = −∂/∂B` and a pair with both shells or no
# shell on `atom` has a zero derivative.
struct _OnePairOn
    atom::Int
end
(k::_OnePairOn)(sa, sb) = (sa.atom == k.atom) != (sb.atom == k.atom)

# One primitive pair of `⟨a|∂/∂B b⟩` times `+1` when `b` is on the atom (and `a` is not) and `−1`
# when `a` is, `⟨∂/∂A a|b⟩ = −⟨a|∂/∂B b⟩`; the ket table runs to `lb + 1`.
function _overlap_grad_kernel!(ws::OneElectronWorkspace{T}, sa, sb, α::T, β::T, p::T, Kab::T, AB, M1, M2, M3, atom::Int) where {T}
    la, lb = sa.l, sb.l
    _fill_E!(ws, la, lb + 1, α, β, AB)
    Ex, Ey, Ez = _etab(ws, la, lb + 1, 1), _etab(ws, la, lb + 1, 2), _etab(ws, la, lb + 1, 3)
    s = T(π) / p
    pref = Kab * s * sqrt(s)
    sb.atom == atom || (pref = -pref)
    b2 = 2β
    ca, cb = _comp_offset(la), _comp_offset(lb)
    for ib in 1:ncart(lb), ia in 1:ncart(la)
        ax, ay, az = ws.comp[ca + ia]
        bx, by, bz = ws.comp[cb + ib]
        sx, sy, sz = Ex[ax + 1, bx + 1, 1], Ey[ay + 1, by + 1, 1], Ez[az + 1, bz + 1, 1]
        dx = _shift(Ex[ax + 1, bx + 2, 1], _below(Ex, ax, bx, 0), bx, b2)
        dy = _shift(Ey[ay + 1, by + 2, 1], _below(Ey, ay, by, 0), by, b2)
        dz = _shift(Ez[az + 1, bz + 2, 1], _below(Ez, az, bz, 0), bz, b2)
        _add3!(M1, M2, M3, sa.ao_offset + ia, sb.ao_offset + ib, pref * dx * sy * sz, pref * sx * dy * sz, pref * sx * sy * dz)
    end
    return ws
end

# `S_{i,j} = E^{ij}_0` from a table built to `jmax`, and for `j = jmax + 1` from the table's last
# column by the recursion of `hermite_E!`, `E^{i,j+1}_0 = X_PB E^{ij}_0 + E^{ij}_1`; zero for `j < 0`.
@inline function _s0(E::Array{T, 3}, i::Int, j::Int, jmax::Int, xpb::T) where {T}
    j < 0 && return zero(T)
    j <= jmax && return E[i + 1, j + 1, 1]
    return xpb * E[i + 1, jmax + 1, 1] + E[i + 1, jmax + 1, 2]
end

# The kinetic factor of one axis, `b(2j+1) S_{i,j} − 2b² S_{i,j+2} − ½ j(j−1) S_{i,j−2}`, for
# `j ≤ jmax − 1`.
@inline function _t1(E::Array{T, 3}, i::Int, j::Int, b::T, jmax::Int, xpb::T) where {T}
    t = b * (2j + 1) * _s0(E, i, j, jmax, xpb) - 2 * b * b * _s0(E, i, j + 2, jmax, xpb)
    j >= 2 && (t -= (j * (j - 1) ÷ 2) * _s0(E, i, j - 2, jmax, xpb))
    return t
end

# As `_overlap_grad_kernel!` for the kinetic energy: per axis the overlap and kinetic factors and
# their shift-relation derivatives on the ket, from the table built to `lb + 2` (and one column
# above it by `_s0`).
function _kinetic_grad_kernel!(ws::OneElectronWorkspace{T}, sa, sb, α::T, β::T, p::T, Kab::T, AB, M1, M2, M3, atom::Int) where {T}
    la, lb = sa.l, sb.l
    jm = lb + 2
    _fill_E!(ws, la, jm, α, β, AB)
    Ex, Ey, Ez = _etab(ws, la, jm, 1), _etab(ws, la, jm, 2), _etab(ws, la, jm, 3)
    s = T(π) / p
    pref = Kab * s * sqrt(s)
    sb.atom == atom || (pref = -pref)
    b2 = 2β
    xx, xy, xz = (α / p) * AB[1], (α / p) * AB[2], (α / p) * AB[3]
    ca, cb = _comp_offset(la), _comp_offset(lb)
    for ib in 1:ncart(lb), ia in 1:ncart(la)
        ax, ay, az = ws.comp[ca + ia]
        bx, by, bz = ws.comp[cb + ib]
        sx, sy, sz = _s0(Ex, ax, bx, jm, xx), _s0(Ey, ay, by, jm, xy), _s0(Ez, az, bz, jm, xz)
        tx, ty, tz = _t1(Ex, ax, bx, β, jm, xx), _t1(Ey, ay, by, β, jm, xy), _t1(Ez, az, bz, β, jm, xz)
        dsx = _shift(_s0(Ex, ax, bx + 1, jm, xx), _s0(Ex, ax, bx - 1, jm, xx), bx, b2)
        dsy = _shift(_s0(Ey, ay, by + 1, jm, xy), _s0(Ey, ay, by - 1, jm, xy), by, b2)
        dsz = _shift(_s0(Ez, az, bz + 1, jm, xz), _s0(Ez, az, bz - 1, jm, xz), bz, b2)
        dtx = _shift(_t1(Ex, ax, bx + 1, β, jm, xx), bx > 0 ? _t1(Ex, ax, bx - 1, β, jm, xx) : zero(T), bx, b2)
        dty = _shift(_t1(Ey, ay, by + 1, β, jm, xy), by > 0 ? _t1(Ey, ay, by - 1, β, jm, xy) : zero(T), by, b2)
        dtz = _shift(_t1(Ez, az, bz + 1, β, jm, xz), bz > 0 ? _t1(Ez, az, bz - 1, β, jm, xz) : zero(T), bz, b2)
        _add3!(
            M1, M2, M3, sa.ao_offset + ia, sb.ao_offset + ib,
            pref * (dtx * sy * sz + dsx * ty * sz + dsx * sy * tz),
            pref * (tx * dsy * sz + sx * dty * sz + sx * dsy * tz),
            pref * (tx * sy * dsz + sx * ty * dsz + sx * sy * dtz),
        )
    end
    return ws
end

"""
    overlap_gradient!(dS::NTuple{3,AbstractMatrix{T}}, bs::BasisSet{T}, atom::Int,
                      ws::OneElectronWorkspace{T}) -> dS

Overwrite `dS[k]` with `∂S/∂R_{atom,k}`, the derivative of the overlap matrix of `bs` along axis
`k` of the atom numbered `atom` (the `atom` field of the shells), and return `dS`. Only the shells on
that atom move. Each matrix is indexed through its own axes and is exactly symmetric.

A primitive's derivative is the shift relation `∂/∂A_k φ(l) = −l_k φ(l − 1_k) + 2α φ(l + 1_k)`,
evaluated on the unnormalized primitive with the original primitive's weight (its normalization
and component scale), so it is the derivative of the normalized function. It is computed on the
ket, `⟨a|∂/∂B b⟩`, whose Hermite tables the workspace holds; the bra term is its negative, since
moving both centers together leaves the overlap unchanged, and a pair with both shells or no shell
on the atom is zero. The shift relation rather than automatic differentiation: it is the exact
analytic derivative, and it reads two extra Hermite coefficients per axis from the tables the
integral already builds, where forward-mode differentiation would carry a dual number through
every kernel. The call runs on the calling task with the workspace's own scratch, which a threaded
workspace holds for the call.

Throws a `DimensionMismatch` unless each matrix is `nao × nao`, and an `ArgumentError` for a
shell above the workspace's `lmax`, for `atom < 1`, and while another call runs on a threaded
workspace.
"""
function overlap_gradient!(dS::NTuple{3, AbstractMatrix{T}}, bs::BasisSet{T}, atom::Int, ws::OneElectronWorkspace{T}) where {T <: AbstractFloat}
    _check_gradient(dS, "dS", bs, ws, atom)
    ws.nworkers > 1 && _acquire_one!(ws)
    try
        _one_gradient!(_overlap_grad_kernel!, _OnePairOn(atom), dS[1], dS[2], dS[3], bs, ws, atom)
    finally
        ws.nworkers > 1 && _release_one!(ws)
    end
    return dS
end

"""
    kinetic_gradient!(dT::NTuple{3,AbstractMatrix{T}}, bs::BasisSet{T}, atom::Int,
                      ws::OneElectronWorkspace{T}) -> dT

Overwrite `dT[k]` with `∂T/∂R_{atom,k}`, the derivative of the kinetic-energy matrix, and return
`dT`; computed, checked and threaded as [`overlap_gradient!`](@ref) states, with the shift relation
applied to the ket's overlap and kinetic factors of each axis (the kinetic factor of `j + 1` reads
`S_{i,j+3}` one step above the workspace's table, by the recursion of [`hermite_E!`](@ref)).
"""
function kinetic_gradient!(dT::NTuple{3, AbstractMatrix{T}}, bs::BasisSet{T}, atom::Int, ws::OneElectronWorkspace{T}) where {T <: AbstractFloat}
    _check_gradient(dT, "dT", bs, ws, atom)
    ws.nworkers > 1 && _acquire_one!(ws)
    try
        _one_gradient!(_kinetic_grad_kernel!, _OnePairOn(atom), dT[1], dT[2], dT[3], bs, ws, atom)
    finally
        ws.nworkers > 1 && _release_one!(ws)
    end
    return dT
end

# Shell pairs with a nonzero nuclear-attraction derivative: a shell on `atom`, or the operator term
# of a nucleus on `atom`.
struct _NuclearPairOn
    atom::Int
    op::Bool
end
(k::_NuclearPairOn)(sa, sb) = k.op || sa.atom == k.atom || sb.atom == k.atom

# Whether the operator term of `atom` exists: asked for, and the atom is a nucleus that attracts.
function _has_operator(mol::Molecule, atom::Int, include::Bool)
    include || return false
    a = mol.atoms[atom]
    return !a.ghost && a.Z > 0
end

# One primitive pair of `∂V/∂R_atom`. With `D_B` the ket term `⟨a|V|∂/∂B b⟩`, `D_C` the operator
# term of one center and `D_all` that of every center, translation invariance gives the bra term
# `−D_B − D_all`; the pair adds `[a on atom](−D_B − D_all) + [b on atom] D_B + [op] q D_atom`. The
# summed table `W = −Σ_C q_C R_{tuv}(P − C)` runs to `L + 1`; `D_all` reads it one step up (the
# derivative `∂R_{tuv}(P − C)/∂C_k = −R_{tuv+1_k}`), and the atom's own nucleus is added last so that
# `ws.R` still holds its `R` when the block is contracted.
function _nuclear_grad_kernel!(
        ws::OneElectronWorkspace{T}, sa, sb, α::T, β::T, p::T, Kab::T, AB, M1, M2, M3, mol::Molecule, atom::Int, op::Bool
    ) where {T}
    la, lb = sa.l, sb.l
    L = la + lb
    nL1 = _hermite_level(L + 2)
    P = (α * sa.center + β * sb.center) / p
    W = ws.W
    for k in 1:nL1
        W[k] = zero(T)
    end
    for (n, a) in enumerate(mol.atoms)
        (a.ghost || a.Z <= 0 || (op && n == atom)) && continue
        _add_center!(ws, L + 1, nL1, p, P, SVector{3, T}(a.position), T(a.Z))
    end
    for c in mol.point_charges
        _add_center!(ws, L + 1, nL1, p, P, SVector{3, T}(c.position), T(c.charge))
    end
    q = zero(T)
    if op
        a = mol.atoms[atom]
        q = T(a.Z)
        _add_center!(ws, L + 1, nL1, p, P, SVector{3, T}(a.position), q)
    end
    R = ws.R
    _fill_E!(ws, la, lb + 1, α, β, AB)
    Ex, Ey, Ez = _etab(ws, la, lb + 1, 1), _etab(ws, la, lb + 1, 2), _etab(ws, la, lb + 1, 3)
    pref = Kab * 2 * T(π) / p
    cA = sa.atom == atom
    fB = T((sb.atom == atom) - cA)
    b2 = 2β
    ca, cb = _comp_offset(la), _comp_offset(lb)
    for ib in 1:ncart(lb), ia in 1:ncart(la)
        ax, ay, az = ws.comp[ca + ia]
        bx, by, bz = ws.comp[cb + ib]
        tx, ty, tz = ax + bx, ay + by, az + bz
        bdx = bdy = bdz = zero(T)
        for t in 0:(tx + 1)
            d = _shift(Ex[ax + 1, bx + 2, t + 1], _below(Ex, ax, bx, t), bx, b2)
            for u in 0:ty, v in 0:tz
                bdx += d * Ey[ay + 1, by + 1, u + 1] * Ez[az + 1, bz + 1, v + 1] * W[hermite_index(t, u, v)]
            end
        end
        for u in 0:(ty + 1)
            d = _shift(Ey[ay + 1, by + 2, u + 1], _below(Ey, ay, by, u), by, b2)
            for t in 0:tx, v in 0:tz
                bdy += Ex[ax + 1, bx + 1, t + 1] * d * Ez[az + 1, bz + 1, v + 1] * W[hermite_index(t, u, v)]
            end
        end
        for v in 0:(tz + 1)
            d = _shift(Ez[az + 1, bz + 2, v + 1], _below(Ez, az, bz, v), bz, b2)
            for t in 0:tx, u in 0:ty
                bdz += Ex[ax + 1, bx + 1, t + 1] * Ey[ay + 1, by + 1, u + 1] * d * W[hermite_index(t, u, v)]
            end
        end
        allx = ally = allz = zero(T)
        atx = aty = atz = zero(T)
        for t in 0:tx, u in 0:ty, v in 0:tz
            e = Ex[ax + 1, bx + 1, t + 1] * Ey[ay + 1, by + 1, u + 1] * Ez[az + 1, bz + 1, v + 1]
            hx, hy, hz = hermite_index(t + 1, u, v), hermite_index(t, u + 1, v), hermite_index(t, u, v + 1)
            allx -= e * W[hx]
            ally -= e * W[hy]
            allz -= e * W[hz]
            if op
                atx += e * R[hx]
                aty += e * R[hy]
                atz += e * R[hz]
            end
        end
        x = fB * bdx + q * atx
        y = fB * bdy + q * aty
        z = fB * bdz + q * atz
        if cA
            x -= allx
            y -= ally
            z -= allz
        end
        _add3!(M1, M2, M3, sa.ao_offset + ia, sb.ao_offset + ib, pref * x, pref * y, pref * z)
    end
    return ws
end

"""
    nuclear_attraction_gradient!(dV::NTuple{3,AbstractMatrix{T}}, bs::BasisSet{T}, mol::Molecule,
                                 atom::Int, ws::OneElectronWorkspace{T};
                                 include_operator_derivative::Bool = true) -> dV

Overwrite `dV[k]` with `∂V/∂R_{atom,k}`, the derivative of the nuclear-attraction matrix of
[`nuclear_attraction!`](@ref) for atom `atom` of `mol` (its position in `mol.atoms`, the `atom` of
the shells on it), and return `dV`. The basis functions on the atom move; with
`include_operator_derivative`, so does its nucleus (a ghost or an atom with `Z ≤ 0` has none), and
without it every nucleus and point charge stays.

The ket term `⟨a|V|∂/∂B b⟩` uses the shift relation of [`overlap_gradient!`](@ref) (and the reason
given there for it), the operator term of a center `C` the Hermite relation
`∂R_{tuv}(P − C)/∂C_k = −R_{tuv+1_k}`, and the bra term is fixed by translational invariance:
`∂/∂A + ∂/∂B + Σ_C ∂/∂C = 0` over every nucleus and point charge of `mol`. Matrices, threading and
checks as for [`overlap_gradient!`](@ref); the atom must also be one of `mol`'s.
"""
function nuclear_attraction_gradient!(
        dV::NTuple{3, AbstractMatrix{T}}, bs::BasisSet{T}, mol::Molecule, atom::Int, ws::OneElectronWorkspace{T};
        include_operator_derivative::Bool = true,
    ) where {T <: AbstractFloat}
    _check_gradient(dV, "dV", bs, ws, atom)
    na = length(mol.atoms)
    atom <= na || throw(ArgumentError(@msg("integrals: atom $(atom) is not an atom of the molecule, which has $(na)")))
    op = _has_operator(mol, atom, include_operator_derivative)
    ws.nworkers > 1 && _acquire_one!(ws)
    try
        _one_gradient!(_nuclear_grad_kernel!, _NuclearPairOn(atom, op), dV[1], dV[2], dV[3], bs, ws, mol, atom, op)
    finally
        ws.nworkers > 1 && _release_one!(ws)
    end
    return dV
end

# Throws unless `G` has 3 columns and a row for every atom that a shell of `bs` (and `aux`) sits on.
function _check_G(G::AbstractMatrix, bs::BasisSet, aux::BasisSet = bs)
    top = 0
    for s in bs.shells
        top = max(top, s.atom)
    end
    for s in aux.shells
        top = max(top, s.atom)
    end
    m, n = size(G)
    (n == 3 && m >= top) ||
        throw(DimensionMismatch(@msg("integrals: G is $(m)×$(n), the basis sets have functions on atoms up to $(top)")))
    return nothing
end

@inline function _addG!(G::AbstractMatrix, atom::Int, d::SVector{3})
    o1, o2 = firstindex(G, 1) - 1, firstindex(G, 2) - 1
    G[o1 + atom, o2 + 1] += d[1]
    G[o1 + atom, o2 + 2] += d[2]
    G[o1 + atom, o2 + 3] += d[3]
    return nothing
end

# The fixed chunks of the quartet loop of `eri_gradient_contract!`, also the largest number of workers: chunk `v` takes the bra
# shell pairs `(a, b)` with `mod(pair_index(a, b) − 1, _GRAD_CHUNKS) + 1 == v`, so that every worker count sums the same
# partial gradients in the same order.
const _GRAD_CHUNKS = 24

# The chunk job of a threaded `eri_gradient_contract!`: the engine, the workers' scratch, the gradient accumulators of the fixed chunks,
# the density copies and their shell-pair maxima, the number of densities, the exchange and Coulomb scales and the number of workers.
struct _ERIGradJob{T, E}
    eng::E
    scratch::Vector{_DerivScratch{T}}
    acc::Vector{Matrix{T}}
    dens::Vector{Matrix{T}}
    pmax::Matrix{T}
    ndens::Int
    exx::T
    coulomb::T
    nworkers::Int
    _ERIGradJob{T, E}(eng, scratch, acc, dens, pmax, ndens, exx, coulomb, nworkers) where {T, E} =
        new{T, E}(eng, scratch, acc, dens, pmax, ndens, exx, coulomb, nworkers)
end

"""
    ERIGradientWorkspace{T<:AbstractFloat,E}
    ERIGradientWorkspace(eng::MDEngine{T}; nworkers::Int = 1) -> ERIGradientWorkspace{T}

Scratch of [`eri_gradient_contract!`](@ref) on the engine `eng`, which it keeps and which every
call must pass again: the shell-pair density maxima `pmax`, for each worker the quartet derivative blocks
(the contraction block of a shell quartet, the bra Hermite blocks and their derivatives, the ket
blocks of every ket primitive pair, and the ket sums), sized from the engine's largest `l` and its
largest shell pair, a gradient (`natom × 3`) for each of the 24 fixed chunks of the bra shell pairs and, with `nworkers > 1`,
copies of two densities (`nao × nao`).

Chunk `v` takes the bra pairs `(a, b)` with `mod(pair_index(a, b) − 1, 24) + 1 == v`, and the chunks are added in the order `1:24`;
worker `c` of `w` runs the chunks `v` with `mod(v − 1, w) + 1 == c`. So the result is `==` for every worker count from 1 to 24. The
workers keep `nworkers − 1` threads until `close(gws)` or until `gws` is garbage collected; one threaded workspace serves one call at a time.

Throws an `ArgumentError` unless `eng` was built with `deriv_order = 1`, whose Hermite tables run to `l + 1`, for `nworkers` outside
`1:24`, and for `nworkers` above the threads that are free.
"""
struct ERIGradientWorkspace{T <: AbstractFloat, E <: MDEngine{T}}
    eng::E
    nworkers::Int
    pmax::Matrix{T}
    scratch::Vector{_DerivScratch{T}}
    acc::Vector{Matrix{T}}
    dens::Vector{Matrix{T}}
    workers::Union{Nothing, ChunkWorkers{_ERIGradJob{T, E}}}
    ERIGradientWorkspace{T, E}(eng, nworkers, pmax, scratch, acc, dens, workers) where {T, E} =
        new{T, E}(eng, nworkers, pmax, scratch, acc, dens, workers)
end

# The derivative scratch of one worker on `eng`, sized from its largest `l` and its largest shell pair.
function _gradient_scratch(eng::MDEngine{T}) where {T}
    shells = eng.basis.shells
    lmax = _lmax(eng.basis)
    nket = 0
    for (i, j) in shell_pairs(eng.basis)
        li, lj = shells[i].l, shells[j].l
        np = length(shells[i].exponents) * length(shells[j].exponents)
        nket = max(nket, 4 * _hermite_level(li + lj + 2) * ncart(li) * ncart(lj) * np)
    end
    return _deriv_scratch(T, 4lmax + 1, lmax, 2lmax + 1, nket)
end

function ERIGradientWorkspace(eng::MDEngine{T}; nworkers::Int = 1) where {T <: AbstractFloat}
    eng.pairs.deriv_order == 1 ||
        throw(ArgumentError("integrals: ERI gradients need an MDEngine built with deriv_order = 1"))
    1 <= nworkers <= _GRAD_CHUNKS ||
        throw(ArgumentError(@msg("integrals: nworkers must be in 1:$(_GRAD_CHUNKS), got $(nworkers)")))
    nworkers > 1 && _check_nworkers(nworkers)
    scratch = [_gradient_scratch(eng) for _ in 1:nworkers]
    nsh, nao, natom = length(eng.basis.shells), eng.basis.nao, _top_atom(eng.basis)
    acc = [zeros(T, natom, 3) for _ in 1:_GRAD_CHUNKS]
    dens = [zeros(T, nao, nao) for _ in 1:(nworkers > 1 ? 2 : 0)]
    E = typeof(eng)
    workers = nworkers > 1 ? ChunkWorkers{_ERIGradJob{T, E}}(nworkers) : nothing
    return ERIGradientWorkspace{T, E}(eng, nworkers, zeros(T, nsh, nsh), scratch, acc, dens, workers)
end

"""
    close(gws::ERIGradientWorkspace) -> nothing

Stop the workers of a threaded `ERIGradientWorkspace` and free their threads; every later call on `gws` throws an
`ArgumentError`. Closing a closed or a serial workspace does nothing.
"""
function Base.close(gws::ERIGradientWorkspace)
    workers = gws.workers
    isnothing(workers) || close(workers)
    return nothing
end

# Writes four Hermite product blocks of the primitive pair `k` of the shell pair `(l1, l2)` of `pd`
# (tables to `l + 1`, the first shell in the row index) into `M` from offset `o`, each
# `ld × ncart(l1) ncart(l2)` column-major and `ld ncart(l1) ncart(l2)` entries after the previous
# one: the block `E^x_t E^y_u E^z_v` and, for each axis, the block with that axis's coefficient
# replaced by its shift-relation derivative on the first center, `2a E^{i+1,j}_t − i E^{i−1,j}_t`
# with `a2 = 2a`; every entry times `(−1)^{t+u+v}` when `sign`, zero in the other slots. `ld` must
# hold the slots with `t + u + v ≤ l1 + l2 + 1`.
function _dpair_block!(
        M::Vector{T}, o::Int, ld::Int, s::_DerivScratch{T}, pd::ShellPairData{T}, k::Int, l1::Int, l2::Int, a2::T, sign::Bool
    ) where {T}
    s1 = l1 + 2
    s2 = s1 * (l2 + 2)
    n = s2 * (l1 + l2 + 3)
    off = pd.E_offset[k] + 1
    E = pd.E
    n1, n2 = ncart(l1), ncart(l2)
    nb = ld * n1 * n2
    c1, c2 = _comp_offset(l1), _comp_offset(l2)
    comp = s.eri.comp
    for jb in 1:n2, ia in 1:n1
        col = o + (ia + (jb - 1) * n1 - 1) * ld
        for m in 0:3, h in 1:ld
            M[col + m * nb + h] = zero(T)
        end
        ax, ay, az = comp[c1 + ia]
        bx, by, bz = comp[c2 + jb]
        ix = off + ax + bx * s1
        iy = off + n + ay + by * s1
        iz = off + 2n + az + bz * s1
        tx, ty, tz = ax + bx, ay + by, az + bz
        for t in 0:(tx + 1)
            ex = E[ix + t * s2]
            dx = _shift(E[ix + 1 + t * s2], ax > 0 ? E[ix - 1 + t * s2] : zero(T), ax, a2)
            for u in 0:(ty + 1)
                ey = E[iy + u * s2]
                dy = _shift(E[iy + 1 + u * s2], ay > 0 ? E[iy - 1 + u * s2] : zero(T), ay, a2)
                for v in 0:(tz + 1)
                    lev = (t > tx) + (u > ty) + (v > tz)
                    lev > 1 && continue
                    ez = E[iz + v * s2]
                    dz = _shift(E[iz + 1 + v * s2], az > 0 ? E[iz - 1 + v * s2] : zero(T), az, a2)
                    h = col + hermite_index(t, u, v)
                    sg = (sign && isodd(t + u + v)) ? -one(T) : one(T)
                    lev == 0 && (M[h] = sg * (ex * ey * ez))
                    u <= ty && v <= tz && (M[h + nb] = sg * (dx * ey * ez))
                    t <= tx && v <= tz && (M[h + 2nb] = sg * (ex * dy * ez))
                    t <= tx && u <= ty && (M[h + 3nb] = sg * (ex * ey * dz))
                end
            end
        end
    end
    return M
end

# The products `H_m[h, c] = Σ_r B_m[h, r] g[r, c]` of the `nblk` bra blocks `B_m` (`ld × nr`, from
# `s.bra`) with `g = s.gam` (`nr × ncol`), into `s.H` (`ld × ncol` each).
function _bra_products!(s::_DerivScratch{T}, ld::Int, nr::Int, ncol::Int, nblk::Int) where {T}
    B, H, g = s.bra, s.H, s.gam
    nb = ld * nr
    nh = ld * ncol
    for i in 1:(nblk * nh)
        H[i] = zero(T)
    end
    for c in 1:ncol, r in 1:nr
        x = g[r + (c - 1) * nr]
        iszero(x) && continue
        for m in 0:(nblk - 1)
            bo = m * nb + (r - 1) * ld
            ho = m * nh + (c - 1) * ld
            for h in 1:ld
                H[ho + h] += B[bo + h] * x
            end
        end
    end
    return s
end

# `V[h, c] = Σ_{h′ ≤ nk} R[hsum[h, h′]] K[h′, c]` for `h ≤ ldb`, with the plain ket block `K` (`ldk`
# rows) from offset `ko` of `s.ket`.
function _ket_sum!(s::_DerivScratch{T}, ldb::Int, ko::Int, ldk::Int, nk::Int, ncol::Int) where {T}
    V, K, R, hsum = s.V, s.ket, s.eri.R, s.eri.hsum
    for i in 1:(ldb * ncol)
        V[i] = zero(T)
    end
    for c in 1:ncol
        vo = (c - 1) * ldb
        for h2 in 1:nk
            e = K[ko + (c - 1) * ldk + h2]
            iszero(e) && continue
            for h1 in 1:ldb
                V[vo + h1] += R[hsum[h1, h2]] * e
            end
        end
    end
    return s
end

# The bra-center and bra-translation sums of a primitive combination:
# `dA_k = Σ H_{1+k}[h, c] V[h, c]` over `h ≤ ldb` and `dP_k = Σ H_1[h, c] V[h + 1_k, c]` over the
# `nh` slots of the plain bra block.
function _bra_terms(s::_DerivScratch{T}, ldb::Int, nh::Int, ncol::Int) where {T}
    H, V, hs = s.H, s.V, s.hshift
    blk = ldb * ncol
    ax = ay = az = zero(T)
    px = py = pz = zero(T)
    for c in 1:ncol
        o = (c - 1) * ldb
        for h in 1:ldb
            v = V[o + h]
            ax += H[blk + o + h] * v
            ay += H[2blk + o + h] * v
            az += H[3blk + o + h] * v
        end
        for h in 1:nh
            x = H[o + h]
            px += x * V[o + hs[h, 1]]
            py += x * V[o + hs[h, 2]]
            pz += x * V[o + hs[h, 3]]
        end
    end
    return SVector{3, T}(ax, ay, az), SVector{3, T}(px, py, pz)
end

# The ket-center sum of a primitive combination: `U[h′, c] = Σ_{h ≤ nh} H_1[h, c] R[hsum[h, h′]]`
# for `h′ ≤ ldk`, then `dC_k = Σ K_{1+k}[h′, c] U[h′, c]` with the ket derivative blocks from offset
# `ko` of `s.ket`.
function _ket_terms(s::_DerivScratch{T}, ldb::Int, nh::Int, ko::Int, ldk::Int, ncol::Int) where {T}
    H, U, K, R, hsum = s.H, s.U, s.ket, s.eri.R, s.eri.hsum
    kb = ldk * ncol
    cx = cy = cz = zero(T)
    for c in 1:ncol
        uo = (c - 1) * ldk
        for h2 in 1:ldk
            U[uo + h2] = zero(T)
        end
        for h1 in 1:nh
            x = H[(c - 1) * ldb + h1]
            iszero(x) && continue
            for h2 in 1:ldk
                U[uo + h2] += x * R[hsum[h1, h2]]
            end
        end
        for h2 in 1:ldk
            u = U[uo + h2]
            cx += K[ko + kb + uo + h2] * u
            cy += K[ko + 2kb + uo + h2] * u
            cz += K[ko + 3kb + uo + h2] * u
        end
    end
    return SVector{3, T}(cx, cy, cz)
end

# The exponent of the first shell of the primitive pair `k` of the shell pair `(i, j)`, `i ≥ j`,
# whose primitive pairs start at `k0` (the primitive of `i` in the outer loop).
@inline _first_exponent(si, sj, k::Int, k0::Int) = si.exponents[(k - k0) ÷ length(sj.exponents) + 1]

# One four-index entry of the contraction of `eri_gradient_contract!` before its quartet weight:
# `4 P_μν P_λσ − x (P_μλ P_νσ + P_μσ P_νλ)` for one density (`x` the exchange fraction) and
# `4 P_μν P_λσ − 2x Σ_s (P^s_μλ P^s_νσ + P^s_μσ P^s_νλ)` with `P = P^1 + P^2` for two.
@inline function _gamma_entry(Ps::Tuple{Any}, x::T, j::T, μ::Int, ν::Int, λ::Int, σ::Int) where {T}
    P = Ps[1]
    c = T(_lower(P, μ, ν)) * T(_lower(P, λ, σ))
    e = T(_lower(P, μ, λ)) * T(_lower(P, ν, σ)) + T(_lower(P, μ, σ)) * T(_lower(P, ν, λ))
    return 4j * c - x * e
end

@inline function _gamma_entry(Ps::Tuple{Any, Any}, x::T, j::T, μ::Int, ν::Int, λ::Int, σ::Int) where {T}
    P1, P2 = Ps
    c = (T(_lower(P1, μ, ν)) + T(_lower(P2, μ, ν))) * (T(_lower(P1, λ, σ)) + T(_lower(P2, λ, σ)))
    e1 = T(_lower(P1, μ, λ)) * T(_lower(P1, ν, σ)) + T(_lower(P1, μ, σ)) * T(_lower(P1, ν, λ))
    e2 = T(_lower(P2, μ, λ)) * T(_lower(P2, ν, σ)) + T(_lower(P2, μ, σ)) * T(_lower(P2, ν, λ))
    return 4j * c - 2x * (e1 + e2)
end

# `_eri_quartet_gradient!(s, eng, Ps, exx, coulomb, a, b, c, d, wt) -> (dA, dP, dC)`: the derivatives of the
# unique shell quartet `(ab|cd)` (`a ≥ b`, `c ≥ d`) contracted with its weight `wt` and the densities:
# `dA` along the center of `a`, `dP` along a translation of the whole bra, `dC` along the center of
# `c`. The centers of `b` and `d` take `dP − dA` and `−dP − dC`.
function _eri_quartet_gradient!(
        s::_DerivScratch{T}, eng::MDEngine{T}, Ps::Tuple, exx::Real, coulomb::Real, a::Int, b::Int, c::Int, d::Int, wt::Real
    ) where {T}
    shells = eng.basis.shells
    pd = eng.pairs
    th = eng.thresholds
    sa, sb, sc, sd = shells[a], shells[b], shells[c], shells[d]
    la, lb, lc, ld = sa.l, sb.l, sc.l, sd.l
    na, nb, nc, nd = ncart(la), ncart(lb), ncart(lc), ncart(ld)
    nab, ncd = na * nb, nc * nd
    x, cj, w = T(exx), T(coulomb), T(wt)
    cs = pd.comp_scale
    oa, ob, oc, od = sa.ao_offset, sb.ao_offset, sc.ao_offset, sd.ao_offset
    g = s.gam
    for l in 1:nd, k in 1:nc, j in 1:nb, i in 1:na
        μ, ν, λ, σ = oa + i, ob + j, oc + k, od + l
        v = _gamma_entry(Ps, x, cj, μ, ν, λ, σ)
        g[i + (j - 1) * na + (k + (l - 1) * nc - 1) * nab] = w * v * ((cs[μ] * cs[ν]) * (cs[λ] * cs[σ]))
    end
    Lab, Lcd = la + lb, lc + ld
    L = Lab + Lcd
    nhab, nhcd = _hermite_level(Lab + 1), _hermite_level(Lcd + 1)
    ldb, ldk = _hermite_level(Lab + 2), _hermite_level(Lcd + 2)
    rab = pd.prim_range[pair_index(a, b)]
    rcd = pd.prim_range[pair_index(c, d)]
    kstep = 4 * ldk * ncd
    for kcd in rcd
        γ = _first_exponent(sc, sd, kcd, first(rcd))
        _dpair_block!(s.ket, (kcd - first(rcd)) * kstep, ldk, s, pd, kcd, lc, ld, 2γ, true)
    end
    c0 = 2 * T(π)^2 * sqrt(T(π))
    dA = dP = dC = zero(SVector{3, T})
    for kab in rab
        p = pd.zeta[kab]
        built = false
        for kcd in rcd
            pd.exparg[kab] + pd.exparg[kcd] > th.exponent_cut && continue
            q = pd.zeta[kcd]
            pref = c0 / (p * q * sqrt(p + q)) * pd.Kab[kab] * pd.Kab[kcd]
            abs(pref) < th.prefactor && continue
            if !built
                α = _first_exponent(sa, sb, kab, first(rab))
                _dpair_block!(s.bra, 0, ldb, s, pd, kab, la, lb, 2α, false)
                _bra_products!(s, ldb, nab, ncd, 4)
                built = true
            end
            hermite_R!(s.eri.R, s.eri.F, L + 1, p * q / (p + q), pd.P[kab] - pd.P[kcd], eng.boys)
            ko = (kcd - first(rcd)) * kstep
            _ket_sum!(s, ldb, ko, ldk, nhcd, ncd)
            ta, tp = _bra_terms(s, ldb, nhab, ncd)
            tc = _ket_terms(s, ldb, nhab, ko, ldk, ncd)
            dA += pref * ta
            dP += pref * tp
            dC += pref * tc
        end
    end
    return dA, dP, dC
end

"""
    eri_gradient_contract!(G::AbstractMatrix{T}, gws::ERIGradientWorkspace{T}, eng::MDEngine{T},
                           densities::NTuple{N,AbstractMatrix}; exx::Real, coulomb::Real = 1) -> G

Add to `G[atom, k]` (indexed through `G`'s axes, one row per atom, the `atom` of the shells, and
three columns) the derivative along axis `k` of the two-electron energy

    E₂ = coulomb · ½ Σ P_μν P_λσ (μν|λσ) − exx · ¼ Σ P_μλ P_νσ (μν|λσ)            (N = 1, P the total density)
    E₂ = coulomb · ½ Σ P_μν P_λσ (μν|λσ) − exx · ½ Σ_s P^s_μλ P^s_νσ (μν|λσ)       (N = 2, P = P¹ + P²)

and return `G`. `coulomb` scales the Coulomb term, so `coulomb = 0` gives the exchange gradient alone in one pass. Each density is read from its lower triangle, as [`jk!`](@ref) reads it, and
the shell quartets are visited, weighted and screened as `jk!` visits, weights and screens them
(the Schwarz screen and the density screen with the six shell-pair maxima, two densities summed);
the integral screen `thresholds.primitive` does not apply to derivatives. A quartet with its four
shells on one atom contributes nothing and is skipped.

Each quartet's derivative uses the shift relation of [`overlap_gradient!`](@ref) (and the reason
given there for it): on the first bra shell, `∂/∂A`; on the first ket shell, `∂/∂C`; and the bra
translation `∂/∂A + ∂/∂B` from `∂R_{tuv}/∂P_k = R_{tuv+1_k}`. The other two centers follow from
translational invariance. The densities are contracted with the quartet block before the Hermite
sums, so a primitive quartet costs about two of `jk!`'s ket sums.

Throws an `ArgumentError` if `gws` was built for another engine or there are other than one or two
densities, and a `DimensionMismatch` for a density that is not `nao × nao` or a `G` without three
columns and a row for each atom of the basis.
"""
function eri_gradient_contract!(
        G::AbstractMatrix{T}, gws::ERIGradientWorkspace{T}, eng::MDEngine{T}, densities::NTuple{N, AbstractMatrix}; exx::Real, coulomb::Real = 1
    ) where {T <: AbstractFloat, N}
    gws.eng === eng || throw(ArgumentError("integrals: the ERIGradientWorkspace belongs to another engine"))
    1 <= N <= 2 || throw(ArgumentError(@msg("integrals: eri_gradient_contract! takes one or two densities, got $(N)")))
    _check_sizes(densities, "density", eng.basis.nao, 1)
    _check_G(G, eng.basis)
    shells = eng.basis.shells
    pm = _density_max!(gws.pmax, shells, densities)
    x, cj, w = T(exx), T(coulomb), gws.nworkers
    if w == 1
        for v in 1:_GRAD_CHUNKS
            _gradient_quartets!(fill!(gws.acc[v], zero(T)), gws.scratch[1], eng, densities, pm, x, cj, v)
        end
    else
        _copy_lower!(gws.dens, densities, 1)
        job = _ERIGradJob{T, typeof(eng)}(eng, gws.scratch, gws.acc, gws.dens, pm, N, x, cj, w)
        run_chunks!(gws.workers::ChunkWorkers, job, 1, w)
    end
    for A in gws.acc
        _add_block!(G, A)
    end
    return G
end

# Worker `c` of `w` runs the fixed chunks `v` with `mod(v − 1, w) + 1 == c`, each into `acc[v]`.
function chunk!(job::_ERIGradJob{T}, phase::Int, c::Int) where {T}
    for v in c:job.nworkers:_GRAD_CHUNKS
        A = fill!(job.acc[v], zero(T))
        if job.ndens == 1
            _gradient_quartets!(A, job.scratch[c], job.eng, (job.dens[1],), job.pmax, job.exx, job.coulomb, v)
        else
            _gradient_quartets!(A, job.scratch[c], job.eng, (job.dens[1], job.dens[2]), job.pmax, job.exx, job.coulomb, v)
        end
    end
    return nothing
end

# The quartets of `eri_gradient_contract!` whose bra pair lies in chunk `chunk`, added into `G`.
function _gradient_quartets!(
        G::Matrix{T}, s::_DerivScratch{T}, eng::MDEngine{T}, densities::Tuple, pm::Matrix{T}, exx::T, coulomb::T, chunk::Int
    ) where {T}
    shells = eng.basis.shells
    Q = eng.pairs.Q
    th = eng.thresholds
    half = inv(T(2))
    for a in eachindex(shells), b in 1:a
        mod(pair_index(a, b) - 1, _GRAD_CHUNKS) + 1 == chunk || continue
        Qab = Q[a, b]
        for c in 1:a, d in 1:(c == a ? b : c)
            q = Qab * Q[c, d]
            q < th.schwarz && continue
            q * _pmax(_JKScreen(), pm, a, b, c, d) < th.density && continue
            at = shells[a].atom
            (shells[b].atom == at && shells[c].atom == at && shells[d].atom == at) && continue
            wt = one(T)
            a == b && (wt *= half)
            c == d && (wt *= half)
            (a == c && b == d) && (wt *= half)
            dA, dP, dC = _eri_quartet_gradient!(s, eng, densities, exx, coulomb, a, b, c, d, wt)
            _addG!(G, at, dA)
            _addG!(G, shells[b].atom, dP - dA)
            _addG!(G, shells[c].atom, dC)
            _addG!(G, shells[d].atom, -dP - dC)
        end
    end
    return G
end

# Throws unless `ctx` holds derivative scratch.
function _check_ri_deriv(ctx::RIContext)
    ctx.eng.pairs.deriv_order == 1 ||
        throw(ArgumentError("integrals: RI gradients need an RIContext built with deriv_order = 1"))
    return nothing
end

"""
    ri_three_center_gradient!(G::AbstractMatrix{T}, ctx::RIContext{T}, Γ::AbstractMatrix;
                              shells::UnitRange{Int} = 1:length(ctx.aux.shells)) -> G

Add to `G[atom, k]` (indexed through `G`'s axes) the derivative along axis `k` of
`Σ_{μ≥ν} Σ_A Γ[pair_index(μ, ν), A] (μν|A)`, with `Γ` packed as [`three_center!`](@ref) packs
`B` (`nao(nao + 1)/2 × naux`, read through its own axes), and return `G`. The basis functions of
both sets move with their atoms. With `shells` a range of auxiliary shells, only the triples of those
shells are added and `Γ` holds their columns alone (`np × (their number of functions)`, the column of
function `A` being `A` less the offset of the first shell), as [`three_center_block!`](@ref) packs them;
the sum of the blocks of a partition of the shells is the full gradient. The engine's exponent and prefactor cuts apply as in
`three_center!`; a triple with its three shells on one atom contributes nothing and is skipped.

The orbital-pair center uses the shift relation of [`overlap_gradient!`](@ref) (and the reason
given there for it) and the pair translation `∂R_{tuv}/∂P_k = R_{tuv+1_k}`; the auxiliary center
follows from translational invariance. Its scratch is the derivative scratch of a context built
with `deriv_order = 1`. The RI-K gradient terms that a caller forms with it are consistent only
with an RI-J + RI-K energy: an RI-K-only gradient (exact J) does not match that energy.

Throws an `ArgumentError` for a context built with `deriv_order = 0` and while another call runs
on `ctx`, and a `DimensionMismatch` for a `Γ` of another size or a `G` without three columns and a
row for each atom of either basis set.
"""
function ri_three_center_gradient!(
        G::AbstractMatrix{T}, ctx::RIContext{T}, Γ::AbstractMatrix; shells::UnitRange{Int} = 1:length(ctx.aux.shells)
    ) where {T <: AbstractFloat}
    _check_ri_deriv(ctx)
    eng, aux = ctx.eng, ctx.aux
    nao = eng.basis.nao
    np = nao * (nao + 1) ÷ 2
    c0, ncol = _check_aux_shells(aux, shells)
    m, n = size(Γ)
    (m == np && n == ncol) ||
        throw(DimensionMismatch(@msg("integrals: Γ is $(m)×$(n), the basis sets need $(np)×$(ncol)")))
    _check_G(G, eng.basis, aux)
    _acquire_ri!(ctx)
    try
        for c in shells, a in eachindex(eng.basis.shells), b in 1:a
            _ri3_triple!(G, ctx.dscratch, eng, aux, Γ, a, b, c, c0)
        end
    finally
        _release_ri!(ctx)
    end
    return G
end

# The chunk job of a threaded `ri_three_center_gradient!`: the engine, the auxiliary set, the workers' scratch, the gradient accumulators of
# the fixed chunks, the packed weight with the auxiliary shells and the function offset of its columns, and the number of workers.
struct _ThreeCenterGradJob{T, E}
    eng::E
    aux::BasisSet{T}
    scratch::Vector{_DerivScratch{T}}
    acc::Vector{Matrix{T}}
    weight::Matrix{T}
    shells::UnitRange{Int}
    c0::Int
    nworkers::Int
    _ThreeCenterGradJob{T, E}(eng, aux, scratch, acc, weight, shells, c0, nworkers) where {T, E} =
        new{T, E}(eng, aux, scratch, acc, weight, shells, c0, nworkers)
end

"""
    ThreeCenterGradientWorkspace{T<:AbstractFloat,E}
    ThreeCenterGradientWorkspace(ctx::RIContext{T}; nworkers::Int = 1) -> ThreeCenterGradientWorkspace{T}

Scratch of [`ri_three_center_gradient!`](@ref) on `nworkers` workers for the basis sets of `ctx`, which must be built with
`deriv_order = 1`: the derivative scratch of each worker and a gradient (`natom × 3`) for each of 24 fixed chunks. Chunk `v` takes the
orbital shell pairs `(a, b)` with `mod(pair_index(a, b) − 1, 24) + 1 == v` and every auxiliary shell, and the chunks are added in the order
`1:24`, so the result is `==` for every worker count. The workers keep `nworkers − 1` threads until `close(ws)` or until `ws` is garbage
collected; one workspace serves one call at a time.

Throws an `ArgumentError` for a `ctx` with `deriv_order = 0`, for `nworkers` outside `1:24`, and for `nworkers` above the threads
that are free.
"""
struct ThreeCenterGradientWorkspace{T <: AbstractFloat, E <: MDEngine{T}}
    eng::E
    aux::BasisSet{T}
    nworkers::Int
    scratch::Vector{_DerivScratch{T}}
    acc::Vector{Matrix{T}}
    workers::Union{Nothing, ChunkWorkers{_ThreeCenterGradJob{T, E}}}
    ThreeCenterGradientWorkspace{T, E}(eng, aux, nworkers, scratch, acc, workers) where {T, E} =
        new{T, E}(eng, aux, nworkers, scratch, acc, workers)
end

function ThreeCenterGradientWorkspace(ctx::RIContext{T, E}; nworkers::Int = 1) where {T <: AbstractFloat, E}
    _check_ri_deriv(ctx)
    1 <= nworkers <= _GRAD_CHUNKS ||
        throw(ArgumentError(@msg("integrals: nworkers must be in 1:$(_GRAD_CHUNKS), got $(nworkers)")))
    nworkers > 1 && _check_nworkers(nworkers)
    bs, aux = ctx.eng.basis, ctx.aux
    natom = max(_top_atom(bs), _top_atom(aux))
    scratch = [_ri_deriv_scratch(T, bs, aux, 1) for _ in 1:nworkers]
    acc = [zeros(T, natom, 3) for _ in 1:_GRAD_CHUNKS]
    workers = nworkers > 1 ? ChunkWorkers{_ThreeCenterGradJob{T, E}}(nworkers) : nothing
    return ThreeCenterGradientWorkspace{T, E}(ctx.eng, aux, nworkers, scratch, acc, workers)
end

"""
    close(ws::ThreeCenterGradientWorkspace) -> nothing

Stop the workers of a threaded `ThreeCenterGradientWorkspace` and free their threads; every later call on `ws` throws an
`ArgumentError`. Closing a closed or a serial workspace does nothing.
"""
function Base.close(ws::ThreeCenterGradientWorkspace)
    workers = ws.workers
    isnothing(workers) || close(workers)
    return nothing
end

"""
    ri_three_center_gradient!(G::AbstractMatrix{T}, ws::ThreeCenterGradientWorkspace{T}, Γ::Matrix{T};
                              shells::UnitRange{Int} = 1:length(ws.aux.shells)) -> G

The same sum on the workers of `ws`, for a `Γ` that holds the columns of `shells` in its leading columns; further columns are not read.
"""
function ri_three_center_gradient!(
        G::AbstractMatrix{T}, ws::ThreeCenterGradientWorkspace{T, E}, Γ::Matrix{T}; shells::UnitRange{Int} = 1:length(ws.aux.shells)
    ) where {T <: AbstractFloat, E}
    c0, ncol = _check_aux_shells(ws.aux, shells)
    np = ws.eng.basis.nao * (ws.eng.basis.nao + 1) ÷ 2
    (size(Γ, 1) == np && size(Γ, 2) >= ncol) ||
        throw(DimensionMismatch(@msg("integrals: Γ is $(size(Γ, 1))×$(size(Γ, 2)), the basis sets need $(np)×$(ncol)")))
    _check_G(G, ws.eng.basis, ws.aux)
    w = ws.nworkers
    job = _ThreeCenterGradJob{T, E}(ws.eng, ws.aux, ws.scratch, ws.acc, Γ, shells, c0, w)
    if w == 1
        chunk!(job, 1, 1)
    else
        run_chunks!(ws.workers::ChunkWorkers, job, 1, w)
    end
    for A in ws.acc
        _add_block!(G, A)
    end
    return G
end

# Worker `c` of `w` runs the fixed chunks `v` with `mod(v − 1, w) + 1 == c`, each into `acc[v]`, in one pass over the columns of the
# weight: a pass per chunk would read every column once for each chunk.
function chunk!(job::_ThreeCenterGradJob{T}, phase::Int, c::Int) where {T}
    s, w = job.scratch[c], job.nworkers
    for v in c:w:_GRAD_CHUNKS
        fill!(job.acc[v], zero(T))
    end
    for x in job.shells, a in eachindex(job.eng.basis.shells), b in 1:a
        v = mod(pair_index(a, b) - 1, _GRAD_CHUNKS) + 1
        mod(v - 1, w) + 1 == c || continue
        _ri3_triple!(job.acc[v], s, job.eng, job.aux, job.weight, a, b, x, job.c0)
    end
    return nothing
end

# The offset of the first function of the auxiliary shells `shells` and their number of functions; throws for shells outside `aux`.
function _check_aux_shells(aux::BasisSet, shells::UnitRange{Int})
    (isempty(shells) || (first(shells) >= 1 && last(shells) <= length(aux.shells))) ||
        throw(ArgumentError(@msg("integrals: shells $(first(shells)):$(last(shells)) are not auxiliary shells 1:$(length(aux.shells))")))
    return _block_columns(aux, shells)
end

# The terms of the shell pair `(a, b)`, `a ≥ b`, and the auxiliary shell `c` added into `G`.
function _ri3_triple!(
        G::AbstractMatrix, s::_DerivScratch{T}, eng::MDEngine{T}, aux::BasisSet{T}, Γ::AbstractMatrix, a::Int, b::Int, c::Int, c0::Int
    ) where {T}
    shells = eng.basis.shells
    sa, sb, sc = shells[a], shells[b], aux.shells[c]
    (sa.atom == sc.atom && sb.atom == sc.atom) && return nothing
    pd = eng.pairs
    th = eng.thresholds
    la, lb, lc = sa.l, sb.l, sc.l
    na, nb, nc = ncart(la), ncart(lb), ncart(lc)
    nab = na * nb
    cs, xs = pd.comp_scale, s.eri.cscale
    co = _comp_offset(lc)
    g = s.gam
    o1, o2 = firstindex(Γ, 1) - 1, firstindex(Γ, 2) - 1
    nonzero = false
    for k in 1:nc, j in 1:nb, i in 1:na
        μ, ν = sa.ao_offset + i, sb.ao_offset + j
        v = zero(T)
        if μ >= ν
            v = T(Γ[o1 + pair_index(μ, ν), o2 + sc.ao_offset - c0 + k]) * ((cs[μ] * cs[ν]) * xs[co + k])
        end
        nonzero |= !iszero(v)
        g[i + (j - 1) * na + (k - 1) * nab] = v
    end
    nonzero || return nothing
    Lab = la + lb
    nhab, ldb = _hermite_level(Lab + 1), _hermite_level(Lab + 2)
    nhc = _hermite_level(lc + 1)
    side = _ShellSide(sc)
    for kc in _prims(side)
        _side_block!(s.ket, (kc - 1) * nhc * nc, s.eri, side, kc, true)
    end
    rab = pd.prim_range[pair_index(a, b)]
    c0 = 2 * T(π)^2 * sqrt(T(π))
    dA = dP = zero(SVector{3, T})
    for kab in rab
        p = pd.zeta[kab]
        built = false
        for kc in _prims(side)
            pd.exparg[kab] > th.exponent_cut && continue
            q = _zeta(side, kc)
            pref = c0 / (p * q * sqrt(p + q)) * pd.Kab[kab] * _weight(side, kc)
            abs(pref) < th.prefactor && continue
            if !built
                α = _first_exponent(sa, sb, kab, first(rab))
                _dpair_block!(s.bra, 0, ldb, s, pd, kab, la, lb, 2α, false)
                _bra_products!(s, ldb, nab, nc, 4)
                built = true
            end
            hermite_R!(s.eri.R, s.eri.F, Lab + lc + 1, p * q / (p + q), pd.P[kab] - sc.center, eng.boys)
            _ket_sum!(s, ldb, (kc - 1) * nhc * nc, nhc, nhc, nc)
            ta, tp = _bra_terms(s, ldb, nhab, nc)
            dA += pref * ta
            dP += pref * tp
        end
    end
    _addG!(G, sa.atom, dA)
    _addG!(G, sb.atom, dP - dA)
    _addG!(G, sc.atom, -dP)
    return nothing
end

"""
    ri_two_center_gradient!(G::AbstractMatrix{T}, ctx::RIContext{T}, Γ2::AbstractMatrix) -> G

Add to `G[atom, k]` (indexed through `G`'s axes) the derivative along axis `k` of
`Σ_{A,B} Γ2[A, B] (A|B)` over the auxiliary basis set of `ctx` (`Γ2` is `naux × naux`, read
through its own axes), and return `G`. Each auxiliary function is centered on its shell, so the
derivative along the first center is the translation `∂R_{tuv}/∂P_k = R_{tuv+1_k}` and the second
center takes its negative; a pair of shells on one atom contributes nothing and is skipped. The
default [`IntegralThresholds`](@ref) cuts apply as in [`two_center`](@ref). Scratch, consistency
with the energy and errors as for [`ri_three_center_gradient!`](@ref).
"""
function ri_two_center_gradient!(G::AbstractMatrix{T}, ctx::RIContext{T}, Γ2::AbstractMatrix) where {T <: AbstractFloat}
    _check_ri_deriv(ctx)
    aux = ctx.aux
    m, n = size(Γ2)
    (m == aux.nao && n == aux.nao) ||
        throw(DimensionMismatch(@msg("integrals: Γ2 is $(m)×$(n), the auxiliary basis has $(aux.nao) functions")))
    _check_G(G, ctx.eng.basis, aux)
    _acquire_ri!(ctx)
    try
        th = IntegralThresholds{T}()
        for a in eachindex(aux.shells), b in 1:(a - 1)
            _ri2_pair!(G, ctx.dscratch, aux, Γ2, a, b, th, ctx.eng.boys)
        end
    finally
        _release_ri!(ctx)
    end
    return G
end

# The terms of the auxiliary shells `a > b` added into `G`.
function _ri2_pair!(
        G::AbstractMatrix, s::_DerivScratch{T}, aux::BasisSet{T}, Γ2::AbstractMatrix, a::Int, b::Int,
        th::IntegralThresholds{T}, boys::F
    ) where {T, F}
    sa, sb = aux.shells[a], aux.shells[b]
    sa.atom == sb.atom && return nothing
    la, lb = sa.l, sb.l
    na, nb = ncart(la), ncart(lb)
    xs = s.eri.cscale
    ca, cb = _comp_offset(la), _comp_offset(lb)
    g = s.gam
    o1, o2 = firstindex(Γ2, 1) - 1, firstindex(Γ2, 2) - 1
    for j in 1:nb, i in 1:na
        A, B = sa.ao_offset + i, sb.ao_offset + j
        v = T(Γ2[o1 + A, o2 + B]) + T(Γ2[o1 + B, o2 + A])
        g[i + (j - 1) * na] = v * (xs[ca + i] * xs[cb + j])
    end
    nha, lda = _hermite_level(la + 1), _hermite_level(la + 2)
    nhb = _hermite_level(lb + 1)
    bra, ket = _ShellSide(sa), _ShellSide(sb)
    for kb in _prims(ket)
        _side_block!(s.ket, (kb - 1) * nhb * nb, s.eri, ket, kb, true)
    end
    c0 = 2 * T(π)^2 * sqrt(T(π))
    dP = zero(SVector{3, T})
    for ka in _prims(bra)
        p = _zeta(bra, ka)
        # The plain block in `s.bra` with leading dimension `lda`; its slots above `la` stay zero.
        for i in 1:(lda * na)
            s.bra[i] = zero(T)
        end
        hermite_E!(s.eri.E1, la, 0, sa.exponents[ka], zero(T), zero(T), one(T))
        for i in 1:na
            _side_column!(s.bra, (i - 1) * lda, s.eri, la, i)
        end
        _bra_products!(s, lda, na, nb, 1)
        for kb in _prims(ket)
            q = _zeta(ket, kb)
            pref = c0 / (p * q * sqrt(p + q)) * _weight(bra, ka) * _weight(ket, kb)
            abs(pref) < th.prefactor && continue
            hermite_R!(s.eri.R, s.eri.F, la + lb + 1, p * q / (p + q), sa.center - sb.center, boys)
            _ket_sum!(s, lda, (kb - 1) * nhb * nb, nhb, nhb, nb)
            tp = _translation_term(s, lda, nha, nb)
            dP += pref * tp
        end
    end
    _addG!(G, sa.atom, dP)
    _addG!(G, sb.atom, -dP)
    return nothing
end

# Column `i` of the Hermite block (no sign) of a lone shell of angular momentum `l` at offset `o`,
# from the one-Gaussian table in `ws.E1`.
function _side_column!(M::Vector{T}, o::Int, ws::ERIWorkspace{T}, l::Int, i::Int) where {T}
    E1 = ws.E1
    ax, ay, az = ws.comp[_comp_offset(l) + i]
    for t in 0:ax, u in 0:ay, v in 0:az
        M[o + hermite_index(t, u, v)] = E1[ax + 1, 1, t + 1] * E1[ay + 1, 1, u + 1] * E1[az + 1, 1, v + 1]
    end
    return M
end

# `dP_k = Σ H_1[h, c] V[h + 1_k, c]` over the `nh` slots of the plain bra block.
function _translation_term(s::_DerivScratch{T}, ldb::Int, nh::Int, ncol::Int) where {T}
    H, V, hs = s.H, s.V, s.hshift
    px = py = pz = zero(T)
    for c in 1:ncol
        o = (c - 1) * ldb
        for h in 1:nh
            x = H[o + h]
            px += x * V[o + hs[h, 1]]
            py += x * V[o + hs[h, 2]]
            pz += x * V[o + hs[h, 3]]
        end
    end
    return SVector{3, T}(px, py, pz)
end
