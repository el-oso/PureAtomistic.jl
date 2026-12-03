# McMurchie–Davidson electron-repulsion integrals after McMurchie & Davidson, J. Comput. Phys. 26,
# 218 (1978), and Helgaker, Jørgensen & Olsen (2000), §9.9.

"""
    AbstractIntegralEngine{T}

The supertype of the two-electron integral engines of element type `T`. Its contract requires
`jk!`, `eri_shell_quartet!` and `schwarz_bounds`, with matrices, buffers and workspaces of
element type `T`; the workspace arguments, `ERIWorkspace{T}` and `JKWorkspace{T}`, are
McMurchie–Davidson scratch.
"""
abstract type AbstractIntegralEngine{T} end

"""
    IntegralThresholds{T<:AbstractFloat}
    IntegralThresholds(; kw...) -> IntegralThresholds{Float64}
    IntegralThresholds{T}(; schwarz = 1e-12, density = 1e-12, primitive = 1e-15,
                          prefactor = 1e-18, exponent_cut = 45) -> IntegralThresholds{T}

The screening thresholds of the two-electron integrals, each converted to `T`:

- `schwarz`: a shell quartet with Schwarz product `Q_ab Q_cd` below it is negligible;
- `density`: the same for `Q_ab Q_cd` times the largest density element it meets;
- `primitive`: an integral of magnitude below it is negligible;
- `prefactor`: [`eri_shell_quartet!`](@ref) skips a primitive quartet whose prefactor
  `2π^{5/2}/(pq√(p+q)) Kab Kcd` is below it in magnitude;
- `exponent_cut`: [`eri_shell_quartet!`](@ref) skips a primitive quartet whose Gaussian-product
  exponents `exparg_ab + exparg_cd` exceed it.

Throws an `ArgumentError` for a threshold that is negative or not finite.
"""
struct IntegralThresholds{T <: AbstractFloat}
    schwarz::T
    density::T
    primitive::T
    prefactor::T
    exponent_cut::T
    function IntegralThresholds{T}(schwarz, density, primitive, prefactor, exponent_cut) where {T}
        th = new{T}(schwarz, density, primitive, prefactor, exponent_cut)
        _check_threshold("schwarz", th.schwarz)
        _check_threshold("density", th.density)
        _check_threshold("primitive", th.primitive)
        _check_threshold("prefactor", th.prefactor)
        _check_threshold("exponent_cut", th.exponent_cut)
        return th
    end
end

IntegralThresholds{T}(;
    schwarz = 1.0e-12, density = 1.0e-12, primitive = 1.0e-15, prefactor = 1.0e-18, exponent_cut = 45,
) where {T} = IntegralThresholds{T}(schwarz, density, primitive, prefactor, exponent_cut)

IntegralThresholds(; kw...) = IntegralThresholds{Float64}(; kw...)

function _check_threshold(name::String, v::AbstractFloat)
    (isfinite(v) && v >= 0) ||
        throw(ArgumentError(@msg("integrals: threshold $(name) must be finite and ≥ 0, got $(Float64(v))")))
    return nothing
end

"""
    ERIWorkspace{T}
    ERIWorkspace(L::Int, T::Type{<:AbstractFloat}) -> ERIWorkspace{T}

Scratch for [`eri_shell_quartet!`](@ref) on shells with `l ≤ L ÷ 4`: the Boys values (`L + 1`),
the packed Hermite Coulomb table (`hermite_R_length(L)`), the bra and ket Hermite product blocks
`E[h, ij]` over the Hermite slots `h` with `t + u + v ≤ cld(L, 2)` and the component pairs `ij`,
the scaled Coulomb block `R[h + h′]`, the primitive accumulator, the contracted block, the
`(t, u, v)` of each Hermite slot and Cartesian component, the Hermite table `E1` of one Gaussian on
its own center, and the scale `cscale` of each Cartesian component `(lx, ly, lz)` of total `l`,
`primitive_norm(1, lx, ly, lz) / primitive_norm(1, l, 0, 0)`. Throws an `ArgumentError` for
`L < 0`.
"""
struct ERIWorkspace{T}
    L::Int
    lmax::Int
    F::Vector{T}
    R::Vector{T}
    Eab::Matrix{T}
    Ecd::Matrix{T}
    Rm::Matrix{T}
    acc::Matrix{T}
    block::Matrix{T}
    htuv::Vector{NTuple{3, Int}}
    comp::Vector{NTuple{3, Int}}
    E1::Array{T, 3}
    cscale::Vector{T}
    ERIWorkspace{T}(L, lmax, F, R, Eab, Ecd, Rm, acc, block, htuv, comp, E1, cscale) where {T} =
        new{T}(L, lmax, F, R, Eab, Ecd, Rm, acc, block, htuv, comp, E1, cscale)
end

function ERIWorkspace(L::Int, ::Type{T}) where {T <: AbstractFloat}
    L >= 0 || throw(ArgumentError(@msg("integrals: ERI workspace order L = $(L) is negative")))
    return _eri_workspace(T, L, L ÷ 4, cld(L, 2))
end

# Scratch of order `L` for shells with `l ≤ lmax` and Hermite slots with `t + u + v ≤ Lh`.
function _eri_workspace(::Type{T}, L::Int, lmax::Int, Lh::Int) where {T <: AbstractFloat}
    nh = _hermite_level(Lh + 1)
    nc = ncart(lmax)^2
    htuv = Vector{NTuple{3, Int}}(undef, nh)
    for n in 0:Lh, t in 0:n, u in 0:(n - t)
        htuv[hermite_index(t, u, n - t - u)] = (t, u, n - t - u)
    end
    comp = NTuple{3, Int}[]
    cscale = T[]
    for l in 0:lmax, c in 1:ncart(l)
        lx, ly, lz = cartesian_component(l, c)
        push!(comp, (lx, ly, lz))
        push!(cscale, primitive_norm(one(T), lx, ly, lz) / primitive_norm(one(T), l, 0, 0))
    end
    return ERIWorkspace{T}(
        L, lmax, zeros(T, L + 1), zeros(T, hermite_R_length(L)), zeros(T, nh, nc), zeros(T, nh, nc),
        zeros(T, nh, nh), zeros(T, nh, nc), zeros(T, nc, nc), htuv, comp, zeros(T, lmax + 1, 1, lmax + 1), cscale
    )
end

"""
    MDEngine{T<:AbstractFloat,F} <: AbstractIntegralEngine{T}
    MDEngine(bs::BasisSet{T}; thresholds = IntegralThresholds{T}(), boys = boys!,
             deriv_order::Int = 0) -> MDEngine{T,typeof(boys)}

The McMurchie–Davidson two-electron integral engine of the basis set `basis`: its shell-pair data
`pairs` ([`ShellPairData`](@ref) with `deriv_order`), whose Schwarz matrix `pairs.Q` it fills, the
screening `thresholds` (an [`IntegralThresholds`](@ref) of any element type, converted to `T`),
one [`ERIWorkspace`](@ref) in `workspaces` for `L = 4 lmax + deriv_order`, and the Boys
function `boys`, called as `boys(F, m, t)`, as `boys!` is.

Throws an `ArgumentError` for a shell with `l > 5` (checked first).
"""
struct MDEngine{T <: AbstractFloat, F} <: AbstractIntegralEngine{T}
    pairs::ShellPairData{T}
    thresholds::IntegralThresholds{T}
    workspaces::Vector{ERIWorkspace{T}}
    boys::F
    basis::BasisSet{T}
    MDEngine{T, F}(pairs, thresholds, workspaces, boys, basis) where {T, F} =
        new{T, F}(pairs, thresholds, workspaces, boys, basis)
end

function MDEngine(
        bs::BasisSet{T}; thresholds::IntegralThresholds = IntegralThresholds{T}(), boys::F = boys!,
        deriv_order::Int = 0,
    ) where {T <: AbstractFloat, F}
    pairs = ShellPairData(bs; deriv_order)
    lmax = 0
    for s in bs.shells
        lmax = max(lmax, s.l)
    end
    ws = ERIWorkspace(4lmax + deriv_order, T)
    t = thresholds
    th = IntegralThresholds{T}(t.schwarz, t.density, t.primitive, t.prefactor, t.exponent_cut)
    eng = MDEngine{T, F}(pairs, th, [ws], boys, bs)
    bufs = Matrix{Array{T, 4}}(undef, lmax + 1, lmax + 1)
    for la in 0:lmax, lb in 0:lmax
        bufs[la + 1, lb + 1] = zeros(T, ncart(la), ncart(lb), ncart(la), ncart(lb))
    end
    _schwarz!(eng, bufs)
    return eng
end

# Q[a, b] = Q[b, a] = sqrt(max_{μ∈a, ν∈b} |(μν|μν)|), with `bufs[la + 1, lb + 1]` the block of
# the shell pair.
function _schwarz!(eng::MDEngine{T}, bufs::Matrix{Array{T, 4}}) where {T}
    shells = eng.basis.shells
    ws = eng.workspaces[1]
    Q = eng.pairs.Q
    for (a, b) in shell_pairs(eng.basis)
        la, lb = shells[a].l, shells[b].l
        buf = eri_shell_quartet!(bufs[la + 1, lb + 1], ws, eng, a, b, a, b)
        m = zero(T)
        for j in 1:ncart(lb), i in 1:ncart(la)
            m = max(m, abs(buf[i, j, i, j]))
        end
        Q[a, b] = Q[b, a] = sqrt(m)
    end
    return eng
end

"""
    schwarz_bounds(eng::MDEngine) -> Matrix{T}

The Schwarz bounds `Q[a, b] = Q[b, a] = sqrt(max_{μ∈a, ν∈b} |(μν|μν)|)` of the shell pairs of the
engine's basis set: `eng.pairs.Q` itself, not a copy.
"""
schwarz_bounds(eng::MDEngine) = eng.pairs.Q

"""
    eri_shell_quartet!(buf::AbstractArray{T,4}, ws::ERIWorkspace{T}, eng::MDEngine{T},
                       a::Int, b::Int, c::Int, d::Int) -> buf

Write the electron-repulsion integrals `buf[i, j, k, l] = (ab|cd)` of the Cartesian components
`i, j, k, l` (in `cartesian_component` order) of the shells `a, b, c, d` of `eng`, in any shell
order, and return `buf`.

For each bra primitive pair, the Hermite product block `E_ab[h, ij] = E^x_t E^y_u E^z_v` is formed
from the pair's stored tables; for each ket primitive pair, `E_cd` the same with the sign
`(−1)^{τ+υ+φ}`, and `R^0` ([`hermite_R!`](@ref) with `eng.boys`) at `α = pq/(p+q)`, `PQ` and
`L = la+lb+lc+ld`. The ket sum `T[h, kl] = Σ pref · Σ_{h′} R_{h+h′} E_cd[h′, kl]` with
`pref = 2π^{5/2}/(pq√(p+q)) · Kab Kcd` is contracted as `E_abᵀ T` into the block, and each element
is multiplied by the scales of its four components at the end. A primitive quartet is skipped when
`exparg_ab + exparg_cd > thresholds.exponent_cut` or `|pref| < thresholds.prefactor`; a quartet
whose primitive quartets are all skipped is exactly zero.

`buf` must be one-based (`Base.require_one_based_indexing`) and of size
`(ncart(la), ncart(lb), ncart(lc), ncart(ld))`, else a `DimensionMismatch`; a shell above the
workspace's `l ≤ L ÷ 4` throws an `ArgumentError`.
"""
function eri_shell_quartet!(
        buf::AbstractArray{T, 4}, ws::ERIWorkspace{T}, eng::MDEngine{T}, a::Int, b::Int, c::Int, d::Int
    ) where {T <: AbstractFloat}
    Base.require_one_based_indexing(buf)
    shells = eng.basis.shells
    sa, sb, sc, sd = shells[a], shells[b], shells[c], shells[d]
    la, lb, lc, ld = sa.l, sb.l, sc.l, sd.l
    na, nb, nc, nd = ncart(la), ncart(lb), ncart(lc), ncart(ld)
    n1, n2, n3, n4 = size(buf)
    (n1 == na && n2 == nb && n3 == nc && n4 == nd) || throw(
        DimensionMismatch(
            @msg("integrals: ERI block is $(n1)×$(n2)×$(n3)×$(n4), the quartet needs $(na)×$(nb)×$(nc)×$(nd)")
        )
    )
    lq = max(la, lb, lc, ld)
    lq <= ws.lmax || throw(
        ArgumentError(@msg("integrals: the ERI workspace holds l ≤ $(ws.lmax), the quartet has a shell with l = $(lq)"))
    )
    pd = eng.pairs
    rab = pd.prim_range[pair_index(max(a, b), min(a, b))]
    rcd = pd.prim_range[pair_index(max(c, d), min(c, d))]
    _md_block!(ws, _PairSide(pd, rab, la, lb, a < b), _PairSide(pd, rcd, lc, ld, c < d), eng.thresholds, eng.boys)
    block = ws.block
    cs = pd.comp_scale
    oa, ob, oc, od = sa.ao_offset, sb.ao_offset, sc.ao_offset, sd.ao_offset
    for l in 1:nd, k in 1:nc, j in 1:nb, i in 1:na
        buf[i, j, k, l] = block[i + (j - 1) * na, k + (l - 1) * nc] * ((cs[oa + i] * cs[ob + j]) * (cs[oc + k] * cs[od + l]))
    end
    return buf
end

# One side (bra or ket) of a McMurchie–Davidson integral. `_PairSide`: the primitive pairs `r` of a
# shell pair of `pd` whose shells have angular momenta `(l1, l2)` in bra order, stored transposed
# when `swap`. `_ShellSide`: one shell times the unit s function, the auxiliary functions of density
# fitting, centered on the shell with `Kab` the contraction coefficient times
# `primitive_norm(α, l, 0, 0)`.
struct _PairSide{T}
    pd::ShellPairData{T}
    r::UnitRange{Int}
    l1::Int
    l2::Int
    swap::Bool
end

struct _ShellSide{T}
    shell::Shell{T}
end

_prims(s::_PairSide) = s.r
_prims(s::_ShellSide) = eachindex(s.shell.exponents)
_zeta(s::_PairSide, k::Int) = s.pd.zeta[k]
_zeta(s::_ShellSide, k::Int) = s.shell.exponents[k]
_exparg(s::_PairSide, k::Int) = s.pd.exparg[k]
_exparg(s::_ShellSide{T}, k::Int) where {T} = zero(T)
_weight(s::_PairSide, k::Int) = s.pd.Kab[k]
_weight(s::_ShellSide, k::Int) = s.shell.coefficients[k] * primitive_norm(s.shell.exponents[k], s.shell.l, 0, 0)
_center(s::_PairSide, k::Int) = s.pd.P[k]
_center(s::_ShellSide, k::Int) = s.shell.center
_ltotal(s::_PairSide) = s.l1 + s.l2
_ltotal(s::_ShellSide) = s.shell.l
_ncomp(s::_PairSide) = ncart(s.l1) * ncart(s.l2)
_ncomp(s::_ShellSide) = ncart(s.shell.l)
_side_block!(M::Matrix, ws::ERIWorkspace, s::_PairSide, k::Int, sign::Bool) =
    _hermite_block!(M, ws, s.pd, k, s.l1, s.l2, s.swap, sign)

# Writes the Hermite product block of primitive `k` of a lone shell into `M`, as `_hermite_block!`
# does for a pair: the three axes share the one-Gaussian table `E^{i,0}_t` (exponent α, β = 0,
# `XAB = 0`, `E00 = 1`).
function _side_block!(M::Matrix{T}, ws::ERIWorkspace{T}, s::_ShellSide{T}, k::Int, sign::Bool) where {T}
    l = s.shell.l
    E1 = ws.E1
    hermite_E!(E1, l, 0, s.shell.exponents[k], zero(T), zero(T), one(T))
    nh = _hermite_level(l + 1)
    co = _comp_offset(l)
    for ia in 1:ncart(l)
        for h in 1:nh
            M[h, ia] = zero(T)
        end
        ax, ay, az = ws.comp[co + ia]
        for t in 0:ax
            ex = E1[ax + 1, 1, t + 1]
            for u in 0:ay
                exy = ex * E1[ay + 1, 1, u + 1]
                for v in 0:az
                    w = exy * E1[az + 1, 1, v + 1]
                    M[hermite_index(t, u, v), ia] = (sign && isodd(t + u + v)) ? -w : w
                end
            end
        end
    end
    return M
end

# The contracted block `ws.block[ij, kl]` of the bra and ket sides, before the component scales:
# for each bra primitive, `E_ab`; for each ket primitive, `E_cd` with the sign `(−1)^{τ+υ+φ}` and
# `R^0` at `α = pq/(p+q)` and `L = L_ab + L_cd`; the ket sum
# `T[h, kl] = Σ pref · Σ_{h′} R_{h+h′} E_cd[h′, kl]`, `pref = 2π^{5/2}/(pq√(p+q)) · K_ab K_cd`, is
# contracted as `E_abᵀ T`. A primitive combination is skipped when its `exparg` sum exceeds
# `th.exponent_cut` or `|pref| < th.prefactor`.
function _md_block!(ws::ERIWorkspace{T}, bra, ket, th::IntegralThresholds{T}, boys::F) where {T, F}
    Lab, Lcd = _ltotal(bra), _ltotal(ket)
    L = Lab + Lcd
    nhab, nhcd = _hermite_level(Lab + 1), _hermite_level(Lcd + 1)
    nab, ncd = _ncomp(bra), _ncomp(ket)
    Eab, Ecd, Rm, acc, block, R, htuv = ws.Eab, ws.Ecd, ws.Rm, ws.acc, ws.block, ws.R, ws.htuv
    for kl in 1:ncd, ij in 1:nab
        block[ij, kl] = zero(T)
    end
    c0 = 2 * T(π)^2 * sqrt(T(π))
    for kab in _prims(bra)
        p = _zeta(bra, kab)
        used = false
        for kcd in _prims(ket)
            _exparg(bra, kab) + _exparg(ket, kcd) > th.exponent_cut && continue
            q = _zeta(ket, kcd)
            pref = c0 / (p * q * sqrt(p + q)) * _weight(bra, kab) * _weight(ket, kcd)
            abs(pref) < th.prefactor && continue
            if !used
                _side_block!(Eab, ws, bra, kab, false)
                for kl in 1:ncd, h in 1:nhab
                    acc[h, kl] = zero(T)
                end
                used = true
            end
            _side_block!(Ecd, ws, ket, kcd, true)
            hermite_R!(R, ws.F, L, p * q / (p + q), _center(bra, kab) - _center(ket, kcd), boys)
            for h2 in 1:nhcd
                τ, υ, φ = htuv[h2]
                for h1 in 1:nhab
                    t, u, v = htuv[h1]
                    Rm[h1, h2] = pref * R[hermite_index(t + τ, u + υ, v + φ)]
                end
            end
            # acc[h, kl] += Σ_{h′} Rm[h, h′] Ecd[h′, kl]; most Ecd entries are exact zeros.
            for kl in 1:ncd, h2 in 1:nhcd
                e = Ecd[h2, kl]
                iszero(e) && continue
                for h1 in 1:nhab
                    acc[h1, kl] += Rm[h1, h2] * e
                end
            end
        end
        used || continue
        for kl in 1:ncd, ij in 1:nab
            s = zero(T)
            for h in 1:nhab
                s += Eab[h, ij] * acc[h, kl]
            end
            block[ij, kl] += s
        end
    end
    return block
end

# Writes the Hermite product block of the primitive pair `k` of the shells with angular momenta
# `(la, lb)` into `M`: `M[hermite_index(t, u, v), ia + (jb − 1) ncart(la)] = E^x_t E^y_u E^z_v`, times
# `(−1)^{t+u+v}` when `sign`, and zero for the other slots with `t + u + v ≤ la + lb`. The pair's
# tables are stored with the first shell of the shell pair `(max, min)` as the row index, so `swap`
# (the bra shell has the smaller index) reads them transposed.
function _hermite_block!(
        M::Matrix{T}, ws::ERIWorkspace{T}, pd::ShellPairData{T}, k::Int, la::Int, lb::Int, swap::Bool, sign::Bool
    ) where {T}
    d = pd.deriv_order
    l1, l2 = swap ? (lb, la) : (la, lb)
    s1 = l1 + d + 1
    s2 = s1 * (l2 + d + 1)
    n = s2 * (l1 + l2 + 2d + 1)
    off = pd.E_offset[k] + 1
    E = pd.E
    nh = _hermite_level(la + lb + 1)
    na, nb = ncart(la), ncart(lb)
    ca, cb = _comp_offset(la), _comp_offset(lb)
    for jb in 1:nb, ia in 1:na
        col = ia + (jb - 1) * na
        for h in 1:nh
            M[h, col] = zero(T)
        end
        ax, ay, az = ws.comp[ca + ia]
        bx, by, bz = ws.comp[cb + jb]
        ix = off + (swap ? bx + ax * s1 : ax + bx * s1)
        iy = off + n + (swap ? by + ay * s1 : ay + by * s1)
        iz = off + 2n + (swap ? bz + az * s1 : az + bz * s1)
        for t in 0:(ax + bx)
            ex = E[ix + t * s2]
            for u in 0:(ay + by)
                exy = ex * E[iy + u * s2]
                for v in 0:(az + bz)
                    w = exy * E[iz + v * s2]
                    M[hermite_index(t, u, v), col] = (sign && isodd(t + u + v)) ? -w : w
                end
            end
        end
    end
    return M
end
