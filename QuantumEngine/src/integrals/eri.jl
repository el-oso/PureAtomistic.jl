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
    IntegralThresholds{T<:Real}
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
struct IntegralThresholds{T <: Real}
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

# The message reports the value of `v` (of a Taylor threshold, its coefficient of order 0).
function _check_threshold(name::String, v::Real)
    (isfinite(v) && v >= 0) ||
        throw(ArgumentError(@msg("integrals: threshold $(name) must be finite and ≥ 0, got $(Float64(value(v)))")))
    return nothing
end

"""
    ERIWorkspace{T}
    ERIWorkspace(L::Int, T::Type{<:Real}) -> ERIWorkspace{T}

Scratch for [`eri_shell_quartet!`](@ref) on shells with `l ≤ L ÷ 4`: the Boys values (`L + 1`),
the packed Hermite Coulomb table (`hermite_R_length(L)`), the bra Hermite product block
`E[h, ij]` over the Hermite slots `h` with `t + u + v ≤ cld(L, 2)` and the component pairs `ij`,
the ket Hermite product blocks of a run of ket primitives (room for at least one block and at
least `_ECD_MIN_ENTRIES = 2^14` entries), the scaled Coulomb block `R[h + h′]`, the primitive accumulator, one row of
the contracted block, the contracted block, the `(t, u, v)` of each Hermite slot and Cartesian
component, the slot `hsum[h, h′]` of the sum of the triples of the slots `h` and `h′`, the Hermite
table `E1` of one Gaussian on its own center, and the scale `cscale` of each Cartesian component
`(lx, ly, lz)` of total `l`, `primitive_norm(1, lx, ly, lz) / primitive_norm(1, l, 0, 0)`. Throws
an `ArgumentError` for `L < 0`.
"""
struct ERIWorkspace{T}
    L::Int
    lmax::Int
    F::Vector{T}
    R::Vector{T}
    Eab::Vector{T}
    Ecd::Vector{T}
    Rm::Vector{T}
    acc::Vector{T}
    row::Vector{T}
    block::Matrix{T}
    htuv::Vector{NTuple{3, Int}}
    comp::Vector{NTuple{3, Int}}
    hsum::Matrix{Int32}
    E1::Array{T, 3}
    cscale::Vector{T}
    ERIWorkspace{T}(L, lmax, F, R, Eab, Ecd, Rm, acc, row, block, htuv, comp, hsum, E1, cscale) where {T} =
        new{T}(L, lmax, F, R, Eab, Ecd, Rm, acc, row, block, htuv, comp, hsum, E1, cscale)
end

function ERIWorkspace(L::Int, ::Type{T}) where {T <: Real}
    L >= 0 || throw(ArgumentError(@msg("integrals: ERI workspace order L = $(L) is negative")))
    return _eri_workspace(T, L, L ÷ 4, cld(L, 2))
end

# Minimum length of `ERIWorkspace.Ecd`. When the ket blocks of every ket primitive pair of a
# quartet fit, they are built once per quartet instead of once per bra primitive.
const _ECD_MIN_ENTRIES = 2^14

# Scratch of order `L` for shells with `l ≤ lmax` and Hermite slots with `t + u + v ≤ Lh`.
function _eri_workspace(::Type{T}, L::Int, lmax::Int, Lh::Int) where {T <: Real}
    nh = _hermite_level(Lh + 1)
    nc = ncart(lmax)^2
    htuv = Vector{NTuple{3, Int}}(undef, nh)
    for n in 0:Lh, t in 0:n, u in 0:(n - t)
        htuv[hermite_index(t, u, n - t - u)] = (t, u, n - t - u)
    end
    hsum = Matrix{Int32}(undef, nh, nh)
    for h2 in 1:nh, h1 in 1:nh
        (t, u, v), (τ, υ, φ) = htuv[h1], htuv[h2]
        hsum[h1, h2] = hermite_index(t + τ, u + υ, v + φ)
    end
    comp = NTuple{3, Int}[]
    cscale = T[]
    for l in 0:lmax, c in 1:ncart(l)
        lx, ly, lz = cartesian_component(l, c)
        push!(comp, (lx, ly, lz))
        push!(cscale, primitive_norm(one(T), lx, ly, lz) / primitive_norm(one(T), l, 0, 0))
    end
    return ERIWorkspace{T}(
        L, lmax, zeros(T, L + 1), zeros(T, hermite_R_length(L)), zeros(T, nh * nc), zeros(T, max(nh * nc, _ECD_MIN_ENTRIES)),
        zeros(T, nh * nh), zeros(T, nh * nc), zeros(T, nc), zeros(T, nc, nc), htuv, comp, hsum,
        zeros(T, lmax + 1, 1, lmax + 1), cscale
    )
end

# Scratch of the derivative contractions (`derivatives.jl`): an ERI workspace for the Boys values,
# the Hermite Coulomb table and the slot tables `hsum`, `htuv` and `comp`; the scaled contraction
# block `gam`; the four bra Hermite blocks `bra` (the plain block and its derivatives on the first
# center along x, y, z) and their products `H` with `gam`; the Hermite blocks of every primitive of
# one ket side `ket`; the ket sum `V`; the ket-derivative sum `U`; and `hshift[h, k]`, the slot of
# `(t, u, v) + 1_k` for the slot `h` of `(t, u, v)`, zero above the workspace's slot level.
struct _DerivScratch{T}
    eri::ERIWorkspace{T}
    gam::Vector{T}
    bra::Vector{T}
    H::Vector{T}
    ket::Vector{T}
    V::Vector{T}
    U::Vector{T}
    hshift::Matrix{Int}
    _DerivScratch{T}(eri, gam, bra, H, ket, V, U, hshift) where {T} = new{T}(eri, gam, bra, H, ket, V, U, hshift)
end

# Derivative scratch with an ERI workspace of order `L` for shells with `l ≤ lmax` and Hermite slots
# with `t + u + v ≤ Lh`, and `nket` entries of ket blocks.
function _deriv_scratch(::Type{T}, L::Int, lmax::Int, Lh::Int, nket::Int) where {T <: AbstractFloat}
    eri = _eri_workspace(T, L, lmax, Lh)
    nh = _hermite_level(Lh + 1)
    nc = ncart(lmax)^2
    hshift = zeros(Int, nh, 3)
    for h in 1:nh
        t, u, v = eri.htuv[h]
        t + u + v < Lh || continue
        hshift[h, 1] = hermite_index(t + 1, u, v)
        hshift[h, 2] = hermite_index(t, u + 1, v)
        hshift[h, 3] = hermite_index(t, u, v + 1)
    end
    return _DerivScratch{T}(
        eri, zeros(T, nc * nc), zeros(T, 4 * nh * nc), zeros(T, 4 * nh * nc), zeros(T, nket), zeros(T, nh * nc),
        zeros(T, nh * nc), hshift,
    )
end

"""
    MDEngine{T<:Real,F} <: AbstractIntegralEngine{T}
    MDEngine(bs::BasisSet{T}; thresholds = IntegralThresholds{T}(), boys = boys!,
             deriv_order::Int = 0) -> MDEngine{T,typeof(boys)}

The McMurchie–Davidson two-electron integral engine of the basis set `basis`: its shell-pair data
`pairs` ([`ShellPairData`](@ref) with `deriv_order`), whose Schwarz matrix `pairs.Q` it fills, the
screening `thresholds` (an [`IntegralThresholds`](@ref) of any element type, converted to `T`),
one [`ERIWorkspace`](@ref) in `workspaces` for `L = 4 lmax + deriv_order`, and the Boys
function `boys`, called as `boys(F, m, t)`, as `boys!` is.

Throws an `ArgumentError` for a shell with `l > 5` (checked first).
"""
struct MDEngine{T <: Real, F} <: AbstractIntegralEngine{T}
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
    ) where {T <: Real, F}
    pairs = ShellPairData(bs; deriv_order)
    lmax = 0
    for s in bs.shells
        lmax = max(lmax, s.l)
    end
    ws = ERIWorkspace(_engine_L(lmax, deriv_order), T)
    t = thresholds
    th = IntegralThresholds{T}(t.schwarz, t.density, t.primitive, t.prefactor, t.exponent_cut)
    eng = MDEngine{T, F}(pairs, th, [ws], boys, bs)
    bufs = Matrix{Array{T, 4}}(undef, lmax + 1, lmax + 1)
    for la in 0:lmax, lb in 0:lmax
        bufs[la + 1, lb + 1] = zeros(T, ncart(la), ncart(lb), ncart(la), ncart(lb))
    end
    # The bounds come from the integrals without the prefactor and exponent cuts: a cut integral is
    # smaller than the exact one, and a bound taken from it would drop quartets the exact bound keeps.
    # A quartet's exponent argument is the sum of two pair arguments, never above twice the largest.
    nocut = 2 * maximum(pairs.exparg; init = zero(T))
    uncut = IntegralThresholds{T}(th.schwarz, th.density, th.primitive, zero(T), nocut)
    _schwarz!(MDEngine{T, F}(pairs, uncut, [ws], boys, bs), bufs)
    return eng
end

# The largest total angular momentum `L` of an engine's ERI workspaces: four shells of `lmax` and
# `deriv_order` derivatives.
_engine_L(lmax::Int, deriv_order::Int) = 4lmax + deriv_order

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
engine's basis set: `eng.pairs.Q` itself, not a copy. The integrals are evaluated without the `prefactor` and
`exponent_cut` cuts, so each bound holds for the exact integrals.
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

The element type `T` may be any `Real` the arithmetic of the kernel and the engine's Boys function
accept: an engine built from a basis set whose shell centers are `PureTaylor.Taylor` numbers (with
`boys!`, which has a method for them) gives the integrals as Taylor series in the coordinates the
centers carry.
"""
function eri_shell_quartet!(
        buf::AbstractArray{T, 4}, ws::ERIWorkspace{T}, eng::MDEngine{T}, a::Int, b::Int, c::Int, d::Int
    ) where {T <: Real}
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
_side_block!(M::Vector, o::Int, ws::ERIWorkspace, s::_PairSide, k::Int, sign::Bool) =
    _hermite_block!(M, o, ws, s.pd, k, s.l1, s.l2, s.swap, sign)

# Writes the Hermite product block of primitive `k` of a lone shell into `M` from offset `o`, as
# `_hermite_block!` does for a pair: the three axes share the one-Gaussian table `E^{i,0}_t`
# (exponent α, β = 0, `XAB = 0`, `E00 = 1`).
function _side_block!(M::Vector{T}, o::Int, ws::ERIWorkspace{T}, s::_ShellSide{T}, k::Int, sign::Bool) where {T}
    l = s.shell.l
    E1 = ws.E1
    hermite_E!(E1, l, 0, s.shell.exponents[k], zero(T), zero(T), one(T))
    nh = _hermite_level(l + 1)
    co = _comp_offset(l)
    for ia in 1:ncart(l)
        col = o + (ia - 1) * nh
        for h in 1:nh
            M[col + h] = zero(T)
        end
        ax, ay, az = ws.comp[co + ia]
        for t in 0:ax
            ex = E1[ax + 1, 1, t + 1]
            for u in 0:ay
                exy = ex * E1[ay + 1, 1, u + 1]
                for v in 0:az
                    w = exy * E1[az + 1, 1, v + 1]
                    M[col + hermite_index(t, u, v)] = (sign && isodd(t + u + v)) ? -w : w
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
#
# The ket blocks do not depend on the bra primitive: when `ws.Ecd` holds the blocks of every ket
# primitive they are built once and read by every bra primitive, otherwise each bra primitive
# builds them one run of ket primitives at a time. Each bra primitive's ket sum runs over every ket
# primitive before its `E_abᵀ T` contraction. The blocks `E_ab`
# (`nhab × nab`), `E_cd` (`nhcd × ncd` each), `pref R_{h+h′}` (`nhab × nhcd`) and `T`
# (`nhab × ncd`) are stored column-major with these leading dimensions.
#
# `_md_block_s!` (all four shells s) and `_md_block_sp!` (shell pairs with `l ≤ 1`) compute the same
# block, `==` to `_md_block_general!`'s for finite entries. The general loop skips Hermite
# coefficients that are exactly zero; `_md_block_sp!` adds them, which can change only the sign of
# a zero, or the result when another term is Inf or NaN. The generated s/p kernels are for plain
# floats: on Taylor numbers their merged code compiles for minutes. Other types take the general
# loop, the one `eri_hessian_contract!` runs.
function _md_block!(ws::ERIWorkspace{T}, bra, ket, th::IntegralThresholds{T}, boys::F) where {T, F}
    iszero(_ltotal(bra) + _ltotal(ket)) && return _md_block_s!(ws, bra, ket, th, boys)
    T <: AbstractFloat && _sp_sides(bra, ket) && return _md_block_sp!(ws, bra, ket, th, boys)
    return _md_block_general!(ws, bra, ket, th, boys)
end

function _md_block_general!(ws::ERIWorkspace{T}, bra, ket, th::IntegralThresholds{T}, boys::F) where {T, F}
    Lab, Lcd = _ltotal(bra), _ltotal(ket)
    L = Lab + Lcd
    nab, ncd = _ncomp(bra), _ncomp(ket)
    block = ws.block
    for kl in 1:ncd, ij in 1:nab
        block[ij, kl] = zero(T)
    end
    nhab, nhcd = _hermite_level(Lab + 1), _hermite_level(Lcd + 1)
    Eab, Ecd, Rm, acc, row, R, hsum = ws.Eab, ws.Ecd, ws.Rm, ws.acc, ws.row, ws.R, ws.hsum
    c0 = 2 * T(π)^2 * sqrt(T(π))
    kets = _prims(ket)
    bsz = nhcd * ncd
    run = length(Ecd) ÷ bsz
    once = length(kets) <= run
    if once
        for kcd in kets
            _side_block!(Ecd, (kcd - first(kets)) * bsz, ws, ket, kcd, true)
        end
    end
    for kab in _prims(bra)
        p = _zeta(bra, kab)
        used = false
        for k1 in first(kets):run:last(kets)
            k2 = min(k1 + run - 1, last(kets))
            if !once
                for kcd in k1:k2
                    _side_block!(Ecd, (kcd - k1) * bsz, ws, ket, kcd, true)
                end
            end
            for kcd in k1:k2
                _exparg(bra, kab) + _exparg(ket, kcd) > th.exponent_cut && continue
                q = _zeta(ket, kcd)
                pref = c0 / (p * q * sqrt(p + q)) * _weight(bra, kab) * _weight(ket, kcd)
                abs(pref) < th.prefactor && continue
                if !used
                    for i in 1:(nhab * ncd)
                        acc[i] = zero(T)
                    end
                    used = true
                end
                hermite_R!(R, ws.F, L, p * q / (p + q), _center(bra, kab) - _center(ket, kcd), boys)
                for h2 in 1:nhcd
                    ro = (h2 - 1) * nhab
                    for h1 in 1:nhab
                        Rm[ro + h1] = pref * R[hsum[h1, h2]]
                    end
                end
                # T[h, kl] += Σ_{h′} Rm[h, h′] Ecd[h′, kl]; most Ecd entries are exact zeros.
                eo = (kcd - k1) * bsz
                for kl in 1:ncd
                    ao = (kl - 1) * nhab
                    for h2 in 1:nhcd
                        e = Ecd[eo + (kl - 1) * nhcd + h2]
                        iszero(e) && continue
                        ro = (h2 - 1) * nhab
                        for h1 in 1:nhab
                            acc[ao + h1] += Rm[ro + h1] * e
                        end
                    end
                end
            end
        end
        used || continue
        _side_block!(Eab, 0, ws, bra, kab, false)
        # row[kl] = Σ_h E_ab[h, ij] T[h, kl], h ascending, with the kl independent of each other.
        for ij in 1:nab
            for kl in 1:ncd
                row[kl] = zero(T)
            end
            eo = (ij - 1) * nhab
            for h in 1:nhab
                e = Eab[eo + h]
                iszero(e) && continue
                for kl in 1:ncd
                    row[kl] += e * acc[(kl - 1) * nhab + h]
                end
            end
            for kl in 1:ncd
                block[ij, kl] += row[kl]
            end
        end
    end
    return block
end

# `_md_block!` for `L_ab = L_cd = 0`, where every Hermite block is the single entry 1 and `R^0` is
# `F_0`.
function _md_block_s!(ws::ERIWorkspace{T}, bra, ket, th::IntegralThresholds{T}, boys::F) where {T, F}
    c0 = 2 * T(π)^2 * sqrt(T(π))
    Fm = ws.F
    total = zero(T)
    for kab in _prims(bra)
        p = _zeta(bra, kab)
        s = zero(T)
        for kcd in _prims(ket)
            _exparg(bra, kab) + _exparg(ket, kcd) > th.exponent_cut && continue
            q = _zeta(ket, kcd)
            pref = c0 / (p * q * sqrt(p + q)) * _weight(bra, kab) * _weight(ket, kcd)
            abs(pref) < th.prefactor && continue
            PQ = _center(bra, kab) - _center(ket, kcd)
            boys(Fm, 0, p * q / (p + q) * sum(abs2, PQ))
            s += pref * Fm[1]
        end
        total += s
    end
    ws.block[1, 1] = total
    return ws.block
end

# Writes the Hermite product block of the primitive pair `k` of the shells with angular momenta
# `(la, lb)` into `M` from offset `o`, with leading dimension `nh`, the number of slots with
# `t + u + v ≤ la + lb`: `M[o + hermite_index(t, u, v) + (ia + (jb − 1) ncart(la) − 1) nh] =
# E^x_t E^y_u E^z_v`, times `(−1)^{t+u+v}` when `sign`, and zero for the other slots. The pair's
# tables are stored with the first shell of the shell pair `(max, min)` as the row index, so `swap`
# (the bra shell has the smaller index) reads them transposed.
function _hermite_block!(
        M::Vector{T}, o::Int, ws::ERIWorkspace{T}, pd::ShellPairData{T}, k::Int, la::Int, lb::Int, swap::Bool, sign::Bool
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
        col = o + (ia + (jb - 1) * na - 1) * nh
        for h in 1:nh
            M[col + h] = zero(T)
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
                    M[col + hermite_index(t, u, v)] = (sign && isodd(t + u + v)) ? -w : w
                end
            end
        end
    end
    return M
end

# `_md_block!` for two shell pairs whose shells all have `l ≤ 1`, at least one with `l = 1`: the
# same products and sums, in the same order, as the general loop apart from additions of exact
# zeros, with the angular momenta fixed at compile time. Each combination dispatches to a method of
# `_md_block_sp!` generated for it.
function _md_block_sp!(ws::ERIWorkspace{T}, bra::_PairSide{T}, ket::_PairSide{T}, th::IntegralThresholds{T}, boys::F) where {T, F}
    k = bra.l1 + 2bra.l2 + 4ket.l1 + 8ket.l2
    k == 1 && return _md_block_sp!(ws, bra, ket, th, boys, Val(1), Val(0), Val(0), Val(0))
    k == 2 && return _md_block_sp!(ws, bra, ket, th, boys, Val(0), Val(1), Val(0), Val(0))
    k == 3 && return _md_block_sp!(ws, bra, ket, th, boys, Val(1), Val(1), Val(0), Val(0))
    k == 4 && return _md_block_sp!(ws, bra, ket, th, boys, Val(0), Val(0), Val(1), Val(0))
    k == 5 && return _md_block_sp!(ws, bra, ket, th, boys, Val(1), Val(0), Val(1), Val(0))
    k == 6 && return _md_block_sp!(ws, bra, ket, th, boys, Val(0), Val(1), Val(1), Val(0))
    k == 7 && return _md_block_sp!(ws, bra, ket, th, boys, Val(1), Val(1), Val(1), Val(0))
    k == 8 && return _md_block_sp!(ws, bra, ket, th, boys, Val(0), Val(0), Val(0), Val(1))
    k == 9 && return _md_block_sp!(ws, bra, ket, th, boys, Val(1), Val(0), Val(0), Val(1))
    k == 10 && return _md_block_sp!(ws, bra, ket, th, boys, Val(0), Val(1), Val(0), Val(1))
    k == 11 && return _md_block_sp!(ws, bra, ket, th, boys, Val(1), Val(1), Val(0), Val(1))
    k == 12 && return _md_block_sp!(ws, bra, ket, th, boys, Val(0), Val(0), Val(1), Val(1))
    k == 13 && return _md_block_sp!(ws, bra, ket, th, boys, Val(1), Val(0), Val(1), Val(1))
    k == 14 && return _md_block_sp!(ws, bra, ket, th, boys, Val(0), Val(1), Val(1), Val(1))
    return _md_block_sp!(ws, bra, ket, th, boys, Val(1), Val(1), Val(1), Val(1))
end

# The Hermite slots of each column `ia + (jb − 1) ncart(l1)` of a pair block `(l1, l2)` that are not
# identically zero, `t ≤ ax + bx`, `u ≤ ay + by`, `v ≤ az + bz`, in ascending order.
function _block_pattern(l1::Int, l2::Int)
    cols = Vector{Int}[]
    for jb in 1:ncart(l2), ia in 1:ncart(l1)
        ax, ay, az = cartesian_component(l1, ia)
        bx, by, bz = cartesian_component(l2, jb)
        hs = Int[]
        for t in 0:(ax + bx), u in 0:(ay + by), v in 0:(az + bz)
            push!(hs, hermite_index(t, u, v))
        end
        push!(cols, sort!(hs))
    end
    return cols
end

@generated function _md_block_sp!(
        ws::ERIWorkspace{T}, bra::_PairSide{T}, ket::_PairSide{T}, th::IntegralThresholds{T}, boys::F,
        ::Val{la}, ::Val{lb}, ::Val{lc}, ::Val{ld}
    ) where {T, F, la, lb, lc, ld}
    Lab, Lcd = la + lb, lc + ld
    L = Lab + Lcd
    nhab, nhcd = _hermite_level(Lab + 1), _hermite_level(Lcd + 1)
    nab, ncd = ncart(la) * ncart(lb), ncart(lc) * ncart(ld)
    htuv = NTuple{3, Int}[]
    for n in 0:max(Lab, Lcd), t in 0:n, u in 0:(n - t)
        push!(htuv, (t, u, n - t - u))
    end
    sort!(htuv; by = x -> hermite_index(x...))
    hsum(h1, h2) = hermite_index(htuv[h1] .+ htuv[h2]...)
    acc(h, kl) = Symbol("acc_", h, "_", kl)
    pr(k) = Symbol("pr_", k)
    needed = sort!(unique!([hsum(h1, h2) for h1 in 1:nhab for h2 in 1:nhcd]))
    prstmts = Any[:($(pr(k)) = pref * R0[$k]) for k in needed]
    inits = Any[:($(acc(h, kl)) = zero($T)) for kl in 1:ncd for h in 1:nhab]
    ketstmts = Any[]
    for (kl, hs) in enumerate(_block_pattern(lc, ld)), h2 in hs
        push!(ketstmts, :(e = Ecd[eo + $((kl - 1) * nhcd + h2)]))
        for h1 in 1:nhab
            push!(ketstmts, :($(acc(h1, kl)) += $(pr(hsum(h1, h2))) * e))
        end
    end
    brastmts = Any[]
    for (ij, hs) in enumerate(_block_pattern(la, lb)), kl in 1:ncd
        terms = Any[:(s = zero($T))]
        for h in hs
            push!(terms, :(s += Eab[$((ij - 1) * nhab + h)] * $(acc(h, kl))))
        end
        push!(brastmts, Expr(:block, terms..., :(block[$ij, $kl] += s)))
    end
    return quote
        c0 = 2 * $T(π)^2 * sqrt($T(π))
        Eab, Ecd, Fv, block = ws.Eab, ws.Ecd, ws.F, ws.block
        for kl in 1:$ncd, ij in 1:$nab
            block[ij, kl] = zero($T)
        end
        kets = _prims(ket)
        bsz = $(nhcd * ncd)
        run = length(Ecd) ÷ bsz
        once = length(kets) <= run
        if once
            for kcd in kets
                _sp_block!(Ecd, (kcd - first(kets)) * bsz, ket.pd, kcd, ket.swap, Val($lc), Val($ld), Val(true))
            end
        end
        for kab in _prims(bra)
            p = _zeta(bra, kab)
            used = false
            $(inits...)
            for k1 in first(kets):run:last(kets)
                k2 = min(k1 + run - 1, last(kets))
                if !once
                    for kcd in k1:k2
                        _sp_block!(Ecd, (kcd - k1) * bsz, ket.pd, kcd, ket.swap, Val($lc), Val($ld), Val(true))
                    end
                end
                for kcd in k1:k2
                    _exparg(bra, kab) + _exparg(ket, kcd) > th.exponent_cut && continue
                    q = _zeta(ket, kcd)
                    pref = c0 / (p * q * sqrt(p + q)) * _weight(bra, kab) * _weight(ket, kcd)
                    abs(pref) < th.prefactor && continue
                    used = true
                    α = p * q / (p + q)
                    PQ = _center(bra, kab) - _center(ket, kcd)
                    X, Y, Z = PQ
                    boys(Fv, $L, α * sum(abs2, PQ))
                    R0 = _hermite_R0(Fv, Val($L), α, X, Y, Z)
                    $(prstmts...)
                    eo = (kcd - k1) * bsz
                    $(ketstmts...)
                end
            end
            used || continue
            _sp_block!(Eab, 0, bra.pd, kab, bra.swap, Val($la), Val($lb), Val(false))
            $(brastmts...)
        end
        return block
    end
end

# Whether `_md_block_sp!` serves the two sides: two shell pairs whose shells all have `l ≤ 1`.
_sp_sides(bra, ket) = bra isa _PairSide && ket isa _PairSide && max(bra.l1, bra.l2, ket.l1, ket.l2) <= 1

# `_hermite_block!` for shells with `l1, l2 ≤ 1`, writing only the slots of `_block_pattern(l1, l2)`,
# with the same products in the same order; the other slots of `M` are not touched.
@generated function _sp_block!(
        M::Vector{T}, o::Int, pd::ShellPairData{T}, k::Int, swap::Bool, ::Val{l1}, ::Val{l2}, ::Val{sign}
    ) where {T, l1, l2, sign}
    nh = _hermite_level(l1 + l2 + 1)
    stmts = Any[]
    col = 0
    for jb in 1:ncart(l2), ia in 1:ncart(l1)
        col += 1
        ax, ay, az = cartesian_component(l1, ia)
        bx, by, bz = cartesian_component(l2, jb)
        push!(stmts, :(ix = off + (swap ? $bx + $ax * s1 : $ax + $bx * s1)))
        push!(stmts, :(iy = off + n + (swap ? $by + $ay * s1 : $ay + $by * s1)))
        push!(stmts, :(iz = off + 2n + (swap ? $bz + $az * s1 : $az + $bz * s1)))
        for t in 0:(ax + bx), u in 0:(ay + by), v in 0:(az + bz)
            w = :((E[ix + $t * s2] * E[iy + $u * s2]) * E[iz + $v * s2])
            dst = (col - 1) * nh + hermite_index(t, u, v)
            push!(stmts, :(M[o + $dst] = $(sign && isodd(t + u + v) ? :(-$w) : w)))
        end
    end
    return quote
        d = pd.deriv_order
        s1 = (swap ? $l2 : $l1) + d + 1
        s2 = s1 * ((swap ? $l1 : $l2) + d + 1)
        n = s2 * ($(l1 + l2) + 2d + 1)
        off = pd.E_offset[k] + 1
        E = pd.E
        $(stmts...)
        return M
    end
end
