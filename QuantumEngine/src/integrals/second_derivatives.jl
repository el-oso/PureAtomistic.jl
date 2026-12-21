# Second-derivative integrals: the generic one-electron kernels of `one_electron.jl` evaluated on
# second-order Taylor numbers (PureTaylor) in the coordinates that move, and the Boys function on
# Taylor arguments, which the Hermite Coulomb tables of those kernels and of `eri_shell_quartet!`
# call.

# The order-k powers h, h², …, h^K of a Taylor number.
_powers(h, ::Val{0}) = ()
_powers(h, ::Val{1}) = (h,)
_powers(h, ::Val{K}) where {K} = (p = _powers(h, Val(K - 1)); (p..., last(p) * h))

# F_m(x + h) = Σ_{k=0}^{K} (−h)^k / k! · F_{m+k}(x) from the window `win = (F_m(x), …, F_{m+K}(x))`
# and the powers `hp` of h, as a Taylor number of type `S` with coefficients of type `T`; the series
# ends at k = K because h^{K+1} vanishes at order K.
@inline function _boys_series(win::NTuple{K1, Float64}, hp::Tuple, ::Type{S}, ::Type{T}) where {K1, S, T}
    K = length(hp)
    s = zero(S) + T(win[1])
    # The chain rule dF_m/dt = −F_{m+1}.
    K >= 1 && (s += hp[1] * T(-win[2]))
    for k in 2:K
        f = win[k + 1] / factorial(k)
        s += hp[k] * T(iseven(k) ? f : -f)
    end
    return s
end

"""
    boys!(F::AbstractVector{Taylor{N,K,M,T,L}}, nmax::Int, t::Taylor{N,K,M,T,L}) where {T<:Union{Float32,Float64}} -> F

The Boys function on a Taylor number `t` of order `K`: `F[begin + m]` is the Taylor series of
`F_m(t)` for `m = 0:nmax`. With `x` the value of `t` and `h = t − x`, `F_m(x + h) =
Σ_{k=0}^{K} (−h)^k/k! · F_{m+k}(x)`, from `dF_m/dt = −F_{m+1}`; the scalars `F_m(x)` for
`m = 0:nmax + K` follow the scalar method's algorithm in Float64, from order `nmax + K`.

Throws as the scalar method does, with the value of `t` as its argument, and an `ArgumentError`
when `nmax + K` is above `BOYS_M_MAX`.
"""
function boys!(F::AbstractVector{Taylor{N, K, M, T, L}}, nmax::Int, t::Taylor{N, K, M, T, L}) where {N, K, M, T <: Union{Float32, Float64}, L}
    x = value(t)
    _check_boys(nmax, x)
    top = nmax + K
    top <= BOYS_M_MAX || throw(
        ArgumentError(@msg("integrals: Boys order $(nmax) on Taylor numbers of order $(K) needs order $(top), above BOYS_M_MAX = $(BOYS_M_MAX)"))
    )
    length(F) >= nmax + 1 || throw(
        DimensionMismatch(@msg("integrals: Boys scratch has length $(length(F)), order $(nmax) needs $(nmax + 1)"))
    )
    hp = _powers(t - x, Val(K))
    xf = Float64(x)
    e = exp(-xf)
    if xf < BOYS_T_LARGE
        # Downward from F_top; the window holds (F_m, …, F_{m+K}).
        f = _boys_taylor(top, xf)
        win = (f, ntuple(_ -> 0.0, Val(K))...)
        for m in top:-1:0
            if m < top
                f = (2xf * f + e) / (2m + 1)
                win = (f, Base.front(win)...)
            end
            m <= nmax && (F[begin + m] = _boys_series(win, hp, Taylor{N, K, M, T, L}, T))
        end
    else
        # Upward from F_0; the window holds (F_{m−K}, …, F_m).
        f = _boys_large_f0(xf)
        win = (ntuple(_ -> 0.0, Val(K))..., f)
        K == 0 && (F[begin] = _boys_series(win, hp, Taylor{N, K, M, T, L}, T))
        for m in 1:top
            f = ((2m - 1) * f - e) / (2xf)
            win = (Base.tail(win)..., f)
            m >= K && (F[begin + m - K] = _boys_series(win, hp, Taylor{N, K, M, T, L}, T))
        end
    end
    return F
end

# Second-order Taylor numbers in the three coordinates of one atom and in the six of two atoms.
const _Taylor3{T} = Taylor{3, 2, 7, T, 10}
const _Taylor6{T} = Taylor{6, 2, 63, T, 28}

"""
    HessianWorkspace{T<:AbstractFloat}
    HessianWorkspace(bs::BasisSet{T}) -> HessianWorkspace{T}

Scratch for [`overlap_hessian!`](@ref), [`kinetic_hessian!`](@ref) and
[`nuclear_attraction_hessian!`](@ref) on a basis set whose shells have `l ≤ lmax`, the largest `l`
of `bs`: two serial [`OneElectronWorkspace`](@ref)s whose element types are second-order
`PureTaylor.Taylor` numbers in 3 variables (one atom's coordinates) and in 6 (two atoms'), and the
scale `primitive_norm(1, lx, ly, lz) / primitive_norm(1, l, 0, 0)` of each Cartesian component.
Throws an `ArgumentError` for a shell with `l > 5`.
"""
struct HessianWorkspace{T <: AbstractFloat}
    lmax::Int
    ws3::OneElectronWorkspace{_Taylor3{T}, typeof(boys!)}
    ws6::OneElectronWorkspace{_Taylor6{T}, typeof(boys!)}
    scale::Vector{T}
    HessianWorkspace{T}(lmax, ws3, ws6, scale) where {T} = new{T}(lmax, ws3, ws6, scale)
end

function HessianWorkspace(bs::BasisSet{T}) where {T <: AbstractFloat}
    lmax = _check_lmax(bs)
    W3 = OneElectronWorkspace{_Taylor3{T}, typeof(boys!)}
    W6 = OneElectronWorkspace{_Taylor6{T}, typeof(boys!)}
    ws3 = _one_scratch(W3, lmax, boys!, 1, 0, W3[], Matrix{_Taylor3{T}}[], nothing)
    ws6 = _one_scratch(W6, lmax, boys!, 1, 0, W6[], Matrix{_Taylor6{T}}[], nothing)
    scale = T[]
    for l in 0:lmax, c in 1:ncart(l)
        lx, ly, lz = cartesian_component(l, c)
        push!(scale, primitive_norm(one(T), lx, ly, lz) / primitive_norm(one(T), l, 0, 0))
    end
    return HessianWorkspace{T}(lmax, ws3, ws6, scale)
end

# The point `x` with Taylor coordinates: variables `o + 1`, `o + 2`, `o + 3` when `o ≥ 0` (the
# first-order coefficient of variable `i` is entry `1 + i` of a full-mask Taylor number), constants
# when `o < 0`.
@inline function _seed(::Type{S}, x::SVector{3}, o::Int) where {N, M, T, L, S <: Taylor{N, 2, M, T, L}}
    o < 0 && return SVector{3, S}(S(x[1]), S(x[2]), S(x[3]))
    c(k) = S(ntuple(j -> j == 1 ? T(x[k]) : (j == 1 + o + k ? one(T) : zero(T)), Val(L)))
    return SVector{3, S}(c(1), c(2), c(3))
end

# ∂²v/∂u_k∂u_l from a Taylor number `v`: in 3 variables, those of one atom (both derivatives on it);
# in 6, the first atom's k (variables 1:3) and the second atom's l (variables 4:6).
@inline _second(v::Taylor{3}, k::Int, l::Int) =
    (k == l ? 2 : 1) * coefficient(v, ntuple(j -> (j == k) + (j == l), Val(3)))
@inline _second(v::Taylor{6}, k::Int, l::Int) = coefficient(v, ntuple(j -> Int(j == k) + Int(j == 3 + l), Val(6)))

# Runs `kernel!(ws, sa, sb, α, β, p, Kab, AB, args...)` for each primitive pair of the shells `sa`
# and `sb`, centered at the Taylor points `A` and `B`, as `_primitive_pairs!` does, with the
# exponents and weights as Taylor constants.
function _taylor_pairs!(kernel!::K, ws::OneElectronWorkspace{S}, sa, sb, A, B, args::Vararg{Any, N}) where {K, S, N}
    AB = A - B
    R2 = AB[1] * AB[1] + AB[2] * AB[2] + AB[3] * AB[3]
    for pa in eachindex(sa.exponents)
        α = sa.exponents[pa]
        wa = sa.coefficients[pa] * primitive_norm(α, sa.l, 0, 0)
        for pb in eachindex(sb.exponents)
            β = sb.exponents[pb]
            p = α + β
            Kab = exp(-(α * β / p) * R2) * (wa * sb.coefficients[pb] * primitive_norm(β, sb.l, 0, 0))
            kernel!(ws, sa, sb, S(α), S(β), S(p), Kab, AB, args...)
        end
    end
    return ws
end

# Writes `sign` times the second derivatives of the block of shells `(sa, sb)` in `ws.block`, times
# the component scales, into the nine matrices (`k + 3(l − 1)` for the pair of axes `(k, l)`, or
# `l + 3(k − 1)` when `swap`) and their mirrors; within a diagonal block only the entries with
# row ≥ column are read.
function _store_hessian!(
        d2X::NTuple{9, AbstractMatrix{T}}, hw::HessianWorkspace{T}, ws::OneElectronWorkspace, sa, sb, same::Bool, sign::T, swap::Bool
    ) where {T}
    ca, cb = _comp_offset(sa.l), _comp_offset(sb.l)
    for ib in 1:ncart(sb.l), ia in 1:ncart(sa.l)
        same && ia < ib && continue
        μ = sa.ao_offset + ia
        ν = sb.ao_offset + ib
        v = ws.block[ia, ib]
        s = sign * hw.scale[ca + ia] * hw.scale[cb + ib]
        for l in 1:3, k in 1:3
            M = d2X[swap ? l + 3(k - 1) : k + 3(l - 1)]
            h = s * _second(v, k, l)
            M[firstindex(M, 1) - 1 + μ, firstindex(M, 2) - 1 + ν] = h
            M[firstindex(M, 1) - 1 + ν, firstindex(M, 2) - 1 + μ] = h
        end
    end
    return d2X
end

# The contraction of the block `(atom1, atom2)` with a matrix: `factor · Σ_μν M_μν ∂²X_μν/∂R_{atom1,k}∂R_{atom2,l}`
# added to `H[3(atom1 − 1) + k, 3(atom2 − 1) + l]` and, when `mirror`, to the transposed entry of the
# block `(atom2, atom1)`, through `H`'s and `M`'s axes.
struct _HessianSink{T, MH <: AbstractMatrix, MM <: AbstractMatrix}
    H::MH
    M::MM
    factor::T
    atom1::Int
    atom2::Int
    mirror::Bool
end

_clear!(d2X::NTuple{9, AbstractMatrix{T}}) where {T} = (foreach(M -> fill!(M, zero(T)), d2X); d2X)
_clear!(s::_HessianSink) = s

# The sink form of `_store_hessian!`: each entry `(μ, ν)` of the block and its mirror `(ν, μ)` weighted
# by `M_μν + M_νμ` (`M_μμ` on the diagonal), so the sum is `Σ M ∘ ∂²X` over the whole matrix.
function _store_hessian!(
        s::_HessianSink{T}, hw::HessianWorkspace{T}, ws::OneElectronWorkspace, sa, sb, same::Bool, sign::T, swap::Bool
    ) where {T}
    ca, cb = _comp_offset(sa.l), _comp_offset(sb.l)
    M = s.M
    m1, m2 = firstindex(M, 1) - 1, firstindex(M, 2) - 1
    H = s.H
    r = firstindex(H, 1) + 3(s.atom1 - 1) - 1
    c = firstindex(H, 2) + 3(s.atom2 - 1) - 1
    r2 = firstindex(H, 1) + 3(s.atom2 - 1) - 1
    c2 = firstindex(H, 2) + 3(s.atom1 - 1) - 1
    for ib in 1:ncart(sb.l), ia in 1:ncart(sa.l)
        same && ia < ib && continue
        μ = sa.ao_offset + ia
        ν = sb.ao_offset + ib
        m = μ == ν ? T(M[m1 + μ, m2 + μ]) : T(M[m1 + μ, m2 + ν]) + T(M[m1 + ν, m2 + μ])
        iszero(m) && continue
        v = ws.block[ia, ib]
        f = s.factor * m * sign * hw.scale[ca + ia] * hw.scale[cb + ib]
        for l in 1:3, k in 1:3
            h = f * _second(v, k, l)
            kk, ll = swap ? (l, k) : (k, l)
            H[r + kk, c + ll] += h
            s.mirror && (H[r2 + ll, c2 + kk] += h)
        end
    end
    return s
end

# The pairs of an operator that does not depend on the nuclei with a nonzero block `(atom1, atom2)`:
# exactly one shell on the atom when `atom1 == atom2`, one shell on each atom otherwise.
struct _HessPairOn
    atom1::Int
    atom2::Int
end
function (k::_HessPairOn)(sa, sb)
    k.atom1 == k.atom2 && return (sa.atom == k.atom1) != (sb.atom == k.atom1)
    return (sa.atom == k.atom1 && sb.atom == k.atom2) || (sa.atom == k.atom2 && sb.atom == k.atom1)
end

# The block `(atom1, atom2)` of an operator that does not depend on the nuclei. Translating both
# centers changes nothing, so with `H = ∂²X/∂A_k∂A_l` (the first center moving, in 3 variables)
# `∂²X/∂B_k∂B_l = H` and `∂²X/∂A_k∂B_l = −H`: the block is `H` on one atom and `−H` across two.
function _hessian_one_moving!(kernel!::K, d2X, bs::BasisSet{T}, hw::HessianWorkspace{T}, atom1::Int, atom2::Int) where {K, T}
    _clear!(d2X)
    ws = hw.ws3
    S = _Taylor3{T}
    sign = atom1 == atom2 ? one(T) : -one(T)
    keep = _HessPairOn(atom1, atom2)
    shells = bs.shells
    for (i, j) in shell_pairs(bs)
        sa, sb = shells[i], shells[j]
        keep(sa, sb) || continue
        fill!(view(ws.block, 1:ncart(sa.l), 1:ncart(sb.l)), zero(S))
        _taylor_pairs!(kernel!, ws, sa, sb, _seed(S, sa.center, 0), _seed(S, sb.center, -1))
        _store_hessian!(d2X, hw, ws, sa, sb, i == j, sign, false)
    end
    return d2X
end

# Throws unless each of the nine matrices is nao × nao, every shell is within the workspace and
# both atoms are ≥ 1.
function _check_hessian(d2X::NTuple{9, AbstractMatrix}, name::String, bs::BasisSet, hw::HessianWorkspace, atom1::Int, atom2::Int)
    foreach(M -> _check_one_electron(M, name, bs, hw.ws3), d2X)
    (atom1 >= 1 && atom2 >= 1) ||
        throw(ArgumentError(@msg("integrals: atoms must be ≥ 1, got $(atom1) and $(atom2)")))
    return nothing
end

"""
    overlap_hessian!(d2S::NTuple{9,AbstractMatrix{T}}, bs::BasisSet{T}, atom1::Int, atom2::Int,
                     hw::HessianWorkspace{T}) -> d2S

Overwrite `d2S[k + 3(l − 1)]` with `∂²S/∂R_{atom1,k}∂R_{atom2,l}`, the second derivative of the
overlap matrix of `bs` along axis `k` of atom `atom1` and axis `l` of atom `atom2` (the `atom` field
of the shells), and return `d2S`. Only the shells on those atoms move. Each matrix is indexed
through its own axes and is exactly symmetric.

The overlap kernel of [`overlap!`](@ref) runs on second-order Taylor numbers (PureTaylor) in the
three coordinates of one center of each shell pair with exactly one shell on a moving atom; moving
both centers together changes nothing, so the other second derivatives of the pair are that one
and its negative. Automatic differentiation rather than repeated shift relations: the same generic
kernel gives the derivatives exactly to rounding, with no second-derivative formula of its own to
derive and maintain.

Throws a `DimensionMismatch` unless each matrix is `nao × nao`, and an `ArgumentError` for a shell
above the workspace's `lmax` and for an atom below 1.
"""
function overlap_hessian!(d2S::NTuple{9, AbstractMatrix{T}}, bs::BasisSet{T}, atom1::Int, atom2::Int, hw::HessianWorkspace{T}) where {T <: AbstractFloat}
    _check_hessian(d2S, "d2S", bs, hw, atom1, atom2)
    return _hessian_one_moving!(_overlap_kernel!, d2S, bs, hw, atom1, atom2)
end

"""
    kinetic_hessian!(d2T::NTuple{9,AbstractMatrix{T}}, bs::BasisSet{T}, atom1::Int, atom2::Int,
                     hw::HessianWorkspace{T}) -> d2T

`∂²T/∂R_{atom1,k}∂R_{atom2,l}` of the kinetic-energy matrix, computed with the kernel of
[`kinetic!`](@ref) and stored and checked as [`overlap_hessian!`](@ref) states.
"""
function kinetic_hessian!(d2T::NTuple{9, AbstractMatrix{T}}, bs::BasisSet{T}, atom1::Int, atom2::Int, hw::HessianWorkspace{T}) where {T <: AbstractFloat}
    _check_hessian(d2T, "d2T", bs, hw, atom1, atom2)
    return _hessian_one_moving!(_kinetic_kernel!, d2T, bs, hw, atom1, atom2)
end

# One primitive pair of the nuclear attraction on Taylor numbers: the centers `A` and `B` of the
# shells, and each nucleus at its position, seeded as variables `o1 + 1:o1 + 3` for atom `atom1`
# and `o2 + 1:o2 + 3` for atom `atom2` (constants for an offset below 0), summed into one table and
# contracted as `_nuclear_general!` does.
function _nuclear_hessian_kernel!(
        ws::OneElectronWorkspace{S}, sa, sb, α::S, β::S, p::S, Kab::S, AB, A, B, mol::Molecule,
        atom1::Int, o1::Int, atom2::Int, o2::Int
    ) where {S}
    la, lb = sa.l, sb.l
    L = la + lb
    nL = _hermite_level(L + 1)
    P = (α * A + β * B) / p
    W = ws.W
    for k in 1:nL
        W[k] = zero(S)
    end
    for (n, a) in enumerate(mol.atoms)
        (a.ghost || a.Z <= 0) && continue
        o = n == atom1 ? o1 : (n == atom2 ? o2 : -1)
        _add_center!(ws, L, nL, p, P, _seed(S, SVector{3, Float64}(a.position), o), S(a.Z))
    end
    for c in mol.point_charges
        _add_center!(ws, L, nL, p, P, _seed(S, SVector{3, Float64}(c.position), -1), S(c.charge))
    end
    return _contract_W!(ws, la, lb, α, β, p, Kab, AB)
end

# The block `(atom1, atom2)` of the nuclear attraction on the Taylor workspace `ws`, whose variables
# are those of `atom1` (from offset 0) and, in 6 variables, of `atom2` (from offset 3); `swap` stores
# the transposed 3 × 3 block, so that the caller can put the lower-numbered atom first and the
# blocks `(a, b)` and `(b, a)` come from the same arithmetic. A pair is computed when some term of it
# depends on both atoms through its shells on them or, when `op1` or `op2`, their nuclei; with one
# atom, every pair depends on its nucleus.
function _hessian_nuclear!(
        d2V, bs::BasisSet{T}, mol::Molecule, hw::HessianWorkspace{T},
        ws::OneElectronWorkspace{S}, atom1::Int, atom2::Int, op1::Bool, op2::Bool, swap::Bool
    ) where {T, S}
    _clear!(d2V)
    o2 = atom1 == atom2 ? 0 : 3
    n1 = op1 ? 0 : -1
    n2 = op2 ? o2 : -1
    shells = bs.shells
    for (i, j) in shell_pairs(bs)
        sa, sb = shells[i], shells[j]
        h1 = sa.atom == atom1 || sb.atom == atom1
        h2 = sa.atom == atom2 || sb.atom == atom2
        keep = atom1 == atom2 ? (h1 || op1) : ((h1 || h2) && (h1 || op1) && (h2 || op2))
        keep || continue
        A = _seed(S, sa.center, sa.atom == atom1 ? 0 : (sa.atom == atom2 ? o2 : -1))
        B = _seed(S, sb.center, sb.atom == atom1 ? 0 : (sb.atom == atom2 ? o2 : -1))
        fill!(view(ws.block, 1:ncart(sa.l), 1:ncart(sb.l)), zero(S))
        _taylor_pairs!(_nuclear_hessian_kernel!, ws, sa, sb, A, B, A, B, mol, atom1, n1, atom2, n2)
        _store_hessian!(d2V, hw, ws, sa, sb, i == j, one(T), swap)
    end
    return d2V
end

"""
    nuclear_attraction_hessian!(d2V::NTuple{9,AbstractMatrix{T}}, bs::BasisSet{T}, mol::Molecule,
                                atom1::Int, atom2::Int, hw::HessianWorkspace{T};
                                include_operator_derivative::Bool = true) -> d2V

`∂²V/∂R_{atom1,k}∂R_{atom2,l}` of the nuclear-attraction matrix of [`nuclear_attraction!`](@ref)
for atoms `atom1` and `atom2` of `mol` (their positions in `mol.atoms`, the `atom` of the shells on
them), stored as [`overlap_hessian!`](@ref) states. The basis functions on the two atoms move;
with `include_operator_derivative`, so do their nuclei (a ghost or an atom with `Z ≤ 0` has none),
and without it every nucleus and point charge stays.

The kernel of [`nuclear_attraction!`](@ref) runs on second-order Taylor numbers (PureTaylor) in
the three coordinates of the atom when `atom1 == atom2` and in the six of the two atoms otherwise,
over the shell pairs with a term that depends on both atoms, with the Boys function's Taylor
method; the reason for automatic differentiation is the one [`overlap_hessian!`](@ref) gives.
Checks as for [`overlap_hessian!`](@ref); both atoms must also be atoms of `mol`.
"""
function nuclear_attraction_hessian!(
        d2V::NTuple{9, AbstractMatrix{T}}, bs::BasisSet{T}, mol::Molecule, atom1::Int, atom2::Int, hw::HessianWorkspace{T};
        include_operator_derivative::Bool = true,
    ) where {T <: AbstractFloat}
    _check_hessian(d2V, "d2V", bs, hw, atom1, atom2)
    na = length(mol.atoms)
    (atom1 <= na && atom2 <= na) || throw(
        ArgumentError(@msg("integrals: atoms $(atom1) and $(atom2) are not both atoms of the molecule, which has $(na)"))
    )
    op1 = _has_operator(mol, atom1, include_operator_derivative)
    op2 = _has_operator(mol, atom2, include_operator_derivative)
    atom1 == atom2 && return _hessian_nuclear!(d2V, bs, mol, hw, hw.ws3, atom1, atom2, op1, op2, false)
    atom1 < atom2 && return _hessian_nuclear!(d2V, bs, mol, hw, hw.ws6, atom1, atom2, op1, op2, false)
    return _hessian_nuclear!(d2V, bs, mol, hw, hw.ws6, atom2, atom1, op2, op1, true)
end

# The nine `nao × nao` matrices of a new block.
_hessian_block(bs::BasisSet{T}) where {T} = ntuple(_ -> Matrix{T}(undef, bs.nao, bs.nao), Val(9))

"""
    overlap_hessian(bs::BasisSet{T}, atom1::Int, atom2::Int) -> NTuple{9,Matrix{T}}

The block `(atom1, atom2)` of second derivatives of the overlap matrix in nine new matrices,
computed with a new [`HessianWorkspace`](@ref) by [`overlap_hessian!`](@ref).
"""
overlap_hessian(bs::BasisSet{T}, atom1::Int, atom2::Int) where {T <: AbstractFloat} =
    overlap_hessian!(_hessian_block(bs), bs, atom1, atom2, HessianWorkspace(bs))

"""
    kinetic_hessian(bs::BasisSet{T}, atom1::Int, atom2::Int) -> NTuple{9,Matrix{T}}

The block `(atom1, atom2)` of second derivatives of the kinetic-energy matrix in nine new
matrices, computed with a new [`HessianWorkspace`](@ref) by [`kinetic_hessian!`](@ref).
"""
kinetic_hessian(bs::BasisSet{T}, atom1::Int, atom2::Int) where {T <: AbstractFloat} =
    kinetic_hessian!(_hessian_block(bs), bs, atom1, atom2, HessianWorkspace(bs))

"""
    nuclear_attraction_hessian(bs::BasisSet{T}, mol::Molecule, atom1::Int, atom2::Int;
                               include_operator_derivative::Bool = true) -> NTuple{9,Matrix{T}}

The block `(atom1, atom2)` of second derivatives of the nuclear-attraction matrix in nine new
matrices, computed with a new [`HessianWorkspace`](@ref) by [`nuclear_attraction_hessian!`](@ref).
"""
nuclear_attraction_hessian(
    bs::BasisSet{T}, mol::Molecule, atom1::Int, atom2::Int; include_operator_derivative::Bool = true
) where {T <: AbstractFloat} =
    nuclear_attraction_hessian!(_hessian_block(bs), bs, mol, atom1, atom2, HessianWorkspace(bs); include_operator_derivative)
