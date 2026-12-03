"""
    pair_index(i::Int, j::Int) -> Int

The position of the shell pair `(i, j)`, `i ≥ j`, in the order of `shell_pairs`:
`i(i − 1)/2 + j`.
"""
pair_index(i::Int, j::Int) = i * (i - 1) ÷ 2 + j

"""
    ShellPairData{T<:AbstractFloat}
    ShellPairData(bs::BasisSet{T}; deriv_order::Int = 0) -> ShellPairData{T}

The data of every primitive pair of the shell pairs `(i, j)`, `i ≥ j`, of `bs`, in the order of
`shell_pairs`; within a shell pair the primitive of shell `i` runs in the outer loop and that of
shell `j` in the inner loop. For the primitive pair `k` of exponents `α` (on `A`, shell `i`) and
`β` (on `B`, shell `j`):

- `zeta[k] = α + β` and `P[k] = (αA + βB)/ζ`, except `P[k] = A` exactly when `A == B`;
- `exparg[k] = αβ/ζ · |A − B|²`;
- `Kab[k] = exp(−exparg[k]) · c_α c_β · primitive_norm(α, l_i, 0, 0) · primitive_norm(β, l_j, 0, 0)`,
  with the stored contraction coefficients `c`;
- the Hermite tables of the three axes ([`hermite_E!`](@ref) with `XAB = A_x − B_x` and so on),
  each of size `(l_i + d + 1) × (l_j + d + 1) × (l_i + l_j + 2d + 1)` with `d = deriv_order`,
  stored column-major and one after the other (x, y, z) in `E`, from the 0-based offset
  `E_offset[k]`; `E_offset` has one more entry than there are primitive pairs, the last being
  `length(E)`.

The tables are built with `E00 = one(T)`: the Gaussian-product exponential `exp(−exparg)` is in
`Kab` only, so an integral formula multiplies `Kab` by the tables' product and never by the
default-`E00` coefficients. The tables run to `l + deriv_order` on each center, so a derivative
reads its `l + 1` coefficients from them.

`prim_range[pair_index(i, j)]` is the range of the primitive pairs of the shell pair `(i, j)`.
`comp_scale[μ]` is, for the AO `μ` with Cartesian component `(lx, ly, lz)` of total `l`,
`primitive_norm(1, lx, ly, lz) / primitive_norm(1, l, 0, 0)`, a ratio that does not depend on the
exponent. `Q` is the `nshell × nshell` matrix of Schwarz bounds, allocated as zeros here and filled
by the ERI engine.

Throws an `ArgumentError` for a shell with `l > 5` (checked first) and for a `deriv_order` other
than 0 or 1.
"""
struct ShellPairData{T <: AbstractFloat}
    zeta::Vector{T}
    P::Vector{SVector{3, T}}
    Kab::Vector{T}
    E::Vector{T}
    E_offset::Vector{Int}
    prim_range::Vector{UnitRange{Int}}
    Q::Matrix{T}
    exparg::Vector{T}
    comp_scale::Vector{T}
    deriv_order::Int
end

function ShellPairData(bs::BasisSet{T}; deriv_order::Int = 0) where {T <: AbstractFloat}
    for s in bs.shells
        s.l <= 5 || throw(ArgumentError(@msg("integrals: l = $(s.l) is above the supported l ≤ 5")))
    end
    deriv_order in 0:1 ||
        throw(ArgumentError(@msg("integrals: deriv_order must be 0 or 1, got $(deriv_order)")))
    shells = bs.shells
    d = deriv_order
    npp = 0
    nE = 0
    for (i, j) in shell_pairs(bs)
        np = length(shells[i].exponents) * length(shells[j].exponents)
        npp += np
        nE += np * 3 * _table_length(shells[i].l, shells[j].l, d)
    end
    zeta = Vector{T}(undef, npp)
    P = Vector{SVector{3, T}}(undef, npp)
    Kab = Vector{T}(undef, npp)
    exparg = Vector{T}(undef, npp)
    E = Vector{T}(undef, nE)
    E_offset = Vector{Int}(undef, npp + 1)
    prim_range = Vector{UnitRange{Int}}(undef, length(shell_pairs(bs)))
    k = 0
    off = 0
    for (i, j) in shell_pairs(bs)
        sa, sb = shells[i], shells[j]
        la, lb = sa.l, sb.l
        A, B = sa.center, sb.center
        AB = A - B
        R2 = AB[1] * AB[1] + AB[2] * AB[2] + AB[3] * AB[3]
        n = _table_length(la, lb, d)
        Ework = zeros(T, la + d + 1, lb + d + 1, la + lb + 2d + 1)
        k0 = k + 1
        for pa in eachindex(sa.exponents), pb in eachindex(sb.exponents)
            k += 1
            α, β = sa.exponents[pa], sb.exponents[pb]
            ζ = α + β
            zeta[k] = ζ
            # One-center pair: P = A exactly, so P − A and P − B are exact zeros and every
            # integral that vanishes by parity on one center is exactly zero; the weighted mean
            # rounds to P ≠ A for many exponent pairs.
            P[k] = A == B ? A : (α * A + β * B) / ζ
            x = (α * β / ζ) * R2
            exparg[k] = x
            Kab[k] = exp(-x) * sa.coefficients[pa] * sb.coefficients[pb] *
                primitive_norm(α, la, 0, 0) * primitive_norm(β, lb, 0, 0)
            E_offset[k] = off
            for ax in 1:3
                hermite_E!(Ework, la + d, lb + d, α, β, AB[ax], one(T))
                copyto!(E, off + 1, Ework, 1, n)
                off += n
            end
        end
        prim_range[pair_index(i, j)] = k0:k
    end
    E_offset[npp + 1] = off
    comp_scale = Vector{T}(undef, bs.nao)
    for s in shells
        r = ao_range(s)
        for c in 1:ncart(s.l)
            lx, ly, lz = cartesian_component(s.l, c)
            comp_scale[r[c]] = primitive_norm(one(T), lx, ly, lz) / primitive_norm(one(T), s.l, 0, 0)
        end
    end
    Q = zeros(T, length(shells), length(shells))
    return ShellPairData{T}(zeta, P, Kab, E, E_offset, prim_range, Q, exparg, comp_scale, d)
end

# Entries of one axis's Hermite table for angular momenta la, lb and derivative order d.
_table_length(la::Int, lb::Int, d::Int) = (la + d + 1) * (lb + d + 1) * (la + lb + 2d + 1)
