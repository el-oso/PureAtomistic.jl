# The Hermite Coulomb integrals R^n_{tuv}, after Helgaker, Jørgensen & Olsen, Molecular
# Electronic-Structure Theory (2000), §9.9 (eqs. 9.9.18–9.9.20).

"""
    hermite_index(t::Int, u::Int, v::Int) -> Int

The packed slot of `(t, u, v)`, `t, u, v ≥ 0`, in a Hermite Coulomb table: slots run by
`n = t + u + v`, then `t` descending, then `u` descending, so the `binomial(N + 3, 3)` triples with
`n ≤ N` fill slots `1:binomial(N + 3, 3)`. The slot is
`binomial(n + 2, 3) + (n − t)(n − t + 1) ÷ 2 + (n − t − u) + 1`.
"""
function hermite_index(t::Int, u::Int, v::Int)
    n = t + u + v
    k = n - t
    return _hermite_level(n) + k * (k + 1) ÷ 2 + (k - u) + 1
end

# binomial(n + 2, 3): the number of triples with t + u + v < n, the 0-based start of level n.
_hermite_level(n::Int) = n * (n + 1) * (n + 2) ÷ 6

"""
    hermite_R_length(L::Int) -> Int

The length `binomial(L + 4, 4)` of the scratch [`hermite_R!`](@ref) needs for orders `m = 0:L`:
the table of order `m` holds the `binomial(L − m + 3, 3)` entries with `t + u + v ≤ L − m`, and the
first `binomial(L + 3, 3)` slots hold the order-0 result.
"""
hermite_R_length(L::Int) = (L + 1) * (L + 2) * (L + 3) * (L + 4) ÷ 24

"""
    hermite_R!(R::AbstractVector{T}, F::AbstractVector{T}, L::Int, p::T, PC::SVector{3,T},
               boys = boys!) where {T<:AbstractFloat} -> R

Write the Hermite Coulomb integrals `R^0_{tuv}(p, PC)` for `t + u + v ≤ L` into
`R[hermite_index(t, u, v)]`, and return `R`. With `PC = (X, Y, Z)`,
`R^0_{tuv} = ∂^t/∂X^t ∂^u/∂Y^u ∂^v/∂Z^v F_0(p|PC|²)`.

`F` is Boys scratch, filled by `boys(F, L, p * sum(abs2, PC))` (the order-`m` values in
`F[m + 1]`); `boys` defaults to [`boys!`](@ref). The recursion starts from
`R^m_{000} = c_m F_m`, with `c_0 = 1` and `c_{m+1} = c_m · (−2p)` (the power `(−2p)^m` by
repeated multiplication), and runs `R^m_{t+1,u,v} = t R^{m+1}_{t−1,u,v} + X R^{m+1}_{tuv}` (and its
`u` and `v` forms) for `m` from `L` down to 0, with the table of order `m` at offset
`hermite_R_length(L) − hermite_R_length(L − m)` of `R`, so order 0 comes first. The entries of `R`
past slot `binomial(L + 3, 3)` hold the higher orders and are scratch.

`R` and `F` must be one-based (`Base.require_one_based_indexing`). Throws an `ArgumentError` for
`L` outside `0:BOYS_M_MAX`, and a `DimensionMismatch` when `length(R) < hermite_R_length(L)` or
`length(F) < L + 1`.
"""
function hermite_R!(
        R::AbstractVector{T}, F::AbstractVector{T}, L::Int, p::T, PC::SVector{3, T}, boys::B = boys!
    ) where {T <: AbstractFloat, B}
    Base.require_one_based_indexing(R, F)
    L >= 0 || throw(ArgumentError(@msg("integrals: Hermite order L = $(L) is negative")))
    L <= BOYS_M_MAX ||
        throw(ArgumentError(@msg("integrals: Hermite order L = $(L) is above BOYS_M_MAX = $(BOYS_M_MAX)")))
    total = hermite_R_length(L)
    length(R) >= total ||
        throw(DimensionMismatch(@msg("integrals: R scratch has length $(length(R)), L = $(L) needs $(total)")))
    length(F) >= L + 1 ||
        throw(DimensionMismatch(@msg("integrals: Boys scratch has length $(length(F)), L = $(L) needs $(L + 1)")))
    boys(F, L, p * sum(abs2, PC))
    X, Y, Z = PC
    c = one(T)
    for m in 0:L
        R[total - hermite_R_length(L - m) + 1] = c * F[m + 1]
        c *= -2p
    end
    for m in L:-1:0
        N = L - m
        o = total - hermite_R_length(N)        # 0-based start of order m
        q = total - hermite_R_length(N - 1)    # 0-based start of order m + 1
        for n in 1:N
            # Within level n the triples (t, ·, ·) form a segment of n − t + 1 slots starting at
            # (n − t)(n − t + 1) ÷ 2, and the segment of (t − 1, ·, ·) at level n − 1, and of
            # (t − 2, ·, ·) at level n − 2, starts at the same offset, slot for slot.
            ln = o + _hermite_level(n)
            l1 = q + _hermite_level(n - 1)
            l2 = q + _hermite_level(n - 2)
            # The segments t + 1 = n:-1:1 from t at level n − 1 and t − 1 at level n − 2.
            for t in (n - 1):-1:0
                s = (n - t - 1) * (n - t) ÷ 2
                d, a, b = ln + s, l1 + s, l2 + s
                if t >= 1
                    for j in 1:(n - t)
                        R[d + j] = t * R[b + j] + X * R[a + j]
                    end
                else
                    for j in 1:n
                        R[d + j] = X * R[a + j]
                    end
                end
            end
            # The segment t = 0: slot j holds (0, n − j + 1, j − 1). Slots j ≤ n raise u from
            # (0, u, v) at level n − 1, slot n + 1 raises v from (0, 0, n − 1).
            s = n * (n + 1) ÷ 2
            d = ln + s
            a = l1 + (n - 1) * n ÷ 2
            b = l2 + (n - 2) * (n - 1) ÷ 2
            for u in (n - 1):-1:0
                j = n - u
                x = Y * R[a + j]
                u >= 1 && (x += u * R[b + j])
                R[d + j] = x
            end
            x = Z * R[a + n]
            n >= 2 && (x += (n - 1) * R[b + n - 1])
            R[d + n + 1] = x
        end
    end
    return R
end

# The order-0 Hermite Coulomb integrals of `hermite_R!` as a tuple, `R0[hermite_index(t, u, v)]`
# for `t + u + v ≤ L`, from the Boys values `Fv[m + 1] = F_m` already computed at `α |PC|²` and
# `PC = (X, Y, Z)`: the same recursion, operand order and powers `(−2α)^m` by repeated
# multiplication, unrolled for the order `L`.
@generated function _hermite_R0(Fv::AbstractVector{T}, ::Val{L}, α::T, X::T, Y::T, Z::T) where {T, L}
    r(m, t, u, v) = Symbol("r_", m, "_", t, "_", u, "_", v)
    stmts = Any[:(m2a = -2α), :(c_0 = one($T))]
    for m in 1:L
        push!(stmts, :($(Symbol("c_", m)) = $(Symbol("c_", m - 1)) * m2a))
    end
    for m in L:-1:0, n in 0:(L - m), t in n:-1:0, u in (n - t):-1:0
        v = n - t - u
        ex = if t > 0
            t > 1 ? :($(t - 1) * $(r(m + 1, t - 2, u, v)) + X * $(r(m + 1, t - 1, u, v))) : :(X * $(r(m + 1, 0, u, v)))
        elseif u > 0
            u > 1 ? :(Y * $(r(m + 1, 0, u - 1, v)) + $(u - 1) * $(r(m + 1, 0, u - 2, v))) : :(Y * $(r(m + 1, 0, 0, v)))
        elseif v > 0
            v > 1 ? :(Z * $(r(m + 1, 0, 0, v - 1)) + $(v - 1) * $(r(m + 1, 0, 0, v - 2))) : :(Z * $(r(m + 1, 0, 0, 0)))
        else
            :($(Symbol("c_", m)) * Fv[$(m + 1)])
        end
        push!(stmts, :($(r(m, t, u, v)) = $ex))
    end
    out = Any[]
    for n in 0:L, t in n:-1:0, u in (n - t):-1:0
        push!(out, r(0, t, u, n - t - u))
    end
    return quote
        $(Expr(:meta, :inline))
        $(stmts...)
        return ($(out...),)
    end
end
