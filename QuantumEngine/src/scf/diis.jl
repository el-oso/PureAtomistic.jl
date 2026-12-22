"""
    DIIS{T}(nao::Int, subspace::Int; channels::Int = 1)

Pulay's direct inversion in the iterative subspace for `channels` Fock matrices of size
`nao × nao` and element type `T` that are extrapolated together, holding at most `subspace` pairs
of Fock matrices and their errors. Every channel takes the same coefficients, found from the inner
products of the errors of all channels together: the Fock matrices of an unrestricted reference
depend on both spin densities, so one combination of the stored iterations is a consistent pair of
densities, where separate coefficients per channel combine each spin with a different mixture of
the other. The pairs are kept in a ring: column `k` of `F` holds the Fock matrices, channel after
channel, column `k` of `E` their errors divided by `scale[k]`, the power of two at or below their
largest magnitude (`floatmin(T)` when that magnitude is subnormal, 1 when it is zero), and `G` the
inner products of the scaled errors. `B`, `rhs` and `piv` (`subspace + 1` rows) hold the KKT system
of [`extrapolate!`](@ref), `c` its coefficients by column and `out` the extrapolated matrices.
`push!` adds a pair, `extrapolate!` combines them, `reset!` keeps the newest ones and `length`
counts them.

Throws an `ArgumentError` when `nao < 0`, `subspace < 2` or `channels < 1`.
"""
mutable struct DIIS{T}
    const nao::Int
    const channels::Int
    const subspace::Int
    const F::Matrix{T}
    const E::Matrix{T}
    const scale::Vector{T}
    const G::Matrix{T}
    const g::Vector{T}
    const B::Matrix{T}
    const rhs::Vector{T}
    const piv::Vector{Int}
    const c::Vector{T}
    const out::Vector{T}
    first::Int
    count::Int
    function DIIS{T}(nao::Int, subspace::Int; channels::Int = 1) where {T}
        nao >= 0 || throw(ArgumentError(@msg("scf: DIIS needs nao ≥ 0, got $(nao)")))
        subspace >= 2 || throw(ArgumentError(@msg("scf: DIIS needs a subspace of at least 2 pairs, got $(subspace)")))
        channels >= 1 || throw(ArgumentError(@msg("scf: DIIS needs at least 1 channel, got $(channels)")))
        m = channels * nao * nao
        return new{T}(
            nao, channels, subspace, zeros(T, m, subspace), zeros(T, m, subspace), ones(T, subspace),
            zeros(T, subspace, subspace), zeros(T, subspace), zeros(T, subspace + 1, subspace + 1),
            zeros(T, subspace + 1), zeros(Int, subspace + 1), zeros(T, subspace), zeros(T, m), 1, 0,
        )
    end
end

Base.length(d::DIIS) = d.count

# The ring column of the k-th oldest stored pair.
_slot(d::DIIS, k::Int) = mod(d.first + k - 2, d.subspace) + 1

_drop_oldest!(d::DIIS) = (d.first = _slot(d, 2); d.count -= 1; nothing)

"""
    push!(d::DIIS, F, e) -> d

Stores the Fock matrices `F` and their errors `e` as the newest pair: for one channel two
matrices, for `d.channels` channels two tuples of that many matrices, each `d.nao × d.nao` and
read through its axes. Then it applies the oracle's rule: with `min_err` the smallest Frobenius
norm of the stored errors (all channels together), this one included, taken once, the oldest pair
is dropped while more than `d.subspace` are stored, or more than 3 with the oldest error's norm
above `20 min_err`. Allocates nothing.

Throws an `ArgumentError` when the number of matrices is not `d.channels`, a `DimensionMismatch`
when a matrix is not `d.nao × d.nao`, an `ArgumentError` when `Base.mightalias` finds one sharing
memory with `d.F` or `d.E`, and a `NumericalError` when one has an entry that is not finite in `T`
(an entry above `floatmax(T)` included); nothing is stored when it throws.
"""
Base.push!(d::DIIS, F, e) = _push!(d, _channel_tuple(F), _channel_tuple(e))

_channel_tuple(A::AbstractMatrix) = (A,)
_channel_tuple(t::Tuple) = t

function _check_channels(d::DIIS, k::Int, f::String)
    k == d.channels || throw(ArgumentError(@msg("scf: $(f) needs $(d.channels) matrices per argument, got $(k)")))
    return nothing
end

# The rows of channel `c` in a column of `d.F`, `d.E` or in `d.out`.
_channel_rows(d::DIIS, c::Int) = ((c - 1) * d.nao * d.nao + 1):(c * d.nao * d.nao)

function _push!(d::DIIS{T}, F::NTuple{N, AbstractMatrix}, e::NTuple{M, AbstractMatrix}) where {T, N, M}
    _check_channels(d, N, "push!")
    _check_channels(d, M, "push!")
    n = d.nao
    for c in 1:N
        Fc, ec = F[c], e[c]
        (size(Fc) == (n, n) && size(ec) == (n, n)) || throw(
            DimensionMismatch(
                @msg("scf: push! needs F and e of size $(n) × $(n), got $(size(Fc, 1)) × $(size(Fc, 2)) and $(size(ec, 1)) × $(size(ec, 2))")
            )
        )
        (Base.mightalias(Fc, d.F) || Base.mightalias(Fc, d.E) || Base.mightalias(ec, d.F) || Base.mightalias(ec, d.E)) &&
            throw(ArgumentError("scf: push! needs F and e that do not share memory with the stored pairs"))
    end
    emax, finite = zero(T), true
    for c in 1:N
        for x in e[c]
            y = T(x)
            finite &= isfinite(y)
            emax = max(emax, abs(y))
        end
        for x in F[c]
            finite &= isfinite(T(x))
        end
    end
    finite || throw(NumericalError("push! needs finite F and e"))
    # The scale is a power of two, so dividing by it is exact except for entries so far below the
    # largest that their quotient is subnormal (below about `floatmin(T)` times the largest). The scaled
    # entries are below 2 in magnitude, so the inner products of the scaled errors cannot overflow,
    # and a small error is not driven into underflow by its own size.
    p = iszero(emax) ? 0 : max(exponent(emax), exponent(floatmin(T)))
    s, sinv = ldexp(one(T), p), ldexp(one(T), -p)
    # The pair the cap drops still counts towards `min_err`, as in the oracle.
    min_err = typemax(T)
    for k in 1:d.count
        min_err = min(min_err, _error_norm(d, _slot(d, k)))
    end
    d.count == d.subspace && _drop_oldest!(d)
    d.count += 1
    j = _slot(d, d.count)
    for c in 1:N
        rows = _channel_rows(d, c)
        fj, ej = view(d.F, rows, j), view(d.E, rows, j)
        for (i, x) in zip(eachindex(fj), F[c])
            fj[i] = x
        end
        for (i, x) in zip(eachindex(ej), e[c])
            ej[i] = T(x) * sinv
        end
    end
    d.scale[j] = s
    mul!(d.g, transpose(d.E), view(d.E, :, j))
    for i in eachindex(d.g)
        d.G[i, j] = d.g[i]
        d.G[j, i] = d.g[i]
    end
    min_err = min(min_err, _error_norm(d, j))
    while d.count > 3 && _error_norm(d, _slot(d, 1)) > 20 * min_err
        _drop_oldest!(d)
    end
    return d
end

# ‖e‖_F of the error in ring column j.
_error_norm(d::DIIS, j::Int) = d.scale[j] * sqrt(d.G[j, j])

# ‖e‖_F of the newest stored error.
_newest_error_norm(d::DIIS) = _error_norm(d, _slot(d, d.count))

# The largest `Σ|c_i|` of an extrapolation, the oracle's constant.
const DIIS_MAX_COEFFICIENT_SUM = 4

"""
    extrapolate!(F, d::DIIS{T}, max_sum::T = T(4)) -> Bool

The DIIS extrapolation of the stored pairs into `F`: for one channel a matrix, for `d.channels`
channels a tuple of that many, each `d.nao × d.nao` and written through its axes. With `m ≥ 2`
pairs, oldest first, it solves `[B −1; −1ᵀ 0][c; λ] = [0; −1]`, `B_ij = ⟨e_i, e_j⟩_F` summed over
the channels, with `max(1e-7, 8 eps(T)) · max(|B_11|, 1e-12)` added to its diagonal, by
partial-pivot LU, and writes `F = Σ c_i F_i` in every channel and returns `true` when
`Σ|c_i| ≤ max_sum`. Otherwise (a larger sum, not a number, or an exactly zero pivot) the oldest pair is
dropped and the solve repeated; with fewer than two pairs it returns `false` and `F` is not
written. Only the stored pairs' Fock matrices enter the sum. `B` is formed in units of `s²`, `s`
the largest stored error's scale or 1 if that is smaller, which in exact arithmetic leaves `c`
unchanged. Checked in Float64: errors multiplied by `2^600`
or `2^1000` give the same `F` as at scale 1, and errors multiplied by `2^-600`, or subnormal, give
the mean of the stored `F` (the `1e-12` floor dominates `B`). When `s > 2^511` the floor term
`1e-12 / s²` underflows to zero, so an oldest error small enough that its `B_11` also underflows in
those units leaves `B` unregularized. Allocates nothing.

Throws an `ArgumentError` when the number of matrices is not `d.channels`, a `DimensionMismatch`
when a matrix is not `d.nao × d.nao`, and an `ArgumentError` when `Base.mightalias` finds one
sharing memory with `d.F`, `d.E` or `d.out`.
"""
extrapolate!(F, d::DIIS{T}, max_sum::T = T(DIIS_MAX_COEFFICIENT_SUM)) where {T} = _extrapolate!(_channel_tuple(F), d, max_sum)

function _extrapolate!(F::NTuple{N, AbstractMatrix}, d::DIIS{T}, max_sum::T) where {N, T}
    _check_channels(d, N, "extrapolate!")
    n = d.nao
    for c in 1:N
        Fc = F[c]
        size(Fc) == (n, n) ||
            throw(DimensionMismatch(@msg("scf: extrapolate! needs F of size $(n) × $(n), got $(size(Fc, 1)) × $(size(Fc, 2))")))
        (Base.mightalias(Fc, d.F) || Base.mightalias(Fc, d.E) || Base.mightalias(Fc, d.out)) &&
            throw(ArgumentError("scf: extrapolate! needs an F that does not share memory with the stored pairs"))
    end
    r = max(T(1.0e-7), 8 * eps(T))
    while d.count >= 2
        m = d.count
        sref = one(T)
        for k in 1:m
            sref = max(sref, d.scale[_slot(d, k)])
        end
        B, rhs = d.B, d.rhs
        for k in 1:m
            jk = _slot(d, k)
            uk = d.scale[jk] / sref
            for i in 1:m
                ji = _slot(d, i)
                B[i, k] = (d.scale[ji] / sref * uk) * d.G[ji, jk]
            end
            B[m + 1, k] = -one(T)
            B[k, m + 1] = -one(T)
            rhs[k] = zero(T)
        end
        B[m + 1, m + 1] = zero(T)
        rhs[m + 1] = -one(T)
        reg = r * max(abs(B[1, 1]), T(1.0e-12) / sref^2)
        for k in 1:m
            B[k, k] += reg
        end
        if _lu_solve!(view(B, 1:(m + 1), 1:(m + 1)), view(rhs, 1:(m + 1)), view(d.piv, 1:(m + 1)))
            sabs = zero(T)
            for k in 1:m
                sabs += abs(rhs[k])
            end
            if sabs <= max_sum
                for k in 1:m
                    d.c[_slot(d, k)] = rhs[k]
                end
                # The stored pairs occupy at most two runs of ring columns, `first` onward and the
                # wrapped run from column 1; only those columns enter the sum.
                j1 = d.first
                j2 = min(d.subspace, j1 + m - 1)
                mul!(d.out, view(d.F, :, j1:j2), view(d.c, j1:j2))
                w = m - (j2 - j1 + 1)
                w > 0 && mul!(d.out, view(d.F, :, 1:w), view(d.c, 1:w), one(T), one(T))
                for c in 1:N
                    Fc = F[c]
                    for (x, i) in zip(view(d.out, _channel_rows(d, c)), eachindex(Fc))
                        Fc[i] = x
                    end
                end
                return true
            end
        end
        _drop_oldest!(d)
    end
    return false
end

"""
    reset!(d::DIIS, keep::Int) -> d

Keeps the newest `min(keep, length(d))` pairs and drops the others. Allocates nothing. Throws an
`ArgumentError` when `keep < 0`.
"""
function reset!(d::DIIS, keep::Int)
    keep >= 0 || throw(ArgumentError(@msg("scf: reset! needs keep ≥ 0, got $(keep)")))
    while d.count > keep
        _drop_oldest!(d)
    end
    return d
end

# Solves `A x = b` in place by LU with partial pivoting: `A` is overwritten by its factors, `b` by
# `x`, and `piv[k]` is the row swapped with row k at step k. Returns `false`, leaving `b` partly
# reduced, at the first exactly zero pivot.
function _lu_solve!(A::AbstractMatrix{T}, b::AbstractVector{T}, piv::AbstractVector{Int}) where {T}
    Base.require_one_based_indexing(A, b, piv)
    n = length(b)
    for k in 1:n
        p, amax = k, abs(A[k, k])
        for i in (k + 1):n
            a = abs(A[i, k])
            if a > amax
                p, amax = i, a
            end
        end
        piv[k] = p
        iszero(amax) && return false
        if p != k
            for j in 1:n
                A[k, j], A[p, j] = A[p, j], A[k, j]
            end
            b[k], b[p] = b[p], b[k]
        end
        akk = A[k, k]
        for i in (k + 1):n
            l = A[i, k] / akk
            A[i, k] = l
            for j in (k + 1):n
                A[i, j] = muladd(-l, A[k, j], A[i, j])
            end
            b[i] = muladd(-l, b[k], b[i])
        end
    end
    for k in n:-1:1
        s = b[k]
        for j in (k + 1):n
            s = muladd(-A[k, j], b[j], s)
        end
        b[k] = s / A[k, k]
    end
    return true
end
