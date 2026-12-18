"""
    occupations!(occ, ε, nelec_σ::Int, g::Int, options::SCFOptions{T}, ws::EigenWorkspace{T}) -> entropy::T

The occupations of the orbitals with energies `ε` into `occ`, `g` electrons per orbital at most (2
for a restricted reference, 1 for an unrestricted spin channel), and the entropy term `−TS` of
those occupations. Both vectors are indexed through their axes. Allocates nothing.

With `options.smearing = :none` the occupations are integer: `g` on the `nelec_σ ÷ g` lowest
energies, equal energies taken in the order of their index, and zero on the others; the entropy
term is `zero(T)`.

Otherwise each orbital holds `g f_i`, with `w = options.smearing_width` and
`x_i = (ε_i − μ)/w`:
- `:fermi_dirac`: `f = 1/(1 + e^{x})` and `−TS = w Σ_i g [f_i ln f_i + (1 − f_i) ln(1 − f_i)]`,
  where a part with `f_i` or `1 − f_i` equal to zero contributes zero (Mermin's finite-temperature
  functional, `w = k_B T`);
- `:gaussian`: `f = ½ erfc(x)` and `−TS = −(w/(2√π)) Σ_i g e^{−x_i²}` (order-0 Methfessel–Paxton
  smearing, `w = σ`).
Both satisfy `∂(Σ ε g f − TS)/∂ε_k = g f_k` at fixed electron count. The Fermi level μ makes
`Σ_i g f_i = nelec_σ`: it is found by bisection on `[min ε − c, max ε + c]`, `c = 40w + 1`, which
is first checked to contain the root, halving until the electron count at the midpoint equals
`nelec_σ` or the midpoint equals an endpoint; that midpoint is μ. The occupations at μ then take
the step `g f_i ← g f_i + g f_i (1 − f_i) δ` that makes their sum `nelec_σ` to rounding (the
bisection alone misses it by up to one ulp of μ times dN/dμ); the entropy term is that of the
occupations before the step. With `nelec_σ = 0` every
occupation is zero and the entropy term zero (the limit μ → −∞).

Throws an `ArgumentError` when `Base.mightalias` finds `occ` and `ε` sharing memory (views of one
array whose indices may overlap count as sharing), when `nelec_σ` is negative or not a multiple
of `g`, when `g < 1` or when `nelec_σ ÷ g` exceeds the orbitals; a `DimensionMismatch` when `ε`
or `occ` does not have length `ws.n`; and a `NumericalError` when `ε` has a non-finite entry or when
the bracket does not contain the Fermi level (an end of the bracket not finite, or `ε` so large that
adding `c` rounds away).
"""
function occupations!(
        occ::AbstractVector{T}, ε::AbstractVector{T}, nelec_σ::Int, g::Int, options::SCFOptions{T},
        ws::EigenWorkspace{T},
    ) where {T}
    n = ws.n
    length(ε) == n || throw(DimensionMismatch(@msg("scf: occupations! needs ε of length $(n), got $(length(ε))")))
    length(occ) == n || throw(DimensionMismatch(@msg("scf: occupations! needs occ of length $(n), got $(length(occ))")))
    Base.mightalias(occ, ε) && throw(ArgumentError("scf: occupations! needs occ and ε that do not share memory"))
    g >= 1 || throw(ArgumentError(@msg("scf: the occupation of an orbital must be at least 1, got $(g)")))
    nelec_σ >= 0 || throw(ArgumentError(@msg("scf: the electron count must be non-negative, got $(nelec_σ)")))
    iszero(nelec_σ % g) ||
        throw(ArgumentError(@msg("scf: $(nelec_σ) electrons cannot fill orbitals of occupation $(g)")))
    nocc = nelec_σ ÷ g
    nocc <= n || throw(ArgumentError(@msg("scf: $(nocc) occupied orbitals exceed the $(n) orbitals")))
    all(isfinite, ε) || throw(NumericalError(@msg("occupations! needs finite orbital energies")))
    smearing = options.smearing
    smearing === :none && return _integer_occupations!(occ, ε, nocc, g)
    if iszero(nelec_σ)
        fill!(occ, zero(T))
        return zero(T)
    end
    w = options.smearing_width
    μ = _fermi_level(smearing, ε, nelec_σ, g, w)
    mTS = _smeared_terms(smearing, ε, μ, w, g, occ)
    _fix_count!(occ, nelec_σ, g)
    return mTS
end

# Smeared occupations sum to the electron count to rounding; the bisection alone leaves an error of
# one ulp of μ times dN/dμ. The correction `occ_i += g f_i (1 − f_i) δ`, `δ = (n − Σ occ)/(g Σ f(1 − f))`,
# is one Newton step in μ for Fermi–Dirac smearing, where df/dμ = f(1 − f)/w; for Gaussian smearing
# it is a weighting that keeps 0 ≤ f ≤ 1 and fixes the sum, not the exact df/dμ. It is skipped when
# Σ f(1 − f) = 0, where every f is 0 or 1 and the sum is already exact.
function _fix_count!(occ::AbstractVector{T}, nelec::Int, g::Int) where {T}
    t = zero(T)
    v = zero(T)
    for o in occ
        f = o / g
        t += o
        v += f * (1 - f)
    end
    iszero(v) && return occ
    δ = (nelec - t) / (g * v)
    for i in eachindex(occ)
        f = occ[i] / g
        occ[i] += g * f * (1 - f) * δ
    end
    return occ
end

# `g` on the `nocc` lowest energies, equal ones in the order of their index, and zero elsewhere.
function _integer_occupations!(occ::AbstractVector{T}, ε::AbstractVector{T}, nocc::Int, g::Int) where {T}
    n = length(ε)
    e0, o0 = firstindex(ε) - 1, firstindex(occ) - 1
    for k in 1:n
        εk = ε[e0 + k]
        rank = 0
        for j in 1:n
            εj = ε[e0 + j]
            rank += (εj < εk) | ((εj == εk) & (j < k))
        end
        occ[o0 + k] = rank < nocc ? T(g) : zero(T)
    end
    return zero(T)
end

# The fraction `f` of an orbital at `x = (ε − μ)/w`.
@inline _fraction(smearing::Symbol, x) = smearing === :gaussian ? _gaussian(x) : _fermi_dirac(x)[1]

@inline _gaussian(x) = erfc(x) / 2

# The Fermi–Dirac `f = 1/(1 + e^x)` and `1 − f`, both from `e^{−|x|}`, which does not overflow, so
# each keeps its relative accuracy where it is small.
@inline function _fermi_dirac(x)
    e = x > 0 ? exp(-x) : exp(x)
    p, q = inv(1 + e), e / (1 + e)
    return x > 0 ? (q, p) : (p, q)
end

# The electron count `Σ_i g f_i` at the Fermi level μ.
function _electron_count(smearing::Symbol, ε::AbstractVector{T}, μ::T, w::T, g::Int) where {T}
    s = zero(T)
    for e in ε
        s += _fraction(smearing, (e - μ) / w)
    end
    return T(g) * s
end

# The Fermi level of `nelec ≥ 1` electrons by bisection on `[min ε − c, max ε + c]`, `c = 40w + 1`,
# until the count at the midpoint is `nelec` or the midpoint is an end of the bracket. A count that
# is `nelec` exactly stops the bisection inside a range of such μ (a gap far wider than w), where the
# occupations round to exactly `g` and 0; bisecting on would end at the edge of that range, where
# the highest occupied orbital holds one rounding less than `g`. The bracket:
# at the lower end every `(ε − μ)/w` is at least `40 + 1/w`, so the count is below `g n e^{−40}`, and
# at the upper end above `g n (1 − e^{−40})`. The bracket is checked, since rounding can lose `c`.
function _fermi_level(smearing::Symbol, ε::AbstractVector{T}, nelec::Int, g::Int, w::T) where {T}
    εmin, εmax = extrema(ε)
    c = 40 * w + 1
    lo, hi = εmin - c, εmax + c
    N = T(nelec)
    (isfinite(lo) && isfinite(hi) && _electron_count(smearing, ε, lo, w, g) <= N <= _electron_count(smearing, ε, hi, w, g)) ||
        throw(NumericalError(@msg("the Fermi level is not bracketed by [$(Float64(lo)), $(Float64(hi))] for $(nelec) electrons")))
    m = lo / 2 + hi / 2
    while lo < m < hi
        n = _electron_count(smearing, ε, m, w, g)
        n == N && break
        n < N ? (lo = m) : (hi = m)
        m = lo / 2 + hi / 2
    end
    return m
end

# The occupations `g f_i` at the Fermi level μ into `occ`, and the entropy term −TS. Generic in the
# element types, so the orbital energies can be carried as Taylor numbers.
function _smeared_terms(smearing::Symbol, ε::AbstractVector, μ, w, g::Int, occ::AbstractVector)
    e0, o0 = firstindex(ε) - 1, firstindex(occ) - 1
    s = zero(eltype(occ))
    for k in 1:length(ε)
        x = (ε[e0 + k] - μ) / w
        if smearing === :gaussian
            occ[o0 + k] = g * _gaussian(x)
            s += exp(-x * x)
        else
            f, fb = _fermi_dirac(x)
            occ[o0 + k] = g * f
            s += _xlogx(f) + _xlogx(fb)
        end
    end
    return smearing === :gaussian ? -(w / (2 * sqrt(oftype(w, π)))) * g * s : w * g * s
end

# x ln x, zero at x = 0.
_xlogx(x) = iszero(x) ? zero(x) : x * log(x)

"""
    density!(P, C, occ, ws::EigenWorkspace{T}) -> P

The density `P = Σ_k occ[k] C[:, k] C[:, k]ᵀ` of the orbitals in the columns of `C` with
occupations `occ`. Each entry of the lower triangle is the sum, in ascending `k`, of
`(occ[k] C[j, k]) C[i, k]` (`muladd`), started from zero, and is mirrored onto the upper triangle,
so `P` is exactly symmetric. The arithmetic is the same for every occupation, integer or fractional,
and for every array type; an orbital with zero occupation adds nothing and its column is not read.
The products of the occupied columns with their occupations are written into `ws.B`; when `C` is a
`Matrix` whose leading columns are the occupied ones, `C` is read in place, otherwise the occupied
columns are copied through the axes of `C` into `ws.A`. The entries are summed in register tiles of
up to 8 × 4. `P` and `occ` are indexed through their axes. Allocates nothing. `P` and `C` must not
share memory with each other or with `ws.A` or `ws.B`.

Throws a `DimensionMismatch` when `P` is not `ws.n × ws.n`, when `C` does not have `ws.n` rows or
has more than `ws.n` columns, or when `occ` does not have one entry per column of `C`, an
`ArgumentError` when `Base.mightalias` finds `P` and `C`, or either and `ws.A` or `ws.B`, sharing
memory (it compares the parent arrays, so views of one array count as sharing), and a
`NumericalError` when `occ` or an occupied column of `C` has a non-finite entry.
"""
function density!(P::AbstractMatrix{T}, C::AbstractMatrix{T}, occ::AbstractVector{T}, ws::EigenWorkspace{T}) where {T}
    n = ws.n
    _check_square(P, n, "density!", "P")
    size(C, 1) == n || throw(DimensionMismatch(@msg("scf: density! needs C with $(n) rows, got $(size(C, 1))")))
    m = size(C, 2)
    m <= n || throw(DimensionMismatch(@msg("scf: density! needs C with at most $(n) columns, got $(m)")))
    length(occ) == m ||
        throw(DimensionMismatch(@msg("scf: density! needs occ of length $(m) (the columns of C), got $(length(occ))")))
    _check_no_alias(P, C, ws)
    q, leading = _occupied_count(occ)
    rp, cp = first(axes(P, 1)) - 1, first(axes(P, 2)) - 1
    if leading && C isa Matrix{T}
        _scaled_columns!(ws.B, C, occ, q)
        _density_lower!(P, C, ws.B, q, rp, cp)
    else
        _occupied_columns!(ws.A, ws.B, C, occ)
        _density_lower!(P, ws.A, ws.B, q, rp, cp)
    end
    return P
end

# The number of nonzero occupations and whether they are the leading ones. Throws a
# `NumericalError` when an occupation is not finite.
function _occupied_count(occ::AbstractVector{T}) where {T}
    q, last = 0, 0
    finite = true
    for (k, o) in enumerate(occ)
        finite &= isfinite(o)
        if !iszero(o)
            q += 1
            last = k
        end
    end
    finite || throw(NumericalError(@msg("density! needs finite occupations and occupied orbital coefficients")))
    return q, last == q
end

# The leading q columns of `C` times their occupations into `B`. Throws a `NumericalError` when an
# entry of those columns is not finite.
function _scaled_columns!(B::Matrix{T}, C::Matrix{T}, occ::AbstractVector{T}, q::Int) where {T}
    o0 = firstindex(occ) - 1
    finite = true
    for r in 1:q
        o = occ[o0 + r]
        b, cr = view(B, :, r), view(C, :, r)
        for i in eachindex(b, cr)
            x = cr[i]
            finite &= isfinite(x)
            b[i] = o * x
        end
    end
    finite || throw(NumericalError(@msg("density! needs finite occupations and occupied orbital coefficients")))
    return nothing
end

# The columns k of `C` with `occ[k] ≠ 0`, in ascending k, into the leading columns of `A`, and the
# same columns times `occ[k]` into `B`. Throws a `NumericalError` when an entry of a copied column is
# not finite.
function _occupied_columns!(A::Matrix{T}, B::Matrix{T}, C::AbstractMatrix{T}, occ::AbstractVector{T}) where {T}
    rc, cc = first(axes(C, 1)) - 1, first(axes(C, 2)) - 1
    o0 = firstindex(occ) - 1
    q = 0
    finite = true
    for k in 1:size(C, 2)
        o = occ[o0 + k]
        iszero(o) && continue
        q += 1
        a, b, ck = view(A, :, q), view(B, :, q), view(C, (rc + 1):(rc + size(A, 1)), cc + k)
        for i in eachindex(a, b, ck)
            x = ck[i]
            finite &= isfinite(x)
            a[i] = x
            b[i] = o * x
        end
    end
    finite || throw(NumericalError(@msg("density! needs finite occupations and occupied orbital coefficients")))
    return nothing
end

# The lower triangle of `P` and its mirror image from the q orbital columns of `A` and the same
# columns times their occupations, `B`: column blocks j:j+3 in register tiles, then the triangle of
# the last n mod 4 columns one entry at a time.
function _density_lower!(P::AbstractMatrix{T}, A::Matrix{T}, B::Matrix{T}, q::Int, rp::Int, cp::Int) where {T}
    n = size(A, 1)
    j = 1
    while j + 3 <= n
        _density_block!(P, A, B, j, q, rp, cp)
        j += 4
    end
    for jj in j:n, i in jj:n
        s = zero(T)
        for r in 1:q
            s = muladd(B[jj, r], A[i, r], s)
        end
        P[rp + i, cp + jj] = s
        P[rp + jj, cp + i] = s
    end
    return nothing
end

# Columns j:j+3 of the lower triangle (j + 3 ≤ n) in register tiles. The first holds the 4 × 4
# diagonal block: rows j:j+7 when there are 8, else rows j:j+3. Below it come tiles of 8 rows, the
# last of them ending at row n (it may overlap the one before, whose entries it writes again);
# fewer rows take tiles of 4 or 2. Every tile after the first starts at row j + 3 or later.
function _density_block!(P::AbstractMatrix{T}, A::Matrix{T}, B::Matrix{T}, j::Int, q::Int, rp::Int, cp::Int) where {T}
    n = size(A, 1)
    if j + 7 <= n
        _store_diagonal!(P, _density_tile(A, B, j, j, q, Val(8)), j, rp, cp)
        i = j + 8
    else
        _store_diagonal!(P, _density_tile(A, B, j, j, q, Val(4)), j, rp, cp)
        i = j + 4
    end
    while i + 7 <= n
        _store_tile!(P, _density_tile(A, B, i, j, q, Val(8)), i, j, rp, cp)
        i += 8
    end
    i > n && return nothing
    if n - 7 >= j + 3
        _store_tile!(P, _density_tile(A, B, n - 7, j, q, Val(8)), n - 7, j, rp, cp)
    elseif n - i + 1 >= 3
        n - i + 1 > 4 && _store_tile!(P, _density_tile(A, B, i, j, q, Val(4)), i, j, rp, cp)
        _store_tile!(P, _density_tile(A, B, n - 3, j, q, Val(4)), n - 3, j, rp, cp)
    else
        _store_tile!(P, _density_tile(A, B, n - 1, j, q, Val(2)), n - 1, j, rp, cp)
    end
    return nothing
end

# Rows i:i+R-1 of columns j:j+3: `c[s][t] = Σ_r B[j+s−1, r] A[i+t−1, r]` (`muladd`, ascending r,
# from zero), kept in registers through the whole sum. The whole region the tile reads is checked
# once on entry and the reads inside it are `@inbounds`. LLVM does not hoist the per-read checks out
# of the loop, nor does it drop them for per-tile views iterated over their own axes or after an
# explicit `checkbounds`; on a Zen 5 core at 2 GHz (n = 66, 21 occupied) they cost `density!` 9.5 µs
# against 5.5 µs with the region checks, and 3.0 µs against 2.2 µs on an Apple M-series core.
# `muladd` may be fused or not depending on the code around it, so the same tile can round
# differently in the specializations of the caller for different `P` types; `fma` would pin the
# rounding but makes `density!` 15 to 40 % slower on the Apple core. The tile and store code below
# is written so that every array type gets results `==` to those of a `Matrix` (test item
# "orthogonal: generic indexing", run with `--check-bounds=yes`).
@inline function _density_tile(A::Matrix{T}, B::Matrix{T}, i::Int, j::Int, q::Int, ::Val{R}) where {T, R}
    checkbounds(A, i:(i + R - 1), 1:q)
    checkbounds(B, j:(j + 3), 1:q)
    z = ntuple(_ -> zero(T), Val(R))
    c = (z, z, z, z)
    for r in 1:q
        x = ntuple(t -> @inbounds(A[i + t - 1, r]), Val(R))
        y = ntuple(s -> @inbounds(B[j + s - 1, r]), Val(4))
        c = _tile_step(c, x, y)
    end
    return c
end

# One term of the sums of a tile: `c[s] .+= y[s] .* x` (`muladd`).
@inline _tile_step(c::NTuple{4, NTuple{R, T}}, x::NTuple{R, T}, y::NTuple{4, T}) where {R, T} =
    ntuple(s -> muladd.(y[s], x, c[s]), Val(4))

# A tile at rows i ≥ j + 3, wholly on or below the diagonal, into `P`: rows i:i+R−1 of each column
# j+s−1 and, mirrored, rows j:j+3 of each column i+t−1, each a contiguous segment of a column.
# Both blocks are checked once on entry, the writes inside them are not.
@inline function _store_tile!(P::AbstractMatrix{T}, c::NTuple{4, NTuple{R, T}}, i::Int, j::Int, rp::Int, cp::Int) where {T, R}
    checkbounds(P, (rp + i):(rp + i + R - 1), (cp + j):(cp + j + 3))
    checkbounds(P, (rp + j):(rp + j + 3), (cp + i):(cp + i + R - 1))
    for s in 1:4, t in 1:R
        @inbounds P[rp + i + t - 1, cp + j + s - 1] = c[s][t]
    end
    for t in 1:R, s in 1:4
        @inbounds P[rp + j + s - 1, cp + i + t - 1] = c[s][t]
    end
    return nothing
end

# The tile at rows j:j+R−1 of columns j:j+3, R = 4 or 8: in its 4 × 4 diagonal block, entry (t, s)
# with t ≥ s is `c[s][t]` and the entry (s, t) above the diagonal is its mirror image; rows j+4:j+7
# lie wholly below the diagonal. The 16 entries are written as explicit tuple assignments: the same
# stores written as a loop over (s, t) choosing `c[s][t]` or `c[t][s]` made one diagonal entry of a
# padded-view `P` differ by one rounding from that of a `Matrix` under `--check-bounds=yes`.
@inline function _store_diagonal!(P::AbstractMatrix{T}, c::NTuple{4, NTuple{R, T}}, j::Int, rp::Int, cp::Int) where {T, R}
    checkbounds(P, (rp + j):(rp + j + 3), (cp + j):(cp + j + 3))
    c1, c2, c3, c4 = c
    r, k = rp + j, cp + j
    @inbounds P[r, k], P[r + 1, k], P[r + 2, k], P[r + 3, k] = c1[1], c1[2], c1[3], c1[4]
    @inbounds P[r, k + 1], P[r + 1, k + 1], P[r + 2, k + 1], P[r + 3, k + 1] = c1[2], c2[2], c2[3], c2[4]
    @inbounds P[r, k + 2], P[r + 1, k + 2], P[r + 2, k + 2], P[r + 3, k + 2] = c1[3], c2[3], c3[3], c3[4]
    @inbounds P[r, k + 3], P[r + 1, k + 3], P[r + 2, k + 3], P[r + 3, k + 3] = c1[4], c2[4], c3[4], c4[4]
    R == 8 && _store_tile!(P, map(x -> (x[5], x[6], x[7], x[8]), c), j + 4, j, rp, cp)
    return nothing
end

# `density!` writes `P`, `ws.A` and `ws.B` while it reads `C`.
function _check_no_alias(P::AbstractMatrix, C::AbstractMatrix, ws::EigenWorkspace)
    Base.mightalias(P, C) && throw(ArgumentError("scf: density! needs P and C that do not share memory"))
    (Base.mightalias(P, ws.A) || Base.mightalias(P, ws.B) || Base.mightalias(C, ws.A) || Base.mightalias(C, ws.B)) &&
        throw(ArgumentError("scf: density! needs P and C that do not share memory with ws.A or ws.B"))
    return nothing
end
