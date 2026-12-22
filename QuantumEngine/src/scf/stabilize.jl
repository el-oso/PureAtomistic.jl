# The oracle's mixing schedule, damping, level shift and stabilizer of a self-consistent field run.

"""
    Stabilizer{T}()

The convergence-stabilizer record of a run: `sign_flips`, the count of consecutive sign changes of
the energy change ΔE, and `last_sign` (−1, 0 or +1), the sign of the last ΔE that counted;
`jumps` and `oscillations`, the trigger counts; `damping` and `shift`, the damping and level shift
the stabilizer adds. Every field starts at zero. [`scf_step!`](@ref) updates `sign_flips` and
`last_sign` by the oracle's rule, which only a ΔE of an iteration after the second (0-based
`iter > 1`) with `|ΔE| > 1e-9` changes: +1 when its sign differs from a nonzero `last_sign`,
otherwise reset to 0, and `last_sign` set to its sign. [`stabilize!`](@ref) sets the other fields.
"""
mutable struct Stabilizer{T}
    sign_flips::Int
    last_sign::Int
    jumps::Int
    oscillations::Int
    damping::T
    shift::T
end

Stabilizer{T}() where {T} = Stabilizer{T}(0, 0, 0, 0, zero(T), zero(T))

# The smallest |ΔE| (Ha) that updates the sign-flip count, the oracle's constant.
const SIGN_FLIP_MIN_DE = 1.0e-9

# The oracle's stabilizer constants: per trigger the damping grows by 0.15 up to 0.9 and the level
# shift by 0.1 Ha up to 2.0 Ha; the relative energy jump that triggers is at most 0.01, and it is
# measured only against a previous energy above 1e-10 Ha in magnitude.
const STAB_DAMPING_STEP = 0.15
const STAB_DAMPING_MAX = 0.9
const STAB_SHIFT_STEP = 0.1
const STAB_SHIFT_MAX = 2.0
const STAB_JUMP_MAX = 0.01
const STAB_MIN_E_OLD = 1.0e-10

# The oracle's oscillation shift: 0.20 Ha while `sign_flips ≥ 8` and `|ΔE| > 0.1` Ha.
const OSCILLATION_SHIFT = 0.2
const OSCILLATION_FLIPS = 8
const OSCILLATION_MIN_DE = 0.1

# The sign-flip rule of `Stabilizer` for the energy change `dE` of the 0-based iteration `iter`.
function _count_sign_flip!(s::Stabilizer{T}, iter::Int, dE::T) where {T}
    if iter > 1 && abs(dE) > T(SIGN_FLIP_MIN_DE)
        sgn = dE > 0 ? 1 : -1
        s.sign_flips = (s.last_sign != 0 && sgn != s.last_sign) ? s.sign_flips + 1 : 0
        s.last_sign = sgn
    end
    return s
end

# Whether the oscillation shift applies: `sign_flips ≥ 8` and `|ΔE| > 0.1` Ha.
_oscillating(s::Stabilizer{T}, dE::T) where {T} = s.sign_flips >= OSCILLATION_FLIPS && abs(dE) > T(OSCILLATION_MIN_DE)

# The level shift of an iteration, the three parts added in this order: the configured shift, the
# oscillation shift and the stabilizer's.
_total_shift(o::SCFOptions{T}, s::Stabilizer{T}, oscillating::Bool) where {T} =
    o.level_shift + (oscillating ? T(OSCILLATION_SHIFT) : zero(T)) + s.shift

"""
    _total_damping(options::SCFOptions{T}, stab::Stabilizer{T}) -> T

The damping of an iteration. While the stabilizer has added nothing (`stab.damping == 0`) it is
`options.damping` as given, any value the options accept (`[0, 1)`) included. Once the stabilizer
has added damping it is `min(options.damping + stab.damping, 0.9)`: the cap bounds what the
stabilizer adds, so a configured `options.damping > 0.9` is lowered to 0.9 by the first trigger,
as the oracle's `current_damping = min(current_damping + 0.15, 0.9)` lowers it.
"""
_total_damping(o::SCFOptions{T}, s::Stabilizer{T}) where {T} =
    s.damping > 0 ? min(o.damping + s.damping, T(STAB_DAMPING_MAX)) : o.damping

"""
    stabilize!(stab::Stabilizer{T}, diis::NTuple{N, DIIS{T}}, E::T, E_old::T, iter::Int, options::SCFOptions{T}) -> stab

The oracle's convergence stabilizer after the energy `E` of the 0-based iteration `iter`, `E_old`
that of the iteration before. It triggers on

- an energy jump: with DIIS on (`options.diis ≠ :none`), from iteration 6 on (`iter > 5`) and
  `|E_old| > 1e-10`, a rise of the energy with `(E − E_old) / |E_old|` above
  `min(options.diis_reset_threshold, 0.01)`; a fall, however large, is progress and does not trigger;
- an oscillation: `stab.sign_flips ≥ 2` from iteration 6 on.

A trigger keeps the newest 4 pairs of every DIIS in `diis` when `sign_flips > 3` and the newest 6
otherwise (`reset!`), sets `sign_flips` to 0, counts one jump (every trigger) and, for an
oscillation, one oscillation, raises `stab.damping` by 0.15 up to 0.9 and, when `options.robust`,
more than 2 jumps or any oscillation, `stab.shift` by 0.1 Ha up to 2.0 Ha. Neither is lowered again: some
restricted open-shell Kohn–Sham runs oscillate anew without them. Allocates nothing.
"""
function stabilize!(
        stab::Stabilizer{T}, diis::NTuple{N, DIIS{T}}, E::T, E_old::T, iter::Int, o::SCFOptions{T},
    ) where {N, T}
    jump = (iter > 5 && abs(E_old) > T(STAB_MIN_E_OLD)) ? (E - E_old) / abs(E_old) : zero(T)
    jumping = o.diis !== :none && jump > min(o.diis_reset_threshold, T(STAB_JUMP_MAX))
    oscillating = stab.sign_flips >= 2 && iter > 5
    (jumping || oscillating) || return stab
    keep = stab.sign_flips > 3 ? 4 : 6
    for d in diis
        reset!(d, keep)
    end
    stab.sign_flips = 0
    stab.jumps += 1
    oscillating && (stab.oscillations += 1)
    stab.damping = min(stab.damping + T(STAB_DAMPING_STEP), T(STAB_DAMPING_MAX))
    if o.robust || stab.jumps > 2 || stab.oscillations > 0
        stab.shift = min(stab.shift + T(STAB_SHIFT_STEP), T(STAB_SHIFT_MAX))
    end
    return stab
end

"""
    mix!(Fp::Matrix{T}, F::Matrix{T}, H::Matrix{T}, iter::Int, attempted::Bool, used::Bool, d::T = zero(T)) -> Fp

The Fock mixing for the 0-based iteration `iter`, in place: `Fp` holds the previous mixed Fock
matrix on entry and the new one on return. `F` is the Fock matrix of the iteration, or its DIIS
extrapolation when `used`; `attempted` says that DIIS tried to extrapolate this iteration.

With the damping `d = 0`, the oracle's schedule: entry by entry, with `F_m = ½F + ½Fp` when the
extrapolation was attempted and failed and `F_m = F` otherwise, the result is `½F_m + ½H` at
iteration 0, `F_m` when the extrapolation was used, `0.7F_m + 0.3Fp` at iterations 1 and 2, and
`½F_m + ½Fp` after them. With `d > 0` the result is `(1 − d)F + d Fp` at every iteration. Allocates
nothing.

Throws a `DimensionMismatch` when `Fp`, `F` and `H` do not have the same axes, and an
`ArgumentError` when `d` is not in `[0, 1)`.
"""
function mix!(Fp::Matrix{T}, F::Matrix{T}, H::Matrix{T}, iter::Int, attempted::Bool, used::Bool, d::T = zero(T)) where {T}
    (axes(Fp) == axes(F) && axes(Fp) == axes(H)) ||
        throw(DimensionMismatch(@msg("scf: mix! needs Fp, F and H of one size, got $(size(Fp, 1)) × $(size(Fp, 2)), $(size(F, 1)) × $(size(F, 2)) and $(size(H, 1)) × $(size(H, 2))")))
    zero(T) <= d < one(T) || throw(ArgumentError(@msg("scf: mix! needs a damping in [0, 1), got $(Float64(d))")))
    if d > 0
        e = one(T) - d
        for k in eachindex(Fp, F)
            Fp[k] = e * F[k] + d * Fp[k]
        end
        return Fp
    end
    half, a, b = T(0.5), T(0.7), T(0.3)
    failed = attempted & !used
    for k in eachindex(Fp, F, H)
        fk, pk = F[k], Fp[k]
        fm = failed ? half * fk + half * pk : fk
        Fp[k] = iter == 0 ? half * fm + half * H[k] : used ? fm : iter < 3 ? a * fm + b * pk : half * fm + half * pk
    end
    return Fp
end

"""
    level_shift!(F, Shalf, P, shift::T, ws::EigenWorkspace{T}) -> F

The oracle's level shift in the AO basis, in place: `F += shift · X⁻ᵀ(I − Shalf P Shalf)X⁻¹` with
`X⁻¹ = Shalf = S^{1/2}` (the Löwdin orthogonalizer `X = S^{-1/2}` is symmetric), so in the
orthogonal basis `XᵀFX` gains `shift (I − Shalf P Shalf)`. With a total density `P` (orbital
occupation 2, a restricted reference) the occupied orbitals of `P` move by `−shift` and the virtual
ones by `+shift`; with a spin density (occupation 1, one channel of an unrestricted reference) the
occupied ones stay and the virtual ones move by `+shift`. `Shalf` and `P` are copied through their
axes into `ws.V` and `ws.B`, the products are formed in `ws.A` and `ws.B`, and `F` is updated
through its axes, so the arithmetic is the same for every array type. `ws.A`, `ws.B` and `ws.V` are
overwritten. Allocates nothing.

Throws a `DimensionMismatch` when `F`, `Shalf` or `P` does not have `ws.n` rows and columns, an
`ArgumentError` when `Base.mightalias` finds one of them sharing memory with `ws.A`, `ws.B` or
`ws.V`, and a `NumericalError`, before `F` is written, when `shift` is not finite or `F`, `Shalf` or
`P` has a non-finite entry.
"""
function level_shift!(
        F::AbstractMatrix{T}, Shalf::AbstractMatrix{T}, P::AbstractMatrix{T}, shift::T, ws::EigenWorkspace{T},
    ) where {T}
    n = ws.n
    _check_square(F, n, "level_shift!", "F")
    _check_square(Shalf, n, "level_shift!", "Shalf")
    _check_square(P, n, "level_shift!", "P")
    (_shares_ws(F, ws) || _shares_ws(Shalf, ws) || _shares_ws(P, ws)) &&
        throw(ArgumentError("scf: level_shift! needs F, Shalf and P that do not share memory with ws.A, ws.B or ws.V"))
    isfinite(shift) || throw(NumericalError(@msg("level_shift! needs a finite shift, got $(Float64(shift))")))
    iszero(n) && return F
    _all_finite(F) || throw(NumericalError(@msg("level_shift! needs a finite F")))
    A, B, V = ws.A, ws.B, ws.V
    finite = _copy_in!(V, Shalf)
    finite &= _copy_in!(B, P)
    finite || throw(NumericalError(@msg("level_shift! needs a finite Shalf and P")))
    # X⁻ᵀ(I − Shalf P Shalf)X⁻¹ = S − S P S with S = Shalf², three products.
    mul!(A, V, V)
    mul!(V, A, B)
    mul!(B, V, A)
    r0, c0 = first(axes(F, 1)) - 1, first(axes(F, 2)) - 1
    for j in axes(B, 2), i in axes(B, 1)
        F[r0 + i, c0 + j] += shift * (A[i, j] - B[i, j])
    end
    return F
end

_shares_ws(M::AbstractMatrix, ws::EigenWorkspace) =
    Base.mightalias(M, ws.A) || Base.mightalias(M, ws.B) || Base.mightalias(M, ws.V)

# Whether every entry of `A` is finite.
function _all_finite(A::AbstractMatrix)
    finite = true
    for x in A
        finite &= isfinite(x)
    end
    return finite
end
