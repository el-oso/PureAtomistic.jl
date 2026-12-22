# Velocity autocorrelation function and its cosine transform, the velocity spectrum.

"""
    vacf(frames; masses, max_lag, dt = nothing) -> (lag_fs, c)

The mass-weighted velocity autocorrelation function of `frames` for lags `0, 1, …, max_lag` frames, as new vectors of
lags (fs) and values; see [`vacf!`](@ref). The buffer it allocates holds the velocities once: `24 n nframes` bytes in
Float64, a third of what the frames hold in positions, velocities and forces.
"""
function vacf(frames; masses::AbstractVector, max_lag::Integer, dt = nothing)
    idx = eachindex(frames)
    isempty(idx) && throw(ArgumentError("pureatomistic: vacf has no frames"))
    T = float(eltype(frames[first(idx)].velocities))
    L = max(Int(max_lag), 0)
    return vacf!(Vector{T}(undef, L + 1), Vector{T}(undef, L + 1), Vector{T}(undef, 3 * length(masses) * length(idx)), frames; masses, dt)
end

"""
    vacf!(lag_fs, c, work, frames; masses, dt = nothing) -> (lag_fs, c)

The mass-weighted velocity autocorrelation function of `frames`, normalized to 1 at lag 0:

    c(τ) = C(τ) / C(0),   C(τ) = ⟨Σ_a m_a v_a(t)·v_a(t + τ)⟩_t,

for the lags `τ = 0, 1, …, L` frames with `L = length(c) - 1 ≥ 1`. The average of each lag runs over all
`nframes - τ` time origins that have a frame `τ` later. `lag_fs` receives `τ · Δt`; it and `c` are 1-based
and of one length. `masses` holds one mass per atom, none negative, on the atom axis of the velocities; only
their ratios matter. The scratch `work` is a 1-based vector of at least `3 n nframes` numbers: the weighted
velocities are copied into it, and every lag is one sum over contiguous memory.

`frames` is any collection with `eachindex` and `getindex` whose elements have `velocities` (`3 × n`, a
vector of `System`s or `Frame`s, or a `TrajectoryReader`), with the same axes in every frame. The frame
times are taken as in [`msd!`](@ref): each frame's `time` (fs), evenly spaced, or `dt` apart. Throws an
`ArgumentError` for frames without velocities, for no more frames than the largest lag, when every velocity is
zero and when the average at lag 0 is not finite, and a `DimensionMismatch` for arrays that do not match.
Allocates nothing for frames that are already in memory; a `TrajectoryReader` reads every frame twice.
"""
function vacf!(lag_fs::AbstractVector, c::AbstractVector, work::AbstractVector, frames; masses::AbstractVector, dt = nothing)
    Base.require_one_based_indexing(lag_fs, c, work)
    length(lag_fs) == length(c) ||
        throw(DimensionMismatch(lazy"pureatomistic: lag_fs has length $(length(lag_fs)), c $(length(c))"))
    L = length(c) - 1
    L >= 1 || throw(ArgumentError(lazy"pureatomistic: vacf! needs at least 2 lags, got $(length(c))"))
    isnothing(dt) || dt > 0 || throw(ArgumentError(lazy"pureatomistic: dt must be positive, got $dt"))
    idx = eachindex(frames)
    nf = length(idx)
    nf > L || throw(ArgumentError(lazy"pureatomistic: vacf! has $nf frames, too few for a lag of $L frames"))
    T = float(eltype(c))
    Δt = _check_velocity_frames(T, frames, masses, dt)
    _lagged_products!(c, work, frames, masses)
    c0 = T(c[1])
    isfinite(c0) || throw(ArgumentError(lazy"pureatomistic: the average of the squared velocities is $c0"))
    c0 > 0 || throw(ArgumentError("pureatomistic: every velocity is zero, so the autocorrelation function has no normalization"))
    for τ in 0:L
        c[τ + 1] = T(c[τ + 1]) / c0
        lag_fs[τ + 1] = τ * Δt
    end
    return (lag_fs = lag_fs, c = c)
end

# `c[τ + 1] = ⟨Σ_a m_a v_a(t)·v_a(t + τ)⟩_t` for every lag of `c`. The numbers `x = √m_a v_a(t)` are copied frame
# after frame into `work`, so lag τ is the sum of the products `x_i x_{i + 3nτ}`.
function _lagged_products!(c::AbstractVector, work::AbstractVector, frames, masses::AbstractVector)
    T = float(eltype(c))
    n, nf = 3 * length(masses), length(eachindex(frames))
    length(work) >= n * nf ||
        throw(DimensionMismatch(lazy"pureatomistic: work has length $(length(work)), vacf! needs $(n * nf) for $nf frames"))
    k = 0
    for t in eachindex(frames)
        v = frames[t].velocities
        for a in axes(v, 2)
            w = sqrt(T(masses[a]))
            for i in axes(v, 1)
                work[k += 1] = w * T(v[i, a])
            end
        end
    end
    for τ in 0:(length(c) - 1)
        c[τ + 1] = _shifted_dot(T, work, n * τ, n * (nf - τ)) / (nf - τ)
    end
    return c
end

# Σ x[i] x[i + shift] over i = 1 … n. The bounds are checked once for the whole loop, which vectorizes only
# without a check per element.
function _shifted_dot(::Type{T}, x::AbstractVector, shift::Int, n::Int) where {T}
    checkbounds(x, 1:(n + shift))
    s = zero(T)
    @inbounds @simd for i in 1:n
        s += T(x[i]) * T(x[i + shift])
    end
    return s
end

# Checks that every frame has the velocities of the first one's axes, one column per mass, at evenly
# spaced times, and returns the time between two frames.
function _check_velocity_frames(::Type{T}, frames, masses, dt) where {T}
    idx = eachindex(frames)
    v1 = frames[first(idx)].velocities
    size(v1, 1) == 3 || throw(ArgumentError(lazy"pureatomistic: velocities need 3 rows, got $(size(v1, 1))"))
    size(v1, 2) == 0 && throw(ArgumentError("pureatomistic: these frames carry no velocities"))
    axes(masses, 1) == axes(v1, 2) ||
        throw(DimensionMismatch(lazy"pureatomistic: masses axes $(axes(masses)) differ from the atom axis $(axes(v1, 2))"))
    all(>=(0), masses) || throw(ArgumentError("pureatomistic: the masses must not be negative"))
    t_prev, Δt = zero(T), zero(T)
    for (n, k) in enumerate(idx)
        f = frames[k]
        axes(f.velocities) == axes(v1) ||
            throw(DimensionMismatch(lazy"pureatomistic: frame $k has velocities $(axes(f.velocities)), frame 1 $(axes(v1))"))
        t = T(_frame_time(f, n, dt))
        if n == 2
            Δt = t - t_prev
            Δt > 0 || throw(ArgumentError(lazy"pureatomistic: frame times must increase, got $t after $t_prev"))
        elseif n > 2
            abs(t - t_prev - Δt) <= 8 * eps(T) * max(abs(t), Δt) ||
                throw(ArgumentError(lazy"pureatomistic: frame times are not evenly spaced: $t after $t_prev, interval $Δt"))
        end
        t_prev = t
    end
    return Δt
end

# The speed of light in cm/fs: a wavenumber ν̃ (cm⁻¹) has the frequency c ν̃ (1/fs).
const _LIGHT_CM_PER_FS = 2.99792458e-5

# The cosines of a transform are advanced by a three-term recurrence and computed afresh every
# `_COSINE_RESTART` lags, which bounds the growth of its rounding error.
const _COSINE_RESTART = 64

"""
    velocity_spectrum(wavenumbers, lag_fs, c; window = :hann) -> I

The spectrum of [`velocity_spectrum!`](@ref) in a new array with the axes of `wavenumbers`.
"""
velocity_spectrum(wavenumbers::AbstractVector, lag_fs::AbstractVector, c::AbstractVector; window::Symbol = :hann) =
    velocity_spectrum!(similar(wavenumbers, float(promote_type(eltype(c), eltype(lag_fs)))), wavenumbers, lag_fs, c; window)

"""
    velocity_spectrum!(I, wavenumbers, lag_fs, c; window = :hann) -> I

The cosine transform of the autocorrelation function `c` at the lags `lag_fs` ([`vacf!`](@ref)), at each of
`wavenumbers` (cm⁻¹):

    I(ν̃) = Δt Σ_k w_k h_k c_k cos(2π c₀ ν̃ k Δt),   k = 0 … n,   n = length(c) - 1,

with the trapezoidal weights `w = 1/2` at both ends and 1 between them, the speed of light `c₀` and the
window `h_k = (1 + cos(π k / (n + 1))) / 2` (`window = :hann`), which would reach 0 one lag after the
last, or `h_k = 1` (`window = :none`). The result is in fs. The peaks of a harmonic motion lie at its
wavenumbers and are about `1 / (c₀ n Δt)` wide. The window lowers the side lobes of the finite length, which
can be negative; negative values are returned as computed.

`I` has the axes of `wavenumbers`, `c` those of `lag_fs`, which must start at 0 and be evenly spaced, with at
least 2 lags. Allocates nothing.
"""
function velocity_spectrum!(I::AbstractVector, wavenumbers::AbstractVector, lag_fs::AbstractVector, c::AbstractVector; window::Symbol = :hann)
    axes(I) == axes(wavenumbers) ||
        throw(DimensionMismatch(lazy"pureatomistic: the spectrum has axes $(axes(I)), the wavenumbers $(axes(wavenumbers))"))
    axes(c) == axes(lag_fs) ||
        throw(DimensionMismatch(lazy"pureatomistic: the autocorrelation function has axes $(axes(c)), the lags $(axes(lag_fs))"))
    window === :hann || window === :none ||
        throw(ArgumentError(lazy"pureatomistic: unknown window :$window (expected :hann or :none)"))
    T = float(promote_type(eltype(I), eltype(c), eltype(lag_fs)))
    Δt = _check_lags(T, lag_fs)
    # Half turns per lag: cospi(2 c₀ ν̃ Δt k).
    for (i, j) in zip(eachindex(I), eachindex(wavenumbers))
        I[i] = Δt * _windowed_cosine_sum(T, c, 2 * T(_LIGHT_CM_PER_FS) * T(wavenumbers[j]) * Δt, window === :hann)
    end
    return I
end

function _check_lags(::Type{T}, lag_fs::AbstractVector) where {T}
    n = length(lag_fs) - 1
    n >= 1 || throw(ArgumentError(lazy"pureatomistic: a spectrum needs at least 2 lags, got $(n + 1)"))
    k0 = firstindex(lag_fs)
    Δt = T(lag_fs[k0 + 1])
    # The lags carry the rounding error of their own type.
    ϵ = T(eps(float(eltype(lag_fs))))
    iszero(lag_fs[k0]) && Δt > 0 || throw(ArgumentError("pureatomistic: the lags must start at 0 and increase"))
    for k in 2:n
        abs(T(lag_fs[k0 + k]) - k * Δt) <= 8 * ϵ * k * Δt ||
            throw(ArgumentError(lazy"pureatomistic: the lags are not evenly spaced: lag $k is $(lag_fs[k0 + k]) fs at an interval of $Δt fs"))
    end
    return Δt
end

# Σ_k w_k h_k c_k cos(π x k) with the trapezoidal weights w and, when `hann`, the window h.
function _windowed_cosine_sum(::Type{T}, c::AbstractVector, x::T, hann::Bool) where {T}
    n = length(c) - 1
    k0 = firstindex(c)
    y = hann ? inv(T(n + 1)) : zero(T)
    s = zero(T)
    for start in 0:_COSINE_RESTART:n
        # cos(π x k) and cos(π y k) at k = start - 1 and start.
        p0, p1 = cospi(x * (start - 1)), cospi(x * start)
        q0, q1 = cospi(y * (start - 1)), cospi(y * start)
        tx, ty = 2 * cospi(x), 2 * cospi(y)
        for k in start:min(start + _COSINE_RESTART - 1, n)
            w = k == 0 || k == n ? T(0.5) : one(T)
            s += w * (1 + q1) / 2 * T(c[k0 + k]) * p1
            p0, p1 = p1, tx * p1 - p0
            q0, q1 = q1, ty * q1 - q0
        end
    end
    return s
end
