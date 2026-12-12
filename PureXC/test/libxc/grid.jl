# The oracle grid of the comparison with Libxc, shared by the oracle items and the speed bench.
#
# - ρ: the total density, log-spaced over [1e-10, 1e3] (131 points, 10 per decade).
# - s: the reduced gradient, 0 and 41 points log-spaced over [1e-3, 10] (10 per decade).
# - ζ: the spin polarization, from the set `GRID_ZETA`.
# - α: the meta-GGA's τ above the von Weizsäcker bound, from the set `GRID_ALPHA`.
#
# `near_polarized_points` adds polarized points near full polarization with both channels above
# n_thr: ζ from `NEAR_POLARIZED_ZETA`, ρ from `GRID_RHO`, for a GGA or meta-GGA s from
# `NEAR_POLARIZED_S`, and for a meta-GGA α from `GRID_ALPHA`.
#
# A restricted LDA point is ρ; a restricted GGA point is (ρ, σ) with σ = 4(3π²)^(2/3)·ρ^(8/3)·s².
# A polarized point has the channels ρα = ρ(1 + ζ)/2 and ρβ = ρ(1 − ζ)/2; a polarized GGA point has
# σ_σσ = 4(6π²)^(2/3)·ρσ^(8/3)·s² in each channel (the same s in both) and parallel gradients,
# σαβ = √σαα·√σββ. Each σ is the one at which its channel's reduced gradient equals s. A meta-GGA
# point adds τ to the GGA point: restricted τ = τ^W + α·τ^unif with τ^W = σ/(8ρ) =
# (3π²)^(2/3)·ρ^(5/3)·s²/2 and τ^unif = (3/10)(3π²)^(2/3)·ρ^(5/3); polarized (τα, τβ), each
# channel's τ_σ = τ^W_σ + α·τ^unif_σ formed in the same way from ρσ with (6π²)^(2/3) (the same s and
# α in both), so τ_σ = 0 in an empty channel.
#
# A point is "above" for a set of thresholds (density n_thr, σ floor σ_thr², spin threshold ε_ζ)
# when n ≥ n_thr, every channel n_σ > n_thr (restricted: n/2), every σ_σσ (restricted: σ) is
# above σ_thr², and u± ≥ ε_ζ for u± = 2n_σ/(ρα + ρβ), the factors 1 ± ζ as PureXC forms them
# (`_zeta_parts`); otherwise it is "below". A meta-GGA point is above when, in addition, every τ_σ
# (restricted: τ) is above the functional's τ threshold τ_thr, so that no τ is raised by the τ
# floor. For a sum of functionals a point is above when it is above for every term.

using PureXC: PureXC, Thresholds

const GRID_RHO = exp10.(range(-10, 3; length = 131))
const GRID_S = [0.0; exp10.(range(-3, 1; length = 41))]
const GRID_ZETA = (-1.0, -(1 - eps(1.0)), -0.6, 0.0, 0.25, 0.95, 1 - eps(1.0), 1.0)
const NEAR_POLARIZED_ZETA = (-(1 - 1.0e-6), -(1 - 1.0e-9), -(1 - 1.0e-12), 1 - 1.0e-12, 1 - 1.0e-9, 1 - 1.0e-6)
const NEAR_POLARIZED_S = (0.0, 1.0e-2, 0.1, 1.0, 10.0)
const GRID_ALPHA = (0.01, 0.1, 0.5, 0.9, 0.97, 0.99, 1.0, 1.005, 1.1, 2.0, 5.0, 10.0)
const FAMILIES = (:lda, :gga, :mgga)

_sigma_restricted(n, s) = 4 * cbrt(3π^2)^2 * n^(8 / 3) * s^2
_sigma_channel(nσ, s) = 4 * cbrt(6π^2)^2 * nσ^(8 / 3) * s^2
_tau_restricted(n, s, α) = cbrt(3π^2)^2 * n^(5 / 3) * (s^2 / 2 + 3α / 10)
_tau_channel(nσ, s, α) = cbrt(6π^2)^2 * nσ^(5 / 3) * (s^2 / 2 + 3α / 10)

function _check_family(family)
    family in FAMILIES || throw(ArgumentError("grid: family must be one of $FAMILIES, got $family"))
    return nothing
end

"""
    grid_points(family, spin)

The grid points of a functional family (`:lda`, `:gga` or `:mgga`) and spin case (`:restricted`
or `:polarized`) in Float64. Restricted LDA points are densities; restricted GGA points are
`(ρ, σ)`; restricted meta-GGA points are `(ρ, σ, τ)`; polarized LDA points are `((ρα, ρβ),)`;
polarized GGA points are `((ρα, ρβ), (σαα, σαβ, σββ))`; polarized meta-GGA points are
`((ρα, ρβ), (σαα, σαβ, σββ), (τα, τβ))`.
"""
function grid_points(family::Symbol, spin::Symbol)
    _check_family(family)
    spin in (:restricted, :polarized) || throw(ArgumentError("grid: spin must be :restricted or :polarized, got $spin"))
    if spin === :restricted
        family === :lda && return [(n,) for n in GRID_RHO]
        family === :gga && return [(n, _sigma_restricted(n, s)) for n in GRID_RHO for s in GRID_S]
        return [(n, _sigma_restricted(n, s), _tau_restricted(n, s, α)) for n in GRID_RHO for s in GRID_S for α in GRID_ALPHA]
    end
    return _polarized_points(family, GRID_ZETA, GRID_S)
end

_channels(n, ζ) = (n * (1 + ζ) / 2, n * (1 - ζ) / 2)

function _polarized_points(family, zetas, ss)
    family === :lda && return [(_channels(n, ζ),) for n in GRID_RHO for ζ in zetas]
    gga(n, ζ, s) = begin
        a, b = _channels(n, ζ)
        σa, σb = _sigma_channel(a, s), _sigma_channel(b, s)
        ((a, b), (σa, sqrt(σa) * sqrt(σb), σb))
    end
    family === :gga && return [gga(n, ζ, s) for n in GRID_RHO for ζ in zetas for s in ss]
    pts = Tuple{NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}}[]
    for n in GRID_RHO, ζ in zetas, s in ss
        ρ, σ = gga(n, ζ, s)
        for α in GRID_ALPHA
            push!(pts, (ρ, σ, (_tau_channel(ρ[1], s, α), _tau_channel(ρ[2], s, α))))
        end
    end
    return pts
end

"""
    near_polarized_points(family)

Polarized points of a functional family (`:lda`, `:gga` or `:mgga`) near full polarization, in the
layout of `grid_points(family, :polarized)`: 1 − |ζ| ∈ {1e-6, 1e-9, 1e-12} of either sign, where
1 ∓ ζ formed from the rounded ζ carries a relative error of about eps/(1 − |ζ|), at every ρ of the
grid, for a GGA or meta-GGA at the s of `NEAR_POLARIZED_S`, and for a meta-GGA at every α of
`GRID_ALPHA`. The points below the thresholds are filtered by the caller (`is_above`).
"""
function near_polarized_points(family::Symbol)
    _check_family(family)
    return _polarized_points(family, NEAR_POLARIZED_ZETA, NEAR_POLARIZED_S)
end

"""
    is_above(point, thresholds)

Whether a point of `grid_points` is above the `PureXC.Thresholds` `thresholds`, or above every
element of a tuple of them. A meta-GGA point takes `(; thresholds, tau)` (`thresholds_of` of a
meta-GGA), with `tau` the functional's τ threshold.
"""
is_above(p::Tuple, t::Tuple) = all(x -> is_above(p, x), t)
is_above(p::Tuple{Real}, t::Thresholds) = p[1] >= t.density && p[1] / 2 > t.density
is_above(p::Tuple{Real, Real}, t::Thresholds) = is_above((p[1],), t) && p[2] > t.sigma_floor
function is_above(p::Tuple{NTuple{2, Real}}, t::Thresholds)
    a, b = p[1]
    n = a + b
    return n >= t.density && a > t.density && b > t.density && 2 * a / n >= t.zeta && 2 * b / n >= t.zeta
end
is_above(p::Tuple{NTuple{2, Real}, NTuple{3, Real}}, t::Thresholds) =
    is_above((p[1],), t) && p[2][1] > t.sigma_floor && p[2][3] > t.sigma_floor
is_above(p::Tuple{Real, Real, Real}, t::NamedTuple{(:thresholds, :tau)}) = is_above((p[1], p[2]), t.thresholds) && p[3] > t.tau
is_above(p::Tuple{NTuple{2, Real}, NTuple{3, Real}, NTuple{2, Real}}, t::NamedTuple{(:thresholds, :tau)}) =
    is_above((p[1], p[2]), t.thresholds) && p[3][1] > t.tau && p[3][2] > t.tau

"""
    thresholds_of(f)

The `PureXC.Thresholds` of a functional, or a tuple of those of the terms of an `XC`. For a
meta-GGA, `(; thresholds, tau)` with its τ threshold.
"""
thresholds_of(f::PureXC.XC) = map(t -> thresholds_of(t[2]), f.terms)
thresholds_of(f::PureXC.AbstractFunctional) = f.thresholds
thresholds_of(f::PureXC.AbstractMGGA) = (; thresholds = f.thresholds, tau = PureXC._tau_threshold(f))
"""
    zeta_tie(point, thresholds)

Whether a polarized point lies within a few roundings of u = ε_ζ, with u the smaller of
u± = 2n_σ/n_r of the channels raised to n_thr: u formed in the type of the point as PureXC forms
it (two roundings, of the sum and of the quotient) or exact is within 4 ulps of ε_ζ, or the two
lie on different sides of it. PureXC's decision of the ζ-factor rule there can differ from the
exact one. For a tuple of thresholds, whether it holds for any of them. Restricted points never
tie.
"""
zeta_tie(p::Tuple, t::Tuple) = any(x -> zeta_tie(p, x), t)
zeta_tie(p::Tuple{Vararg{Real}}, t::Thresholds) = false
function zeta_tie(p::Tuple{NTuple{2, Real}, Vararg}, t::Thresholds)
    a, b = max(p[1][1], t.density), max(p[1][2], t.density)
    u = 2 * min(a, b) / (a + b)
    ue = 2 * min(big(a), big(b)) / (big(a) + big(b))
    ε = t.zeta
    w = 4 * big(eps(ε))
    return abs(big(u) - ε) <= w || abs(ue - ε) <= w || ((u < ε) != (ue < ε))
end

"""
    libxc_straddles(point, thresholds)

Whether Libxc and PureXC decide the ζ-factor rule differently at a polarized point: Libxc compares
the smaller of 1 ± ζ, with ζ = (n_α − n_β)/(n_α + n_β) rounded from the channels raised to n_thr,
with ε_ζ, and PureXC compares u, the smaller of u± = 2n_σ/n_r (spec lda_c_pw, section 7, rule 3).
For a tuple of thresholds, whether it holds for any of them. Restricted points never straddle.
"""
libxc_straddles(p::Tuple, t::Tuple) = any(x -> libxc_straddles(p, x), t)
libxc_straddles(p::Tuple{Vararg{Real}}, t::Thresholds) = false
function libxc_straddles(p::Tuple{NTuple{2, Real}, Vararg}, t::Thresholds)
    a, b = max(p[1][1], t.density), max(p[1][2], t.density)
    ζ = (a - b) / (a + b)
    return (min(1 + ζ, 1 - ζ) < t.zeta) != (2 * min(a, b) / (a + b) < t.zeta)
end

"""
    to_float32(point)

The grid point with every input rounded to Float32.
"""
to_float32(p::Tuple) = map(x -> x isa Tuple ? Float32.(x) : Float32(x), p)
