# The threshold rules of the TPSS meta-GGAs (`mgga/mgga_x_tpss.md` and `mgga/mgga_c_tpss.md`,
# section 7). Each moves a value only (`_raise`, `_with_value`): a raised or lowered input keeps the
# series part of its variable, so every derivative is the partial derivative at the moved value.

# Rule 1: the exact total density nα + nβ below n_thr (`_sum_below`, `_two_sum_below`).
@inline _mgga_total_cut(f::AbstractMGGA, ρ::Tuple) = _sum_below(ρ[1], ρ[2], f.thresholds.density)

# Rule 2: a spin channel at or below n_thr contributes nothing.
@inline _mgga_channel_cut(f::AbstractMGGA, n) = value(n) <= f.thresholds.density

# Rules 3 and 4 at the density n (a channel's, or the restricted total), in this order: σ raised to
# the floor σ_thr² (`sigma_floor`) and τ to τ_thr (not squared), then σ lowered to 8nτ with the
# raised τ. The cap keeps z = σ/(8nτ) at most 1; it is a value move like the floors, so that at a
# capped point ∂e/∂σ is the partial at 8nτ and ∂e/∂τ has no contribution through the cap.
@inline function _mgga_floors(f::AbstractMGGA, n, σ, τ)
    t = _raise(τ, _tau_threshold(f))
    g = _raise(σ, f.thresholds.sigma_floor)
    return _mgga_cap(g, value(n), value(t)), t
end

@inline _mgga_cap(g::Real, n::Real, t::Real) = min(g, (8 * n) * t)
@inline _mgga_cap(g::Taylor, n::Real, t::Real) = _with_value(g, min(value(g), (8 * n) * t))

# Rule 5 of `mgga/mgga_c_tpss.md`: σ_αβ times √(σ'αα/σαα)·√(σ'ββ/σββ), with `ga`, `gb` the
# components after the cap and `fa`, `fb` their values after the floor, before it. Each ∇n_σ is
# shortened with its direction kept, so that σ_αβ² ≤ σ_αα·σ_ββ still holds; where the cap leaves both
# components the factor is exactly 1.
@inline _mgga_sigma_ab(ab::Real, ga, fa, gb, fb) = ab * (fast_sqrt(value(ga) / fa) * fast_sqrt(value(gb) / fb))
@inline _mgga_sigma_ab(ab::Taylor, ga, fa, gb, fb) = _with_value(ab, value(_mgga_sigma_ab(value(ab), ga, fa, gb, fb)))
