# Prototype: polarized pbe_c expanded in the reduced variables (ρα, ρβ, σ_tot) instead of the five
# inputs (ρα, ρβ, σαα, σαβ, σββ). pbe_c depends on the σ inputs only through
# σ_tot = σαα + 2σαβ + σββ (`_pbe_c_energy_flagged` forms it first; each σσσ is raised to the floor
# by its value only, so the series part is untouched), so with D(a, b, k) the derivative
# ∂ρα^a ∂ρβ^b ∂σ_tot^k,
#     ∂ρα^a ∂ρβ^b ∂σαα^i ∂σαβ^j ∂σββ^l = 2^j · D(a, b, i + j + l),
# and every output entry is a reduced derivative times a power of two: exact in binary floating
# point. The series is 3-variable (10 coefficients at order 2) instead of 5-variable (21).
#
# Not part of the package: this file is included by the measurement scripts beside it. It calls
# PureXC internals and leaves PureXC unchanged; `install!()` points the polarized pbe_c driver
# methods at the reduced form in the process that calls it.

using PureXC, PureTaylor

const PX = PureXC

# The positions in `PureTaylor.multi_indices(Val(3), Val(K))` and the factors 2^α₄ of the entries
# of `PureTaylor.multi_indices(Val(5), Val(K))`, in that order.
@generated function expand_reduced(::Val{K}, d::NTuple{L3, T}) where {K, L3, T}
    i3 = PureTaylor.multi_indices(Val(3), Val(K))
    pos = Dict(α => j for (j, α) in enumerate(i3))
    length(i3) == L3 || error("expected $(length(i3)) reduced derivatives, got $L3")
    terms = map(PureTaylor.multi_indices(Val(5), Val(K))) do α
        j = pos[(α[1], α[2], α[3] + α[4] + α[5])]
        α[4] == 0 ? :(d[$j]) : :($(T(2)^α[4]) * d[$j])
    end
    return Expr(:block, Expr(:meta, :inline), Expr(:tuple, terms...))
end

# The energy density of `f` at the 3-variable seeds: ρα, ρβ at scale s[1] = s[2], σαα carrying the
# σ_tot variable at scale s[3] (= s[4] = s[5]), σαβ and σββ as constants. The values of the σ
# entering `_sigma_total` are the caller's, so σ_tot has the value of the 5-variable form bit for
# bit; its series part is s[3]·u₃.
@inline function reduced_seeds(::Val{K}, r::NTuple{2, R}, g::NTuple{3, R}, s) where {K, R}
    a = variable(Val(3), Val(K), Val(1), r[1], s[1])
    b = variable(Val(3), Val(K), Val(2), r[2], s[2])
    t = variable(Val(3), Val(K), Val(3), g[1], s[3])
    return (a, b), (t, constant(Val(3), Val(K), g[2]), constant(Val(3), Val(K), g[3]))
end

@inline function reduced_derived(f, ::Val{K}, r, g, s, e) where {K}
    d = expand_reduced(Val(K), derivatives(e, (inv(s[1]), inv(s[2]), inv(s[3]))))
    cut = PX._cutoff(f, r, g)
    return PX._outputs(Val(K), Val(2), Val(3), ntuple(i -> ifelse(cut, zero(d[i]), d[i]), Val(length(d))))
end

@inline function reduced_inputs(f, ρ, σ)
    R = PX._result_type(f, ρ, σ)
    return (convert(R, ρ[1]), convert(R, ρ[2])), (convert(R, σ[1]), convert(R, σ[2]), convert(R, σ[3]))
end

# `_derivatives_at` of polarized pbe_c in the reduced variables.
@inline function reduced_derivatives_at(f::PX.PBECorrelation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    r, g = reduced_inputs(f, ρ, σ)
    s = PX._seed_scales(f, Val(K), r, g)
    return reduced_derived(f, Val(K), r, g, s, PX._energy_density(f, reduced_seeds(Val(K), r, g, s)...))
end

# `_derivatives_default` (`_gga_derivatives_default`) of polarized pbe_c in the reduced variables.
@inline function reduced_derivatives_default(f::PX.PBECorrelation, ::Val{K}, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) where {K}
    r, g = reduced_inputs(f, ρ, σ)
    s = PX._default_seed_scales(f, Val(K), r, g)
    e, raised = PX._energy_density_default(f, reduced_seeds(Val(K), r, g, s)...)
    return reduced_derived(f, Val(K), r, g, s, e), raised
end

# Route the polarized pbe_c driver through the reduced form in this process.
function install!()
    @eval PX begin
        @inline _derivatives_at(f::PBECorrelation, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) =
            Main.reduced_derivatives_at(f, k, ρ, σ)
        @inline _derivatives_default(f::PBECorrelation, k::Val, ρ::NTuple{2, Real}, σ::NTuple{3, Real}) =
            Main.reduced_derivatives_default(f, k, ρ, σ)
    end
    return nothing
end
