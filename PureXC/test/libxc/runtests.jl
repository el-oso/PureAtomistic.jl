# Comparison of PureXC with Libxc 7.0.0 and with the same Julia code in 256-bit BigFloat, on the
# oracle grid of `grid.jl`.
#
#   julia --check-bounds=yes --project=PureXC/test/libxc PureXC/test/libxc/runtests.jl
#
# PUREXC_LIBXC_ONLY (a comma-separated list of names) runs only those functionals and sample rows;
# PUREXC_LIBXC_SPINS (restricted, polarized) restricts the spin cases.
#
# For each functional (lda_x, lda_c_pw, lda_c_pw_mod, pbe_x, pbe_c, pbe() = pbe_x + pbe_c,
# lda_c_vwn, lda_c_vwn_rpa, b88_x, lyp_c, b3lyp(), which is compared with Libxc's single
# hyb_gga_xc_b3lyp evaluated with the GGA inputs, lda_c_pz, p86_c, mpw91_x, and b2plyp(),
# dsd_pbep86(), mpw2plyp() and tpss(), which are compared with the sum of Libxc's components weighted
# by PureXC's Float64 weights, `references`, and the meta-GGAs tpss_x and tpss_c) and spin case, the
# grid points (polarized: with
# `near_polarized_points`) are labeled above or below the thresholds (`is_above`). Every gated item
# takes the above points; the below points are printed, not gated (the rule items of the main suite
# gate them). For a functional with a ζ-factor rule (`has_zeta_rule`), the polarized points where
# the smaller u± = 2n_σ/n_r of the raised channels lies within a few roundings of ε_ζ (`zeta_tie`)
# are the tie points: PureXC's decision of the rule there can differ from Libxc's and from the exact
# one, so they are compared with the functional rebuilt in BigFloat by its default constructor
# (`spec_big`), (a) FLOOR, and not with Libxc. The known differences are the polarized points where
# Libxc, which forms 1 ± ζ from the rounded ζ, and PureXC decide the rule differently
# (`libxc_straddles`), and the points where Libxc's own error against `spec_big` exceeds FLOOR at
# orders 0 to 2. There PureXC is compared with `spec_big` instead of Libxc, (a) FLOOR; the run
# prints and asserts their count and Libxc's largest error. Single entries far below the largest
# entry of their field, where Libxc's value is its rounding noise, are compared with `spec_big` at
# FLOOR at every point, and the other entries of the point keep the Libxc items (`ROUTED`); so are
# the entries where Libxc departs from mPW91's formula (`sample_routed`), in mpw91_x and in the sums
# with an mPW91 term. Above points in the ε_ζ band of a PZ81 or P86 term that are not tie points
# (`in_zeta_band`) are compared with `spec_big` as the tie points are. In a row with a tpss_c term,
# a point that would be a known difference but where Libxc agrees with `spec_big` evaluated with
# Libxc's ε_σ (`rule8_big`) is a rule-8 point, counted apart (`RULE8`).
#
# Oracles: Libxc's outputs (orders 0 to 2, Float64; Libxc 7.0.0 is built without third
# derivatives), and the same functional converted exactly to BigFloat at 256 bits (`exact_big`),
# evaluated on the same inputs converted exactly. Every component of every output field is compared
# in Libxc's layout (zk·n against e; the rows of vrho, vsigma, v2rho2, v2rhosigma and v2sigma2),
# so a layout difference fails. A Float32 call is compared with the exact function of the Float32
# functional (its parameters rounded to Float32), which measures its evaluation error; the
# difference between that function and the Float64 functional's is printed, not gated.
#
# The zero rule: where the BigFloat value of a component is exactly 0, a relative bound r·|x| is
# replaced by r·m, with m the largest |BigFloat value| among the components of that field at that
# point. The Richardson check also holds an entry below 1e-6·m to 1e-6·m (`richardson_relerr`).
#
# The sample rows (`SAMPLES`, `compare_sample`) compare a composite that Libxc does not have with the
# sum of Libxc's components weighted by PureXC's Float64 weights, or a single functional with its
# Libxc functional, at orders 0 to 2 in Float64, on a fraction of its above points. Polarized points
# in the ε_ζ band of a functional (`in_zeta_band`) and the tie points are compared with `spec_big`
# entry by entry, (a) FLOOR, not with Libxc. Their results are recorded apart from the full rows
# (`sample_key`).
#
# The check `mgga_layout` maps Libxc's mgga_x_tpss outputs at the reference rows of
# `mgga/mgga_x_tpss.md` (section 9) into the meta-GGA layout (`libxc_fields`) and compares them
# with the rows; a meta-GGA's Laplacian input is 0 and its Laplacian outputs, which Libxc leaves
# untouched for a functional of τ only, are asserted 0 and not compared further.

using Libxc: Libxc
using PureXC
using Printf
using Serialization: deserialize, serialize
using Test

include("grid.jl")

setprecision(BigFloat, 256)

# The rows of the full-grid comparison: (name, constructor, reference). The reference is one Libxc
# name, compared with weight 1 (b3lyp() with Libxc's single hyb_gga_xc_b3lyp, evaluated with the GGA
# inputs), or a tuple of Libxc names, one per term of the XC in the order of its terms, summed with
# the XC's Float64 weights (`references`).
const FUNCTIONALS = (
    ("lda_x", lda_x, :lda_x),
    ("lda_c_pw", lda_c_pw, :lda_c_pw),
    ("lda_c_pw_mod", lda_c_pw_mod, :lda_c_pw_mod),
    ("pbe_x", pbe_x, :gga_x_pbe),
    ("pbe_c", pbe_c, :gga_c_pbe),
    ("pbe", pbe, (:gga_x_pbe, :gga_c_pbe)),
    ("lda_c_vwn", lda_c_vwn, :lda_c_vwn),
    ("lda_c_vwn_rpa", lda_c_vwn_rpa, :lda_c_vwn_rpa),
    ("b88_x", b88_x, :gga_x_b88),
    ("lyp_c", lyp_c, :gga_c_lyp),
    ("b3lyp", b3lyp, :hyb_gga_xc_b3lyp),
    ("lda_c_pz", lda_c_pz, :lda_c_pz),
    ("p86_c", p86_c, :gga_c_p86),
    ("mpw91_x", mpw91_x, :gga_x_mpw91),
    ("b2plyp", b2plyp, (:gga_x_b88, :gga_c_lyp)),
    ("dsd_pbep86", dsd_pbep86, (:gga_x_pbe, :gga_c_p86)),
    ("mpw2plyp", mpw2plyp, (:gga_x_mpw91, :gga_c_lyp)),
    ("tpss_x", tpss_x, :mgga_x_tpss),
    ("tpss_c", tpss_c, :mgga_c_tpss),
    ("tpss", tpss, (:mgga_x_tpss, :mgga_c_tpss)),
)
const SPINS = (:restricted, :polarized)

"""
    references(f, reference)

The Libxc reference of a row as (weight, Libxc name) pairs: `((1.0, id),)` for one Libxc name, and
`((w₁, id₁), (w₂, id₂), …)` for a tuple of names, with wᵢ the Float64 weight of term i of the XC `f`.
"""
references(f, id::Symbol) = ((1.0, id),)
function references(f::PureXC.XC, ids::Tuple)
    length(ids) == length(f.terms) || throw(ArgumentError("libxc: $(length(ids)) Libxc names for $(length(f.terms)) terms"))
    return map((t, id) -> (Float64(t[1]), id), f.terms, ids)
end

# The sample rows, compared at orders 0 to 2 on every SAMPLE_STRIDE-th point of the above population
# of their grid (`compare_sample`), with a reference as in FUNCTIONALS.
const SAMPLES = (
    ("b2plyp", b2plyp, (:gga_x_b88, :gga_c_lyp)), ("lda_c_pz", lda_c_pz, :lda_c_pz), ("p86_c", p86_c, :gga_c_p86),
    ("mpw91_x", mpw91_x, :gga_x_mpw91), ("dsd_pbep86", dsd_pbep86, (:gga_x_pbe, :gga_c_p86)),
    ("mpw2plyp", mpw2plyp, (:gga_x_mpw91, :gga_c_lyp)), ("tpss_x", tpss_x, :mgga_x_tpss),
)
const SAMPLE_STRIDE = 8

# The known differences and routed entries of the sample rows per platform, functional and spin
# case: (count of known differences, Libxc's largest relative error against `spec_big` over them,
# count of entries routed to `spec_big`), measured. A platform without a measured row is a
# KeyError.
const SAMPLE_KNOWN = Dict(
    (:Darwin, :aarch64) => Dict(
        ("b2plyp", :restricted) => (0, 0.0, 0), ("b2plyp", :polarized) => (111, 304.1, 17796),
        ("lda_c_pz", :restricted) => (0, 0.0, 0), ("lda_c_pz", :polarized) => (8, 1.481e-4, 34),
        ("p86_c", :restricted) => (0, 0.0, 0), ("p86_c", :polarized) => (30, 1.481e-4, 63),
        ("mpw91_x", :restricted) => (0, 0.0, 0), ("mpw91_x", :polarized) => (0, 0.0, 34260),
        ("dsd_pbep86", :restricted) => (0, 0.0, 0), ("dsd_pbep86", :polarized) => (49, 1.859e-3, 2807),
        ("mpw2plyp", :restricted) => (0, 0.0, 0), ("mpw2plyp", :polarized) => (0, 0.0, 20379),
        ("tpss_x", :restricted) => (0, 0.0, 0), ("tpss_x", :polarized) => (555, 3.27e5, 591594),
    ),
    (:Linux, :x86_64) => Dict(
        ("b2plyp", :restricted) => (0, 0.0, 0), ("b2plyp", :polarized) => (111, 304.1, 17796),
        ("lda_c_pz", :restricted) => (0, 0.0, 0), ("lda_c_pz", :polarized) => (8, 1.481e-4, 34),
        ("p86_c", :restricted) => (0, 0.0, 0), ("p86_c", :polarized) => (30, 1.481e-4, 63),
        ("mpw91_x", :restricted) => (0, 0.0, 0), ("mpw91_x", :polarized) => (0, 0.0, 34260),
        ("dsd_pbep86", :restricted) => (0, 0.0, 0), ("dsd_pbep86", :polarized) => (49, 1.859e-3, 2807),
        ("mpw2plyp", :restricted) => (0, 0.0, 0), ("mpw2plyp", :polarized) => (0, 0.0, 20379),
        ("tpss_x", :restricted) => (0, 0.0, 0), ("tpss_x", :polarized) => (555, 3.27e5, 591594),
    ),
)

# The ε_ζ band of `lda/lda_c_pz.md` (section 7, Libxc behavior), where Libxc, which forms 1 ± ζ from
# the rounded ζ, and PureXC can decide rule 3 differently: a polarized point with a channel raised to
# n_thr and n_r in [2n_thr/ε_ζ·(1 − 1e-3), 20], or with no raised channel and the smaller
# u = 2n_σ/n_r in [0.45 ε_ζ, (1 + 1e-3) ε_ζ]. Such a point is compared with `spec_big`, (a) FLOOR,
# entry by entry, as is a tie point (`zeta_tie`); the count of both per spin case is fixed by the grid
# (`SAMPLE_BAND`, measured).
function in_zeta_band(f::PureXC.PZ81Correlation, p::Tuple{NTuple{2, Real}})
    t, ε = f.thresholds.density, big(f.thresholds.zeta)
    a, b = max(big(p[1][1]), big(t)), max(big(p[1][2]), big(t))
    n = a + b
    min(p[1]...) < t && return 2 * big(t) / ε * (1 - big(1.0e-3)) <= n <= 20
    u = 2 * min(a, b) / n
    return big(0.45) * ε <= u <= (1 + big(1.0e-3)) * ε
end
# The same band of `gga/gga_c_p86.md` (section 7, Libxc behavior), and a polarized point whose σ_tot
# = σ_αα + 2σ_αβ + σ_ββ, with σ_αα and σ_ββ raised to the floor, is below the floor (rule 5: Libxc
# gives v2sigma2 = −Inf there).
function in_zeta_band(f::PureXC.P86Correlation, p::Tuple{NTuple{2, Real}, NTuple{3, Real}})
    fl = big(f.thresholds.sigma_floor)
    σ = p[2]
    max(big(σ[1]), fl) + 2 * big(σ[2]) + max(big(σ[3]), fl) < fl && return true
    return in_zeta_band(PureXC.PZ81Correlation{Float64}(f.pz.U, f.pz.P, f.thresholds), (p[1],))
end
# A composite: a point in the band of any of its terms.
in_zeta_band(f::PureXC.XC, p) = any(t -> in_zeta_band(t[2], p), f.terms)
in_zeta_band(f, p) = false

# The entries of a sample row compared with `spec_big` at FLOOR instead of Libxc, besides those below
# ROUTE_THETA of their field (`compare_sample`), as component indices of the field `name` in Libxc's
# layout. For `mpw91_x` (spec `gga/gga_x_mpw91.md`, section 7, Libxc behavior), by the channel values
# raised as the evaluation raises them: v2sigma2 of a channel with x_σ < 1e-11, where Libxc departs
# from the formula (by up to 1.8e-3); and every entry of a weak channel, whose Libxc error the spec
# bounds by eps·n/(2n_σ), where that bound exceeds FLOOR/100 (n_σ/n < 1.1e-8).
sample_routed(f, p, name) = Int[]

# The vtau entries of a TPSS exchange term at the uniform gas: a channel at σ_σσ at or below the
# σ floor whose α_σ = (τ − τ^W)/τ_unif of its spin-scaled inputs (2n_σ, 4σ_σσ, 2τ_σ), τ_σ raised to
# τ_thr as the evaluation raises it, lies within TPSS_X_UNIFORM_ZONE of 1. There vtau is proportional to α − 1 with condition about 1/|α − 1| in
# the inputs, so no Float64 evaluation reaches FLOOR (`tpss_tests.jl`, "tpss_x vtau at the uniform
# gas"; `test/scans/tpss_x_entry_zeros.jl` measures the error as 0.8·eps(Float64)/|α − 1|, above
# FLOOR for |α − 1| below 2e-10). The tie and band items leave these entries out of their gate and
# print their count and largest error. Component indices of the field `name`, polarized only.
const TPSS_X_UNIFORM_ZONE = 2.5e-10
uniform_gas_entries(f, p, name) = Int[]
uniform_gas_entries(f::PureXC.XC, p, name) = sort!(union(Int[], (uniform_gas_entries(t[2], p, name) for t in f.terms)...))
function uniform_gas_entries(f::PureXC.TPSSExchange, p, name)
    (name === :vtau && !(p[1] isa Real)) || return Int[]
    τu(n) = 3 * cbrt(3 * big(π)^2)^2 / 10 * n^(big(5) / 3)
    out = Int[]
    for (c, (n, σ, τ)) in enumerate(((p[1][1], p[2][1], p[3][1]), (p[1][2], p[2][3], p[3][2])))
        n2 = 2 * big(n)
        (iszero(n2) || big(σ) > big(f.thresholds.sigma_floor)) && continue
        α = (2 * max(big(τ), big(f.tau_threshold)) - 4 * big(σ) / (8 * n2)) / τu(n2)
        abs(α - 1) < TPSS_X_UNIFORM_ZONE && push!(out, c)
    end
    return out
end
# A composite: the entries that any of its terms routes, each term as its own row routes them.
sample_routed(f::PureXC.XC, p, name) = sort!(union(Int[], (sample_routed(t[2], p, name) for t in f.terms)...))
function sample_routed(f::PureXC.MPW91Exchange, p, name)
    t, fl = big(f.thresholds.density), big(f.thresholds.sigma_floor)
    x2(n, σ) = max(big(σ), fl) / max(big(n), t)^(big(8) / 3)
    if p[1] isa Real
        y = max(big(p[2]), fl) / 4 / max(big(p[1]) / 2, t)^(big(8) / 3)
        return name === :v2sigma2 && y < big(1.0e-22) ? [1] : Int[]
    end
    (na, nb), σ = p
    n = big(na) + big(nb)
    out = Int[]
    if name === :v2sigma2
        x2(na, σ[1]) < big(1.0e-22) && push!(out, 1)
        x2(nb, σ[3]) < big(1.0e-22) && push!(out, 6)
    end
    weak(c) = eps(Float64) * n / (2 * big(c)) > FLOOR / 100
    # The components of each field that involve the α (1) or β (2) channel.
    involve = Dict(
        :vrho => ((1,), (2,)), :vsigma => ((1,), (3,)), :v2rho2 => ((1, 2), (2, 3)),
        :v2rhosigma => ((1, 2, 3, 4), (3, 4, 5, 6)),
        :v2sigma2 => ((1, 2, 3), (3, 5, 6)),
    )
    haskey(involve, name) || return out
    weak(na) && append!(out, involve[name][1])
    weak(nb) && append!(out, involve[name][2])
    return sort!(unique!(out))
end
const SAMPLE_BAND = Dict(("lda_c_pz", :polarized) => 6, ("p86_c", :polarized) => 180, ("dsd_pbep86", :polarized) => 180)
# The count of above points in the ε_ζ band per full row and spin case (`in_zeta_band`), measured;
# a row without an entry has none.
const BAND_COUNT = Dict{Tuple{String, Symbol}, Int}()

# PUREXC_LIBXC_ONLY, a comma-separated list of names of FUNCTIONALS, SAMPLES and CHECKS, runs only
# those (default: all).
const CHECKS = ("mgga_layout",)
const NAMES = String[[r[1] for r in (FUNCTIONALS..., SAMPLES...)]; CHECKS...]
const ONLY = split(get(ENV, "PUREXC_LIBXC_ONLY", join(NAMES, ",")), ','; keepempty = false)
for name in ONLY
    name in NAMES || error("PUREXC_LIBXC_ONLY names \"$name\", which is no functional, sample row or check")
end
const RUN_FUNCTIONALS = filter(r -> r[1] in ONLY, FUNCTIONALS)
const RUN_SAMPLES = filter(r -> r[1] in ONLY, SAMPLES)
# PUREXC_LIBXC_SPINS (a comma-separated list of restricted, polarized) runs only those spin cases.
const RUN_SPINS = filter(s -> String(s) in split(get(ENV, "PUREXC_LIBXC_SPINS", join(SPINS, ",")), ','), SPINS)

# Bound (a), the user's floor: relative difference from Libxc (orders 0 to 2) and from BigFloat
# (orders 3 and 4), Float64.
const FLOOR = 1.0e-6
# Bound (a): Richardson central differences of Libxc's order 2 are accurate to about 1e-6 to 1e-4
# (design, "Validation against Libxc").
const RICHARDSON_TOL = 1.0e-3
# Bound (c) of item (B), |jl − big| ≤ c·max(|libxc − big|, 4·eps·|big|), Float64, orders 0 to 2, per
# functional and spin case: (c, the measured maximum over the above points). Each c is about 10
# times its measurement, except pbe_c: about 27 (restricted) and 92 (polarized) times. Two maxima
# are above those of the other LDAs. lda_c_vwn_rpa polarized, v2rho2_αα at (9.905582452881964e-6,
# 5.9433494717291775e-6): the entry is ill-conditioned in the inputs, condition number 63.2
# (`PerEntry.condition_in`). lda_c_vwn polarized, v2rho2_ββ at (1.5452708626495865e-8,
# 3.962232981152789e-10): an error of 36 ulps at condition number 1.23, with G of ε_P, ε_F and α_c
# within 0.81 eps at x = r_s^(1/2) = 15.7, carried through ε_F − ε_P of (E4) (κ_Δ 5.2) and the
# (n, ζ) chain rule (κ_nζ 2.5): κ = κ_Δ·κ_nζ = 12.9, 2.8 ulps per unit of κ. This κ is
# `PerEntry.kappa`, the factor the PW92 and VWN per-entry tests of the main suite use for the same
# chain.
# The rows of lda_c_pz, p86_c, mpw91_x and the double hybrids: each c is about 10 times its
# measurement. One maximum is above those of the other LDAs: lda_c_pz polarized, v2rho2_αα at
# (1.5699290196934888e-9, 9.419574118160932e-10), an error of 133 ulps (Libxc's 8.2) at condition
# number 19.5 in the inputs (`PerEntry.condition_in`), with ε_c^P − ε_c^U of (E3) (κ_Δ 5.5) carried
# through the (n, ζ) chain rule (κ_nζ 51.7): κ = κ_Δ·κ_nζ = 286 (`PerEntry.kappa`), 0.46 ulps per
# unit of κ. The GGA maxima are within those of pbe_x, pbe_c, pbe() and b3lyp.
# The TPSS rows: each c is about 10 times its measurement. The maxima of tpss_x and tpss are at vtau
# at the uniform gas, where vtau is proportional to α − 1 and its condition in the inputs is about
# 1/|α − 1|: restricted at (630.957344480193, 17769.450231950457, 133274.39707471692), α − 1 =
# 6.3e-16; polarized at ((1.0023744672545445, 4.009497869018178), (0.001536174825159611,
# 0.009754102133861726, 0.06193468795318945), (4.576042956097046, 46.12362276487865)), α − 1 = −1.4e-16
# and 1.2e-16 in the two channels. Those of tpss_c are at v2sigma2 at small σ: (0.0007943282347242813,
# 8.247848177605936e-13, 3.912310884757636e-5) and, polarized, n_σ = 0.0062946270589708374,
# σ_σσ' = 1.3010100959545132e-10, τ_σ = 0.0009780770599415222 in both channels.
const C_B = Dict(
    ("lda_x", :restricted) => (13, 1.251), ("lda_x", :polarized) => (14, 1.322),
    ("lda_c_pw", :restricted) => (21, 2.021), ("lda_c_pw", :polarized) => (50, 5.294),
    ("lda_c_pw_mod", :restricted) => (22, 2.145), ("lda_c_pw_mod", :polarized) => (58, 6.591),
    ("pbe_x", :restricted) => (490, 48.89), ("pbe_x", :polarized) => (690, 68.24),
    ("pbe_c", :restricted) => (940, 35.12), ("pbe_c", :polarized) => (3400, 36.78),
    ("pbe", :restricted) => (1.2e4, 1121), ("pbe", :polarized) => (1400, 133.7),
    ("lda_c_vwn", :restricted) => (12, 1.15), ("lda_c_vwn", :polarized) => (95, 9.115),
    ("lda_c_vwn_rpa", :restricted) => (14, 1.133), ("lda_c_vwn_rpa", :polarized) => (140, 14.09),
    ("b88_x", :restricted) => (51, 5.131), ("b88_x", :polarized) => (99, 9.906),
    ("lyp_c", :restricted) => (210, 21.49), ("lyp_c", :polarized) => (320, 31.54),
    ("b3lyp", :restricted) => (1300, 133.6), ("b3lyp", :polarized) => (310, 31.44),
    ("lda_c_pz", :restricted) => (14, 1.37), ("lda_c_pz", :polarized) => (160, 16.1),
    ("p86_c", :restricted) => (700, 69.91), ("p86_c", :polarized) => (2000, 203.8),
    ("mpw91_x", :restricted) => (600, 60.3), ("mpw91_x", :polarized) => (2000, 202.3),
    ("b2plyp", :restricted) => (120, 12.42), ("b2plyp", :polarized) => (480, 48.12),
    ("dsd_pbep86", :restricted) => (1500, 153.9), ("dsd_pbep86", :polarized) => (1600, 161.8),
    ("mpw2plyp", :restricted) => (1300, 126.5), ("mpw2plyp", :polarized) => (1300, 126.7),
    ("tpss_x", :restricted) => (1.2e4, 1245), ("tpss_x", :polarized) => (5.0e4, 4962),
    ("tpss_c", :restricted) => (330, 33.11), ("tpss_c", :polarized) => (1900, 191.3),
    ("tpss", :restricted) => (1.2e4, 1242), ("tpss", :polarized) => (4.8e4, 4811),
)
# Bound (c) of the Float32 items, max(|jl32 − big32| − floatmin(Float32), 0) ≤
# c·eps(Float32)·max(1, κ̂)·|big32| (`float32_ratio`), orders 0 to 4, per functional and spin case:
# (c, the measured maximum over the above points and the orders 0 to 4, except order 3 of polarized
# correlation). Each c is about 10 times its measurement (pbe polarized 12.5 times), except
# polarized lda_c_pw (1.4 times) and lda_c_pw_mod (4.1 times). Their maxima, at v2rho2_αα at
# (9.905582f-10, 5.9433497f-10) and v2rho2_ββ at (2.5178508f-6, 1.0071403f-5), are entries
# ill-conditioned in the inputs, with condition numbers 58.3 and 12.6 (`PerEntry.condition_in`),
# where the Float64 error κ̂ is 1.0 and 0.59 ulps. The order-3 maxima of polarized correlation are
# within c: lda_c_pw 0.49, lda_c_pw_mod 0.45, pbe_c 870.5.
# pbe() above order 1, where it evaluates its terms in Float64 and rounds once: at most 0.50
# (restricted and polarized); its maxima are at order 1, at vsigma. The largest pbe_c
# values, 1736 (restricted) and 870.5 (polarized), both at v3rho3, are at outputs that are
# ill-conditioned in the inputs: their condition numbers Σ_i |x_i ∂out/∂x_i| / |out|, measured in
# BigFloat, are 142.5 and 974.
# The VWN, B88, LYP and B3LYP rows: each c is about 10 times its measurement over orders 0 to 4
# (their order-3 maxima are at most 0.50), except polarized lda_c_vwn (3.6 times). The polarized VWN
# maxima are at v2rho2 at order 2, where ε_F − ε_P of (E4) and the (n, ζ) chain rule amplify the
# rounding (κ = κ_Δ·κ_nζ, `PerEntry.kappa`) and the Float64 error κ̂ of the denominator is about one
# ulp. lda_c_vwn, v2rho2_ββ at (3.8815448f-10, 9.952679f-12): 50.9 eps(Float32) at κ 19.9 (κ_Δ 6.0,
# κ_nζ 3.3), 2.6 per unit of κ. lda_c_vwn_rpa, v2rho2_αα at (5.0f-6, 5.0f-6): 92.9 eps(Float32) at
# κ 98.8 (condition number 6.7 in the inputs, κ_Δ 10.8, κ_nζ 9.1), 0.94 per unit of κ.
# The rows of lda_c_pz, p86_c, mpw91_x and the double hybrids: each c is about 10 times its
# measurement over orders 0 to 4; every maximum is within those of the shipped functionals of its
# family, and above `_float32_max_order` (an evaluation in Float64 rounded once) at most 0.50.
# The TPSS rows: each c is about 10 times its measurement over orders 0 to 4. Every term is
# evaluated in Float32 at order 0 and in Float64 rounded once above it, so every maximum is at most
# 0.50 (tpss_x 0.4992 and 0.4993, tpss_c 0.4996 and 0.4998, tpss 0.4986 and 0.4997).
const C_32 = Dict(
    ("lda_x", :restricted) => (33, 3.266), ("lda_x", :polarized) => (39, 4.425),
    ("lda_c_pw", :restricted) => (79, 7.818), ("lda_c_pw", :polarized) => (320, 234.6),
    ("lda_c_pw_mod", :restricted) => (73, 7.236), ("lda_c_pw_mod", :polarized) => (220, 53.81),
    ("pbe_x", :restricted) => (1600, 160.0), ("pbe_x", :polarized) => (1600, 159.0),
    ("pbe_c", :restricted) => (1.8e4, 1736), ("pbe_c", :polarized) => (1900, 208.7),
    ("pbe", :restricted) => (4.7e4, 4653), ("pbe", :polarized) => (5500, 439.7),
    ("lda_c_vwn", :restricted) => (41, 4.06), ("lda_c_vwn", :polarized) => (240, 67.18),
    ("lda_c_vwn_rpa", :restricted) => (36, 3.596), ("lda_c_vwn_rpa", :polarized) => (990, 55.43),
    ("b88_x", :restricted) => (220, 21.81), ("b88_x", :polarized) => (880, 88.08),
    ("lyp_c", :restricted) => (160, 16.2), ("lyp_c", :polarized) => (840, 84.31),
    ("b3lyp", :restricted) => (270, 27.24), ("b3lyp", :polarized) => (740, 74.06),
    ("lda_c_pz", :restricted) => (47, 4.713), ("lda_c_pz", :polarized) => (270, 26.52),
    ("p86_c", :restricted) => (2200, 223.8), ("p86_c", :polarized) => (1100, 108.6),
    ("mpw91_x", :restricted) => (410, 40.62), ("mpw91_x", :polarized) => (550, 55.44),
    ("b2plyp", :restricted) => (510, 50.88), ("b2plyp", :polarized) => (510, 50.88),
    ("dsd_pbep86", :restricted) => (870, 87.33), ("dsd_pbep86", :polarized) => (5200, 518.4),
    ("mpw2plyp", :restricted) => (410, 40.6), ("mpw2plyp", :polarized) => (1300, 126.9),
    ("tpss_x", :restricted) => (5, 0.4992), ("tpss_x", :polarized) => (5, 0.4993),
    ("tpss_c", :restricted) => (5, 0.4996), ("tpss_c", :polarized) => (5, 0.4998),
    ("tpss", :restricted) => (5, 0.4986), ("tpss", :polarized) => (5, 0.4997),
)
# The number of tie points per functional and spin case (`zeta_tie`), measured: the points of the
# polarized rows ζ = ±(1 − eps) of the grid whose smaller channel n·eps/2 is above n_thr, so that
# it is not raised and u is eps: 2·21 points (n ≥ 10, LDA n_thr = 1e-15) for PW92 and both VWNs;
# 2·21·42 for b3lyp (the 42 reduced gradients of each point, through its lda_c_vwn_rpa term); none
# for pbe_c (and pbe), whose n_thr = 1e-12 raises that channel at every n of the grid; none for
# lda_x, pbe_x, b88_x and lyp_c, which have no ζ-factor rule. lda_c_pz: 2·21, as PW92; p86_c and
# dsd_pbep86 (through its p86_c term): 2·21·42; none for mpw91_x, b2plyp and mpw2plyp.
# tpss_c (n_thr = 1e-15) and tpss (through its tpss_c term): 2·21·504 (the 42 reduced gradients and
# 12 values of α of each point); none for tpss_x, which has no ζ-factor rule.
const TIE_COUNT = Dict(
    ("lda_x", :restricted) => 0, ("lda_x", :polarized) => 0,
    ("lda_c_pw", :restricted) => 0, ("lda_c_pw", :polarized) => 42,
    ("lda_c_pw_mod", :restricted) => 0, ("lda_c_pw_mod", :polarized) => 42,
    ("pbe_x", :restricted) => 0, ("pbe_x", :polarized) => 0,
    ("pbe_c", :restricted) => 0, ("pbe_c", :polarized) => 0,
    ("pbe", :restricted) => 0, ("pbe", :polarized) => 0,
    ("lda_c_vwn", :restricted) => 0, ("lda_c_vwn", :polarized) => 42,
    ("lda_c_vwn_rpa", :restricted) => 0, ("lda_c_vwn_rpa", :polarized) => 42,
    ("b88_x", :restricted) => 0, ("b88_x", :polarized) => 0,
    ("lyp_c", :restricted) => 0, ("lyp_c", :polarized) => 0,
    ("b3lyp", :restricted) => 0, ("b3lyp", :polarized) => 1764,
    ("lda_c_pz", :restricted) => 0, ("lda_c_pz", :polarized) => 42,
    ("p86_c", :restricted) => 0, ("p86_c", :polarized) => 1764,
    ("mpw91_x", :restricted) => 0, ("mpw91_x", :polarized) => 0,
    ("b2plyp", :restricted) => 0, ("b2plyp", :polarized) => 0,
    ("dsd_pbep86", :restricted) => 0, ("dsd_pbep86", :polarized) => 1764,
    ("mpw2plyp", :restricted) => 0, ("mpw2plyp", :polarized) => 0,
    ("tpss_x", :restricted) => 0, ("tpss_x", :polarized) => 0,
    ("tpss_c", :restricted) => 0, ("tpss_c", :polarized) => 21168,
    ("tpss", :restricted) => 0, ("tpss", :polarized) => 21168,
)
# The known differences per functional and spin case: (count, Libxc's largest relative error
# against `spec_big` over them, by the zero rule, at orders 0 to 2), measured. None is a straddle
# point: no point of the grid or of `near_polarized_points` has u± within the reach of a rounding of
# ε_ζ outside the tie points. Each is a point where Libxc's own error exceeds FLOOR, by 1 − |ζ| = u:
# lda_c_pw and lda_c_pw_mod 64 (all at u = 1e-12), pbe_c 198 (u = 1e-12), lda_x 42 (the rows
# ζ = ±(1 − eps), u = 2.2e-16), pbe_x 1630 (1370 at u = 2.2e-16, 16 at 1e-9, 244 at 1e-12), pbe
# 1314 (674 at 1e-6, 440 at 1e-9, 200 at 1e-12), lda_c_vwn and lda_c_vwn_rpa 64 (u = 1e-12), b88_x
# 1748 (1370 at u = 2.2e-16, 134 at 1e-9, 244 at 1e-12), lyp_c 2059 on aarch64 macOS and 2060 on
# x86_64 Linux (586 at u = 2.2e-16, 580 at 1e-6, 533 or 534 at 1e-9, 360 at 1e-12), b3lyp 332 (124
# at 1e-9, 208 at 1e-12); for b3lyp polarized Libxc's error is taken over the entries not routed to
# `spec_big` (`ROUTED`). PureXC is within 1.3e-10 of `spec_big` there. The ζ-factor switch of rule 3
# is checked in the main suite ("PW92 ζ-factor decided on the channels"). Libxc_jll's lyp_c builds
# differ at u = 1e-9: five points are known differences only on aarch64 macOS and six only on
# x86_64 Linux. Its count is measured per platform (`LYP_C_KNOWN`); a platform without a measured
# count is a KeyError. lda_c_pz 64 and p86_c 244 (u = 1e-12), dsd_pbep86 306 (62 at 1e-9, 244 at
# 1e-12), b2plyp 902 (586 at u = 2.2e-16, 124 at 1e-9, 192 at 1e-12), none for mpw91_x and
# mpw2plyp; PureXC is within 3.2e-13 of `spec_big` there.
# tpss_x 4420, tpss_c 14232 and tpss 32275, polarized; none restricted.
const LYP_C_KNOWN = Dict((:Darwin, :aarch64) => 2059, (:Linux, :x86_64) => 2060)
const KNOWN = Dict(
    ("lda_x", :restricted) => (0, 0.0), ("lda_x", :polarized) => (42, 1.0),
    ("lda_c_pw", :restricted) => (0, 0.0), ("lda_c_pw", :polarized) => (64, 1.481e-4),
    ("lda_c_pw_mod", :restricted) => (0, 0.0), ("lda_c_pw_mod", :polarized) => (64, 1.481e-4),
    ("pbe_x", :restricted) => (0, 0.0), ("pbe_x", :polarized) => (1630, 2.94e5),
    ("pbe_c", :restricted) => (0, 0.0), ("pbe_c", :polarized) => (198, 3.771e-4),
    ("pbe", :restricted) => (0, 0.0), ("pbe", :polarized) => (1314, 1.091e17),
    ("lda_c_vwn", :restricted) => (0, 0.0), ("lda_c_vwn", :polarized) => (64, 1.481e-4),
    ("lda_c_vwn_rpa", :restricted) => (0, 0.0), ("lda_c_vwn_rpa", :polarized) => (64, 1.481e-4),
    ("b88_x", :restricted) => (0, 0.0), ("b88_x", :polarized) => (1748, 5.98e5),
    ("lyp_c", :restricted) => (0, 0.0), ("lyp_c", :polarized) => (LYP_C_KNOWN[(Sys.KERNEL, Sys.ARCH)], 6.858e15),
    ("b3lyp", :restricted) => (0, 0.0), ("b3lyp", :polarized) => (332, 7.219e-3),
    ("lda_c_pz", :restricted) => (0, 0.0), ("lda_c_pz", :polarized) => (64, 1.481e-4),
    ("p86_c", :restricted) => (0, 0.0), ("p86_c", :polarized) => (244, 1.481e-4),
    ("mpw91_x", :restricted) => (0, 0.0), ("mpw91_x", :polarized) => (0, 0.0),
    ("b2plyp", :restricted) => (0, 0.0), ("b2plyp", :polarized) => (902, 304.1),
    ("dsd_pbep86", :restricted) => (0, 0.0), ("dsd_pbep86", :polarized) => (306, 1.859e-3),
    ("mpw2plyp", :restricted) => (0, 0.0), ("mpw2plyp", :polarized) => (0, 0.0),
    ("tpss_x", :restricted) => (0, 0.0), ("tpss_x", :polarized) => (4420, 3.31e5),
    ("tpss_c", :restricted) => (0, 0.0), ("tpss_c", :polarized) => (14232, 2.681e11),
    ("tpss", :restricted) => (0, 0.0), ("tpss", :polarized) => (32275, 2.617e9),
)
# The rule-8 points per functional and spin case (`rule8_big`): (count, Libxc's largest relative
# error against `spec_big` over them, by the zero rule, at orders 0 to 2), measured; a row without an
# entry has none.
const RULE8 = Dict(
    ("tpss_c", :restricted) => (2, 3.904e-6), ("tpss_c", :polarized) => (120, 2.96e-4),
    ("tpss", :polarized) => (124, 2.863e-4),
)

# Entries compared with `spec_big` instead of Libxc, per functional and spin case: a list of routed
# populations, each (field, the candidate components in Libxc's layout, the count over the above
# points that are not known differences, measured). A candidate goes to `spec_big` at a point where
# its exact value (`spec_big`) is below ROUTE_THETA times the largest exact |entry| of its field
# there, or where the functional's own rule routes it (`sample_routed`: mPW91's v2sigma2 at small
# x_σ and its weak channels, also as a term of a composite); every other entry of the point keeps
# the Libxc items.
# B3LYP polarized v2rhosigma α-ββ (3) and β-αα (4): the exact entry is LYP's alone (B88 exchange is
# spin-separable, so its cross entries are 0), and at low density LYP's is far below the field's
# largest entry (3.1e-213 at a field of 1e21 at ((9.75e-11, 2.5e-12), …)); Libxc's gga_x_b88 leaves
# rounding noise there of up to 6.1e-15 of the field's largest entry, which is then the whole of
# Libxc's value. The selection of an entry uses its exact values only. ROUTE_THETA, bound (c), is
# about 10 times that noise over FLOOR: on an entry above ROUTE_THETA times the largest the noise is
# at most 6.1e-8 of its value.
# The rows of lda_c_pz, p86_c, mpw91_x and the double hybrids take every component of every field at
# orders 0 to 2 as a candidate (`every_component`).
const ROUTE_THETA = 1.0e-7

# The components of each field at orders 0 to 2 in Libxc's layout, per family and spin case.
const FIELD_SIZES = Dict(
    (:lda, :restricted) => (e = 1, vrho = 1, v2rho2 = 1),
    (:lda, :polarized) => (e = 1, vrho = 2, v2rho2 = 3),
    (:gga, :restricted) => (e = 1, vrho = 1, vsigma = 1, v2rho2 = 1, v2rhosigma = 1, v2sigma2 = 1),
    (:gga, :polarized) => (e = 1, vrho = 2, vsigma = 3, v2rho2 = 3, v2rhosigma = 6, v2sigma2 = 6),
    (:mgga, :restricted) => (e = 1, vrho = 1, vsigma = 1, vtau = 1, v2rho2 = 1, v2rhosigma = 1, v2rhotau = 1, v2sigma2 = 1, v2sigmatau = 1, v2tau2 = 1),
    (:mgga, :polarized) => (e = 1, vrho = 2, vsigma = 3, vtau = 2, v2rho2 = 3, v2rhosigma = 6, v2rhotau = 4, v2sigma2 = 6, v2sigmatau = 6, v2tau2 = 3),
)
# One routed population per field of a family and spin case, every component a candidate, with
# the measured count of each field in `counts` (a NamedTuple over the fields of FIELD_SIZES).
function every_component(family, spin, counts::NamedTuple)
    sizes = FIELD_SIZES[(family, spin)]
    keys(counts) == keys(sizes) || throw(ArgumentError("libxc: counts of $(keys(counts)) for the fields $(keys(sizes))"))
    return [(field = k, components = Tuple(1:sizes[k]), count = counts[k]) for k in keys(sizes)]
end

const ROUTED = Dict(
    ("b3lyp", :polarized) => [(field = :v2rhosigma, components = (3, 4), count = 18249)],
    ("lda_c_pz", :restricted) => every_component(:lda, :restricted, (e = 0, vrho = 0, v2rho2 = 0)),
    ("lda_c_pz", :polarized) => every_component(:lda, :polarized, (e = 0, vrho = 0, v2rho2 = 244)),
    ("p86_c", :restricted) => every_component(:gga, :restricted, (e = 0, vrho = 0, vsigma = 0, v2rho2 = 0, v2rhosigma = 0, v2sigma2 = 0)),
    ("p86_c", :polarized) => every_component(:gga, :polarized, (e = 0, vrho = 0, vsigma = 0, v2rho2 = 800, v2rhosigma = 0, v2sigma2 = 0)),
    ("mpw91_x", :restricted) => every_component(:gga, :restricted, (e = 0, vrho = 0, vsigma = 0, v2rho2 = 0, v2rhosigma = 0, v2sigma2 = 0)),
    ("mpw91_x", :polarized) => every_component(:gga, :polarized, (e = 0, vrho = 2490, vsigma = 30794, v2rho2 = 29194, v2rhosigma = 105476, v2sigma2 = 105476)),
    ("b2plyp", :restricted) => every_component(:gga, :restricted, (e = 0, vrho = 0, vsigma = 0, v2rho2 = 0, v2rhosigma = 0, v2sigma2 = 0)),
    ("b2plyp", :polarized) => every_component(:gga, :polarized, (e = 0, vrho = 0, vsigma = 10396, v2rho2 = 440, v2rhosigma = 37616, v2sigma2 = 93356)),
    ("dsd_pbep86", :restricted) => every_component(:gga, :restricted, (e = 0, vrho = 0, vsigma = 0, v2rho2 = 0, v2rhosigma = 0, v2sigma2 = 0)),
    ("dsd_pbep86", :polarized) => every_component(:gga, :polarized, (e = 0, vrho = 0, vsigma = 3566, v2rho2 = 636, v2rhosigma = 9193, v2sigma2 = 10704)),
    ("mpw2plyp", :restricted) => every_component(:gga, :restricted, (e = 0, vrho = 0, vsigma = 0, v2rho2 = 0, v2rhosigma = 0, v2sigma2 = 0)),
    ("mpw2plyp", :polarized) => every_component(:gga, :polarized, (e = 0, vrho = 1546, vsigma = 13616, v2rho2 = 4048, v2rhosigma = 43637, v2sigma2 = 99412)),
)

# The components of field k of `names` at the point p that go to `spec_big`, from its exact fields
# `spec` and the functional f's own routing rule (`sample_routed`).
function routed_components(name, spin, f, p, names, k, spec)
    m = maximum(abs, spec[k])
    out = Int[]
    for r in get(ROUTED, (name, spin), ())
        names[k] === r.field || continue
        own = sample_routed(f, p, r.field)
        append!(out, (i for i in r.components if abs(spec[k][i]) < ROUTE_THETA * m || i in own))
    end
    return sort!(unique!(out))
end

# The functionals whose outputs depend on a non-integer power of σ, alone or as a term of a sum (P86:
# Φ ∝ √σ_tot; mPW91: the term x_σ^d, d = 3.72, a power σ^1.86): their Richardson steps in σ are on
# the scale of σ itself (`richardson_order3`).
sigma_own_scale(f) = f isa Union{PureXC.P86Correlation, PureXC.MPW91Exchange}
sigma_own_scale(f::PureXC.XC) = any(t -> sigma_own_scale(t[2]), f.terms)

# Rule 8 of `mgga/mgga_c_tpss.md`: PureXC evaluates ε_σ at ζ = 1 exactly, φ = 2^(−1/3); Libxc with
# 1 − ζ replaced by ε_ζ, φ = (2^(2/3) + ε_ζ^(2/3))/2 (spec section 7, Libxc behavior). While
# LIBXC_PHI[] is set, a BigFloat TPSS correlation takes Libxc's φ in ε_σ, in the ε_σ of the larger
# channel of form 7 included; every other evaluation is unchanged. `rule8_big(sb, p)` gives the
# outputs to order 2 of the BigFloat functional `sb` evaluated so at the point p. A point where
# Libxc's error against `spec_big` exceeds FLOOR but its error against `rule8_big` does not is a
# rule-8 point (`RULE8`): PureXC is compared with `spec_big` there, (a) FLOOR, and the count and
# Libxc's largest error are recorded apart from the known differences.
const LIBXC_PHI = Ref(false)
function PureXC._tpss_c_constants(::Type{BigFloat})
    c = map(BigFloat, PureXC._TPSS_C_EXACT)
    LIBXC_PHI[] || return c
    return ((cbrt(big(2))^2 + cbrt(big(eps(Float64)))^2) / 2, Base.tail(c)...)
end
function rule8_big(sb, p)
    LIBXC_PHI[] = true
    try
        return bigfields(sb, 2, p)
    finally
        LIBXC_PHI[] = false
    end
end
has_rule8(f) = f isa PureXC.TPSSCorrelation
has_rule8(f::PureXC.XC) = any(t -> has_rule8(t[2]), f.terms)

# The functionals whose thresholds rule has a ζ-factor rule (PW92 and VWN rule 3, pbe_c rule 4,
# tpss_c rule 7), and the thresholds of those terms of a functional: the tie points are taken over
# them alone.
has_zeta_rule(f) = f isa Union{PureXC.PW92Correlation, PureXC.VWNCorrelation, PureXC.VWNRPACorrelation, PureXC.PZ81Correlation, PureXC.PBECorrelation, PureXC.P86Correlation, PureXC.TPSSCorrelation}
zeta_thresholds(f::PureXC.XC) = Tuple(t[2].thresholds for t in f.terms if has_zeta_rule(t[2]))
zeta_thresholds(f::PureXC.AbstractFunctional) = has_zeta_rule(f) ? f.thresholds : ()

# ---------------------------------------------------------------------------------------------
# Layouts and components
# ---------------------------------------------------------------------------------------------

# The functional converted exactly to BigFloat: its parameters and thresholds are Float64 (or
# Float32) values, which BigFloat holds exactly, so it is the same function.
exact_big(f) = PureXC._with_number_type(f, BigFloat)

# The order of each output field, from its name.
field_order(name::Symbol) = name === :e ? 0 : (s = String(name); isdigit(s[2]) ? parse(Int, s[2]) : 1)

# The components of an output field as a vector.
components(x::Real) = [x]
components(x::Tuple) = collect(x)

# The multi-index α (counts over the nρ density, nσ σ and nτ τ inputs) of each component of each
# output field to order K, in the output layout of `xc_derivatives`: order j has one field per
# split a + b + d = j in descending lexicographic order, each field's components over the density
# multisets, then the σ multisets, then the τ multisets.
function layout(nρ, nσ, nτ, K)
    ms(n, m) = iszero(m) ? [()] : [(i, r...) for i in 1:n for r in ms(n, m - 1) if isempty(r) || r[1] >= i]
    cnt(s, n) = ntuple(i -> count(==(i), s), n)
    N = nρ + nσ + nτ
    out = Vector{Vector{NTuple{N, Int}}}([[ntuple(_ -> 0, N)]])
    for (a, b, d) in layout_splits(nσ, nτ, K)
        push!(out, [(cnt(r, nρ)..., cnt(s, nσ)..., cnt(t, nτ)...) for r in ms(nρ, a) for s in ms(nσ, b) for t in ms(nτ, d)])
    end
    return out
end
layout(nρ, nσ, K) = layout(nρ, nσ, 0, K)

# The splits (a, b, d) over (ρ, σ, τ) of the output fields of orders 1 to K, in their order; a
# family without σ (or τ) has no split with b > 0 (or d > 0).
layout_splits(nσ, nτ, K) =
    [(a, b, j - a - b) for j in 1:K for a in j:-1:0 for b in (j - a):-1:0 if (iszero(b) || nσ > 0) && (iszero(j - a - b) || nτ > 0)]

# The output field name of a split, as `xc_derivatives` names it: `v[j]rho[a]sigma[b]tau[d]`.
function split_name((a, b, d))
    part(s, e) = iszero(e) ? "" : isone(e) ? s : string(s, e)
    j = a + b + d
    return Symbol("v", isone(j) ? "" : string(j), part("rho", a), part("sigma", b), part("tau", d))
end

nvars(family, spin) = (spin === :restricted ? 1 : 2, family === :lda ? 0 : (spin === :restricted ? 1 : 3))
ntau(family, spin) = family === :mgga ? (spin === :restricted ? 1 : 2) : 0

# ---------------------------------------------------------------------------------------------
# Libxc
# ---------------------------------------------------------------------------------------------

# Libxc's outputs at orders 0 to 2 at the points `pts`, as the components of each field of
# `xc_derivatives` at order 2, in its order: e = n·zk, then the rows of each derivative. `refs` are
# (weight, Libxc name) pairs (`references`); a sum adds the outputs of its terms in Float64, each
# times its weight. A meta-GGA is evaluated with the Laplacian input 0 and every Laplacian output
# passed as a zeroed buffer, which Libxc leaves untouched for a functional of τ only; a nonzero
# Laplacian output throws, and the Laplacian outputs are not compared further.
const LAPL_SIZES = (
    restricted = (vlapl = 1, v2rholapl = 1, v2sigmalapl = 1, v2lapl2 = 1, v2lapltau = 1),
    polarized = (vlapl = 2, v2rholapl = 4, v2sigmalapl = 6, v2lapl2 = 3, v2lapltau = 4),
)

# Libxc's outputs of orders 0 to 2 of the functional `id` at `np` points of the inputs `kw`, and its
# Laplacian outputs (none for an LDA or GGA). A meta-GGA's outputs are written into zeroed
# buffers, its Laplacian outputs included.
function libxc_evaluate(id, family, pol, kw, np)
    f = Libxc.Functional(id; n_spin = pol ? 2 : 1)
    family === :mgga || return Libxc.evaluate(f; kw..., derivatives = 0:2), (;)
    spin = pol ? :polarized : :restricted
    buffer(c) = pol ? zeros(c, np) : zeros(np)
    fields = (; zk = zeros(np), (k => buffer(c) for (k, c) in pairs(FIELD_SIZES[(:mgga, spin)]) if k !== :e)...)
    lapl = map(buffer, LAPL_SIZES[spin])
    Libxc.evaluate!(f; kw..., fields..., lapl...)
    return fields, lapl
end

function libxc_fields(refs, family, spin, pts)
    pol = spin === :polarized
    input(j) = pol ? reduce(vcat, [collect(p[j]) for p in pts]) : [p[j] for p in pts]
    rho = input(1)
    kw = family === :lda ? (; rho) : family === :gga ? (; rho, sigma = input(2)) :
        (; rho, sigma = input(2), lapl = zero(input(3)), tau = input(3))
    names = Tuple(split_name(s) for s in layout_splits(nvars(family, spin)[2], ntau(family, spin), 2))
    total = Dict{Symbol, Matrix{Float64}}()
    zk = zeros(length(pts))
    for (w, id) in refs
        r, lapl = libxc_evaluate(id, family, pol, kw, length(pts))
        for (k, v) in pairs(lapl)
            all(iszero, v) || error("libxc: $id returned a nonzero Laplacian output $k")
        end
        zk .+= w .* vec(r.zk)
        for n in names
            m = w .* getfield(r, n)
            m = pol ? m : reshape(m, 1, :)
            total[n] = haskey(total, n) ? total[n] .+ m : copy(m)
        end
    end
    n = [p[1] isa Tuple ? big(p[1][1]) + big(p[1][2]) : big(p[1]) for p in pts]
    out = Vector{Vector{Vector{BigFloat}}}(undef, length(pts))
    for i in eachindex(pts)
        out[i] = pushfirst!([big.(total[nm][:, i]) for nm in names], [n[i] * big(zk[i])])
    end
    return out
end

# ---------------------------------------------------------------------------------------------
# Errors
# ---------------------------------------------------------------------------------------------

# The magnitude of each component of a field for a relative bound: |big|, or by the zero rule m.
function magnitudes(want::Vector{BigFloat})
    m = maximum(abs, want)
    return [iszero(w) ? m : abs(w) for w in want]
end

# The largest relative error of `got` against `want` over a field, by the zero rule; a NaN, or an
# infinity, is Inf. A field whose BigFloat values are all 0 must be exactly 0.
function field_relerr(got, want::Vector{BigFloat})
    mag = magnitudes(want)
    worst = 0.0
    for i in eachindex(want)
        g = big(got[i])
        isfinite(g) || return Inf
        d = abs(g - want[i])
        e = iszero(mag[i]) ? (iszero(d) ? 0.0 : Inf) : Float64(d / mag[i])
        worst = max(worst, e)
    end
    return worst
end

# The largest relative error of Richardson differences `got` against `want` over a field: each
# entry relative to the larger of |want| and 1e-6·m, with m the largest |want| of the field, and an
# entry whose BigFloat value is exactly 0 relative to m (the zero rule). Libxc's
# order-2 components carry rounding noise relative to the largest component of their field, which
# their differences carry into the small entries: at ((388, 9.95), (3.07e10, 2.32e8, 1.76e6)),
# gga_x_pbe's v2rhosigma_αββ, exactly 0, is −7.4e-24 beside −1.8e-7 in the same field, and its
# difference in σββ adds 1.2e-27 (1.8% relative) to the v3rhosigma2 entry 6.9e-26 of pbe(), whose
# field's largest entry is 1.8e-13. A field whose BigFloat values are all 0 must be exactly 0. An
# entry of `got` that is `nothing` (no difference formed, `richardson_order3`) is skipped.
function richardson_relerr(got, want::Vector{BigFloat})
    m = maximum(abs, want)
    worst = 0.0
    for i in eachindex(want)
        isnothing(got[i]) && continue
        g = big(got[i])
        isfinite(g) || return Inf
        d = abs(g - want[i])
        ref = iszero(want[i]) ? m : max(abs(want[i]), m / 10^6)
        e = iszero(ref) ? (iszero(d) ? 0.0 : Inf) : Float64(d / ref)
        worst = max(worst, e)
    end
    return worst
end

# Item (A), against Libxc: |jl − libxc| ≤ FLOOR·|libxc| per component, and |jl| ≤ FLOOR·m where
# the BigFloat value is exactly 0. Returns the largest ratio of the difference to FLOOR·magnitude.
function libxc_ratio(got, lx::Vector{BigFloat}, want::Vector{BigFloat})
    m = maximum(abs, want)
    worst = 0.0
    for i in eachindex(want)
        g = big(got[i])
        isfinite(g) || return Inf
        num, den = iszero(want[i]) ? (abs(g), m) : (abs(g - lx[i]), abs(lx[i]))
        r = iszero(den) ? (iszero(num) ? 0.0 : Inf) : Float64(num / den) / FLOOR
        worst = max(worst, r)
    end
    return worst
end

# Item (B): the largest |jl − big| / max(|libxc − big|, 4·eps·|big|) over a field, with |big|
# replaced by m by the zero rule.
function conditioning_ratio(got, lx::Vector{BigFloat}, want::Vector{BigFloat})
    mag = magnitudes(want)
    worst = 0.0
    for i in eachindex(want)
        g = big(got[i])
        isfinite(g) || return Inf
        den = max(abs(lx[i] - want[i]), 4 * big(eps(Float64)) * mag[i])
        num = abs(g - want[i])
        r = iszero(den) ? (iszero(num) ? 0.0 : Inf) : Float64(num / den)
        worst = max(worst, r)
    end
    return worst
end

# The Float32 ratio max(|jl32 − big32| − floatmin(Float32), 0) / (eps(Float32)·max(1, κ̂)·|big32|),
# with big32 the exact value of the Float32 functional, κ̂ = |jl64 − big64|/(eps(Float64)·|big64|)
# the Float64 error in ulps at the same point (big64 the exact value of the Float64 functional), and
# |big| replaced by m by the zero rule. floatmin(Float32) is the absolute accuracy to which a Float32
# output can hold a value, as in the error metric of the main suite: an exact value below it
# underflows. An infinity is accepted, with ratio 0, only where |big32| > floatmax(Float32) with the
# same sign; a NaN or another infinity is Inf. With `want64` `nothing`, κ̂ = 0: an upper bound of the ratio.
function float32_ratio(got32, got64, want32::Vector{BigFloat}, want64::Union{Nothing, Vector{BigFloat}})
    mag32 = magnitudes(want32)
    mag64 = isnothing(want64) ? nothing : magnitudes(want64)
    worst = 0.0
    for i in eachindex(want32)
        g = got32[i]
        if !isfinite(g)
            (isinf(g) && abs(want32[i]) > floatmax(Float32) && sign(g) == sign(want32[i])) || return Inf
            continue
        end
        d = max(abs(big(g) - want32[i]) - big(floatmin(Float32)), 0)
        iszero(mag32[i]) && (iszero(d) ? continue : return Inf)
        κ = isnothing(want64) || iszero(mag64[i]) ? 0.0 : Float64(abs(big(got64[i]) - want64[i]) / (big(eps(Float64)) * mag64[i]))
        worst = max(worst, Float64(d / (big(eps(Float32)) * max(1, κ) * mag32[i])))
    end
    return worst
end

# ---------------------------------------------------------------------------------------------
# Evaluation
# ---------------------------------------------------------------------------------------------

# The output fields of `f` at order K at the point `p`, as component vectors, or `nothing` where
# the inputs are a caller error.
function fields_at(f, K, p)
    r = try
        xc_derivatives(f, Val(K), p...)
    catch err
        err isa ArgumentError || rethrow()
        return nothing
    end
    return [components(getfield(r, n)) for n in keys(r)]
end

big_point(p) = map(x -> x isa Tuple ? map(big, x) : big(x), p)

# The BigFloat outputs at order K at the point, without the input check: a σαβ formed as
# √σαα·√σββ in Float64 can exceed the exact bound by a rounding, which the check of a BigFloat
# functional, at 256 bits, rejects. The point has passed the check of the Float64 functional.
function bigfields(fb, K, p)
    r = PureXC._xc_derivatives_unchecked(fb, Val(K), big_point(p)...)
    return [BigFloat.(components(getfield(r, n))) for n in keys(r)]
end

# Richardson differences of Libxc's order 2 for the order-3 components at the points `pts`: each
# order-3 component ∂_i∂_j∂_k e is the derivative in input i of the order-2 component ∂_j∂_k e.
#
# A density input takes central differences D(h) = (f(x + h) − f(x − h))/(2h); a σ or τ input,
# one-sided second-order differences D(h) = s·(−3f(x) + 4f(x + s·h) − f(x + 2s·h))/(2h), forward
# for σαα, σββ, restricted σ and every τ, and backward for σαβ (the grid's parallel gradients put
# σαβ at its bound √σαα·√σββ, which an increase of σαβ or a decrease of σαα or σββ would cross). The
# value is the Richardson extrapolation (4D(h/2) − D(h))/3.
#
# The step h is 1e-3 of the scale on which the input varies: x for a density and for τ; for σ
# (restricted, σαα and σββ) max(σ, σ₁), with σ₁ the smaller of the σ at which the reduced gradient s
# of its channel (restricted: of n) is 1 and the σ at which t is 1 (φ = 1; polarized, a quarter of
# it, at the total density). At σ ≪ σ₁ a step of 1e-3·σ changes the outputs by less than their
# rounding, and a step of 1e-3 of the larger of the two scales has a truncation error near 1e-3
# where the other is far smaller. For σαβ, h = 1e-3·max(|σαβ|, √(σ₁α·σ₁β)), at most
# (σαβ + √σαα·√σββ)/4, so that σαβ − 2h stays within the bound. A functional whose outputs depend on
# a non-integer power of σ (`sigma_own_scale`) varies on the scale of σ itself, so with `sigma_own`
# each σ input takes h = 1e-3·|σ| (σαβ: at most (σαβ + √σαα·√σββ)/4): its order-3 σ entries grow
# without bound as σ → 0, and a step of the scale σ₁ ≫ σ has a truncation error of the order of the
# entry.
#
# A meta-GGA (per channel σ_σσ, n_σ, τ_σ; restricted σ, n, τ) varies with α = (τ − τ^W)/τ^unif,
# τ^W = σ/(8n), by 1 over a change of τ^unif in τ, of 8n·τ^unif in σ and of n·τ^unif/τ in n, and
# follows a different formula where σ > 8nτ (the cap, which lowers σ), where Libxc's derivatives at
# z = σ/(8nτ) = 1 depend on the rounding of z. τ steps forward, h = 1e-3·min(τ, τ^unif); a density
# step is the GGA's times min(1, τ^unif/τ), at most (n − σ/(8τ))/2, so that n − h stays below the cap
# by half its distance; σαβ takes the GGA's step, at most 1e-3·8·√(n_ατ_α·n_βτ_β)·min over the
# channels of min(1, τ^unif/τ). σ (restricted, σαα and σββ) takes two estimators, one of the GGA's
# step and one of h = 1e-2·σ, each at most 1e-3·8n·min(τ, τ^unif) and (8nτ − σ)/4, so that σ + 2h
# stays below the cap by half its distance. The τ-derivatives of z² and z³ vanish as powers of σ at
# σ → 0, so those order-3 entries vary on the scale of σ itself, where the GGA's step, far larger,
# has a truncation error of the order of the entry; the exchange entries at small σ vary on the GGA's
# scale, where a step of 1e-3·σ is lost in Libxc's rounding of its order-2 entries (1.4e-10 relative
# for mgga_x_tpss's v2sigma2 at n = 1.6e-7, s = 1e-3). At the grid's smallest α = 0.01 and largest
# s = 10, τ^W/τ ≈ 1 − 6e-5, so the cap limits a step to about 3e-5 of its input there.
# Each of these base steps is one rung of a ladder of five, the step times 10^k for k = −2, …, 2,
# each at most the bound that keeps the shifted points on the side of the cap (or of σαβ's range) of
# the point: the scale on which a component varies is not known in advance at every point.
#
# For a meta-GGA, of the estimators (input and rung) of the component, the one whose Richardson
# value R(h) has the smallest estimated error relative to it is taken, the larger of the truncation
# |R(10h) − R(h)|/10³ and the rounding |R(h) − R(h/10)|/11, from its neighbors on the ladder; the
# rungs at either end, and a rung with a neighbor of the same step at the point, are not taken.
# This uses Libxc's values alone: Libxc's order-2 error at a point can exceed eps·|g| by orders of
# magnitude, so a rounding estimate from g does not bound it. For an LDA or GGA, of the inputs i of
# the component, the one whose order-2 component g has the smallest |g|/h_i is taken, with g the
# BigFloat value at that point (`wants`, the BigFloat fields of each point to order 2 or more): the differences of g over the steps are of size h_i·|∂_i g|, so |g|/h_i
# measures the digits they lose to cancellation, for each i against the same ∂_i g. A large
# order-2 component loses most of them: for example a v3sigma3 entry that only correlation
# contributes to, taken from the exchange part of v2sigma2. Only inputs whose order-2 component the
# functional's own rule does not route to `spec_big` at the point (`routed`, per point those
# components of each field to order 2, `sample_routed`) are candidates: Libxc departs from the
# formula there, so its differences do not estimate the entry. An order-3 component with no
# candidate is `nothing` (its comparison with BigFloat is the order-3 item). An entry routed for
# being below ROUTE_THETA of its field stays a candidate: `richardson_relerr` holds the order-3
# entries its differences give to 1e-6·m where they are below it.
function richardson_order3(refs, family, spin, pts, wants; routed = nothing, sigma_own = false)
    nρ, nσ = nvars(family, spin)
    nτ = ntau(family, spin)
    N = nρ + nσ + nτ
    lay2 = layout(nρ, nσ, nτ, 2)
    lay3 = layout(nρ, nσ, nτ, 3)
    # position of each order-2 multi-index: (field index, component index) in the fields to order 2
    pos2 = Dict{NTuple{N, Int}, Tuple{Int, Int}}()
    for (fi, αs) in enumerate(lay2), (ci, α) in enumerate(αs)
        sum(α) == 2 && (pos2[α] = (fi, ci))
    end
    pol = spin === :polarized
    flat(p) = Tuple(Iterators.flatten(map(x -> pol ? x : (x,), p)))
    unflat(v) = pol ? (nσ == 0 ? ((v[1], v[2]),) : nτ == 0 ? ((v[1], v[2]), (v[3], v[4], v[5])) : ((v[1], v[2]), (v[3], v[4], v[5]), (v[6], v[7]))) : Tuple(v)
    xs = [collect(flat(p)) for p in pts]
    # σ at t = 1 (φ = 1) at the total density n, 16·k_F·n²/π.
    sigma_t(n) = 16 * cbrt(3π^2 * n) * n^2 / π
    function gga_step(x, i)
        i <= nρ && return 1.0e-3 * x[i]
        if sigma_own
            pol && i == nρ + 2 && return min(1.0e-3 * abs(x[i]), (x[i] + sqrt(x[3]) * sqrt(x[5])) / 4)
            return 1.0e-3 * x[i]
        end
        pol || return 1.0e-3 * max(x[i], min(_sigma_restricted(x[1], 1), sigma_t(x[1])))
        st = sigma_t(x[1] + x[2]) / 4
        s1a, s1b = min(_sigma_channel(x[1], 1), st), min(_sigma_channel(x[2], 1), st)
        i == nρ + 1 && return 1.0e-3 * max(x[i], s1a)
        i == nρ + 3 && return 1.0e-3 * max(x[i], s1b)
        return min(1.0e-3 * max(abs(x[i]), sqrt(s1a * s1b)), (x[i] + sqrt(x[3]) * sqrt(x[5])) / 4)
    end
    # τ^unif of a channel (restricted: of n), and its τ_σ (restricted: τ): α = (τ − τ^W)/τ^unif
    # varies by 1 over a change of τ^unif in τ, and of 8n·τ^unif in σ.
    tau_unif(x, c) = (pol ? cbrt(6π^2)^2 : cbrt(3π^2)^2) * 3 / 10 * x[c]^(5 / 3)
    tau_of(x, c) = x[nρ + nσ + c]
    # The scale of α in a channel relative to τ: min(1, τ^unif/τ).
    alpha_ratio(x, c) = min(1, tau_unif(x, c) / tau_of(x, c))
    # The steps of input i at the point x: one for an LDA or GGA; for a meta-GGA the base steps
    # below, each times 10^k for k = −2, …, 2, at most the bound of the input at the point.
    ladder(hs, lim) = Tuple(min(h * 10.0^k, lim) for h in hs for k in -2:2)
    function steps(x, i)
        family === :mgga || return (gga_step(x, i),)
        if i > nρ + nσ
            c = i - nρ - nσ
            return ladder((1.0e-3 * min(x[i], tau_unif(x, c)),), Inf)
        end
        if i <= nρ
            lim = (x[i] - (pol ? x[2i + 1] : x[2]) / (8 * tau_of(x, i))) / 2
            return ladder((min(alpha_ratio(x, i) * gga_step(x, i), lim),), lim)
        end
        if pol && i == nρ + 2
            lim = min((x[i] + sqrt(x[3]) * sqrt(x[5])) / 4, 1.0e-3 * 8 * min(alpha_ratio(x, 1), alpha_ratio(x, 2)) * sqrt(x[1] * x[6] * x[2] * x[7]))
            return ladder((min(gga_step(x, i), lim), min(1.0e-2 * abs(x[i]), lim)), (x[i] + sqrt(x[3]) * sqrt(x[5])) / 4)
        end
        c = pol ? (i - 1) ÷ 2 : 1
        n, σ, τ = x[c], x[i], tau_of(x, c)
        lim = min(1.0e-3 * 8n * min(τ, tau_unif(x, c)), (8n * τ - σ) / 4)
        return ladder((min(gga_step(x, i), lim), min(1.0e-2 * σ, lim)), (8n * τ - σ) / 4)
    end
    # The estimators: (input i, its step at each point), one per step of `steps`.
    est = [(i, [steps(x, i)[j] for x in xs], j) for i in 1:N for j in eachindex(steps(xs[1], i))]
    direction(i) = i <= nρ ? 0 : (pol && i == nρ + 2 ? -1 : 1)
    # Libxc order 2 at the points shifted by t·h in input i, with h the steps `hs` of the points
    shifted(i, hs, t) = libxc_fields(refs, family, spin, [unflat(setindex!(copy(x), x[i] + t * hs[pt], i)) for (pt, x) in pairs(xs)])
    base = libxc_fields(refs, family, spin, pts)
    # Each estimator gives, at a point and order-2 component, the Richardson value and |D(h) − D(h/2)|.
    deriv = map(est) do (i, hs)
        s = direction(i)
        if s == 0
            fp1, fm1, fph, fmh = shifted(i, hs, 1), shifted(i, hs, -1), shifted(i, hs, 0.5), shifted(i, hs, -0.5)
            return (pt, f2, c) -> begin
                h = big(hs[pt])
                D1 = (fp1[pt][f2][c] - fm1[pt][f2][c]) / (2h)
                Dh = (fph[pt][f2][c] - fmh[pt][f2][c]) / h
                ((4Dh - D1) / 3, abs(Dh - D1))
            end
        end
        f1, f2s, fh = shifted(i, hs, s), shifted(i, hs, 2s), shifted(i, hs, s / 2)
        return (pt, f2, c) -> begin
            h = big(hs[pt])
            D1 = s * (-3 * base[pt][f2][c] + 4 * f1[pt][f2][c] - f2s[pt][f2][c]) / (2h)
            Dh = s * (-3 * base[pt][f2][c] + 4 * fh[pt][f2][c] - f1[pt][f2][c]) / h
            ((4Dh - D1) / 3, abs(Dh - D1))
        end
    end
    order3 = filter(αs -> sum(first(αs)) == 3, lay3)
    return map(eachindex(pts)) do pt
        map(order3) do αs
            map(αs) do α
                below(i) = pos2[Base.setindex(α, α[i] - 1, i)]
                ok(i) = isnothing(routed) || !(below(i)[2] in routed[pt][below(i)[1]])
                cands = [e for e in eachindex(est) if α[est[e][1]] > 0 && ok(est[e][1])]
                isempty(cands) && return nothing
                at(e) = deriv[e](pt, below(est[e][1])...)
                if family === :mgga
                    # The error of the value from its neighbors on the ladder (the same input and base
                    # step, the step times 10^±1): truncation, |R(10h) − R(h)|/10³ (the Richardson
                    # values have an error of order h³ or smaller), and rounding, |R(h) − R(h/10)|/11
                    # (the rounding of R(h/10) is ten times that of R(h)), relative to the value. A
                    # neighbor with the same step at the point (both at the limit) is none, and an
                    # estimator without both neighbors is not taken.
                    function rel(e)
                        v = first(at(e))
                        k = (est[e][3] - 1) % 5
                        (iszero(v) || k == 0 || k == 4) && return big(Inf)
                        h = est[e][2][pt]
                        (est[e - 1][2][pt] == h || est[e + 1][2][pt] == h) && return big(Inf)
                        return max(abs(first(at(e + 1)) - v) / 1000, abs(v - first(at(e - 1))) / 11) / abs(v)
                    end
                    return first(at(argmin(rel, cands)))
                end
                cost(e) = (h = est[e][2][pt]; iszero(h) ? big(Inf) : abs(wants[pt][below(est[e][1])[1]][below(est[e][1])[2]]) / h)
                return first(at(argmin(cost, cands)))
            end
        end
    end
end

# ---------------------------------------------------------------------------------------------
# The comparison of one functional and spin case
# ---------------------------------------------------------------------------------------------

# The largest value of each measured quantity, with the point and field where it occurs.
mutable struct Worst
    value::Float64
    point::Any
    field::Symbol
end
Worst() = Worst(0.0, nothing, :none)
function record!(w::Worst, v, p, field)
    (isnan(v) || v > w.value) && ((w.value, w.point, w.field) = (isnan(v) ? Inf : v, p, field))
    return w
end

const RESULTS = Dict{Tuple{String, Symbol, Symbol}, Worst}()
result(name, spin, item) = get!(Worst, RESULTS, (name, spin, item))

# Ten points spread evenly over a population, in its order.
subgrid(pop) = isempty(pop) ? pop : pop[unique(round.(Int, range(1, length(pop); length = 10)))]

# The known differences of `above` (Libxc's error against `spec_big` beyond FLOOR, over the entries
# not routed to `spec_big` by `routed_components`) are moved to `known` and compared with `spec_big`
# (`record_known!`); the other points take the items below, with their routed entries compared with
# `spec_big` (`routed_jl`) instead of Libxc.
# The Richardson differences of the points in `near` (`near_polarized_points`) are printed, not
# gated: there the differences of Libxc's order 2 are rounding noise on the scale of the steps.
# Measured: 0.61 for lda_c_pw at ((3.15e-10, 631),), where Libxc's v2rho2_αα, formed from the
# rounded ζ, is between 5e-16 and 1.9e-4 relative off at the five points of the differences (about
# eps/(1 − |ζ|) = 2.2e-4 at 1 − |ζ| = 1e-12), and 2.0e4 for pbe_c at v3sigma3 at
# ((3.15e-7, 631), (2.8e-14, 0.071, 1.8e11)), where a step of 1e-3 to 1e-1 of σαα changes
# v2sigma2 (8e-26) by far less than its rounding, so the differences are its rounding alone.
#
# The row loop passes the above points in chunks of CHUNK: the BigFloat fields and Libxc's shifted
# fields of the Richardson differences are held for one chunk at a time (a polarized meta-GGA row
# has about 2.8e5 above points, whose order-3 BigFloat fields alone take several gigabytes).
const CHUNK = 512
# Every PARAM32_STRIDE-th point of a Float32 pass records the difference of the exact functions
# of the Float32 and Float64 functionals (`param32`, printed, not gated).
const PARAM32_STRIDE = 16
function compare_float64(name, refs, f, fb, sb, spin, above, names, known, rule8, near)
    fam = family(f)
    lx = libxc_fields(refs, fam, spin, above)
    wants = [bigfields(fb, 3, p) for p in above]
    own = [[sample_routed(f, p, names[k]) for k in eachindex(wants[i])] for (i, p) in pairs(above)]
    rich = richardson_order3(refs, fam, spin, above, wants; routed = own, sigma_own = sigma_own_scale(f))
    for (i, p) in pairs(above)
        jl2 = fields_at(f, 2, p)
        jl3 = fields_at(f, 3, p)
        want = wants[i]
        if isnothing(jl2) || isnothing(jl3)
            record!(result(name, spin, :rejected), 1.0 + result(name, spin, :rejected).value, p, :none)
            continue
        end
        length(jl2) == length(lx[i]) || error("$name $spin: $(length(jl2)) fields at order 2, Libxc gives $(length(lx[i]))")
        # `spec_big` decides only where Libxc is not already within FLOOR/2 of the exact function of the
        # Float64 functional (`want`; the two exact functions differ by the rounding of the parameters,
        # about 1e-16), and in the rows that route entries to it, which select them by its values.
        decided = !haskey(ROUTED, (name, spin)) && maximum(k -> field_relerr(lx[i][k], want[k]), eachindex(jl2)) <= FLOOR / 2
        spec = decided ? want : bigfields(sb, 2, p)
        routed = [decided ? Int[] : routed_components(name, spin, f, p, names, k, spec) for k in eachindex(jl2)]
        kept = [setdiff(eachindex(spec[k]), routed[k]) for k in eachindex(jl2)]
        if !decided && maximum(k -> field_relerr(lx[i][k][kept[k]], spec[k][kept[k]]), eachindex(jl2)) > FLOOR
            s8 = has_rule8(f) ? rule8_big(sb, p) : nothing
            if !isnothing(s8) && maximum(k -> field_relerr(lx[i][k][kept[k]], s8[k][kept[k]]), eachindex(jl2)) <= FLOOR
                push!(rule8, p)
                for k in eachindex(jl2)
                    record!(result(name, spin, :rule8_libxc), field_relerr(lx[i][k][kept[k]], spec[k][kept[k]]), p, names[k])
                    record!(result(name, spin, :rule8_jl), field_relerr(jl2[k], spec[k]), p, names[k])
                end
                continue
            end
            push!(known, p)
            record_known!(name, spin, f, p, jl2, lx[i], spec, names)
            continue
        end
        for k in eachindex(jl2)
            length(jl2[k]) == length(lx[i][k]) || error("$name $spin $(names[k]): layout lengths differ from Libxc")
            # The m of the zero rule is the largest exact entry of the kept ones: that of the field
            # where only entries below ROUTE_THETA of it are routed, and no larger where a
            # functional's own rule routes a larger one.
            g, l, w = jl2[k][kept[k]], lx[i][k][kept[k]], want[k][kept[k]]
            if !isempty(w)
                record!(result(name, spin, :libxc), libxc_ratio(g, l, w), p, names[k])
                record!(result(name, spin, :conditioning), conditioning_ratio(g, l, w), p, names[k])
                record!(result(name, spin, :libxc_vs_big), field_relerr(l, w), p, names[k])
            end
            record!(result(name, spin, :jl_vs_big), field_relerr(jl2[k], want[k]), p, names[k])
            for c in routed[k]
                record!(result(name, spin, :routed_count), 1.0 + result(name, spin, :routed_count).value, p, names[k])
                item = Symbol(:routed_count_, names[k])
                record!(result(name, spin, item), 1.0 + result(name, spin, item).value, p, names[k])
                record!(result(name, spin, :routed_jl), field_relerr([jl2[k][c]], [spec[k][c]]), p, names[k])
                record!(result(name, spin, :routed_libxc), field_relerr([lx[i][k][c]], [spec[k][c]]), p, names[k])
            end
        end
        n2 = length(jl2)
        for k in (n2 + 1):length(jl3)
            record!(result(name, spin, :order3), field_relerr(jl3[k], want[k]), p, names[k])
            record!(result(name, spin, p in near ? :richardson_near : :richardson), richardson_relerr(rich[i][k - n2], want[k]), p, names[k])
            skipped = count(isnothing, rich[i][k - n2])
            skipped > 0 && record!(result(name, spin, :richardson_routed), skipped + result(name, spin, :richardson_routed).value, p, names[k])
        end
    end
    return
end

# Order 4 against BigFloat, on ten points spread over the above points (`subgrid`).
function compare_order4(name, f, fb, spin, above, names)
    for p in subgrid(above)
        got = fields_at(f, 4, p)
        want = bigfields(fb, 4, p)
        for k in eachindex(want)
            field_order(names[k]) == 4 && record!(result(name, spin, :order4), field_relerr(got[k], want[k]), p, names[k])
        end
    end
    return
end

# A known difference: Libxc's error against `spec_big` over the entries not routed to it
# (`routed_components`) and PureXC's over every entry, per field at orders 0 to 2 by the zero rule.
function record_known!(name, spin, f, p, jl2, lx, spec, names)
    for k in eachindex(jl2)
        kept = setdiff(eachindex(spec[k]), routed_components(name, spin, f, p, names, k, spec))
        record!(result(name, spin, :known_libxc), field_relerr(lx[k][kept], spec[k][kept]), p, names[k])
        record!(result(name, spin, :known_jl), field_relerr(jl2[k], spec[k]), p, names[k])
    end
    return
end

# The points where Libxc and PureXC decide the ζ-factor rule differently, all known differences.
function compare_straddles(name, refs, f, sb, spin, pop, names, known)
    isempty(pop) && return
    lx = libxc_fields(refs, family(f), spin, pop)
    for (i, p) in pairs(pop)
        jl2 = fields_at(f, 2, p)
        isnothing(jl2) && continue
        push!(known, p)
        record_known!(name, spin, f, p, jl2, lx[i], bigfields(sb, 2, p), names)
    end
    return
end

# The tie points (`item` :tie) and the points of the ε_ζ band (:band): PureXC against `spec_big`
# (gated, (a) FLOOR) and against Libxc (printed), per field at orders 0 to 2 by the zero rule.
function compare_bigfloat(name, refs, f, sb, spin, pop, names, item)
    isempty(pop) && return
    lx = libxc_fields(refs, family(f), spin, pop)
    for (i, p) in pairs(pop)
        got = fields_at(f, 2, p)
        if isnothing(got)
            r = Symbol(item, :_rejected)
            record!(result(name, spin, r), 1.0 + result(name, spin, r).value, p, :none)
            continue
        end
        spec = bigfields(sb, 2, p)
        for k in eachindex(got)
            u = uniform_gas_entries(f, p, names[k])
            kept = setdiff(eachindex(spec[k]), u)
            record!(result(name, spin, Symbol(item, :_jl)), field_relerr(got[k][kept], spec[k][kept]), p, names[k])
            for c in u
                r = Symbol(item, :_uniform)
                record!(result(name, spin, r), 1.0 + result(name, spin, r).value, p, names[k])
                record!(result(name, spin, Symbol(item, :_uniform_jl)), field_relerr([got[k][c]], [spec[k][c]]), p, names[k])
            end
            record!(result(name, spin, Symbol(item, :_libxc)), field_relerr(got[k], lx[i][k]), p, names[k])
        end
    end
    return
end

# Below points: the largest relative difference of the outputs at orders 0 to 2
# from Libxc and from BigFloat, per the zero rule. Printed, not gated.
function compare_ungated(name, refs, f, fb, spin, pop, item, names)
    isempty(pop) && return
    lx = libxc_fields(refs, family(f), spin, pop)
    for (i, p) in pairs(pop)
        got = fields_at(f, 2, p)
        isnothing(got) && continue
        want = bigfields(fb, 2, p)
        for k in eachindex(got)
            record!(result(name, spin, Symbol(item, :_libxc)), field_relerr(got[k], lx[i][k]), p, names[k])
            record!(result(name, spin, Symbol(item, :_big)), field_relerr(got[k], want[k]), p, names[k])
        end
    end
    return
end

# Float32: the accuracy items on the points that, rounded to Float32, are above both the Float64
# and the Float32 thresholds (the Float32 ε_ζ is eps(Float32)) and straddle neither, and the
# finiteness item on every grid point and at `band_points`. The oracle is the exact function of the
# Float32 functional (`exact_big(f32)`, its parameters rounded to Float32), so the items measure the
# evaluation error; above `_float32_max_order`, where the call evaluates the default functional in
# Float64, it is that default functional in BigFloat with the Float32 thresholds
# (`PureXC._widened(f32, BigFloat)`, the `exact_spec` of the per-entry tests); κ̂ comes from the Float64 functional and its exact function at the same point.
# The difference of the two exact functions (the rounding of the parameters) is recorded per order,
# not gated.
# With `points`, the per-point items run over those points (a part of `pts`) and, with `tail`, the
# order-4 subgrid and `band_points` follow; it returns the number of above points of `points`.
function compare_float32(name, f64, f32, fb, spin, pts, names; points = pts, tail = true)
    t64, t32 = thresholds_of(f64), thresholds_of(f32)
    z64, z32 = zeta_thresholds(f64), zeta_thresholds(f32)
    fb32, fw = exact_big(f32), PureXC._widened(f32, BigFloat)
    oracle32(K) = K > PureXC._float32_max_order(typeof(f32)) ? fw : fb32
    isabove(q) = is_above(q, t64) && is_above(q, t32) && !zeta_tie(q, z64) && !zeta_tie(q, z32) && !libxc_straddles(q, z64)
    # Each exact function is evaluated once per point, at the highest order any check of the point
    # needs, and the lower orders are read from that result (they are its leading fields).
    topK(o) = o === fb ? 3 : maximum(K for K in 1:3 if oracle32(K) === o; init = 0)
    above32 = 0
    for (index, p) in enumerate(points)
        q = to_float32(p)
        ab = isabove(q)
        exact = IdDict{Any, Tuple{Int, Any}}()
        function exact_fields(o, K)
            Kc, r = get(exact, o, (-1, nothing))
            if Kc < K
                Kc = ab ? max(K, topK(o)) : K
                r = bigfields(o, Kc, q)
                exact[o] = (Kc, r)
            end
            return r[1:count(k -> field_order(names[k]) <= K, eachindex(names))]
        end
        # Each order is read from the call of that order (orders 0 and 1 from an order-1 call), so
        # that it is measured in the evaluation type of that call: an XC is evaluated in Float32
        # only to order 1.
        for (K, orders) in ((1, 0:1), (2, 2:2), (3, 3:3), (4, 4:4))
            got = fields_at(f32, K, q)
            if isnothing(got)
                ab && K == 2 && record!(result(name, spin, :rejected32), 1.0 + result(name, spin, :rejected32).value, q, :none)
                continue
            end
            # The exact values are needed only where an output is not finite, or at an above point.
            want32 = all(c -> all(isfinite, c), got) ? nothing : exact_fields(oracle32(K), K)
            record_nonfinite32!(name, spin, got, want32, names, orders, q)
            ab && K <= 3 || continue
            want32 = something(want32, exact_fields(oracle32(K), K))
            K == 2 && (above32 += 1)
            # κ̂ ≥ 0 only enlarges the allowance max(1, κ̂), so the ratio with κ̂ = 0 bounds the ratio
            # above; the Float64 functional's exact function and its error are evaluated only where
            # that bound exceeds the largest ratio recorded so far (the ratio then can change the
            # maximum), and, for the printed `param32` difference, on every PARAM32_STRIDE-th point.
            ratio0(k) = float32_ratio(got[k], nothing, want32[k], nothing)
            need = index % PARAM32_STRIDE == 1 || any(k -> field_order(names[k]) in orders && ratio0(k) > result(name, spin, Symbol(:float32_order, field_order(names[k]))).value, eachindex(got))
            need || continue
            want64 = exact_fields(fb, K)
            ref = fields_at(f64, K, q)
            for k in eachindex(got)
                j = field_order(names[k])
                j in orders || continue
                record!(result(name, spin, Symbol(:float32_order, j)), float32_ratio(got[k], ref[k], want32[k], want64[k]), q, names[k])
                record!(result(name, spin, Symbol(:param32_order, j)), field_relerr(want32[k], want64[k]), q, names[k])
            end
        end
    end
    tail || return above32
    for p in subgrid(filter(p -> isabove(to_float32(p)), pts))
        q = to_float32(p)
        got = fields_at(f32, 4, q)
        isnothing(got) && continue
        want32, want64, ref = bigfields(oracle32(4), 4, q), bigfields(fb, 4, q), fields_at(f64, 4, q)
        for k in eachindex(got)
            field_order(names[k]) == 4 || continue
            record!(result(name, spin, :float32_order4), float32_ratio(got[k], ref[k], want32[k], want64[k]), q, names[k])
            record!(result(name, spin, :param32_order4), field_relerr(want32[k], want64[k]), q, names[k])
        end
    end
    for q in band_points(family(f32), spin), (K, orders) in ((1, 0:1), (2, 2:2), (3, 3:3), (4, 4:4))
        got = fields_at(f32, K, q)
        isnothing(got) && continue
        want32 = all(c -> all(isfinite, c), got) ? nothing : bigfields(oracle32(K), K, q)
        record_nonfinite32!(name, spin, got, want32, names, orders, q)
    end
    return above32
end

# The finiteness item: each non-finite output at the orders `orders` of the fields `got` at the
# Float32 point q is counted, unless it is the infinity of the sign of its exact value `want32`
# where that exceeds floatmax(Float32).
function record_nonfinite32!(name, spin, got, want32, names, orders, q)
    for k in eachindex(got), i in eachindex(got[k])
        j = field_order(names[k])
        (j in orders && !isfinite(got[k][i])) || continue
        g, w = got[k][i], want32[k][i]
        item = Symbol(:nonfinite32_order, j)
        isinf(g) && abs(w) > floatmax(Float32) && sign(g) == sign(w) && continue
        record!(result(name, spin, item), 1.0 + result(name, spin, item).value, q, names[k])
    end
    return
end

# Float32 points of the finiteness item below the grid, at the smallest accepted densities and σ:
# n = 1e-12 and 21 log-spaced values over [1e-12, 1e-11]; for a GGA or meta-GGA, σ = 0 and 10^m for
# m = −40 … −28 (restricted σ; polarized σ_cc in each channel that is not empty, with σαβ =
# ±√σαα·√σββ); for a meta-GGA, τ = 0, 1e-20 and 1e-12 (restricted τ; polarized τ_σ in each channel
# that is not empty, 0 in an empty one). Polarized splits: one channel empty in either order, equal
# channels and 9:1. There, at order 2, pbe_x(Float32) and pbe_c(Float32) give v2sigma2 entries
# beyond floatmax(Float32) of opposite signs, while their exact sum is beyond floatmax(Float32) too
# (at (1e-12, 0), 5.93e43).
function band_points(fam, spin)
    ns = unique(Float32[1.0f-12; Float32.(exp10.(range(-12, -11; length = 21)))])
    splits(n) = ((n, 0.0f0), (0.0f0, n), (n / 2, n / 2), (Float32(0.9 * n), Float32(0.1 * n)))
    if fam === :lda
        spin === :restricted && return [(n,) for n in ns]
        return [(ρ,) for n in ns for ρ in splits(n)]
    end
    σs = Float32[0; Float32.(exp10.(-40:-28))]
    τs = (0.0f0, 1.0f-20, 1.0f-12)
    if spin === :restricted
        fam === :gga && return [(n, σ) for n in ns for σ in σs]
        return [(n, σ, τ) for n in ns for σ in σs for τ in τs]
    end
    pts = Tuple{NTuple{2, Float32}, NTuple{3, Float32}}[((0.0f0, 1.1215681f-12), (0.0f0, -0.0f0, 0.0f0))]
    for n in ns, ρ in splits(n), σ in σs
        a, b = iszero(ρ[1]) ? 0.0f0 : σ, iszero(ρ[2]) ? 0.0f0 : σ
        c = sqrt(a) * sqrt(b)
        push!(pts, (ρ, (a, c, b)), (ρ, (a, -c, b)))
    end
    fam === :gga && return pts
    channel(ρ, τ) = (iszero(ρ[1]) ? 0.0f0 : τ, iszero(ρ[2]) ? 0.0f0 : τ)
    return [(p..., channel(p[1], τ)) for p in pts for τ in τs]
end

# ---------------------------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------------------------

const COUNTS = Dict{Tuple{String, Symbol}, NamedTuple}()
const KNOWN_POINTS = Dict{Tuple{String, Symbol}, Vector{Any}}()
const RULE8_POINTS = Dict{Tuple{String, Symbol}, Vector{Any}}()
const TIES = Dict{Tuple{String, Symbol}, Vector{Any}}()
const BANDS = Dict{Tuple{String, Symbol}, Vector{Any}}()

# PUREXC_LIBXC_STATE, a file path, makes the run resumable: each step of a row (`step!`: a chunk of
# the above points, of the below points or of the grid's Float32 points, or one of the other items)
# is recorded there when it completes, with the results so far, and a run that finds the file skips
# the steps it records and continues from them. Default: no file, nothing recorded.
const STATE_FILE = get(ENV, "PUREXC_LIBXC_STATE", "")
const DONE = Set{Any}()
const ABOVE32 = Dict{Tuple{String, Symbol}, Int}()
if !isempty(STATE_FILE) && isfile(STATE_FILE)
    let s = deserialize(STATE_FILE)
        union!(DONE, s.done)
        merge!(RESULTS, s.results)
        merge!(KNOWN_POINTS, s.known)
        merge!(RULE8_POINTS, s.rule8)
        merge!(ABOVE32, s.above32)
    end
    println("resumed from ", STATE_FILE, ": ", length(DONE), " steps done")
end
function step!(body, key)
    key in DONE && return
    body()
    push!(DONE, key)
    if !isempty(STATE_FILE)
        tmp = STATE_FILE * ".tmp"
        serialize(tmp, (; done = DONE, results = RESULTS, known = KNOWN_POINTS, rule8 = RULE8_POINTS, above32 = ABOVE32))
        mv(tmp, STATE_FILE; force = true)
    end
    return
end

# The populations of a row: the tie points; the above points in the ε_ζ band of a PZ81 or P86 term
# (`in_zeta_band`), compared with `spec_big` as the ties are; the straddles; the other above points;
# and the below points.
for (name, build, ref) in RUN_FUNCTIONALS, spin in RUN_SPINS
    f64, f32 = build(Float64), build(Float32)
    refs = references(f64, ref)
    fb = exact_big(f64)
    sb = build(BigFloat)
    t64, z64 = thresholds_of(f64), zeta_thresholds(f64)
    pts = grid_points(family(f64), spin)
    near_pts = spin === :polarized ? near_polarized_points(family(f64)) : Any[]
    near = Set(near_pts)
    append!(pts, near_pts)
    ties = filter(p -> zeta_tie(p, z64), pts)
    rest = filter(p -> !zeta_tie(p, z64), pts)
    band = filter(p -> is_above(p, t64) && in_zeta_band(f64, p), rest)
    rest = filter(p -> !(is_above(p, t64) && in_zeta_band(f64, p)), rest)
    straddles = filter(p -> libxc_straddles(p, z64) && is_above(p, t64), rest)
    above = filter(p -> is_above(p, t64) && !libxc_straddles(p, z64), rest)
    below = filter(p -> !is_above(p, t64), rest)
    known = get!(Vector{Any}, KNOWN_POINTS, (name, spin))
    rule8 = get!(Vector{Any}, RULE8_POINTS, (name, spin))
    get!(ABOVE32, (name, spin), 0)
    names = collect(keys(xc_derivatives(f64, Val(4), first(above)...)))
    t = @elapsed begin
        for (c, chunk) in enumerate(Iterators.partition(above, CHUNK))
            step!(() -> compare_float64(name, refs, f64, fb, sb, spin, chunk, names, known, rule8, near), (name, spin, :float64, c))
        end
        step!(() -> compare_order4(name, f64, fb, spin, above, names), (name, spin, :order4))
        step!(() -> compare_straddles(name, refs, f64, sb, spin, straddles, names, known), (name, spin, :straddles))
        for (c, chunk) in enumerate(Iterators.partition(below, CHUNK))
            step!(() -> compare_ungated(name, refs, f64, fb, spin, chunk, :below, names), (name, spin, :below, c))
        end
        step!(() -> compare_bigfloat(name, refs, f64, sb, spin, ties, names, :tie), (name, spin, :tie))
        step!(() -> compare_bigfloat(name, refs, f64, sb, spin, band, names, :band), (name, spin, :band))
        for (c, chunk) in enumerate(Iterators.partition(pts, CHUNK))
            step!((name, spin, :float32, c)) do
                ABOVE32[(name, spin)] += compare_float32(name, f64, f32, fb, spin, pts, names; points = chunk, tail = false)
            end
        end
        step!(() -> compare_float32(name, f64, f32, fb, spin, pts, names; points = Any[]), (name, spin, :float32_tail))
    end
    above32 = ABOVE32[(name, spin)]
    TIES[(name, spin)] = ties
    BANDS[(name, spin)] = band
    COUNTS[(name, spin)] = (; grid = length(pts), above = length(above), below = length(below), known = length(known), rule8 = length(rule8), ties = length(ties), band = length(band), above32)
    @printf("%-13s %-10s grid %6d above %6d below %6d known %4d rule8 %5d ties %5d band %4d above32 %6d  %.1f s\n", name, spin, length(pts), length(above), length(below), length(known), length(rule8), length(ties), length(band), above32, t)
    flush(stdout)
end

# A sample row: on every SAMPLE_STRIDE-th above point outside the ε_ζ band and the ties, item (A) at
# orders 0 to 2 against the sum of Libxc's components weighted by the XC's Float64 weights (1 for a
# single functional), by the zero rule, with each entry below ROUTE_THETA times the largest exact
# |entry| of its field compared with `spec_big` instead (the composite inherits the rounding noise
# of Libxc's components there), and each point where Libxc's error against `spec_big` over the other
# entries exceeds FLOOR a known difference, compared with `spec_big` over every entry. The points in
# the ε_ζ band and the tie points are compared with `spec_big` over every entry. Every comparison
# with `spec_big` is (a) FLOOR.
function compare_sample(name, f, sb, refs, spin, pts, names, known)
    lx = libxc_fields(refs, family(f), spin, pts)
    for (i, p) in pairs(pts)
        jl2 = fields_at(f, 2, p)
        if isnothing(jl2)
            record!(result(name, spin, :rejected), 1.0 + result(name, spin, :rejected).value, p, :none)
            continue
        end
        spec = bigfields(sb, 2, p)
        if in_zeta_band(f, p) || zeta_tie(p, zeta_thresholds(f))
            record!(result(name, spin, :band_count), 1.0 + result(name, spin, :band_count).value, p, :none)
            for k in eachindex(jl2)
                record!(result(name, spin, :band_jl), field_relerr(jl2[k], spec[k]), p, names[k])
            end
            continue
        end
        routed = [union(findall(x -> abs(x) < ROUTE_THETA * maximum(abs, spec[k]), spec[k]), sample_routed(f, p, names[k])) for k in eachindex(spec)]
        kept = [setdiff(eachindex(spec[k]), routed[k]) for k in eachindex(spec)]
        if maximum(k -> field_relerr(lx[i][k][kept[k]], spec[k][kept[k]]), eachindex(jl2)) > FLOOR
            push!(known, p)
            for k in eachindex(jl2)
                record!(result(name, spin, :known_libxc), field_relerr(lx[i][k][kept[k]], spec[k][kept[k]]), p, names[k])
                record!(result(name, spin, :known_jl), field_relerr(jl2[k], spec[k]), p, names[k])
            end
            continue
        end
        for k in eachindex(jl2)
            record!(result(name, spin, :libxc), libxc_ratio(jl2[k][kept[k]], lx[i][k][kept[k]], spec[k][kept[k]]), p, names[k])
            for c in routed[k]
                record!(result(name, spin, :routed_count), 1.0 + result(name, spin, :routed_count).value, p, names[k])
                record!(result(name, spin, :routed_jl), field_relerr([jl2[k][c]], [spec[k][c]]), p, names[k])
            end
        end
    end
    return
end

# A sample row records its results under `sample_key(name)`, apart from the full row of the same
# functional.
sample_key(name) = name * " (sample)"
for (name, build, ref) in RUN_SAMPLES, spin in RUN_SPINS
    f = build(Float64)
    key = sample_key(name)
    pts = grid_points(family(f), spin)
    spin === :polarized && append!(pts, near_polarized_points(family(f)))
    above = filter(p -> is_above(p, thresholds_of(f)), pts)
    sample = above[1:SAMPLE_STRIDE:end]
    known = Any[]
    names = collect(keys(xc_derivatives(f, Val(2), first(sample)...)))
    t = @elapsed compare_sample(key, f, build(BigFloat), references(f, ref), spin, sample, names, known)
    KNOWN_POINTS[(key, spin)] = known
    routed = haskey(RESULTS, (key, spin, :routed_count)) ? Int(RESULTS[(key, spin, :routed_count)].value) : 0
    COUNTS[(key, spin)] = (; grid = length(pts), above = length(above), sample = length(sample), known = length(known), routed)
    @printf("%-22s %-10s grid %6d above %6d sample %6d known %4d routed %6d  %.1f s\n", key, spin, length(pts), length(above), length(sample), length(known), routed, t)
    flush(stdout)
end

println("\nMeasured maxima (item, functional, spin: value at field, point)")
for key in sort(collect(keys(RESULTS)); by = k -> (string(k[3]), k[1], string(k[2])))
    w = RESULTS[key]
    @printf("%-22s %-13s %-10s %.4g  %s  %s\n", key[3], key[1], key[2], w.value, w.field, string(w.point))
end
println("\nKnown differences (count, Libxc's largest error against spec_big, PureXC's largest error)")
for ((name, spin), pts) in sort(collect(KNOWN_POINTS); by = first)
    lxe = haskey(RESULTS, (name, spin, :known_libxc)) ? RESULTS[(name, spin, :known_libxc)].value : 0.0
    jle = haskey(RESULTS, (name, spin, :known_jl)) ? RESULTS[(name, spin, :known_jl)].value : 0.0
    @printf("%-13s %-10s %d points, Libxc %.4g, PureXC %.4g: %s\n", name, spin, length(pts), lxe, jle, join(string.(pts), ", "))
end
println("\nRule-8 points (count, Libxc's largest error against spec_big, PureXC's largest error)")
for ((name, spin), pts) in sort(collect(RULE8_POINTS); by = first)
    lxe = haskey(RESULTS, (name, spin, :rule8_libxc)) ? RESULTS[(name, spin, :rule8_libxc)].value : 0.0
    jle = haskey(RESULTS, (name, spin, :rule8_jl)) ? RESULTS[(name, spin, :rule8_jl)].value : 0.0
    @printf("%-13s %-10s %d points, Libxc %.4g, PureXC %.4g: %s\n", name, spin, length(pts), lxe, jle, join(string.(pts[1:min(end, 20)]), ", "))
end
println("\nRouted entries (count per field)")
for key in sort(collect(keys(RESULTS)); by = k -> (k[1], string(k[2]), string(k[3])))
    startswith(string(key[3]), "routed_count_") || continue
    @printf("%-13s %-10s %-12s %d\n", key[1], key[2], string(key[3])[14:end], Int(RESULTS[key].value))
end
println("\nTie points (u within a few roundings of ε_ζ): count")
for ((name, spin), pts) in sort(collect(TIES); by = first)
    @printf("%-13s %-10s %d\n", name, spin, length(pts))
end
flush(stdout)

value(name, spin, item) = haskey(RESULTS, (name, spin, item)) ? RESULTS[(name, spin, item)].value : 0.0

@testset "PureXC against Libxc 7.0.0 and BigFloat" begin
    for (name, _, _) in RUN_FUNCTIONALS, spin in RUN_SPINS
        @testset "$name $spin" begin
            v(item) = value(name, spin, item)
            # No above point is a caller error.
            @test v(:rejected) == 0
            @test v(:rejected32) == 0
            # The tie points are exactly the rows ζ = ±(1 − eps) of the grid.
            ties = TIES[(name, spin)]
            @test length(ties) == TIE_COUNT[(name, spin)]
            @test all(p -> abs(1 - abs((big(p[1][1]) - big(p[1][2])) / (big(p[1][1]) + big(p[1][2])))) < 4 * big(eps(1.0)), ties)
            # The tie points against spec_big, (a) FLOOR.
            @test v(:tie_jl) <= FLOOR
            # The points of the ε_ζ band: their count, measured (`BAND_COUNT`); none a caller error;
            # PureXC against spec_big, (a) FLOOR.
            @test length(BANDS[(name, spin)]) == get(BAND_COUNT, (name, spin), 0)
            @test v(:band_rejected) == 0
            @test v(:band_jl) <= FLOOR
            # Known differences: their count and Libxc's largest error, measured (`KNOWN`); PureXC
            # against spec_big within FLOOR, (a).
            n, e = KNOWN[(name, spin)]
            @test length(KNOWN_POINTS[(name, spin)]) == n
            @test iszero(n) ? v(:known_libxc) == 0 : isapprox(v(:known_libxc), e; rtol = 1.0e-3)
            @test v(:known_jl) <= FLOOR
            # Rule-8 points: their count and Libxc's largest error against spec_big, measured
            # (`RULE8`); PureXC against spec_big within FLOOR, (a).
            n8, e8 = get(RULE8, (name, spin), (0, 0.0))
            @test length(RULE8_POINTS[(name, spin)]) == n8
            @test iszero(n8) ? iszero(v(:rule8_libxc)) : isapprox(v(:rule8_libxc), e8; rtol = 1.0e-3)
            @test v(:rule8_jl) <= FLOOR
            # Entries routed to spec_big: their count per routed population and in all, measured
            # (`ROUTED`); PureXC against spec_big within FLOOR, (a).
            pops = get(ROUTED, (name, spin), ())
            for r in pops
                @test v(Symbol(:routed_count_, r.field)) == r.count
            end
            @test v(:routed_count) == sum(r -> r.count, pops; init = 0)
            @test v(:routed_jl) <= FLOOR
            # Float64, orders 0 to 2: (A) against Libxc, (B) against BigFloat.
            @test v(:libxc) <= 1
            @test v(:conditioning) <= C_B[(name, spin)][1]
            # Float64, orders 3 and 4, against BigFloat; Richardson differences of Libxc's order 2.
            @test v(:order3) <= FLOOR
            @test v(:order4) <= FLOOR
            @test v(:richardson) <= RICHARDSON_TOL
            # Float32: accuracy at orders 0 to 4 and finiteness at orders 0 to 4.
            for j in 0:4
                @test v(Symbol(:float32_order, j)) <= C_32[(name, spin)][1]
                @test v(Symbol(:nonfinite32_order, j)) == 0
            end
        end
    end
    # The sample rows: (A) against the weighted Libxc components; the count of known differences,
    # Libxc's largest error over them and the count of routed entries, measured per platform
    # (`SAMPLE_KNOWN`); PureXC against spec_big at the known differences and routed entries, (a)
    # FLOOR.
    for (name, _, _) in RUN_SAMPLES, spin in RUN_SPINS
        @testset "$name $spin (sample)" begin
            v(item) = value(sample_key(name), spin, item)
            n, e, r = SAMPLE_KNOWN[(Sys.KERNEL, Sys.ARCH)][(name, spin)]
            @test v(:rejected) == 0
            @test v(:libxc) <= 1
            @test length(KNOWN_POINTS[(sample_key(name), spin)]) == n
            @test iszero(n) ? v(:known_libxc) == 0 : isapprox(v(:known_libxc), e; rtol = 1.0e-3)
            @test v(:known_jl) <= FLOOR
            @test v(:routed_count) == r
            @test v(:routed_jl) <= FLOOR
            # The ε_ζ band and the ties: their count (`SAMPLE_BAND`) and PureXC against spec_big,
            # (a) FLOOR.
            @test v(:band_count) == get(SAMPLE_BAND, (name, spin), 0)
            @test v(:band_jl) <= FLOOR
        end
    end
end

# The reference rows of `mgga/mgga_x_tpss.md` (section 9), Libxc 7.0.0: the point and the outputs
# of orders 0 to 2 in the order of `layout_splits` (zk, then vrho, vsigma, vtau, v2rho2, v2rhosigma,
# v2rhotau, v2sigma2, v2sigmatau, v2tau2), each a tuple of its components in Libxc's layout.
const MGGA_X_TPSS_ROWS = (
    (
        (1.0e-6, 1.0e-14, 2.0e-9),
        (
            (-0.009315968074692066,), (-0.008238912494936374,), (-166520.10955851976,), (0.0774473950722437,),
            (-2350.5937857017984,), (-6.823926993851791e10,), (427201.04572504526,), (1.269664659031772e19,),
            (-1.449334791757849e13,), (-1.9958269884110007e7,),
        ),
    ),
    (
        (0.01, 0.001, 0.05),
        (
            (-0.22825726994550086,), (-0.1995672045223114,), (-0.3958396213022526,), (9.376923306930966e-5,),
            (14.165722096164657,), (-79.65204489728285,), (0.05070996708404607,), (498.33642264435974,),
            (-0.05508619610953601,), (-0.004697514706857614,),
        ),
    ),
    (
        (1.0, 0.5, 0.3),
        (
            (-0.7565568218934684,), (-0.9973104261775326,), (-0.025902339406592718,), (0.04620889905673011,),
            (-0.3403911409750944,), (0.011454834888410353,), (-0.014637561870593977,), (-0.030905914310199154,),
            (0.12857900680129095,), (-0.344408160433408,),
        ),
    ),
    (
        (100.0, 1.0e4, 200.0),
        (
            (-3.483425934921989,), (-4.638338170051875,), (-0.0001008985089845997,), (0.006202957765534789,),
            (-0.015450424131050411,), (-1.8928667804573796e-8,), (-1.696637312386017e-6,), (-2.8318782043990468e-9,),
            (6.358228926316947e-7,), (-5.655979798235456e-5,),
        ),
    ),
    (
        ((0.3, 0.1), (0.02, 0.005, 0.01), (0.1, 0.05)),
        (
            (-0.5848454357223708,), (-0.8429365291630762, -0.5770300680831014),
            (-0.04418984708480127, 0.0, -0.1429992157343097), (0.014565419530911962, 0.028907210171050687),
            (-0.9396605686175941, 0.0, -2.165228452204076),
            (0.03540125244380407, 0.0, 0.0, 0.0, 0.0, 1.155749781945165),
            (-0.005812435596500538, 0.0, 0.0, -0.07968605990996708),
            (-0.7876872355153048, 0.0, 0.0, 0.0, 0.0, -8.809217013744647),
            (0.5418564376444602, 0.0, 0.0, 0.0, 0.0, 3.7200371578130453),
            (-0.1920625150343502, 0.0, -1.2104174592924168),
        ),
    ),
    (
        ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (0.3, 1.0e-3)),
        (
            (-0.9527935536204559,), (-1.2571260077836202, -0.10013868491778742),
            (-0.03134414307036131, 0.0, -16.115039690117378), (0.054797272486535806, 0.000526915694243862),
            (-0.42628619946602003, 0.0, -84.34321569440766),
            (0.011287821354429588, 0.0, 0.0, 0.0, 0.0, 18561.168822273452),
            (-0.015612463202185806, 0.0, 0.0, 0.8803223174497318),
            (-0.0361865885897639, 0.0, 0.0, 0.0, 0.0, 753831.2282700929),
            (0.15750630838480806, 0.0, 0.0, 0.0, 0.0, 549.2004934992143),
            (-0.4253234109461404, 0.0, -1.512297318917367),
        ),
    ),
)

# The meta-GGA layout: the fields `libxc_fields` returns for a meta-GGA, named by `split_name`, are
# those of FIELD_SIZES in its order, each with as many components as `layout` gives it; mapped by
# `libxc_fields`, Libxc's mgga_x_tpss reproduces the reference rows, (a) FLOOR by the zero rule
# (Libxc leaves rounding noise where the rows have exact zeros); and every Laplacian output of
# mgga_x_tpss, a functional of τ only, stays 0.
if "mgga_layout" in ONLY
    @testset "Libxc meta-GGA layout (mgga_x_tpss reference rows)" begin
        for spin in SPINS
            sizes = FIELD_SIZES[(:mgga, spin)]
            nρ, nσ = nvars(:mgga, spin)
            splits = layout_splits(nσ, ntau(:mgga, spin), 2)
            @test [:e; map(split_name, splits)] == collect(keys(sizes))
            @test map(length, layout(nρ, nσ, ntau(:mgga, spin), 2)) == collect(values(sizes))
        end
        for (p, row) in MGGA_X_TPSS_ROWS
            spin = p[1] isa Tuple ? :polarized : :restricted
            lx = only(libxc_fields(((1.0, :mgga_x_tpss),), :mgga, spin, [p]))
            n = p[1] isa Tuple ? big(p[1][1]) + big(p[1][2]) : big(p[1])
            want = [isone(k) ? [n * big(row[1][1])] : big.(collect(row[k])) for k in eachindex(row)]
            @test length(lx) == length(want)
            @test all(k -> length(lx[k]) == length(want[k]), eachindex(want))
            @test maximum(k -> field_relerr(lx[k], want[k]), eachindex(want)) <= FLOOR
            pol = spin === :polarized
            input(j) = pol ? collect(p[j]) : [p[j]]
            _, lapl = libxc_evaluate(:mgga_x_tpss, :mgga, pol, (; rho = input(1), sigma = input(2), lapl = zero(input(3)), tau = input(3)), 1)
            @test keys(lapl) == keys(LAPL_SIZES[spin])
            @test all(v -> all(iszero, v), lapl)
        end
    end
end
