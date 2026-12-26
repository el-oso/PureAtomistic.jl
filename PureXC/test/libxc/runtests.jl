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
# dsd_pbep86(), mpw2plyp(), tpss(), scan(), m06l() and m062x(), which are compared with the sum of Libxc's components weighted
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
# point.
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
    ("scan_x", scan_x, :mgga_x_scan),
    ("scan_c", scan_c, :mgga_c_scan),
    ("scan", scan, (:mgga_x_scan, :mgga_c_scan)),
    ("m06l_x", m06l_x, :mgga_x_m06_l),
    ("m06l_c", m06l_c, :mgga_c_m06_l),
    ("m062x_c", m062x_c, :mgga_c_m06_2x),
    ("m06l", m06l, (:mgga_x_m06_l, :mgga_c_m06_l)),
    ("m062x_x", m062x_x, :hyb_mgga_x_m06_2x),
    ("m062x", m062x, (:hyb_mgga_x_m06_2x, :mgga_c_m06_2x)),
    ("wb97x_d", wb97x_d, :hyb_gga_xc_wb97x_d),
    ("wb97m_v", wb97m_v, :hyb_mgga_xc_wb97m_v),
    ("pbe_vdw", pbe_vdw, (:gga_x_pbe, :lda_c_pw)),
    ("b88_vdw", b88_vdw, (:gga_x_b88, :lda_c_pw)),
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

# Bound (a), the user's floor: relative difference from Libxc (orders 0 to 2), Float64.
const FLOOR = 1.0e-6
# Bound (c) of the Float32 items, max(|jl32 − big32| − floatmin(Float32), 0) ≤
# c·eps(Float32)·max(1, κ̂)·|big32| (`float32_ratio`), orders 0 to 2, per functional and spin case:
# (c, the measured maximum over the above points and the orders 0 to 2). pbe() above order 1, and
# the TPSS rows above order 0, evaluate their terms in Float64 and round once, so their maxima are
# at most 0.50. scan_x is limited by the condition of its entries: its worst entries, vtau of
# the restricted row at (1.5848932e-10, 1.1211765e-30, 1.3327177e-16) (BigFloat condition in the
# inputs 5.2e5) and vsigma_αα, vsigma_ββ of the polarized row at ((31.70, 126.79), (9.69e5, 6.15e6,
# 3.91e7), (5269.3, 53111)) (condition 3.6e4), are at order 1.
# m06l_x is limited by its evaluation in Float32 at orders 0 and 1: its worst entries, vsigma of the
# restricted row at (3.1622777, 8247.849, 345.5863) and vsigma_αα of the polarized row at
# ((6.151834e-8, 1.5773933e-9), (3.584041e-17, 2.7099013e-19, 2.0489625e-21), (7.719412e-11,
# 1.721115e-13)), are at order 1, with a BigFloat condition in the inputs of 234 at both (2.4 and
# 2.9 times it in eps(Float32)); at order 0 its worst entry, e at (0.0063095735, 1.3071959e-8,
# 6.444857e-6), reaches 33.5 at a condition of 2.06. The m06l_c and m06l rows evaluate in Float64
# and round once, as does m062x_x above order 0 (its order 0 stays within 0.5).
const C_32 = Dict(
    ("lda_x", :restricted) => (33, 2.452), ("lda_x", :polarized) => (39, 3.409),
    ("lda_c_pw", :restricted) => (79, 2.93), ("lda_c_pw", :polarized) => (320, 10.38),
    ("lda_c_pw_mod", :restricted) => (73, 3.348), ("lda_c_pw_mod", :polarized) => (220, 6.392),
    ("pbe_x", :restricted) => (1600, 103.4), ("pbe_x", :polarized) => (1600, 301.7),
    ("pbe_c", :restricted) => (1.8e4, 11.7), ("pbe_c", :polarized) => (1900, 27.74),
    ("pbe", :restricted) => (4.7e4, 0.4971), ("pbe", :polarized) => (5500, 0.4981),
    ("lda_c_vwn", :restricted) => (41, 4.06), ("lda_c_vwn", :polarized) => (240, 23.24),
    ("lda_c_vwn_rpa", :restricted) => (36, 3.596), ("lda_c_vwn_rpa", :polarized) => (990, 41.34),
    ("b88_x", :restricted) => (220, 21.81), ("b88_x", :polarized) => (880, 88.08),
    ("lyp_c", :restricted) => (160, 16.2), ("lyp_c", :polarized) => (840, 84.31),
    ("b3lyp", :restricted) => (270, 27.24), ("b3lyp", :polarized) => (740, 74.06),
    ("lda_c_pz", :restricted) => (47, 4.713), ("lda_c_pz", :polarized) => (270, 26.52),
    ("p86_c", :restricted) => (2200, 223.8), ("p86_c", :polarized) => (1100, 108.6),
    ("mpw91_x", :restricted) => (410, 40.62), ("mpw91_x", :polarized) => (550, 55.44),
    ("b2plyp", :restricted) => (510, 50.88), ("b2plyp", :polarized) => (510, 50.88),
    ("dsd_pbep86", :restricted) => (870, 87.33), ("dsd_pbep86", :polarized) => (5200, 518.4),
    ("mpw2plyp", :restricted) => (410, 40.6), ("mpw2plyp", :polarized) => (1300, 126.9),
    ("tpss_x", :restricted) => (5, 0.4992), ("tpss_x", :polarized) => (5, 0.4992),
    ("tpss_c", :restricted) => (5, 0.4993), ("tpss_c", :polarized) => (5, 0.4998),
    ("tpss", :restricted) => (5, 0.4986), ("tpss", :polarized) => (5, 0.4996),
    ("scan_x", :restricted) => (7.7e5, 7.734e4), ("scan_x", :polarized) => (8.3e4, 8346),
    ("scan_c", :restricted) => (5, 0.497), ("scan_c", :polarized) => (5, 0.499),
    ("scan", :restricted) => (5, 0.498), ("scan", :polarized) => (5, 0.4997),
    ("m06l_x", :restricted) => (5500, 551.9), ("m06l_x", :polarized) => (6700, 667),
    ("m06l_c", :restricted) => (5, 0.497), ("m06l_c", :polarized) => (5, 0.4997),
    ("m062x_c", :restricted) => (5, 0.4973), ("m062x_c", :polarized) => (5, 0.4998),
    ("m06l", :restricted) => (5, 0.4993), ("m06l", :polarized) => (5, 0.4995),
    ("m062x_x", :restricted) => (5, 0.4992), ("m062x_x", :polarized) => (5, 0.4992),
    ("m062x", :restricted) => (5, 0.4991), ("m062x", :polarized) => (5, 0.4998),
    ("wb97x_d", :restricted) => (5, 0.4976), ("wb97x_d", :polarized) => (5, 0.498),
    ("wb97m_v", :restricted) => (5, 0.4994), ("wb97m_v", :polarized) => (5, 0.4996),
    ("pbe_vdw", :restricted) => (5, 0.4966), ("pbe_vdw", :polarized) => (5, 0.4983),
    ("b88_vdw", :restricted) => (5, 0.4942), ("b88_vdw", :polarized) => (5, 0.498),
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
    ("scan_x", :restricted) => 0, ("scan_x", :polarized) => 0,
    ("scan_c", :restricted) => 0, ("scan_c", :polarized) => 0,
    ("scan", :restricted) => 0, ("scan", :polarized) => 0,
    ("m06l_x", :restricted) => 0, ("m06l_x", :polarized) => 0,
    ("m06l_c", :restricted) => 0, ("m06l_c", :polarized) => 0,
    ("m062x_c", :restricted) => 0, ("m062x_c", :polarized) => 0,
    ("m06l", :restricted) => 0, ("m06l", :polarized) => 0,
    ("m062x_x", :restricted) => 0, ("m062x_x", :polarized) => 0,
    ("m062x", :restricted) => 0, ("m062x", :polarized) => 0,
    ("wb97x_d", :restricted) => 0, ("wb97x_d", :polarized) => 0,
    ("wb97m_v", :restricted) => 0, ("wb97m_v", :polarized) => 0,
    ("pbe_vdw", :restricted) => 0, ("pbe_vdw", :polarized) => 1764,
    ("b88_vdw", :restricted) => 0, ("b88_vdw", :polarized) => 1764,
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
# tpss_x 4420, tpss_c 14175 and tpss 32207, polarized; none restricted. The counts are those of the
# GitHub Actions runner (x86_64 Linux); other CPUs measure other counts.
# scan_x 2990, scan_c 11362 and scan 17916, polarized; none restricted (the points of `SWITCH` are not
# among them); the counts of the GitHub Actions runner.
# m06l_x 3024, m06l_c 3927, m06l 3924, m062x_x 3024, m062x_c 3572 and m062x 3607, polarized; none restricted; measured on
# the x86_64 Linux speed host (AMD Ryzen AI 7 350, Zen 5); other CPUs measure other counts.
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
    ("tpss_c", :restricted) => (0, 0.0), ("tpss_c", :polarized) => (14175, 4.151e11),
    ("tpss", :restricted) => (0, 0.0), ("tpss", :polarized) => (32207, 2.617e9),
    ("scan_x", :restricted) => (0, 0.0), ("scan_x", :polarized) => (2990, 2.556e6),
    ("scan_c", :restricted) => (0, 0.0), ("scan_c", :polarized) => (11362, 3.244e12),
    ("scan", :restricted) => (0, 0.0), ("scan", :polarized) => (17916, 1.227e24),
    ("m06l_x", :restricted) => (0, 0.0), ("m06l_x", :polarized) => (3024, 1.464e7),
    ("m06l_c", :restricted) => (0, 0.0), ("m06l_c", :polarized) => (3927, 0.02299),
    ("m062x_c", :restricted) => (0, 0.0), ("m062x_c", :polarized) => (3572, 0.03079),
    ("m06l", :restricted) => (0, 0.0), ("m06l", :polarized) => (3924, 0.02349),
    ("m062x_x", :restricted) => (0, 0.0), ("m062x_x", :polarized) => (3024, 1.103e6),
    ("m062x", :restricted) => (0, 0.0), ("m062x", :polarized) => (3607, 0.03136),
    ("wb97x_d", :restricted) => (0, 0.0), ("wb97x_d", :polarized) => (1088, 627.8),
    ("wb97m_v", :restricted) => (0, 0.0), ("wb97m_v", :polarized) => (5358, 10.95),
    ("pbe_vdw", :restricted) => (0, 0.0), ("pbe_vdw", :polarized) => (264, 0.001859),
    ("b88_vdw", :restricted) => (0, 0.0), ("b88_vdw", :polarized) => (390, 0.00503),
)
# The rule-8 points per functional and spin case (`rule8_big`): (count, Libxc's largest relative
# error against `spec_big` over them, by the zero rule, at orders 0 to 2), measured; a row without an
# entry has none.
const RULE8 = Dict(
    ("tpss_c", :restricted) => (2, 3.904e-6), ("tpss_c", :polarized) => (120, 2.96e-4),
    ("tpss", :polarized) => (124, 2.863e-4),
)

# The switch points per functional and spin case (`in_switch_band`): (count, Libxc's largest relative
# error against `spec_big` over them, by the zero rule, at orders 0 to 2), measured; a row without an
# entry has none.
const SWITCH = Dict{Tuple{String, Symbol}, Tuple{Int, Float64}}(
    ("scan_c", :restricted) => (5371, 1.0), ("scan_c", :polarized) => (24426, 1.001),
    ("scan", :polarized) => (24426, 2.62e61),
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

# The switching function of SCAN is cut off in Libxc at machine epsilon: f = 0 for α_L < α < α_R,
# α_L = L/(L + c₁), α_R = (L_d + c₂)/L_d, L = −ln ε, L_d = L + ln|d|, ε = 2^−52; PureXC cuts it off
# at X = 200 (`mgga_x_scan.md` rule 6, `mgga_c_scan.md` rule 9), inside Libxc's band. A point where
# the α of a channel (scan_x) or of the total (scan_c) lies between the two cutoffs and Libxc's error
# against `spec_big` exceeds FLOOR is a switch point (`SWITCH`): PureXC is compared with `spec_big`
# there, (a) FLOOR, and the count and Libxc's largest error are recorded apart from the known
# differences. `in_switch_band(f, p)` tests the α of the point p in Float64.
in_switch_band(f, p) = false
in_switch_band(f::PureXC.XC, p) = any(t -> in_switch_band(t[2], p), f.terms)
function outside_switch_cutoffs(α, c1, c2, d, X)
    L = 52 * log(2.0)
    αL, αR = L / (L + c1), (L + log(abs(d)) + c2) / (L + log(abs(d)))
    return αL < α < 200 / (200 + c1) || 1 + c2 / X < α < αR
end
tau_unif(n) = 3 * cbrt(3 * big(π)^2)^2 / 10 * big(n)^(big(5) / 3)
function in_switch_band(f::PureXC.SCANExchange, p)
    c(n, σ, τ) = n > f.thresholds.density && outside_switch_cutoffs(Float64((max(big(τ), big(f.tau_threshold)) - big(σ) / (8 * big(n))) / tau_unif(n)), f.c1, f.c2, f.d, 200)
    p[1] isa Real && return c(p[1] / 2, p[2] / 4, p[3] / 2)
    return c(p[1][1], p[2][1], p[3][1]) || c(p[1][2], p[2][3], p[3][2])
end
function in_switch_band(f::PureXC.SCANCorrelation, p)
    p[1] isa Real && return big(p[1]) > f.thresholds.density && outside_switch_cutoffs(Float64((max(big(p[3]), big(f.tau_threshold)) - big(p[2]) / (8 * big(p[1]))) / tau_unif(p[1])), 0.64, 1.5, 0.7, 200)
    n = big(p[1][1]) + big(p[1][2])
    n > f.thresholds.density || return false
    ζ = (big(p[1][1]) - big(p[1][2])) / n
    ds = ((1 + ζ)^(big(5) / 3) + (1 - ζ)^(big(5) / 3)) / 2
    σ = big(p[2][1]) + 2 * big(p[2][2]) + big(p[2][3])
    τ = big(p[3][1]) + big(p[3][2])
    return outside_switch_cutoffs(Float64((τ - σ / (8 * n)) / (tau_unif(n) * ds)), 0.64, 1.5, 0.7, 200)
end

# The functionals whose thresholds rule has a ζ-factor rule (PW92 and VWN rule 3, pbe_c rule 4,
# tpss_c rule 7, m06l_c rule 6), and the thresholds of those terms of a functional: the tie points are taken over
# them alone.
has_zeta_rule(f) = f isa Union{PureXC.PW92Correlation, PureXC.VWNCorrelation, PureXC.VWNRPACorrelation, PureXC.PZ81Correlation, PureXC.PBECorrelation, PureXC.P86Correlation, PureXC.TPSSCorrelation, PureXC.M06Correlation}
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
        # An LDA term of a GGA or meta-GGA sum depends on the density only and has no gradient or
        # kinetic-energy outputs.
        lda = startswith(String(id), "lda")
        r, lapl = libxc_evaluate(id, lda ? :lda : family, pol, lda ? (; rho) : kw, length(pts))
        for (k, v) in pairs(lapl)
            all(iszero, v) || error("libxc: $id returned a nonzero Laplacian output $k")
        end
        zk .+= w .* vec(r.zk)
        for n in names
            if !hasproperty(r, n)
                lda || error("libxc: $id has no output $n")
                continue
            end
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
#
# A point where every entry of PureXC is within AGREE·FLOOR of Libxc's, relative to Libxc's entry,
# is an agreement: item (A) is its largest ratio and no BigFloat is evaluated. Libxc's error
# against `spec_big` at such a point exceeds FLOOR only if PureXC's own exceeds (1 − AGREE)·FLOOR,
# which `known_jl` bounds by FLOOR; AGREE keeps that window narrow. A point
# that has an entry where either value is not finite, or Libxc's is exactly 0 and PureXC's is not,
# is not an agreement, and neither is any point of a row that routes entries to `spec_big`
# (`ROUTED`), which selects them by its values.
#
# The row loop passes the above points in chunks of CHUNK, so that the BigFloat fields of the
# points that need them are held for one chunk at a time.
const CHUNK = 512
const AGREE = 0.1
# Every PARAM32_STRIDE-th point of a Float32 pass records the difference of the exact functions
# of the Float32 and Float64 functionals (`param32`, printed, not gated).
const PARAM32_STRIDE = 16

# The largest ratio |jl − libxc|/(FLOOR·|libxc|) over the entries of `got` and `lx`, in Float64,
# or Inf where an entry is not finite or Libxc's is 0 and PureXC's is not.
function agreement_ratio(got, lx)
    worst = 0.0
    for k in eachindex(got), i in eachindex(got[k])
        g, l = Float64(got[k][i]), Float64(lx[k][i])
        (isfinite(g) && isfinite(l)) || return Inf
        iszero(l) && (iszero(g) ? continue : return Inf)
        worst = max(worst, abs(g - l) / (FLOOR * abs(l)))
    end
    return worst
end

function compare_float64(name, refs, f, sb, spin, above, names, known, rule8, switch)
    lx = libxc_fields(refs, family(f), spin, above)
    for (i, p) in pairs(above)
        jl2 = fields_at(f, 2, p)
        if isnothing(jl2)
            record!(result(name, spin, :rejected), 1.0 + result(name, spin, :rejected).value, p, :none)
            continue
        end
        length(jl2) == length(lx[i]) || error("$name $spin: $(length(jl2)) fields at order 2, Libxc gives $(length(lx[i]))")
        for k in eachindex(jl2)
            length(jl2[k]) == length(lx[i][k]) || error("$name $spin $(names[k]): layout lengths differ from Libxc")
        end
        ratio = haskey(ROUTED, (name, spin)) ? Inf : agreement_ratio(jl2, lx[i])
        if ratio <= AGREE
            record!(result(name, spin, :libxc), ratio, p, :none)
            continue
        end
        spec = bigfields(sb, 2, p)
        routed = [routed_components(name, spin, f, p, names, k, spec) for k in eachindex(jl2)]
        kept = [setdiff(eachindex(spec[k]), routed[k]) for k in eachindex(jl2)]
        if maximum(k -> field_relerr(lx[i][k][kept[k]], spec[k][kept[k]]), eachindex(jl2)) > FLOOR
            s8 = has_rule8(f) ? rule8_big(sb, p) : nothing
            if !isnothing(s8) && maximum(k -> field_relerr(lx[i][k][kept[k]], s8[k][kept[k]]), eachindex(jl2)) <= FLOOR
                push!(rule8, p)
                for k in eachindex(jl2)
                    record!(result(name, spin, :rule8_libxc), field_relerr(lx[i][k][kept[k]], spec[k][kept[k]]), p, names[k])
                    record!(result(name, spin, :rule8_jl), field_relerr(jl2[k], spec[k]), p, names[k])
                end
                continue
            end
            if in_switch_band(f, p)
                push!(switch, p)
                for k in eachindex(jl2)
                    record!(result(name, spin, :switch_libxc), field_relerr(lx[i][k][kept[k]], spec[k][kept[k]]), p, names[k])
                    record!(result(name, spin, :switch_jl), field_relerr(jl2[k], spec[k]), p, names[k])
                end
                continue
            end
            push!(known, p)
            record_known!(name, spin, f, p, jl2, lx[i], spec, names)
            continue
        end
        for k in eachindex(jl2)
            # The m of the zero rule is the largest exact entry of the kept ones: that of the field
            # where only entries below ROUTE_THETA of it are routed, and no larger where a
            # functional's own rule routes a larger one.
            g, l, w = jl2[k][kept[k]], lx[i][k][kept[k]], spec[k][kept[k]]
            isempty(w) || record!(result(name, spin, :libxc), libxc_ratio(g, l, w), p, names[k])
            for c in routed[k]
                record!(result(name, spin, :routed_count), 1.0 + result(name, spin, :routed_count).value, p, names[k])
                item = Symbol(:routed_count_, names[k])
                record!(result(name, spin, item), 1.0 + result(name, spin, item).value, p, names[k])
                record!(result(name, spin, :routed_jl), field_relerr([jl2[k][c]], [spec[k][c]]), p, names[k])
                record!(result(name, spin, :routed_libxc), field_relerr([lx[i][k][c]], [spec[k][c]]), p, names[k])
            end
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
# from Libxc, and from BigFloat where they do not agree, per the zero rule. Printed, not gated.
function compare_ungated(name, refs, f, fb, spin, pop, item, names)
    isempty(pop) && return
    lx = libxc_fields(refs, family(f), spin, pop)
    for (i, p) in pairs(pop)
        got = fields_at(f, 2, p)
        isnothing(got) && continue
        for k in eachindex(got)
            record!(result(name, spin, Symbol(item, :_libxc)), field_relerr(got[k], lx[i][k]), p, names[k])
        end
        # The exact values are evaluated only where PureXC and Libxc do not agree (`agreement_ratio`).
        agreement_ratio(got, lx[i]) <= AGREE && continue
        want = bigfields(fb, 2, p)
        for k in eachindex(got)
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
# With `points`, the per-point items run over those points (a part of `pts`) and, with `tail`,
# `band_points` follow; it returns the number of above points of `points`.
function compare_float32(name, f64, f32, fb, spin, pts, names; points = pts, tail = true)
    t64, t32 = thresholds_of(f64), thresholds_of(f32)
    z64, z32 = zeta_thresholds(f64), zeta_thresholds(f32)
    fb32, fw = exact_big(f32), PureXC._widened(f32, BigFloat)
    oracle32(K) = K > PureXC._float32_max_order(typeof(f32)) ? fw : fb32
    isabove(q) = is_above(q, t64) && is_above(q, t32) && !zeta_tie(q, z64) && !zeta_tie(q, z32) && !libxc_straddles(q, z64)
    # Each exact function is evaluated once per point, at the highest order any check of the point
    # needs, and the lower orders are read from that result (they are its leading fields).
    topK(o) = o === fb ? 2 : maximum(K for K in 1:2 if oracle32(K) === o; init = 0)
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
        for (K, orders) in ((1, 0:1), (2, 2:2))
            got = fields_at(f32, K, q)
            if isnothing(got)
                ab && K == 2 && record!(result(name, spin, :rejected32), 1.0 + result(name, spin, :rejected32).value, q, :none)
                continue
            end
            # The exact values are needed only where an output is not finite, or at an above point.
            want32 = all(c -> all(isfinite, c), got) ? nothing : exact_fields(oracle32(K), K)
            record_nonfinite32!(name, spin, got, want32, names, orders, q)
            ab || continue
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
    for q in band_points(family(f32), spin), (K, orders) in ((1, 0:1), (2, 2:2))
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
const SWITCH_POINTS = Dict{Tuple{String, Symbol}, Vector{Any}}()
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
        merge!(SWITCH_POINTS, s.switch)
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
        serialize(tmp, (; done = DONE, results = RESULTS, known = KNOWN_POINTS, rule8 = RULE8_POINTS, switch = SWITCH_POINTS, above32 = ABOVE32))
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
    switch = get!(Vector{Any}, SWITCH_POINTS, (name, spin))
    get!(ABOVE32, (name, spin), 0)
    names = collect(keys(xc_derivatives(f64, Val(4), first(above)...)))
    t = @elapsed begin
        for (c, chunk) in enumerate(Iterators.partition(above, CHUNK))
            step!(() -> compare_float64(name, refs, f64, sb, spin, chunk, names, known, rule8, switch), (name, spin, :float64, c))
        end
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
    COUNTS[(name, spin)] = (; grid = length(pts), above = length(above), below = length(below), known = length(known), rule8 = length(rule8), switch = length(switch), ties = length(ties), band = length(band), above32)
    @printf("%-13s %-10s grid %6d above %6d below %6d known %4d rule8 %5d switch %5d ties %5d band %4d above32 %6d  %.1f s\n", name, spin, length(pts), length(above), length(below), length(known), length(rule8), length(switch), length(ties), length(band), above32, t)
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
    @printf("%-13s %-10s %d points, Libxc %.4g, PureXC %.4g: %s\n", name, spin, length(pts), lxe, jle, join(string.(pts[1:min(end, 20)]), ", "))
end
println("\nRule-8 points (count, Libxc's largest error against spec_big, PureXC's largest error)")
for ((name, spin), pts) in sort(collect(RULE8_POINTS); by = first)
    lxe = haskey(RESULTS, (name, spin, :rule8_libxc)) ? RESULTS[(name, spin, :rule8_libxc)].value : 0.0
    jle = haskey(RESULTS, (name, spin, :rule8_jl)) ? RESULTS[(name, spin, :rule8_jl)].value : 0.0
    @printf("%-13s %-10s %d points, Libxc %.4g, PureXC %.4g: %s\n", name, spin, length(pts), lxe, jle, join(string.(pts[1:min(end, 20)]), ", "))
end
println("\nSwitch points (count, Libxc's largest error against spec_big, PureXC's largest error)")
for ((name, spin), pts) in sort(collect(SWITCH_POINTS); by = first)
    lxe = haskey(RESULTS, (name, spin, :switch_libxc)) ? RESULTS[(name, spin, :switch_libxc)].value : 0.0
    jle = haskey(RESULTS, (name, spin, :switch_jl)) ? RESULTS[(name, spin, :switch_jl)].value : 0.0
    @printf("%-13s %-10s %d points, Libxc %.4g, PureXC %.4g\n", name, spin, length(pts), lxe, jle)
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
            # Switch points: their count and Libxc's largest error against spec_big, measured (`SWITCH`);
            # PureXC against spec_big within FLOOR, (a).
            ns, es = get(SWITCH, (name, spin), (0, 0.0))
            @test length(SWITCH_POINTS[(name, spin)]) == ns
            @test iszero(ns) ? iszero(v(:switch_libxc)) : isapprox(v(:switch_libxc), es; rtol = 1.0e-3)
            @test v(:switch_jl) <= FLOOR
            # Entries routed to spec_big: their count per routed population and in all, measured
            # (`ROUTED`); PureXC against spec_big within FLOOR, (a).
            pops = get(ROUTED, (name, spin), ())
            for r in pops
                @test v(Symbol(:routed_count_, r.field)) == r.count
            end
            @test v(:routed_count) == sum(r -> r.count, pops; init = 0)
            @test v(:routed_jl) <= FLOOR
            # Float64, orders 0 to 2: (A) against Libxc.
            @test v(:libxc) <= 1
            # Float32: accuracy and finiteness at orders 0 to 2.
            for j in 0:2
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
