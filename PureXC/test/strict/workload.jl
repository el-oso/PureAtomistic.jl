# The calls whose compiled specializations the StrictMode policy item judges. `check.jl` includes
# this file in a child process that loads only the package, so no test fixture adds a
# specialization of its own.
using PureXC
using PureTaylor: variable
using TypeContracts: TypeContracts, interface_trait

# Under `scan` (an argument of `check.jl`) the workload compiles every shipped functional for the whole-package scan. Otherwise it
# compiles one functional of each code path that the proofs of `check.jl` judge: the LDA exchange, the PBE exchange, the TPSS
# exchange and the composite of four terms.
const FULL_WORKLOAD = "scan" in ARGS

# The shipped functionals in the number type `T` that the workload runs.
functionals(::Type{T}) where {T} = FULL_WORKLOAD ? all_functionals(T) : (lda_x(T), pbe_x(T), tpss_x(T), b3lyp(T))

all_functionals(::Type{T}) where {T} = (
    lda_x(T), lda_c_pw(T), lda_c_pw_mod(T), lda_c_vwn(T), lda_c_vwn_rpa(T), lda_c_pz(T), pbe_x(T), pbe_c(T), b88_x(T), lyp_c(T), p86_c(T), mpw91_x(T), pbe(T), b3lyp(T), b2plyp(T), dsd_pbep86(T), mpw2plyp(T),
    tpss_x(T), tpss_c(T), tpss(T), scan_x(T), scan_c(T), scan(T), m06l_x(T), m06l_c(T), m06l(T), m062x_x(T), m062x_c(T), m062x(T), wb97x_d(T), wb97m_v(T), pbe_vdw(T), b88_vdw(T),
)

# Restricted and polarized point inputs in `T`, with σαβ inside its bound.
point_inputs(::Type{T}) where {T} = ((T(0.3), T(0.02)), ((T(0.3), T(0.1)), (T(0.02), T(0.005), T(0.01))))

# The point inputs of a functional: ρ alone for an LDA, (ρ, σ) for a GGA, and (ρ, σ, τ) for a
# meta-GGA with τ = 0.1 restricted and (0.1, 0.05) polarized.
point_args(f, x) = PureXC.family(f) === :gga ? x : PureXC.family(f) === :mgga ? (x..., tau_input(x[1])) : (x[1],)
tau_input(ρ::T) where {T <: Real} = T(0.1)
tau_input(ρ::NTuple{2, T}) where {T} = (T(0.1), T(0.05))
tau_input(ρ::Vector{T}) where {T} = fill(T(0.1), length(ρ))
tau_input(ρ::Matrix{T}) where {T} = repeat([T(0.1), T(0.05)], 1, size(ρ, 2))

# Array inputs over `n` points: restricted vectors, polarized `2 × n` and `3 × n` matrices.
function array_inputs(::Type{T}, n) where {T}
    ρ = fill(T(0.3), n)
    σ = fill(T(0.02), n)
    ρp = repeat([T(0.3), T(0.1)], 1, n)
    σp = repeat([T(0.02), T(0.005), T(0.01)], 1, n)
    return (ρ, σ), (ρp, σp)
end

# `xc_outputs` and `xc_evaluate!` on the dense arrays `x` (the pointer path) and on views of them
# (the checked path).
function exercise_arrays(f, k::Val, x)
    args = point_args(f, x)
    out = xc_outputs(f, k, args...)
    xc_evaluate!(out, f, k, args...)
    vargs = map(a -> view(a, axes(a)...), args)
    vout = map(a -> view(a, axes(a)...), out)
    xc_evaluate!(vout, f, k, vargs...)
    return nothing
end

# Orders 0 to 2 (the last order evaluated in Float32) and the first order above the default `_float32_max_order` for Float32 (the Float64 route), orders
# 0 to 2 for Float64. Tests stop at order 4. The Float32 functionals whose own limit differs from the
# default add order 4: PBE (order 4 is above its limit) and lda_x (order 4 is below its limit).
point_orders(::Type{Float32}) = (Val(0), Val(1), Val(2), Val(3))
point_orders(::Type{Float64}) = (Val(0), Val(1), Val(2))
array_orders(::Type{Float32}) = (Val(0), Val(2))
array_orders(::Type{Float64}) = (Val(0), Val(2))
extra_orders(f) = ()
extra_orders(f::Union{PureXC.PBEExchange{Float32}, PureXC.PBECorrelation{Float32}, PureXC.LDAExchange{Float32}}) = (Val(4),)

# Calls `g(a, args...)` for each element `a` of `t`, through `invokelatest`, which inference does not
# follow. Called directly on an element of a tuple of mixed types, `g` would be inferred on their
# union and compile package instances on abstract argument types that no real call has; through
# the barrier each call compiles only the instance of its element's concrete type.
function each(g, t, args...)
    for a in t
        Base.invokelatest(g, a, args...)
    end
    return nothing
end

function strict_workload(::Type{T}) where {T}
    points, arrays = point_inputs(T), array_inputs(T, 4)
    each(exercise_functional, functionals(T), T, points, arrays)
    # The array path above the Float32 limit takes the Float64 route, and the same call below a
    # functional's own limit does not; the code is shared across functionals, so one of each kind reaches it.
    T === Float32 && each(exercise_array_order4, (lda_x(T), pbe_x(T), pbe(T), b3lyp(T)), arrays)
    # Orders 3 and 4 in Float64: one functional of each family.
    T === Float64 && each(exercise_high_orders, (lda_x(T), pbe_x(T), tpss_x(T)), points)
    return nothing
end

function exercise_functional(f, ::Type{T}, points, arrays) where {T}
    PureXC.family(f); PureXC.kind(f)
    each(exercise_point, points, f)
    each(exercise_order, (point_orders(T)..., extra_orders(f)...), f, points)
    each(exercise_array_order, array_orders(T), f, arrays)
    return nothing
end

function exercise_point(x, f)
    energy_density(f, point_args(f, x)...)
    zk(energy_density(f, point_args(f, x)...), x[1])
    return nothing
end

exercise_order(k, f, points) = each(derivatives_at, points, f, k)
exercise_high_orders(f, points) = each(exercise_order, (Val(3), Val(4)), f, points)
derivatives_at(x, f, k) = (xc_derivatives(f, k, point_args(f, x)...); nothing)
exercise_array_order(k, f, arrays) = each(exercise_arrays_at, arrays, f, k)
exercise_array_order4(f, arrays) = exercise_array_order(Val(4), f, arrays)
exercise_arrays_at(x, f, k) = exercise_arrays(f, k, x)

# The energy density of an XC and its derivatives at the point orders of `T`, at point `x`.
function exercise_xc_point(x, xc, ::Type{T}) where {T}
    energy_density(xc, x...)
    each(xc_order, point_orders(T), xc, x)
    return nothing
end
xc_order(k, xc, x) = (xc_derivatives(xc, k, x...); nothing)
exercise_xc(xc, ::Type{T}, points) where {T} = each(exercise_xc_point, points, xc, T)

function exercise_interface(::Type{I}) where {I}
    TypeContracts._contract_specs(I)
    TypeContracts._contract_desc(I)
    each(trait_of, functionals(Float64), I)
    return nothing
end
trait_of(f, ::Type{I}) where {I} = (interface_trait(I, typeof(f)); nothing)

function exercise_hybrid(h)
    energy_density(h, 0.3, 0.02)
    energy_density(h, (0.3, 0.1), (0.02, 0.005, 0.01))
    exx_fraction(h)
    pt2_fractions(h)
    return nothing
end

# The calls of `run_workload` in the number type `T`.
function number_type_workload(::Type{T}) where {T}
    strict_workload(T)
    nlc_workload(T)
    potential_workload(T)
    PureXC.default_thresholds(T, 1.0e-12, 1.0e-16, 2.220446049250313e-16)
    XC(((1, pbe_x(T)), (1, pbe_c(T))))
    exx_fraction(b3lyp(T))
    exact_exchange(wb97x_d(T)); exact_exchange(lda_x(T))
    pt2_fractions(lda_x(T))
    pt2_fractions(XC(((T(0.5), b3lyp(T)),); pt2 = (T(0.1), T(0.2))))
    if FULL_WORKLOAD
        pt2_fractions(b2plyp(T))
        pt2_fractions(dsd_pbep86(T))
        pt2_fractions(dsd_pbep86(T; DSD_PBEP86_SET_A...))
        pt2_fractions(mpw2plyp(T))
        pt2_fractions(XC(((T(0.5), b2plyp(T)),); pt2 = (T(0.1), T(0.2))))
    end
    # An XC with an XC term, Float32 above its `_float32_max_order` included, and a nested
    # hybrid: a mixed-family XC whose hybrid term carries an exact-exchange fraction.
    nested = XC(((1, pbe(T)), (1, pbe_x(T))))
    hybrid = XC(((1, b3lyp(T)), (0.5, lda_x(T))); exx = 0.1)
    exx_fraction(hybrid)
    each(exercise_xc, (nested, hybrid), T, point_inputs(T))
    # The densities lie in the range of the short form of `ksdt_xc` (`_ksdt_short`).
    each(exercise_array_order, (Val(0), Val(1), Val(2)), math_functional(Val(:ksdt_xc), T), array_inputs(T, 4))
    return nothing
end

# The array call of a potential without an energy (`bj06_x` takes ρ, σ, lapl and τ), at four points.
function potential_workload(::Type{T}) where {T}
    n = 4
    ρ, σ, l, τ = (fill(T(x), n) for x in (0.3, 0.02, 0.1, 0.1))
    xc_potential!(zeros(T, 1, n), math_functional(Val(:bj06_x), T), ρ, σ, l, τ)
    return nothing
end

# The nonlocal grid calls of a VV10 term and a vdW-DF1 term in `T`: restricted and polarized inputs at orders 0 and 1,
# a range, and the terms of the functionals.
function nlc_workload(::Type{T}) where {T}
    term = vv10(T; b = T(6), C = T(0.01), density_threshold = T(1.0e-13))
    nlc_parameters(term); nlc_parameters(pbe(T)); nonlocal_term(wb97m_v(T)); nonlocal_term(pbe(T))
    nonlocal_term(XC(((1, pbe_x(T)),); nlc = term))
    nlc_grid_workload(term)
    nonlocal_term(pbe_vdw(T)); nonlocal_term(b88_vdw(T))
    nlc_grid_workload(vdw_df1(T))
    return nothing
end

function nlc_grid_workload(term::PureXC.NonlocalCorrelation{T}) where {T}
    n = 6
    r = T[0.1i + 0.3(j == 2) * i for j in 1:3, i in 1:n]
    w = fill(T(0.5), n)
    ρ = T[0.3 / i for i in 1:n]
    σ = T[0.02 / i for i in 1:n]
    ρp = vcat(ρ' ./ 2, ρ' ./ 2)
    σp = vcat(σ' ./ 4, σ' ./ 4, σ' ./ 4)
    ws = nlc_workspace(term, n)
    V, M = () -> zeros(T, n), () -> zeros(T, 2, n)
    nlc_evaluate!((; e = V()), ws, term, Val(0), r, w, ρ, σ)
    nlc_evaluate!((; e = V()), ws, term, Val(0), r, w, ρp, σp)
    nlc_evaluate!((; e = V(), vrho = V(), vsigma = V()), ws, term, Val(1), r, w, ρ, σ)
    nlc_evaluate!((; e = V(), vrho = M(), vsigma = zeros(T, 3, n)), ws, term, Val(1), r, w, ρp, σp)
    nlc_prepare!(ws, term, Val(1), r, w, ρ, σ)
    nlc_accumulate!((; e = V(), vrho = V(), vsigma = V()), ws, term, Val(1), 2:4)
    nlc_accumulate!((; e = V(), vrho = V(), vsigma = V()), ws, term, Val(0), 2:4)
    return nothing
end

function run_workload()
    each(number_type_workload, (Float32, Float64))
    # The methods `@contract` adds to TypeContracts functions, for each interface.
    each(exercise_interface, (AbstractFunctional, AbstractLDA, AbstractGGA, AbstractMGGA))
    # A parameter as a series variable: the energy density of PBE exchange in κ.
    f0 = pbe_x()
    κ = variable(Val(1), Val(1), Val(1), f0.κ)
    f = PureXC.PBEExchange{typeof(κ)}(κ, f0.μ, f0.thresholds)
    energy_density(f, 0.3, 0.02)
    energy_density(f, (0.3, 0.1), (0.02, 0.005, 0.01))
    # The energy density of TPSS exchange in μ.
    t0 = tpss_x()
    μ = variable(Val(1), Val(1), Val(1), t0.μ)
    ft = PureXC.TPSSExchange{typeof(μ)}(t0.κ, μ, t0.c, t0.e, t0.b, t0.thresholds, t0.tau_threshold)
    energy_density(ft, 0.3, 0.02, 0.1)
    energy_density(ft, (0.3, 0.1), (0.02, 0.005, 0.01), (0.1, 0.05))
    if FULL_WORKLOAD
        # The energy density of SCAN exchange in k₁ (b₄ follows k₁).
        s0 = scan_x()
        k1 = variable(Val(1), Val(1), Val(1), s0.k1)
        fs = PureXC.SCANExchange{typeof(k1)}(s0.c1, s0.c2, s0.d, k1, s0.thresholds, s0.tau_threshold)
        energy_density(fs, 0.3, 0.02, 0.1)
        energy_density(fs, (0.3, 0.1), (0.02, 0.005, 0.01), (0.1, 0.05))
        # The energy density of M06-L exchange in d₁.
        m0 = m06l_x()
        d1 = variable(Val(1), Val(1), Val(1), m0.d[2])
        fm = PureXC.M06Exchange{typeof(d1)}(m0.a, Base.setindex(m0.d, d1, 2), m0.αx, m0.κ, m0.μ, m0.exx, m0.thresholds, m0.tau_threshold)
        energy_density(fm, 0.3, 0.02, 0.1)
        energy_density(fm, (0.3, 0.1), (0.02, 0.005, 0.01), (0.1, 0.05))
        # M06-2X exchange in a₃ (no VS98 term).
        m2 = m062x_x()
        a3 = variable(Val(1), Val(1), Val(1), m2.a[4])
        f2 = PureXC.M06Exchange{typeof(a3)}(Base.setindex(m2.a, a3, 4), m2.d, m2.αx, m2.κ, m2.μ, m2.exx, m2.thresholds, m2.tau_threshold)
        energy_density(f2, 0.3, 0.02, 0.1)
        energy_density(f2, (0.3, 0.1), (0.02, 0.005, 0.01), (0.1, 0.05))
    end
    xc = XC(((1, f), (1, pbe_c())))
    energy_density(xc, 0.3, 0.02)
    energy_density(xc, (0.3, 0.1), (0.02, 0.005, 0.01))
    nested = XC(((2, xc), (1, pbe_c())))
    energy_density(nested, 0.3, 0.02)
    energy_density(nested, (0.3, 0.1), (0.02, 0.005, 0.01))
    # A series variable as a weight and as the exact-exchange fraction.
    w = variable(Val(1), Val(1), Val(1), 0.5)
    xw = XC(((w, pbe_x()), (1, pbe_c())))
    energy_density(xw, 0.3, 0.02)
    energy_density(xw, (0.3, 0.1), (0.02, 0.005, 0.01))
    xe = XC(((1, pbe_x()), (0.5, lda_x())); exx = w)
    energy_density(xe, 0.3, 0.02)
    energy_density(xe, (0.3, 0.1), (0.02, 0.005, 0.01))
    exx_fraction(xe)
    # B3LYP with a series variable as its exact-exchange fraction a0, which enters two weights.
    hb = b3lyp(Float64; a0 = w)
    energy_density(hb, 0.3, 0.02)
    energy_density(hb, (0.3, 0.1), (0.02, 0.005, 0.01))
    exx_fraction(hb)
    if FULL_WORKLOAD
        # B2PLYP with a series variable as its exact-exchange fraction ax and as its PT2 fraction c.
        each(exercise_hybrid, (b2plyp(Float64; ax = w), b2plyp(Float64; c = w)))
        # DSD-PBEP86 with a series variable as each of its four fractions, and mPW2PLYP as its ax and c.
        each(
            exercise_hybrid, (
                dsd_pbep86(Float64; ax = w), dsd_pbep86(Float64; cc = w), dsd_pbep86(Float64; co = w), dsd_pbep86(Float64; cs = w),
                mpw2plyp(Float64; ax = w), mpw2plyp(Float64; c = w),
            )
        )
    end
    return nothing
end

# The failing control: the same calls on a functional with the abstract number type `Real`, which
# every gate must reject.
function run_control_workload()
    t = PureXC.Thresholds{Real}(1.0e-15, 1.0e-20, 2.220446049250313e-16)
    f = PureXC.LDAExchange{Real}(t)
    xc_derivatives(f, Val(1), 0.3)
    xc_derivatives(f, Val(1), (0.3, 0.1))
    return nothing
end
