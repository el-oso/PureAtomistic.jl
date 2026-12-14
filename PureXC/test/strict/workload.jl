# The calls whose compiled specializations the StrictMode policy item judges. `check.jl` includes
# this file in a child process that loads only the package, so no test fixture adds a
# specialization of its own.
using PureXC
using PureTaylor: variable
using TypeContracts: TypeContracts, interface_trait

# The groups the policy check splits the workload into, one process each, as strings
# `"<family>[:<type>[:<part>]]"`: the family is `lda`, `gga`, `composite` (the `XC` functionals of the
# other families: hybrids and double hybrids) or `mgga` (composites included); the larger families
# are split by number type (`Float32` or `Float64`) and the largest by part. No group selects every
# functional. Each functional is in exactly one part.
const MEMBERS = (
    lda = ((lda_x, lda_c_pw, lda_c_pw_mod, lda_c_vwn, lda_c_vwn_rpa, lda_c_pz),),
    gga = ((pbe_x, pbe_c, b88_x), (lyp_c, p86_c, mpw91_x), ()),
    composite = ((pbe,), (b3lyp,), (b2plyp, dsd_pbep86, mpw2plyp), ()),
    mgga = ((tpss_x, tpss_c), (tpss,), (scan_x, scan_c, scan), (m06l_x, m06l_c, m06l), ()),
)
const GROUPS = (
    "lda", "gga:Float32:1", "gga:Float32:2", "gga:Float32:3", "gga:Float64",
    "composite:Float32:1", "composite:Float32:2", "composite:Float32:3", "composite:Float32:4",
    "composite:Float64:1", "composite:Float64:2", "composite:Float64:3", "composite:Float64:4",
    "mgga:Float32:1", "mgga:Float32:2", "mgga:Float32:3", "mgga:Float32:4", "mgga:Float32:5",
    "mgga:Float64:1", "mgga:Float64:2", "mgga:Float64:3", "mgga:Float64:4", "mgga:Float64:5",
)
family_of(group) = Symbol(first(split(group, ':')))
function types_of(group)
    parts = split(group, ':')
    return length(parts) == 1 ? (Float32, Float64) : (parts[2] == "Float32" ? Float32 : Float64,)
end
# The parts of a group's family it covers: the one named, or all.
function part_indices(group)
    parts = split(group, ':')
    fam = getfield(MEMBERS, Symbol(parts[1]))
    return length(parts) == 3 ? (parse(Int, parts[3]),) : Tuple(eachindex(fam))
end
# The constructors of the group's functionals.
members(group::AbstractString) = Iterators.flatten(getfield(MEMBERS, family_of(group))[i] for i in part_indices(group))
members(::Nothing) = Iterators.flatten(Iterators.flatten(values(MEMBERS)))
functionals(::Type{T}, group = nothing) where {T} = Tuple(b(T) for b in members(group))
in_group(f, group) = any(b -> typeof(b(Float32)) === typeof(f) || typeof(b(Float64)) === typeof(f), members(group))
# The calls that belong to no functional of the family (a construction, a series variable, a call on
# another precision) run in the family's last part, which has no functionals, or in the whole family.
function has_extras(group)
    isnothing(group) && return true
    parts = split(group, ':')
    return length(parts) < 3 || parse(Int, parts[3]) == length(getfield(MEMBERS, Symbol(parts[1])))
end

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

# Orders 0, 1 and the first order above `_FLOAT32_MAX_ORDER` for Float32 (the Float64 route), orders
# 0 to 2 for Float64. Tests stop at order 4. The Float32 functionals whose own limit differs from the
# default add order 4: PBE (order 4 is above its limit) and lda_x (order 4 is below its limit).
point_orders(::Type{Float32}) = (Val(0), Val(1), Val(3))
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

function strict_workload(::Type{T}, group = nothing) where {T}
    points, arrays = point_inputs(T), array_inputs(T, 4)
    each(exercise_functional, functionals(T, group), T, points, arrays)
    # The array path above the Float32 limit takes the Float64 route, and the same call below a
    # functional's own limit does not; the code is shared across functionals, so one of each kind reaches it.
    T === Float32 && each(exercise_array_order4, (lda_x(T), pbe_x(T), pbe(T), b3lyp(T)), arrays, group)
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
derivatives_at(x, f, k) = (xc_derivatives(f, k, point_args(f, x)...); nothing)
exercise_array_order(k, f, arrays) = each(exercise_arrays_at, arrays, f, k)
exercise_array_order4(f, arrays, group) = in_group(f, group) && exercise_array_order(Val(4), f, arrays)
exercise_arrays_at(x, f, k) = exercise_arrays(f, k, x)

# The energy density of an XC and its derivatives at the point orders of `T`, at point `x`.
function exercise_xc_point(x, xc, ::Type{T}) where {T}
    energy_density(xc, x...)
    each(xc_order, point_orders(T), xc, x)
    return nothing
end
xc_order(k, xc, x) = (xc_derivatives(xc, k, x...); nothing)
exercise_xc(xc, ::Type{T}, points) where {T} = each(exercise_xc_point, points, xc, T)

function exercise_interface(::Type{I}, group) where {I}
    TypeContracts._contract_specs(I)
    TypeContracts._contract_desc(I)
    each(trait_of, functionals(Float64, group), I)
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

# One functional of each family on inputs of another precision: a functional in `T` on Float32 and
# Float16 arrays and points, 70 points long so that the blocked loop is reached. A functional with
# a different number type from its inputs is a supported call.
mixed_representative(::Val{:lda}, ::Type{T}) where {T} = lda_c_pw(T)
mixed_representative(::Val{:gga}, ::Type{T}) where {T} = pbe_x(T)
mixed_representative(::Val{:composite}, ::Type{T}) where {T} = b3lyp(T)
mixed_representative(::Val{:mgga}, ::Type{T}) where {T} = tpss_x(T)

function exercise_mixed(f)
    each(exercise_input_type, (Float32, Float16), f)
    return nothing
end

function exercise_input_type(::Type{Tin}, f) where {Tin}
    arrays, points = array_inputs(Tin, 70), point_inputs(Tin)
    each(exercise_array_order, array_orders(Float64), f, arrays)
    each(exercise_order, (Val(0), Val(1)), f, points)
    return nothing
end

# The calls of `run_workload` in the number type `T` for `group`.
function number_type_workload(::Type{T}, group) where {T}
    on(g) = isnothing(group) || family_of(group) === g
    extras = has_extras(group)
    strict_workload(T, group)
    each(exercise_family_mixed, (:lda, :gga, :composite, :mgga), T, group)
    on(:lda) && PureXC.default_thresholds(T, 1.0e-12, 1.0e-16, 2.220446049250313e-16)
    on(:lda) && pt2_fractions(lda_x(T))
    if on(:composite) && extras
        XC(((1, pbe_x(T)), (1, pbe_c(T))))
        exx_fraction(b3lyp(T))
        pt2_fractions(b2plyp(T))
        pt2_fractions(dsd_pbep86(T))
        pt2_fractions(dsd_pbep86(T; DSD_PBEP86_SET_A...))
        pt2_fractions(mpw2plyp(T))
        pt2_fractions(XC(((T(0.5), b2plyp(T)),); pt2 = (T(0.1), T(0.2))))
    end
    # An XC with an XC term, Float32 above its `_float32_max_order` included, and a nested hybrid: a
    # mixed-family XC whose hybrid term carries an exact-exchange fraction. It runs after the B3LYP
    # calls of its part: an XC of XCs evaluated before them compiles instances for abstract call
    # sites that a run of the whole family does not.
    if on(:composite) && (isnothing(group) || any(==(b3lyp), members(group)))
        nested = XC(((1, pbe(T)), (1, pbe_x(T))))
        hybrid = XC(((1, b3lyp(T)), (0.5, lda_x(T))); exx = 0.1)
        exx_fraction(hybrid)
        each(exercise_xc, (nested, hybrid), T, point_inputs(T))
    end
    return nothing
end

function exercise_family_mixed(fam, ::Type{T}, group) where {T}
    (isnothing(group) || family_of(group) === fam) && has_extras(group) && exercise_mixed(mixed_representative(Val(fam), T))
    return nothing
end


function run_workload(group = nothing)
    each(number_type_workload, isnothing(group) ? (Float32, Float64) : types_of(group), group)
    # The methods `@contract` adds to TypeContracts functions, for each interface.
    each(exercise_interface, (AbstractFunctional, AbstractLDA, AbstractGGA, AbstractMGGA), group)
    # The series-variable calls are in Float64.
    if isnothing(group) || Float64 in types_of(group)
        (isnothing(group) || family_of(group) === :gga) && series_gga()
        (isnothing(group) || family_of(group) === :mgga) && has_extras(group) && series_mgga()
        (isnothing(group) || family_of(group) === :composite) && has_extras(group) && series_composite()
    end
    return nothing
end

# A parameter as a series variable: the energy density of PBE exchange in κ.
function series_gga()
    f0 = pbe_x()
    κ = variable(Val(1), Val(1), Val(1), f0.κ)
    f = PureXC.PBEExchange{typeof(κ)}(κ, f0.μ, f0.thresholds)
    energy_density(f, 0.3, 0.02)
    energy_density(f, (0.3, 0.1), (0.02, 0.005, 0.01))
    return nothing
end

function series_mgga()
    # The energy density of TPSS exchange in μ.
    t0 = tpss_x()
    μ = variable(Val(1), Val(1), Val(1), t0.μ)
    ft = PureXC.TPSSExchange{typeof(μ)}(t0.κ, μ, t0.c, t0.e, t0.b, t0.thresholds, t0.tau_threshold)
    energy_density(ft, 0.3, 0.02, 0.1)
    energy_density(ft, (0.3, 0.1), (0.02, 0.005, 0.01), (0.1, 0.05))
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
    return nothing
end

function series_composite()
    f0 = pbe_x()
    κ = variable(Val(1), Val(1), Val(1), f0.κ)
    f = PureXC.PBEExchange{typeof(κ)}(κ, f0.μ, f0.thresholds)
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
    # B2PLYP with a series variable as its exact-exchange fraction ax and as its PT2 fraction c.
    each(exercise_hybrid, (b2plyp(Float64; ax = w), b2plyp(Float64; c = w)))
    # DSD-PBEP86 with a series variable as each of its four fractions, and mPW2PLYP as its ax and c.
    each(
        exercise_hybrid, (
            dsd_pbep86(Float64; ax = w), dsd_pbep86(Float64; cc = w), dsd_pbep86(Float64; co = w), dsd_pbep86(Float64; cs = w),
            mpw2plyp(Float64; ax = w), mpw2plyp(Float64; c = w),
        )
    )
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
