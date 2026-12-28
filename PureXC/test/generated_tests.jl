# The functionals generated from the math files, each a row of `MATH_FUNCTIONALS`. The values of all of them, orders 0 to 2,
# their agreement with 256 bits and StrictMode's scan of their code are checked by `gen/check_generated.jl`, which runs
# every night; the converter is tested on small files in `convert_tests.jl`. Items tagged :generated run only with
# PUREXC_GENERATED=1.

@testmodule GeneratedSupport begin
    using PureXC, TOML

    # A restricted and two polarized points: moderate values, uneven spins and gradients, τ above σ/(8n).
    const POINTS = (
        (0.3, 0.1, 0.05, 0.3),
        ((0.2, 0.1), (0.04, 0.01, 0.03), (0.02, 0.04), (0.15, 0.1)),
        ((0.02, 0.0004), (0.001, 0.0, 1.0e-6), (0.001, -1.0e-5), (0.01, 0.0002)),
    )
    # The inputs of the row `r` among (ρ, σ, lapl, τ).
    inputs(r, p) = r.inputs === :lda ? (p[1],) : r.inputs === :gga ? (p[1], p[2]) : r.inputs === :mgga ? (p[1], p[2], p[4]) : p

    entries(x::Real) = (x,)
    entries(x::Tuple) = x
    # The order of the derivatives in the field `k`: `v2rhosigma` holds second ones.
    order(k::Symbol) = k === :e ? 0 : (d = String(k)[2]; isdigit(d) ? parse(Int, d) : 1)
    # The difference of each field of `a` relative to its largest entry. A derivative that is zero
    # identically, of an energy linear in ∇²ρ for one, has the rounding error of 256 bits in `b`: it is compared
    # with the largest entry of its order.
    function distances(a::NamedTuple, b::NamedTuple)
        largest(k) = maximum(abs, big.(entries(b[k])))
        return map(keys(a)) do k
            d = maximum(abs, big.(entries(a[k])) .- big.(entries(b[k])))
            m, top = largest(k), maximum(largest(j) for j in keys(b) if order(j) == order(k))
            iszero(d) ? big(0.0) : d / (m <= big"1e-50" * top ? top : m)
        end
    end
    distance(a::NamedTuple, b::NamedTuple) = maximum(distances(a, b))
    functional(r, T) = math_functional(Val(r.name), T)

    # The largest difference of the outputs of the row `r` at orders 0 and 1 from its stored values (`gen/DESIGN.md`), relative
    # to the largest entry of the field, over all points. The stored energy is per particle, that of a functional per volume.
    function distance_from_rows(r)
        dir = joinpath(pkgdir(PureXC), "math", "rows")
        reference, points = TOML.parsefile(joinpath(dir, "$(r.name).toml")), TOML.parsefile(joinpath(dir, "points.toml"))
        numbers(v) = parse.(Float64, v)
        chunk(v, n, j) = n == 1 ? v[j] : Tuple(v[((j - 1) * n + 1):(j * n)])
        f = functional(r, Float64)
        worst = 0.0
        for (set, widths) in (("closed", (1, 1, 1, 1)), ("open", (2, 3, 2, 2)))
            x = [numbers(points[set][k]) for k in ("rho", "sigma", "lapl", "tau")]
            count_ = length(x[1]) ÷ widths[1]
            for j in 1:count_
                p = ntuple(i -> chunk(x[i], widths[i], j), 4)
                o = r.inputs === :potential ? (; vrho = xc_potential(f, p...)) : xc_derivatives(f, Val(1), inputs(r, p)...)
                for (key, values) in reference[set]
                    n = length(values) ÷ count_
                    want = numbers(values)[((j - 1) * n + 1):(j * n)]
                    haskey(o, Symbol(key)) || (all(iszero, want) || (worst = Inf); continue)
                    got = collect(entries(o[Symbol(key)])) ./ (key == "e" ? sum(entries(p[1])) : 1)
                    all(iszero, got .- want) || (worst = max(worst, maximum(abs, got .- want) / maximum(abs, want)))
                end
            end
        end
        return worst
    end
end

# The generated files are those of the committed math files, hints and converter. The nightly item "generated files are up to
# date" converts them again.
@testitem "generated files carry the digest of their inputs" begin
    dir = pkgdir(PureXC)
    include(joinpath(dir, "gen", "convert.jl"))
    index = read(joinpath(dir, "src", "generated", "generated.jl"), String)
    @test occursin("# Digest of the inputs: $(ConvertMath.input_digest(dir))\n", index)
    files = Dict(p => read(joinpath(dir, "src", "generated", p), String) for p in ConvertMath.present_files(joinpath(dir, "src", "generated")))
    @test occursin("# Digest of the other files: $(ConvertMath.output_digest(files))\n", index)
end

# One functional per kind of input and way to form the energy, against its stored Libxc values; the bound is the accuracy
# floor of the package (`docs/src/accuracy.md`).
@testitem "generated functionals: one of each kind against its reference values" setup = [GeneratedSupport] begin
    using .GeneratedSupport: distance_from_rows
    rows = Dict(r.name => r for r in MATH_FUNCTIONALS)
    for name in (:ksdt_xc, :beefvdw_x, :r2scan_x, :hcth_a_c, :cs_c, :bj06_x, :cc_c, :revtca_c)
        @test distance_from_rows(rows[name]) <= 1.0e-6
    end
end

# Formulas that choose one of the two channels by its density. At equal channels both choices must be the same channel in every term; the
# reference is the restricted call, as the rule for equal channels makes the two entries of a pair equal whether they are right or not. Where
# both channels are at or below the density threshold and the total is above it, the outputs must be finite.
@testitem "equal spin channels: derivatives of the formulas that choose a channel" begin
    # The weights with which the polarized entries add up to the restricted one, for σ_αα = σ_αβ = σ_ββ.
    weights = (;
        vrho = (1, 1) ./ 2, vsigma = (1, 1, 1) ./ 4, vtau = (1, 1) ./ 2,
        v2rho2 = (1, 2, 1) ./ 4, v2rhosigma = (1, 1, 1, 1, 1, 1) ./ 8, v2rhotau = (1, 1, 1, 1) ./ 4,
        v2sigma2 = (1, 2, 2, 1, 2, 1) ./ 16, v2sigmatau = (1, 1, 1, 1, 1, 1) ./ 8, v2tau2 = (1, 2, 1) ./ 4,
    )
    failures = String[]
    for name in (:tm_c, :revtm_c, :revtpss_c, :tpss_c, :tpss_gaussian_c, :tpssloc_c, :w94_c)
        f = math_functional(Val(name))
        count_ = family(f) === :gga ? 2 : 3
        restricted(n, σ, τ) = (n, σ, τ)[1:count_]
        polarized(n, σ, τ) = ((n / 2, n / 2), (σ / 4, σ / 4, σ / 4), (τ / 2, τ / 2))[1:count_]
        r, p = xc_derivatives(f, Val(2), restricted(0.02, 1.0e-4, 2.0e-3)...), xc_derivatives(f, Val(2), polarized(0.02, 1.0e-4, 2.0e-3)...)
        for key in keys(r)
            key === :e && continue
            terms = weights[key] .* p[key]
            abs(sum(terms) - r[key]) <= 1.0e-6 * max(abs(r[key]), maximum(abs, terms)) || push!(failures, "$name $key: restricted $(r[key]), from the channels $(sum(terms))")
        end
        for x in ((1.5 * f.thresholds.density, 1.0e-40, 1.0e-22), (2 * f.thresholds.density, 1.0e-40, 1.0e-22))
            for o in (xc_derivatives(f, Val(2), restricted(x...)...), xc_derivatives(f, Val(2), polarized(x...)...))
                all(v -> all(isfinite, v), o) || push!(failures, "$name: not finite at $(x[1])")
            end
        end
    end
    foreach(println, failures)
    @test isempty(failures)
end

# Every function of the five files, at the signatures that a restricted call at order 0 and a polarized one at order 1 compile. A
# restricted call at orders 1 and 2 takes the plain form.
@testitem "TPSS-like correlations: StrictMode signatures" tags = [:checks] begin
    using StrictModeTest
    X = PureXC
    files = (:tm_c, :revtm_c, :revtpss_c, :tpss_c, :tpssloc_c)
    for name in files
        f = math_functional(Val(name))
        xc_derivatives(f, Val(0), 0.02, 1.0e-4, 2.0e-3)
        xc_derivatives(f, Val(1), (0.012, 0.008), (3.0e-5, 1.0e-5, 2.0e-5), (1.2e-3, 8.0e-4))
    end
    sources = [Symbol(joinpath(pkgdir(X), "src", "generated", "mgga", "$name.jl")) for name in files]
    over = Tuple[]
    functions = [getfield(X, n) for n in names(X; all = true) if isdefined(X, n) && getfield(X, n) isa Function]
    for f in functions, m in methods(f, X)
        m.file in sources || continue
        for mi in Base.specializations(m)
            Base.isdispatchtuple(mi.specTypes) && push!(over, (f, Tuple(mi.specTypes.parameters[2:end])))
        end
    end
    judged = Set(nameof(first(s)) for s in over)
    @test issubset((:_math_channel, :_math_total, (Symbol("_", name, "_", part) for name in files for part in ("polarized_part1", "restricted_part1"))...), judged)
    fs = test_signatures(over; guarantees = (:typestable, :noboxing))
    @test length(fs) == 2 * length(over) && iszero(StrictModeTest.StrictMode.nfailures(fs))
end

# What a caller adds to a generated mix, from the parameters of its math file, and the evaluation of a mix and of a
# functional of the Laplacian on arrays.
@testitem "generated functionals: exact exchange, nonlocal terms and arrays" begin
    f = math_functional(Val(:lda0_xc))
    n = 0.3
    @test (family(f), kind(f)) == (:lda, :exchange_correlation)
    @test exx_fraction(f) === 0.25
    @test exact_exchange(f) === ExactExchange{Float64}(0.0, 0.25, 0.25)
    @test isnothing(nonlocal_term(f)) && nlc_parameters(f) === (0.0, 0.0)
    whole = xc_derivatives(lda_x(), Val(1), n).e + xc_derivatives(lda_c_pw_mod(), Val(1), n).e
    @test xc_derivatives(f, Val(1), n).e ≈ 0.75 * whole rtol = 1.0e-14

    # Range separation: the fractions are those at long and short range, and one fraction does not exist.
    g = math_functional(Val(:cam_lda0_xc))
    x = exact_exchange(g)
    @test (x.omega, x.short_range, x.long_range) == (1 / 3, 0.25, 0.5)
    @test only(exact_exchange_terms(g)) isa PureXC.AttenuatedExchange{:erf, Float64}
    @test_throws "xc: exx_fraction: the functional is range-separated" exx_fraction(g)
    y = math_functional(Val(:camy_blyp_xc); omega = 0.3)
    t = only(exact_exchange_terms(y))
    @test t === PureXC.AttenuatedExchange{:yukawa, Float64}(1.0, -0.8, 0.3)
    @test_throws "xc: exact_exchange: the operator is not of the form" exact_exchange(y)
    @test nlc_parameters(math_functional(Val(:lc_vv10_xc))) === (6.3, 0.0089)

    # No exact exchange, and a hand-written hybrid as one term.
    h = math_functional(Val(:rpbe_x), Float32, Float32)
    @test exact_exchange_terms(h) === () && exx_fraction(h) === 0.0f0 && nlc_parameters(h) === (0.0f0, 0.0f0)
    @test exact_exchange(h) === ExactExchange{Float32}(0.0f0, 0.0f0, 0.0f0)
    @test only(exact_exchange_terms(b3lyp())) === PureXC.AttenuatedExchange{:erf, Float64}(0.2, 0.0, 0.0)

    # A potential over arrays.
    lb = math_functional(Val(:lb_x))
    @test xc_potential!(zeros(1, 2), lb, [0.3, 0.02], [0.1, 0.001]) ≈ [xc_potential(lb, 0.3, 0.1) xc_potential(lb, 0.02, 0.001)] rtol = 1.0e-14

    # Arrays give the values of their points to the bit: the loop over single points; the blocks of a polarized LDA, of ζ and of n alone, of which the
    # second holds an empty channel; and 15 outputs large enough to start at one offset in a page, which go through a buffer.
    ρ, σ, l, τ = [0.3, 0.02], [0.1, 0.001], [0.05, -0.01], [0.3, 0.01]
    channels = repeat([0.2 0.01; 0.1 0.02], 1, 600)
    channels[1, 1100] = 0
    for (f, k, x) in (
            (f, Val(1), (ρ,)), (math_functional(Val(:wigner_c)), Val(1), (channels,)),
            (math_functional(Val(:lp96_c)), Val(2), (channels,)),
            (math_functional(Val(:gea2_k)), Val(2), map(v -> repeat(v, 10000), (ρ, σ, l, τ))),
        )
        out = xc_outputs(f, k, x...)
        @test xc_evaluate!(out, f, k, x...) === out
        @test all(axes(x[1], ndims(x[1]))) do j
            p = xc_derivatives(f, k, map(v -> v isa Matrix ? Tuple(v[:, j]) : v[j], x)...)
            all(i -> all(out[i][:, j] .=== p[i]), keys(p))
        end
    end
    g = math_functional(Val(:gea2_k))
    x = ([0.2 0.01; 0.1 0.01], [0.04 0.001; 0.01 0.0; 0.03 0.001], [0.02 0.0; 0.04 -0.01], [0.15 0.01; 0.1 0.01])
    out, p = xc_evaluate!(xc_outputs(g, Val(1), x...), g, Val(1), x...), xc_derivatives(g, Val(1), map(v -> Tuple(v[:, 2]), x)...)
    for k in keys(p)
        @test [selectdim(out[k], ndims(out[k]), 2)...] ≈ [p[k]...] rtol = 1.0e-15
    end
    # Views go through the loop for any array. An invalid input at the last point gives the error of the point call.
    @test xc_evaluate!(deepcopy(out), g, Val(1), map(v -> view(v, :, 1:2), x)...) == out
    for (i, v, message) in ((1, -0.1, "ρ"), (3, NaN, "is not finite"))
        y = map(copy, x)
        y[i][end] = v
        @test_throws message xc_evaluate!(out, g, Val(1), y...)
        @test_throws message xc_evaluate!(xc_outputs(g, Val(1), map(v -> v[1, :], y)...), g, Val(1), map(v -> v[end, :], y)...)
    end
    # Two equal channels have the energy and the potential of the restricted gas, also where the energy takes the totals alone.
    for (name, r, p) in (
            (:lp90_xc, (0.3, 0.1, 0.05, 0.3), ((0.15, 0.15), (0.025, 0.025, 0.025), (0.025, 0.025), (0.15, 0.15))),
            (:wl_c, (0.3, 0.1), ((0.15, 0.15), (0.025, 0.025, 0.025))),
        )
        a, b = (xc_derivatives(math_functional(Val(name)), Val(1), q...) for q in (r, p))
        @test a.e ≈ b.e rtol = 1.0e-14
        @test all(isapprox.(b.vrho, a.vrho; rtol = 1.0e-13))
    end
    @test_throws "xc: ρ, σ, lapl and τ must all be vectors (restricted) or all be matrices (polarized)" xc_outputs(g, Val(1), ρ, x[2], l, τ)
    @test_throws "xc: this functional takes (ρ, σ, lapl, τ)" xc_derivatives(g, Val(1), 0.3, 0.1, 0.3)
end

# A Float32 call is the Float64 one rounded once, a component may get another τ than the functional, and errors name their cause.
@testitem "generated functionals: number types, replaced inputs and errors" begin
    f32(x::Tuple) = map(f32, x)
    f32(x::Real) = Float32(x)
    f64(x) = map(v -> Float64.(v), x)
    points = (((0.3f0,), ((0.2f0, 0.1f0),)), ((0.3f0, 0.1f0, 0.3f0), ((0.2f0, 0.1f0), (0.04f0, 0.01f0, 0.03f0), (0.15f0, 0.1f0))))
    for (name, xs) in zip((:lda0_xc, :r2scan_x), points), x in xs
        a, b = xc_derivatives(math_functional(Val(name), Float32), Val(1), x...), xc_derivatives(math_functional(Val(name)), Val(1), f64(x)...)
        @test all(k -> a[k] === f32(b[k]), keys(a))
        @test energy_density(math_functional(Val(name)), f64(x)...) ≈ b.e rtol = 1.0e-14
    end
    for name in (:lypr_c, :pbe_erf_gws_x)
        a, b = xc_derivatives(math_functional(Val(name), Float32, Float32), Val(2), 0.3f0, 0.1f0), xc_derivatives(math_functional(Val(name)), Val(2), 0.3, 0.1)
        @test all(k -> a[k] isa Float32 && isapprox(a[k], b[k]; rtol = 1.0e-5), keys(a))
    end

    # scanl_x is scan_x at the kinetic energy density of pc07_opt_k; the τ of the caller has no effect.
    f, k = math_functional(Val(:scanl_x)), math_functional(Val(:pc07_opt_k))
    n, σ, l = 0.3, 0.1, 0.05
    e = energy_density(f, n, σ, l, 0.0)
    @test e ≈ energy_density(scan_x(), n, σ, energy_density(k, n, σ, l, 0.0)) rtol = 1.0e-14
    @test energy_density(f, (n, n) ./ 2, (σ, σ, σ) ./ 4, (l, l) ./ 2, (1.0, 2.0)) ≈ e rtol = 1.0e-14

    @test_throws "xc: no math file or variant has the name nothing_x" math_functional(Val(:nothing_x))
    @test_throws "xc: the functional has no settable parameter among (:beta,)" math_functional(Val(:rpbe_x); beta = 1)
    @test_throws "xc: the parameters of a functional must be finite" math_functional(Val(:camy_blyp_xc); omega = Inf)
    @test_throws "xc: the parameters of a functional in Float64 are held in" math_functional(Val(:rpbe_x), Float64, Float32)
    @test_throws "xc: a generated functional needs a number type that is not a Taylor" math_functional(Val(:rpbe_x), PureXC.PureTaylor.Taylor{1, 1, Float64})
    v = math_functional(Val(:lb_x))
    @test_throws "σ" xc_potential(v, 0.3, -0.1)
    @test_throws "σαβ" xc_potential(v, (0.2, 0.1), (0.04, 1.0, 0.03))
    @test_throws "ρ" xc_potential(v, NaN, 0.1)
    @test_throws "xc: nonlocal_term: PureXC has no rVV10 kernel" nonlocal_term(math_functional(Val(:vcml_rvv10_xc)))
end

# Orders 3 and 4 of a tenth of the files and a twentieth of the functionals that share a file, others each night: PUREXC_NIGHT is a day
# number; without it, all. The bound is relative to the largest entry of a field.
@testitem "generated functionals: orders 3 and 4 against BigFloat" tags = [:generated] setup = [GeneratedSupport] begin
    using TOML
    using .GeneratedSupport: POINTS, inputs, functional, distances
    # The accepted differences: (name, point, field) => size.
    known = Dict((d["name"], p, d["output"]) => d["size"] for d in TOML.parsefile(joinpath(@__DIR__, "known_differences.toml"))["orders34"] for p in d["points"])
    night = tryparse(Int, get(ENV, "PUREXC_NIGHT", ""))
    # With PUREXC_NIGHT, the night's share of the rows when all are spread over n nights.
    share(rows, n) = isnothing(night) ? rows : rows[(mod(night, n) + 1):n:end]
    rows = [r for r in MATH_FUNCTIONALS if r.inputs !== :potential]
    # hse06_xc takes 4 minutes and is checked by hand: on 27 Dec 2026 its largest differences at the two points were 2.8e-14 and 3.8e-14.
    shared = [r for r in rows if r.name !== r.file && r.name !== :hse06_xc]
    for r in vcat(share([r for r in rows if r.name === r.file], 10), share(shared, 20)), (j, p) in enumerate(POINTS[1:2])
        x = inputs(r, p)
        a = xc_derivatives(functional(r, Float64), Val(4), x...)
        b = xc_derivatives(functional(r, BigFloat), Val(4), map(v -> big.(v), x)...)
        off = filter(collect(zip(keys(a), distances(a, b)))) do (k, d)
            size = get(known, (string(r.name), "item $j", string(k)), nothing)
            return isnothing(size) ? !(d <= 1.0e-7) : !(size / 10 <= d <= 10 * size)
        end
        isempty(off) || println(r.name, " at ", x, ": ", [k => Float64(d) for (k, d) in off])
        @test isempty(off)
    end
end

# The energy of soft_1d_x is n times an integral up to u = πbn, and its second derivative -2K₀(2πn_σ) for the density of one
# spin is exponentially small at large n although the integrals are not.
@testitem "generated soft_1d_x: the second derivative at high density" tags = [:generated] begin
    using PureTaylor: besselk0
    f = math_functional(Val(:soft_1d_x))
    for n in (0.05, 0.3, 0.32, 2.0, 140.0, 280.0)
        o = xc_derivatives(f, Val(2), (n, n))
        @test o.v2rho2[1] ≈ -2 * besselk0(2π * n) rtol = 1.0e-10
    end
end

# One channel empty, σ = 0, the other of density 1. The formula divides the density of a channel by its exchange energy; the
# empty channel adds zero. The energy and the derivatives of the occupied channel are the limits of a vanishing density;
# `vrho[2]` has no finite limit, and its value is that of Libxc 7.0.0, as all numbers here.
@testitem "generated b88_c and b94_c: one spin channel empty" tags = [:generated] begin
    c = cbrt(6 * π^2)^2
    ρ, σ, l, τ = (1.0, 0.0), (0.0, 0.0, 0.0), (0.1 * c, 0.0), (0.3 * c, 0.0)
    for (name, x, e, vrho) in (
            (:b88_c, (ρ, σ, τ), -0.019992916012698585, (0.011713740281222495, -0.012716114459544571)),
            (:b94_c, (ρ, σ, l, τ), -0.014230683887204809, (0.021475187324866783, -0.01329011590686577)),
        )
        f = math_functional(Val(name))
        a, b = xc_derivatives(f, Val(2), x...), xc_derivatives(f, Val(2), map(reverse, x)...)
        @test a.e ≈ e rtol = 1.0e-10
        @test all(isapprox.(a.vrho, vrho; rtol = 1.0e-10))
        @test b.e == a.e && b.vrho == reverse(a.vrho)
        @test all(v -> all(isfinite, v), a)
    end
end

# The TPSS-like correlations evaluate their formula without the hints at restricted points at orders 1 and 2 at most (`_math_plain_form`): each entry
# is within 1e-6 of that of the hinted formula in 256 bits, from zero gradient to a large one and with τ from its lower bound on.
@testitem "TPSS-like correlations: the plain form at restricted points" tags = [:generated] setup = [GeneratedSupport] begin
    c = 4 * cbrt(3 * π^2)^2
    for name in (:tm_c, :revtm_c, :revtpss_c, :tpss_c, :tpss_gaussian_c, :tpssloc_c)
        f, g = math_functional(Val(name)), math_functional(Val(name), BigFloat)
        for n in (1.0e-10, 1.0e-3, 1.0e3), s in (0.0, 1.0e-4, 1.0, 10.0), t in (0.0, 0.003, 1.0)
            σ = c * cbrt(n)^8 * s^2
            x = (n, σ, σ / (8 * n) + t * cbrt(n)^5)
            PureXC._inputs_ok(f, Val(2), x...) || continue
            for K in 1:2
                a, b = xc_derivatives(f, Val(K), x...), xc_derivatives(g, Val(3), big.(x)...)
                @test all(k -> abs(a[k] - b[k]) <= max(1.0e-6 * abs(b[k]), floatmin(Float64)), keys(a))
            end
        end
    end
end

# Each entry of orders 0 to 2 within 1e-6 of itself against 256 bits, at points where the plain formulas of these functionals
# subtract terms that agree to all digits. In turn: attenuation times enhancement factor at low density, the short-range
# correlation, and factors that start with s⁴; enhancement factors and iso-orbital indicators at zero gradient; an empty
# channel, whose energy is what remains of two terms of the full one; the gap interpolation at low density; and sums in which
# one component is much larger.
@testitem "generated functionals at extreme densities and small gradients" tags = [:generated] setup = [GeneratedSupport] begin
    c = 4 * cbrt(6 * π^2)^2
    channel(n, s, l, t) = (c * n^(8 / 3) * s^2, l * c * cbrt(n)^5, c / 4 * cbrt(n)^5 * (s^2 / 2 + t))
    function point(n, s, ζ, l, t)
        a, b = n * (1 + ζ) / 2, n * (1 - ζ) / 2
        (σa, la, τa), (σb, lb, τb) = channel(a, s, l, t), channel(b, s, l, t)
        return ((a, b), (σa, 0.9 * sqrt(σa) * sqrt(σb), σb), (la, lb), (τa, τb))
    end
    cases = [
        (
            names = (:ityh_x, :ityh_pbe_x, :ityh_optx_x, :sfat_x, :sfat_pbe_x, :pjs18_x, :js18_x, :lc_blyp_xc, :cam_s12g_x, :hjs_b88_v2_x, :pw_erf_c, :pbe_erf_gws_c),
            n = (1.0e-10, 1.0e-8, 1.0e-3), s = (0.0, 1.0e-3, 0.3), ζ = (0.0, 0.9), l = 0.0, t = 0.6,
        ),
        (
            names = (:ak13_x, :cap_x, :ncap_x, :ncapr_x, :case21_xc, :chachiyo_x, :rge2_x, :s12g_x, :exp4_k, :scanl_x, :r2scanl_x, :regtpss_x),
            n = (1.0e-10, 1.0e-3, 1.0e3), s = (0.0, 1.0e-4), ζ = (0.0, 0.95), l = -1.0, t = 3.0,
        ),
        (
            names = (:tpss_c, :tpssloc_c, :revtpss_c, :tm_c, :revtm_c, :scanl_c, :r2scanl_c, :hcth_a_c, :lm_c, :rel_x),
            n = (1.0e-10, 1.0e-3, 1.0e3), s = (0.0, 1.0, 10.0), ζ = (1.0,), l = -1.0, t = 0.003,
        ),
        (names = (:kcis_c, :kcisk_c, :gaploc_c), n = (1.0e-10, 1.0e-8), s = (0.0, 0.01), ζ = (0.0, 0.95), l = 0.0, t = 3.0),
        (names = (:b0kcis_xc, :edmggah_xc, :br3p86_xc), n = (1.0e-3, 1.0e3), s = (0.0, 10.0), ζ = (1.0,), l = -1.0, t = 0.003),
    ]
    for case in cases, r in MATH_FUNCTIONALS
        r.name in case.names || continue
        f, g = GeneratedSupport.functional(r, Float64), GeneratedSupport.functional(r, BigFloat)
        # Outputs of order 0 and 1 come from another form of the formula than those of order 2 in these.
        for K in (r.name in (:ak13_x, :cap_x) ? (0, 1, 2) : (2,)), n in case.n, s in case.s, ζ in case.ζ
            x = GeneratedSupport.inputs(r, point(n, s, ζ, case.l, case.t))
            a, b = xc_derivatives(f, Val(K), x...), xc_derivatives(g, Val(K), map(v -> big.(v), x)...)
            for k in keys(a)
                m = maximum(abs, GeneratedSupport.entries(b[k]))
                close = all(zip(GeneratedSupport.entries(a[k]), GeneratedSupport.entries(b[k]))) do (u, v)
                    # An entry that is zero, as those of both spins of an exchange, has the rounding error of 256 bits. Below the
                    # normal numbers of Float64 it has no digits.
                    abs(u - v) <= max(1.0e-6 * (abs(v) <= big"1e-50" * m ? m : abs(v)), floatmin(Float64))
                end
                close || println(r.name, " ", k, " of order ", K, " at n = ", n, ", s = ", s, ", zeta = ", ζ)
                @test close
            end
        end
    end
end

# The two math files with a hand-written counterpart in every order.
@testitem "generated slater_x and pbe_x against the hand kernels" tags = [:generated] setup = [GeneratedSupport] begin
    using .GeneratedSupport: POINTS, distance
    for (name, hand, take_) in ((:slater_x, lda_x(), 1), (:pbe_x, pbe_x(), 2))
        for p in POINTS
            @test distance(xc_derivatives(math_functional(Val(name)), Val(3), p[1:take_]...), xc_derivatives(hand, Val(3), p[1:take_]...)) <= 1.0e-11
        end
    end
end

# A product of four arguments is a call of `Base.afoldl`, which is not inlined for series: it keeps the loop over the points
# scalar. No product in the source has more than three factors, and the loop of hcth_a_c, which calls the opposite-spin part
# of VWN, holds no such call.
@testitem "products of series: no call of afoldl in the point loop" tags = [:generated] begin
    source, found = joinpath(pkgdir(PureXC), "src"), String[]
    for (root, _, files) in walkdir(source), file in filter(endswith(".jl"), files)
        rest = Any[Meta.parseall(read(joinpath(root, file), String))]
        while !isempty(rest)
            e = pop!(rest)
            e isa Expr || continue
            long = Meta.isexpr(e, :call) && e.args[1] === :* && length(e.args) > 4
            long && push!(found, string(file, ": ", e))
            append!(rest, e.args)
        end
    end
    @test found == String[]
    f = math_functional(Val(:hcth_a_c))
    x = (zeros(2, 8), zeros(3, 8))
    code = only(Base.code_typed(PureXC._evaluate_points!, Base.typesof(PureXC.xc_outputs(f, Val(2), x...), f, Val(2), x...)))[1].code
    @test !any(s -> Meta.isexpr(s, :invoke) && occursin("afoldl", string(s)), code)
end

# The input test of the dense loop with Laplacian inputs refuses the points `_check_inputs` refuses, with its error, at a point
# of the vectorized part and in the remainder, and no others: for the functionals whose second key holds τ and the Laplacian
# (`_laplacian_in_key`) and for one whose excess does.
@testitem "Laplacian functionals: the loop's input test agrees with the input checks" tags = [:generated] setup = [InvalidFixtures] begin
    using .InvalidFixtures: thrown
    using Random
    names = (:rlda_x, :cs_c, :lp90_xc)
    @test map(n -> PureXC._laplacian_in_key(math_functional(Val(n)), Val(0)), names) == (true, true, false)
    n = 70
    for T in (Float64, Float32), name in names, polarized in (false, true)
        f, k = math_functional(Val(name), T), Val(0)
        c = polarized ? (2, 3, 2, 2) : (1, 1, 1, 1)
        fresh() = map((m, v) -> polarized ? fill(T(v), m, n) : fill(T(v), n), c, (0.3, 0.1, -0.2, 0.4))
        call(x) = thrown(() -> xc_evaluate!(xc_outputs(f, k, x...), f, k, x...))
        point(x, j) = map(a -> polarized ? Tuple(a[:, j]) : a[j], x)
        @test isnothing(call(fresh()))
        values = T[0, -0.0, -1.0e-30, 1.0e-30, floatmin(T) / 4, -floatmin(T) / 4, 1.0e20, -1.0, floatmax(T), -floatmax(T), Inf, -Inf, NaN]
        for i in 1:4, m in 1:c[i], v in values, j in (3, n)
            x = fresh()
            polarized ? (x[i][m, j] = v) : (x[i][j] = v)
            @test call(x) == thrown(() -> PureXC._check_inputs(f, k, point(x, j)...))
        end
    end
    # The loop of a functional without τ fills its derivatives by τ with zeros, whatever the arrays held, also through the buffer.
    for T in (Float64, Float32), name in (:lp90_xc, :gea2_k), n in (7, 1500)
        f, k = math_functional(Val(name), T), Val(2)
        x = (fill(T(0.3), n), fill(T(0.1), n), fill(T(-0.2), n), fill(T(0.7), n))
        out = xc_outputs(f, k, x...)
        foreach(a -> fill!(a, T(NaN)), out)
        xc_evaluate!(out, f, k, x...)
        point = xc_derivatives(f, k, map(first, x)...)
        @test all(name -> all(v -> isapprox(v, point[name]; rtol = 8 * eps(T)), out[name]), keys(out))
        @test all(name -> !occursin("tau", String(name)) || all(iszero, out[name]), keys(out))
    end
    # The functionals evaluated without the cut by the total density and the rule for equal channels (`_CHANNELS_ALONE`) have the
    # outputs that both would give, bit for bit: with channels on both sides of n_thr, and equal ones.
    for T in (Float64, Float32), name in (:rlda_x, :mk00_x), K in 0:2
        f, k = math_functional(Val(name), T), Val(K)
        t = f.thresholds.density
        for a in T[0, t / 4, t / 2, t, 2t, 0.3], b in T[0, t / 4, t / 2, t, 2t, 0.3], c in T[0.7, 1.3]
            x = ((a, b), T.((0.1, 0.05, 0.1)), T.((-0.2, -0.2)), T.((c, c)))
            got = xc_derivatives(f, k, x...)
            @test a + b >= t || all(v -> all(iszero, v), got)
            @test PureXC._mirror_ties(got, x...) === got
        end
    end
    # The bound on σαβ without square roots implies the one of `_check_inputs`, over all exponents and at its edge.
    rng = Xoshiro(20261225)
    for T in (Float64, Float32)
        emin, emax = exponent(floatmin(T)) - precision(T), exponent(floatmax(T))
        num() = ldexp(one(T) + rand(rng, T), rand(rng, emin:emax))
        bad = 0
        for _ in 1:30_000
            aa = num()
            bb = rand(rng, (aa, num(), zero(T), nextfloat(aa), floatmax(T)))
            edge = sqrt(aa) * sqrt(bb)
            for ab in (edge, nextfloat(edge), edge * (1 + 8 * eps(T)), nextfloat(edge * (1 + 8 * eps(T))), edge * (1 + 16 * eps(T)), min(aa, bb), num()), E in (T, Float64)
                bad += PureXC._sigma_ab_sure(E, aa, ab, bb) & !PureXC._sigma_ab_bounded((aa, ab, bb))
                bad += PureXC._sigma_ab_sure(E, aa, -ab, bb) & !PureXC._sigma_ab_bounded((aa, -ab, bb))
            end
        end
        @test bad == 0
    end
end

# `xc_potential!` gives the potentials of `xc_potential`: by the vectorized loop over `Array`s, which takes a potential's inputs
# as series of order 0 or plain numbers, and by the loop over any other array.
@testitem "potentials over arrays: values, wrapped arrays and errors" begin
    using OffsetArrays
    names = [r.name for r in MATH_FUNCTIONALS if r.inputs === :potential]
    @test length(names) == 7
    needed(name) = PureXC._potential_arrays(math_functional(Val(name)))
    column(v, j) = v isa AbstractMatrix ? Tuple(v[:, j]) : v[j]
    output(v, j) = size(v, 1) == 1 ? v[1, j] : column(v, j)
    n = 67
    scale(j) = exp10(-4 + 8 * (j - 1) / (n - 1))
    # n points along a line of density, at reduced gradients and kinetic energies that vary from point to point; the last but one
    # lies below the density threshold.
    vectors(T) = (
        ρ = T[j == n - 1 ? 1.0e-30 : scale(j) for j in 1:n];
        c = cbrt.(Float64.(ρ));
        (ρ, T[0.3 * mod1(j, 7) * c[j]^8 for j in 1:n], T[(mod1(j, 5) - 3) * c[j]^5 for j in 1:n], T[(1 + mod1(j, 7)) * c[j]^5 for j in 1:n])
    )
    function matrices(T)
        ρ, σ, l, τ = vectors(T)
        return T[0.6; 0.4] .* ρ', T[0.36; 0.2; 0.16] .* σ', T[0.5; 0.5] .* l', T[0.7; 0.3] .* τ'
    end
    for name in names, T in (Float64, Float32), all_inputs in (vectors(T), matrices(T))
        f = math_functional(Val(name), T)
        x = all_inputs[1:needed(name)]
        rows = ndims(x[1])
        v = fill!(zeros(T, rows, n), NaN)
        @test xc_potential!(v, f, x...) === v
        want = [xc_potential(f, map(a -> column(a, j), x)...) for j in 1:n]
        top = maximum(p -> maximum(abs, p), want)
        @test all(j -> all(isapprox.(output(v, j), want[j]; rtol = 32 * eps(T), atol = 32 * eps(T) * top * scale(1))), 1:n)
        # Any other array: the same numbers as at the single points, on the axes of the inputs.
        w = map(a -> OffsetArray(copy(a), ntuple(_ -> 3, ndims(a))), x)
        o = OffsetArray(zeros(T, rows, n), 0, 3)
        @test axes(xc_potential!(o, f, w...), 2) == axes(w[1], rows)
        @test all(j -> output(parent(o), j) === want[j], 1:n)
        @test xc_potential!(view(zeros(T, rows, n), :, :), f, map(a -> view(a, axes(a)...), x)...) == parent(o)
    end

    g, m = math_functional(Val(:lb_x)), math_functional(Val(:bj06_x))
    ρ, σ, l, τ = vectors(Float64)
    P, S, L, U = matrices(Float64)
    v = zeros(1, n)
    with(a, i, x) = (b = copy(a); b[i] = x; b)
    @test_throws "ρ = NaN" xc_potential!(v, g, with(ρ, n, NaN), σ)
    @test_throws "is negative" xc_potential!(v, g, ρ, with(σ, 3, -0.1))
    @test_throws "σαβ" xc_potential!(similar(P), g, P, with(S, 2, 1.0e30))
    @test_throws "lapl" xc_potential!(v, m, ρ, σ, with(l, 5, Inf), τ)
    @test_throws "τ" xc_potential!(v, m, ρ, σ, l, with(τ, 5, -1.0))
    @test_throws "takes the first 2 of" xc_potential!(v, g, ρ)
    @test_throws "takes the first 4 of" xc_potential!(v, m, ρ, σ)
    @test_throws DimensionMismatch xc_potential!(zeros(1, n - 1), g, ρ, σ)
    @test_throws DimensionMismatch xc_potential!(zeros(2, n), g, ρ, σ)
    @test_throws DimensionMismatch xc_potential!(v, g, ρ, σ[2:end])
    @test_throws "shares memory" xc_potential!(P, g, P, S)
    # A negative zero is a valid input.
    @test xc_potential!(zeros(1, 1), g, [0.3], [-0.0]) == [xc_potential(g, 0.3, 0.0);;]
end

@testitem "potentials over arrays: StrictMode signatures" tags = [:checks] begin
    using StrictModeTest
    bang = Tuple[]
    for (name, m) in ((:tih_xc, 1), (:lb_x, 2), (:bj06_x, 4), (:prhg07_prp10_2d_x, 4)), T in (Float64, Float32), N in (1, 2)
        A = Array{T, N}
        push!(bang, (xc_potential!, (Matrix{T}, typeof(math_functional(Val(name), T)), ntuple(_ -> A, m)...)))
    end
    fs = test_signatures(bang; guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
    fs = test_signatures(bang; guarantees = (:noalloc,))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end

# The point loop of a polarized LDA (`_interior_derivatives`) gives the outputs of the point call, bit for bit, also at equal
# channels, whose mirrored outputs are equal: in a block of interior points, in one that holds a density below n_thr, and in a
# short last block.
@testitem "generated functionals: the loop of a polarized LDA equals the point call, also at equal channels" tags = [:generated] begin
    using Random
    B = PureXC._INTERIOR_BLOCK
    ρ = exp10.(4 .* rand(Xoshiro(20261225), 2, 2B + 301) .- 3)
    ρ[2, 1:3:end] .= ρ[1, 1:3:end]
    ρ[1, B + 5] = 1.0e-30
    names = [r.name for r in MATH_FUNCTIONALS if r.inputs === :lda]
    @test length(names) == 72
    entry(a, j) = Tuple(selectdim(a, ndims(a), j))
    function differs(f, k)
        out = xc_evaluate!(xc_outputs(f, k, ρ), f, k, ρ)
        return any(axes(ρ, 2)) do j
            point = xc_derivatives(f, k, (ρ[1, j], ρ[2, j]))
            any(n -> entry(out[n], j) !== Tuple(point[n]), keys(out))
        end
    end
    bad = [(name, K) for name in names for K in 0:2 if differs(math_functional(Val(name)), Val(K))]
    @test isempty(bad)
    # Some mirrored entries differ without the rule at 1 of 1000 points only, so many points with equal channels.
    n = exp10.(12 .* rand(Xoshiro(20261226), 40_000) .- 8)
    ties = permutedims([n n])
    asymmetric(f, k) = any(v -> v isa Matrix && v[begin, :] != v[end, :], values(xc_evaluate!(xc_outputs(f, k, ties), f, k, ties)))
    @test isempty([(name, K) for name in names for K in 1:2 if asymmetric(math_functional(Val(name)), Val(K))])
end

# The short form of ksdt_xc (`_ksdt_short`), which the loop evaluates at orders 0 to 2, equals the entries of 256 bits and the full formula
# from the density `_ksdt_short_density` on, and the loop the point call on both sides of it.
@testitem "ksdt_xc: the loop at low temperature equals the full formula" tags = [:generated] begin
    using Random
    # In units of rounding, by order. Two forms agree no closer than their own errors allow: at order 2 each is up to 18 away from the exact entry.
    exact, apart = (8, 8, 24), (8, 8, 40)
    # Of 8000 densities for each functional and temperature, those with the largest error of the short form at orders 0, 1 and 2 and with
    # the largest distances of the two forms.
    worst = Dict(
        (:ksdt_xc, 0.0) => (5.226205358046032e-10, 1.6588681848064505e-11, 8.994881028205596e-11, 1.6858294192157108e-11, 1.6569589641721384e-11),
        (:ksdt_xc, 1.0e-3) => (14882.472653055693, 0.0009525255724755296, 0.0005138183703816773, 0.000731725199814305, 0.0010194924663206, 0.0007250150330342097),
        (:corrksdt_xc, 0.0) => (9.486614893261436e-11, 2.5835688980944486e-10, 1.4839178034029759e-8, 2.3413123559583147e-9),
        (:corrksdt_xc, 1.0e-3) => (0.05175120569715372, 0.014053320060767155, 0.0015471747814465862, 0.0884053630199167, 0.006709631476764037, 0.002178093465606832),
        (:gdsmfb_xc, 0.0) => (6.020519122740646e-10, 2.737148479273623e-10, 3.023842534023632e-10, 6.454929526693924e-11, 4.198506265640629e-7),
        (:gdsmfb_xc, 1.0e-3) => (0.007194958428145672, 0.014966071257478904, 0.013508175080518318, 0.1165012577233493, 0.07722998986947831),
    )
    for ((name, temperature), densities) in worst, T in (Float64, Float32)
        f = math_functional(Val(name), T; temperature)
        n0 = PureXC._ksdt_short_density(f)
        # The two parameters are the factors of −2/θ and −cP3/θ.
        @test f.params._q5 / f.params._q2 ≈ f.params.cP3 / 2
        ρ = T.(n0 .* exp10.(8 .* rand(Xoshiro(20261226), 3 * PureXC._INTERIOR_BLOCK) .- 1))
        ρ[(PureXC._INTERIOR_BLOCK + 1):end] .= max.(ρ[(PureXC._INTERIOR_BLOCK + 1):end], nextfloat(T(n0)))
        for K in 0:2
            # In the number type that the loop evaluates in.
            E = PureXC._evaluation_type(f, T, Val(K))
            fe = PureXC._functional_in(f, T, E)
            n1 = PureXC._ksdt_short_density(fe)
            fb = math_functional(Val(name), BigFloat; temperature = big(E(temperature)))
            for n in E.((n1, 1.001 * n1, 1.5 * n1, 10 * n1, 1.0e4 * n1, densities...))
                full, short, x = xc_derivatives(fe, Val(K), n), xc_derivatives(PureXC._ksdt_short(fe, Val(K)), Val(K), n), xc_derivatives(fb, Val(K), big(n))
                @test all(i -> isapprox(short[i], x[i]; rtol = exact[K + 1] * eps(E)), keys(full))
                @test all(i -> isapprox(short[i], full[i]; rtol = apart[K + 1] * eps(E)), keys(full))
            end
            out = xc_evaluate!(xc_outputs(f, Val(K), ρ), f, Val(K), ρ)
            @test all(eachindex(ρ)) do j
                point = xc_derivatives(f, Val(K), ρ[j])
                all(i -> isapprox(out[i][j], point[i]; rtol = (T === Float64 ? apart[K + 1] : 8) * eps(T)), keys(out))
            end
        end
    end
    # (1 + 2w)(3 + w)(1 + w + w²) = 3 + 10w + 12w² + 9w³ + 2w⁴.
    @test PureXC._poly_product((1.0, 2.0), (3.0, 1.0), (1.0, 1.0, 1.0)) === (3.0, 10.0, 12.0, 9.0, 2.0)
end

@testitem "ksdt_xc at low temperature: StrictMode signatures" tags = [:checks] begin
    using StrictModeTest
    X = PureXC
    over = Tuple[]
    bang = Tuple[]
    for T in (Float64, Float32), k in (Val(0), Val(1), Val(2))
        E = X._evaluation_type(math_functional(Val(:ksdt_xc), T), T, k)
        f = math_functional(Val(:ksdt_xc), T)
        fe = X._functional_in(f, T, E)
        short = X._ksdt_short(fe, k)
        Y = typeof(X.variable(Val(1), k, Val(1), one(E)))
        push!(
            over, (X._ksdt_short_density, (typeof(fe),)), (X._ksdt_short, (typeof(fe), typeof(k))), (X._ksdt_orders, (NTuple{7, E}, Int, typeof(k))),
            (X._poly_product, (NTuple{3, E}, NTuple{3, E})), (X._poly_product, (NTuple{3, E}, NTuple{3, E}, NTuple{3, E})),
            (X._ksdt_poly, (NTuple{7, E}, E)), (X._ksdt_series, (typeof(X._ksdt_poly.(short.params.g, one(E))),)),
            (X._ksdt_short_energy, (typeof(short.params), E, E, Y)), (X._ksdt_unit, (Y,)), (X._ksdt_unscaled, (NTuple{typeof(k).parameters[1], E}, E, E)),
            (X._math_shape, (typeof(short),)), (kind, (typeof(short),)), (X._xc_derivatives_unchecked, (typeof(short), typeof(k), E)),
        )
        push!(bang, (xc_evaluate!, (typeof(xc_outputs(f, k, T[1])), typeof(f), typeof(k), Vector{T})))
    end
    fs = test_signatures(unique(over); guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
    fs = test_signatures(bang; guarantees = (:typestable, :noboxing, :noalloc))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end
