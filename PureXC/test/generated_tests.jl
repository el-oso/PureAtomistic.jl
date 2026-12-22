# The functionals generated from the math files, each a row of `MATH_FUNCTIONALS`. The items marked :exhaustive
# take every row, for the nightly run and before a release; the converter itself is tested on small files in
# `convert_tests.jl`. PUREXC_MATH_NAMES, a comma-separated list, restricts the rows.

@testmodule GeneratedSupport begin
    using PureXC, TOML
    const ONLY = Symbol.(split(get(ENV, "PUREXC_MATH_NAMES", ""), ','; keepempty = false))
    const ROWS = [r for r in MATH_FUNCTIONALS if isempty(ONLY) || r.name in ONLY]
    # One row per file: the variants share its code.
    const FILES = [r for r in ROWS if r.name === r.file]

    # A restricted and two polarized points: moderate values, uneven spins and gradients, τ above σ/(8n).
    const POINTS = (
        (0.3, 0.1, 0.05, 0.3),
        ((0.2, 0.1), (0.04, 0.01, 0.03), (0.02, 0.04), (0.15, 0.1)),
        ((0.02, 0.0004), (0.001, 0.0, 1.0e-6), (0.001, -1.0e-5), (0.01, 0.0002)),
    )
    # The inputs of the row `r` among (ρ, σ, lapl, τ).
    inputs(r, p) = r.inputs === :lda ? (p[1],) : r.inputs === :gga ? (p[1], p[2]) : r.inputs === :mgga ? (p[1], p[2], p[4]) : p
    const EVALUATED = [r for r in ROWS if r.inputs !== :potential]

    entries(x::Real) = (x,)
    entries(x::Tuple) = x
    # The largest difference of a field relative to its largest entry, over the fields of `a`.
    function distance(a::NamedTuple, b::NamedTuple)
        return maximum(keys(a)) do k
            x, y = big.(entries(a[k])), big.(entries(b[k]))
            m = maximum(abs, y)
            d = maximum(abs, x .- y)
            iszero(d) ? big(0.0) : d / m
        end
    end
    functional(r, T) = math_functional(Val(r.name), T)
end

# The smallest check that the package holds what the index says: one functional per kind of input.
@testitem "generated functionals: one of each kind of input is finite" setup = [GeneratedSupport] begin
    using .GeneratedSupport: EVALUATED, POINTS, inputs, functional
    for kind_ in (:lda, :gga, :mgga, :laplacian, :laplacian_tau)
        i = findfirst(r -> r.inputs === kind_, EVALUATED)
        isnothing(i) && continue
        r = EVALUATED[i]
        @test all(p -> isfinite(energy_density(functional(r, Float64), inputs(r, p)...)), POINTS)
    end
end

@testitem "generated functionals: finite to order 2, spin symmetric" tags = [:exhaustive] setup = [GeneratedSupport] begin
    using .GeneratedSupport: EVALUATED, POINTS, inputs, functional, entries, distance
    swap(x::Tuple) = reverse(x)
    for r in EVALUATED
        f = functional(r, Float64)
        for p in POINTS
            x = inputs(r, p)
            o = xc_derivatives(f, Val(2), x...)
            @test all(k -> all(isfinite, entries(o[k])), keys(o)) || error("$(r.name) at $x")
            if x[1] isa Tuple
                @test xc_derivatives(f, Val(0), map(swap, x)...).e ≈ o.e rtol = 1.0e-12
            else
                h = map(v -> (v / 2, v / 2), x)
                y = length(x) == 1 ? (h[1],) : (h[1], (x[2] / 4, x[2] / 4, x[2] / 4), h[3:end]...)
                @test xc_derivatives(f, Val(0), y...).e ≈ o.e rtol = 1.0e-11
            end
        end
    end
end

@testitem "generated functionals: StrictMode signatures" tags = [:checks, :exhaustive] setup = [GeneratedSupport] begin
    using StrictModeTest
    using .GeneratedSupport: FILES, POINTS, inputs, functional
    signatures = Tuple[]
    for r in FILES
        f = typeof(functional(r, Float64))
        for p in POINTS[1:2]
            x = map(typeof, inputs(r, p))
            if r.inputs === :potential
                push!(signatures, (xc_potential, (f, x...)))
            else
                for k in 0:2
                    push!(signatures, (xc_derivatives, (f, Val{k}, x...)))
                end
            end
        end
    end
    fs = test_signatures(signatures; guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end

# The Float64 functional against the same one in 256-bit BigFloat, whose constants are the decimals themselves.
# The bound is relative to the largest entry of a field.
@testitem "generated functionals: orders 0 to 2 against BigFloat" tags = [:exhaustive] setup = [GeneratedSupport] begin
    using .GeneratedSupport: EVALUATED, POINTS, inputs, functional, distance
    for r in EVALUATED, p in POINTS
        x = inputs(r, p)
        a = xc_derivatives(functional(r, Float64), Val(2), x...)
        b = xc_derivatives(functional(r, BigFloat), Val(2), map(v -> big.(v), x)...)
        d = distance(a, b)
        d <= 1.0e-9 || println(r.name, " at ", x, ": ", Float64(d))
        @test d <= 1.0e-9
    end
end

@testitem "generated functionals: orders 3 and 4 against BigFloat" tags = [:exhaustive] setup = [GeneratedSupport] begin
    using .GeneratedSupport: EVALUATED, FILES, POINTS, inputs, functional, distance
    for r in EVALUATED
        r in FILES || continue
        for p in POINTS[1:2]
            x = inputs(r, p)
            a = xc_derivatives(functional(r, Float64), Val(4), x...)
            b = xc_derivatives(functional(r, BigFloat), Val(4), map(v -> big.(v), x)...)
            d = distance(a, b)
            d <= 1.0e-7 || println(r.name, " at ", x, ": ", Float64(d))
            @test d <= 1.0e-7
        end
    end
end

# The stored reference values of `math/rows/` (layout: `gen/DESIGN.md`). A functional without a file is listed, not
# failed; the energy is per particle there and per volume here.
@testitem "generated functionals: reference rows" tags = [:exhaustive] setup = [GeneratedSupport] begin
    using TOML
    using .GeneratedSupport: EVALUATED, inputs, functional, entries
    dir = joinpath(pkgdir(PureXC), "math", "rows")
    numbers(v) = [parse(Float64, s) for s in v]
    chunk(v, n, j) = n == 1 ? v[j] : Tuple(v[((j - 1) * n + 1):(j * n)])
    missing_rows = String[]
    if isfile(joinpath(dir, "points.toml"))
        points = TOML.parsefile(joinpath(dir, "points.toml"))
        for r in EVALUATED
            path = joinpath(dir, string(r.name, ".toml"))
            isfile(path) || (push!(missing_rows, string(r.name)); continue)
            reference = TOML.parsefile(path)
            f = functional(r, Float64)
            for (set, widths) in (("closed", (1, 1, 1, 1)), ("open", (2, 3, 2, 2)))
                haskey(reference, set) || continue
                x = [numbers(points[set][k]) for k in ("rho", "sigma", "lapl", "tau")]
                for j in 1:(length(x[1]) ÷ widths[1])
                    p = inputs(r, ntuple(i -> chunk(x[i], widths[i], j), 4))
                    o = xc_derivatives(f, Val(2), p...)
                    for (key, values) in reference[set]
                        got = collect(entries(o[Symbol(key)]))
                        key == "e" && (got ./= sum(entries(p[1])))
                        n = length(got)
                        want = numbers(values)[((j - 1) * n + 1):(j * n)]
                        close = maximum(abs, got .- want) <= 1.0e-6 * maximum(abs, want)
                        close || println(r.name, " ", set, " point ", j, " ", key, ": ", got, " against ", want)
                        @test close
                    end
                end
            end
        end
    end
    isempty(missing_rows) || println("no reference rows: ", join(missing_rows, ", "))
end

# The two math files with a hand-written counterpart in every order.
@testitem "generated slater_x and pbe_x against the hand kernels" setup = [GeneratedSupport] begin
    using .GeneratedSupport: POINTS, distance
    names = [r.name for r in MATH_FUNCTIONALS]
    for (name, hand, take_) in ((:slater_x, lda_x(), 1), (:pbe_x, pbe_x(), 2))
        name in names || continue
        for p in POINTS
            @test distance(xc_derivatives(math_functional(Val(name)), Val(3), p[1:take_]...), xc_derivatives(hand, Val(3), p[1:take_]...)) <= 1.0e-11
        end
    end
end
