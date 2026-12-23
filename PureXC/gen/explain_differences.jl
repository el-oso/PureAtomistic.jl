# Evidence for the cause of a difference between a generated functional and its stored reference values.
#
#     julia --project=PureXC/test PureXC/gen/explain_differences.jl NAME...
#
# For each functional the outputs of orders 0 and 1 at the stored points, one line per entry where the reference
# differs from the 256-bit value of the formula by more than 1e-7 of the entry: the relative errors against that value
# of the reference, of the functional in Float64, and of the functional generated without the hints of `gen/hints/`,
# also in Float64. Where the last error has the size of the first, the rounding of the formula as it is printed explains the
# difference; where both others are small, the reference computes something else at that point.
#
# For three exchange functionals whose reference has errors of 1e-6 to 1e-5 at one point, and for the exchange of
# lc_wpbe_xc, the first derivatives also come from the expressions of the math file, by differences in 512 bits.
module ExplainDifferences

    using PureXC, TOML
    using StrictMode: @strict_policy
    include("convert.jl")

    const MATH = joinpath(pkgdir(PureXC), "math")
    const KEYS = ("rho", "sigma", "lapl", "tau")
    numbers(v) = [lstrip(s, '-') == "nan" ? NaN : parse(Float64, s) for s in v]
    chunk(v, n, j) = n == 1 ? v[j] : Tuple(v[((j - 1) * n + 1):(j * n)])
    entries(x::Real) = [x]
    entries(x::Tuple) = collect(x)
    which_inputs(r) = r.inputs === :lda ? (1,) : r.inputs === :gga ? (1, 2) : r.inputs === :mgga ? (1, 2, 4) : (1, 2, 3, 4)
    function outputs(r, f, p)
        r.inputs === :potential && return Dict("vrho" => entries(xc_potential(f, p...)))
        o = xc_derivatives(f, Val(1), map(i -> p[i], which_inputs(r))...)
        d = Dict(string(q) => entries(o[q]) for q in keys(o))
        d["e"] = d["e"] ./ sum(entries(p[1]))
        return d
    end
    short(x) = string(round(Float64(x); sigdigits = 2))

    # (set, point, inputs, output name, reference entries)
    function reference_entries(r)
        out = Tuple{String, Int, Any, String, Vector{Float64}}[]
        path = joinpath(MATH, "rows", "$(r.name).toml")
        isfile(path) || return out
        reference, points = TOML.parsefile(path), TOML.parsefile(joinpath(MATH, "rows", "points.toml"))
        for (set, w) in (("closed", (1, 1, 1, 1)), ("open", (2, 3, 2, 2)))
            haskey(reference, set) || continue
            x = [numbers(points[set][k]) for k in KEYS]
            n = length(x[1]) ÷ w[1]
            for j in 1:n, key in sort!(collect(keys(reference[set])))
                v = numbers(reference[set][key])
                m = length(v) ÷ n
                push!(out, (set, j, ntuple(i -> chunk(x[i], w[i], j), 4), key, v[((j - 1) * m + 1):(j * m)]))
            end
        end
        return out
    end

    # The energy per volume of one spin channel, and its derivatives in the inputs `keys_`, from the expressions of a math
    # file without components, in the precision in force: nothing of the emitter or of `src/frames.jl` takes part.
    function channel_derivatives(library, name, x::Dict{Symbol, BigFloat}, keys_)
        file = library.files[name]
        n(y) = cbrt(6 * big(pi)^2)^2 * cbrt(y[:n_s])^8
        function energy(y)
            ex = -big(3) / 4 * cbrt(6 / big(pi)) * cbrt(y[:n_s])^4
            file.frame === :general || return ex * ConvertMath.result_value(library, name, "enhancement", Dict(:s => sqrt(y[:sigma_s] / n(y)) / 2, :alpha => (y[:tau_s] - y[:sigma_s] / (8 * y[:n_s])) / (big(3) / 10 * cbrt(6 * big(pi)^2)^2 * cbrt(y[:n_s])^5)))
            haskey(ConvertMath.texts(file.doc, "result"), "spin_energy") && return ConvertMath.result_value(library, name, "spin_energy", y)
            return ex * ConvertMath.result_value(library, name, "spin_enhancement_x", y)
        end
        return map(keys_) do k
            h = abs(x[k]) * big(2.0)^(-precision(BigFloat) ÷ 4)
            up, down = copy(x), copy(x)
            up[k] += h
            down[k] -= h
            (energy(up) - energy(down)) / 2h
        end
    end

    # The first derivatives of exchange functionals at the first channel of an open point: reference, generated code in 256
    # bits, and the expressions of the math file. `parameters` replaces
    # those of the file, which its reference does not have then.
    function against_expressions(name, j; parameters...)
        r = only(filter(r -> string(r.name) == name, MATH_FUNCTIONALS))
        setprecision(BigFloat, 512) do
            library, _ = ConvertMath.read_library(MATH, joinpath(@__DIR__, "no hints"))
            for (key, v) in parameters
                k = string(key)
                t = library.files[name].doc["params"]
                t[k] = typeof(t[k])(t[k].kind, v, t[k].number, t[k].list, t[k].rows)
            end
            all_ = Dict(key => (p, want) for (set, i, p, key, want) in reference_entries(r) if set == "open" && i == j)
            p = map(v -> big.(v), all_["e"][1])
            x = Dict(:n_s => p[1][1], :sigma_s => p[2][1], :lapl_s => p[3][1], :tau_s => p[4][1])
            o = outputs(r, math_functional(Val(r.name), BigFloat; (k => parse(BigFloat, v) for (k, v) in parameters)...), p)
            for (key, k) in (("vrho", :n_s), ("vsigma", :sigma_s), ("vlapl", :lapl_s), ("vtau", :tau_s))
                haskey(o, key) && haskey(all_, key) || continue
                e = channel_derivatives(library, name, x, (k,))[1]
                iszero(e) && continue
                println(join((r.name, "open $j $key[1]", "expressions", Float64(e), "generated", short(abs(o[key][1] / e - 1)), isempty(parameters) ? "reference $(short(abs(all_[key][2][1] / e - 1)))" : ""), ' '))
            end
        end
        return nothing
    end

    function main(names)
        for name in ("br89_x", "br89_explicit_x", "mggac_x")
            name in names && against_expressions(name, 6)
        end
        "wpbeh_x" in names && against_expressions("wpbeh_x", 6; omega = "0.4")
        rows = [r for r in MATH_FUNCTIONALS if string(r.name) in names]
        values = Dict{Any, Any}()
        for r in rows, T in (Float64, BigFloat)
            f = math_functional(Val(r.name), T)
            for (set, j, p, key, _) in reference_entries(r)
                haskey(values, (r.name, T, set, j)) || (values[(r.name, T, set, j)] = outputs(r, f, map(v -> T.(v), p)))
            end
        end
        files, failures = ConvertMath.convert_all(MATH, joinpath(@__DIR__, "no hints"), unique([string(r.file) for r in rows]))
        foreach(println, failures)
        imports = match(r"^using PureTaylor: .*$"m, files["generated.jl"])
        isnothing(imports) || Base.include_string(PureXC, String(imports.match))
        for p in sort!(collect(keys(files)))
            p == "generated.jl" || Base.include_string(PureXC, files[p], p)
        end
        for r in rows
            f = Base.invokelatest(math_functional, Val(r.name), Float64)
            for (set, j, p, key, want) in reference_entries(r)
                exact, ours = values[(r.name, BigFloat, set, j)], values[(r.name, Float64, set, j)]
                haskey(exact, key) || continue
                plain = Base.invokelatest(outputs, r, f, p)
                for i in eachindex(want)
                    e = exact[key][i]
                    s = iszero(e) ? big(1.0) : abs(e)
                    errors = (abs(want[i] - e) / s, abs(ours[key][i] - e) / s, abs(plain[key][i] - e) / s)
                    errors[1] > 1.0e-7 || continue
                    println(join((r.name, set, j, "$key[$i]", "reference ", short(errors[1]), " ours ", short(errors[2]), " without hints ", short(errors[3]), " exact ", short(e)), ' '))
                end
            end
        end
        return nothing
    end

    @strict_policy (:typestable, :noboxing)

end

ExplainDifferences.main(ARGS)
