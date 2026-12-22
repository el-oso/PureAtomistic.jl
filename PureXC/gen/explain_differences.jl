# Evidence for the cause of a difference between a generated functional and its stored reference values.
#
#     julia --project=PureXC/test PureXC/gen/explain_differences.jl NAME...
#
# For each functional the outputs of orders 0 and 1 at the stored points, one line per entry where the reference
# differs from the 256-bit value of the formula by more than 1e-7 of the entry: the relative errors against that value
# of the reference, of the functional in Float64, and of the functional generated without the hints of `gen/hints/`,
# also in Float64. Where the last error has the size of the first, the rounding of the formula as it is printed explains the
# difference; where both others are small, the reference computes something else at that point.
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

function main(names)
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
