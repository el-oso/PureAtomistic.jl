# The summary of a `vxc_ab.sh` sample file: one line per cell with the medians of the per-call times
# of base (A) and head (B), pooled over every run of the arm, the speed-up base/head, the A/A ratio
# of the medians of the two A runs of each round (the median over the rounds and the smallest and
# largest round), and whether every run of the cell returned the same energy and potential sum,
# printed to full precision, so the same text means bitwise-identical values. It exits with status
# 1 when a cell's runs differ.
#
#     julia --project=<HEAD>/QuantumEngine/test vxc_ab_summary.jl <sample file>
#
# A line of the sample file is `<round> <cell> <A1|B1|A2|B2> SAMPLES <ns,…> CHECK <check>`.
module VXCABSummary

    using StrictMode: @strict_policy

    function median_of(v::Vector{Float64})
        isempty(v) && throw(ArgumentError("vxc_ab: median of no samples"))
        s = sort(v)
        n = length(s)
        return isodd(n) ? s[cld(n, 2)] : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2
    end

    fmt(x::Float64) = string(round(x; digits = 3))

    struct Runs
        A::Vector{Float64}
        B::Vector{Float64}
        aa::Vector{Float64}
        checks::Set{String}
    end
    Runs() = Runs(Float64[], Float64[], Float64[], Set{String}())

    # The pieces are joined from a vector, and padded by hand: `string`, interpolation, `match`,
    # `lpad` and `rpad` index a tuple at run time, which boxes.
    cat_strings(parts::Vector{String}) = join(parts)

    function padto(s::String, n::Int, left::Bool)
        p = repeat(" ", max(n - length(s), 0))
        return left ? join([p, s]) : join([s, p])
    end

    """
        summarize(text) -> (summary, identical)

    The summary lines of the sample file contents `text`, cells in order of first appearance, and
    whether every cell's runs returned the same check. Throws an `ArgumentError` for a line of another
    form or a round without both A runs.
    """
    function summarize(text::String)
        cells = String[]
        runs = Dict{String, Runs}()
        firsts = Dict{Tuple{String, String}, Float64}()
        # Indexed loops: the iteration states of `eachline` and `split` are unions that box.
        lines_in = split(text, '\n')
        for k in eachindex(lines_in)
            line = String(lines_in[k])
            isempty(strip(line)) && continue
            f = split(line, ' ')
            (length(f) >= 7 && f[4] == "SAMPLES" && f[6] == "CHECK" && f[3] in ("A1", "B1", "A2", "B2")) ||
                throw(ArgumentError(cat_strings(["vxc_ab: not a sample line: ", line])))
            rnd = String(f[1])
            cell = String(f[2])
            arm = String(f[3])
            fields = split(f[5], ',')
            t = Float64[parse(Float64, fields[j]) for j in eachindex(fields)]
            haskey(runs, cell) || (push!(cells, cell); runs[cell] = Runs())
            r = runs[cell]
            push!(r.checks, join(f[7:end], ' '))
            append!(arm == "A1" || arm == "A2" ? r.A : r.B, t)
            if arm == "A1"
                firsts[(cell, rnd)] = median_of(t)
            elseif arm == "A2"
                haskey(firsts, (cell, rnd)) || throw(ArgumentError(cat_strings(["vxc_ab: round ", rnd, " of ", cell, " has A2 without A1"])))
                push!(r.aa, firsts[(cell, rnd)] / median_of(t))
            end
        end
        out = String["cell         base ms  head ms  speed-up base/head  A/A median  A/A band of rounds  checks identical"]
        identical = true
        for i in eachindex(cells)
            c = cells[i]
            r = runs[c]
            isempty(r.aa) && throw(ArgumentError(cat_strings(["vxc_ab: ", c, " has no A/A pair"])))
            a = median_of(r.A)
            b = median_of(r.B)
            same = length(r.checks) == 1
            identical &= same
            band = cat_strings([fmt(minimum(r.aa)), " to ", fmt(maximum(r.aa))])
            push!(
                out,
                cat_strings(
                    [
                        padto(c, 12, false), " ", padto(fmt(a / 1.0e6), 7, true), "  ", padto(fmt(b / 1.0e6), 7, true), "  ", padto(fmt(a / b), 18, true), "  ",
                        padto(fmt(median_of(r.aa)), 10, true), "  ", padto(band, 18, true), "  ", same ? "true" : "false",
                    ]
                ),
            )
        end
        return join(out, "\n"), identical
    end

    # Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
    @strict_policy (:typestable, :noboxing)
    @strict_policy :noalloc only = r"!$"

end

if abspath(PROGRAM_FILE) == (@__FILE__)
    summary, identical = VXCABSummary.summarize(read(ARGS[1], String))
    println(summary)
    identical || (println(stderr, "vxc_ab: base and head returned different energies or potential sums"); exit(1))
end
