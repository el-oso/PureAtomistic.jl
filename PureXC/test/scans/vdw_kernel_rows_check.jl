# Checks the raw reference rows of `vdw_kernel_reference.jl rows` and writes the committed rows
# `data/vdw_kernel_rows.txt`. Each raw line is `index d d' GL1 GL2 TS` (192-bit values). A row is accepted when
# the three values agree to 1e-30 absolutely and relatively; the rows that miss are listed, and `--rerun`
# recomputes them by tanh-sinh at half the step until they agree. The committed line is
# `index d d' phi` with phi the second Gauss-Legendre value to 40 significant digits.
#
#     julia --project=PureXC/test PureXC/test/scans/vdw_kernel_rows_check.jl [--rerun]

include(joinpath(@__DIR__, "vdw_kernel_reference.jl"))

module VdWRowsCheck

    using ..VdWKernelReference
    using Printf: @sprintf
    using StrictMode: @strict_policy

    const RAW = joinpath(@__DIR__, "data", "vdw_kernel_rows_raw.txt")
    const OUT = joinpath(@__DIR__, "data", "vdw_kernel_rows.txt")
    const TOL = big"1e-30"

    struct Row
        index::Int
        d::Float64
        dp::Float64
        gl1::BigFloat
        gl2::BigFloat
        ts::BigFloat
    end

    function parse_row(line::AbstractString)
        f = split(line)
        return setprecision(BigFloat, 192) do
            Row(parse(Int, f[1]), parse(Float64, f[2]), parse(Float64, f[3]), parse(BigFloat, f[4]), parse(BigFloat, f[5]), parse(BigFloat, f[6]))
        end
    end

    # The largest disagreement of the three values, absolute and relative to |gl2|.
    function spread(r::Row)
        vals = (r.gl1, r.gl2, r.ts)
        a = maximum(abs(x - y) for x in vals, y in vals)
        return a, a / abs(r.gl2)
    end

    accepted(r::Row) = (s = spread(r); s[1] <= TOL && s[2] <= TOL)

    # 40 significant digits of the second Gauss-Legendre value.
    digits40(r::Row) = @sprintf("%.39e", r.gl2)

    @strict_policy (:typestable, :noboxing)

end

using .VdWRowsCheck: Row, parse_row, spread, accepted, digits40, RAW, OUT
using .VdWKernelReference: kernel_phi, Config, reference_points

function main(rerun::Bool)
    rows = Dict{Int, Row}()
    for line in eachline(RAW)
        isempty(strip(line)) && continue
        r = parse_row(line)
        rows[r.index] = r
    end
    pts = reference_points()
    println(length(rows), " of ", length(pts), " rows read")
    missing_idx = [p for p in eachindex(pts) if !haskey(rows, p)]
    isempty(missing_idx) || (println("missing rows: ", missing_idx); exit(1))
    worst = (0.0, 0.0)
    misses = Int[]
    for p in sort!(collect(keys(rows)))
        a, rel = spread(rows[p])
        worst = (max(worst[1], Float64(a)), max(worst[2], Float64(rel)))
        accepted(rows[p]) || push!(misses, p)
    end
    println("largest spread of the three values: absolute ", worst[1], ", relative ", worst[2])
    println("rows missing 1e-30: ", misses)
    if rerun && !isempty(misses)
        cg2 = Config(:gl, 32, 0.0, 2.0, 36, 1.3, 1.0e10)
        for p in misses
            h = 0.05
            r = rows[p]
            while !accepted(r) && h > 1.0e-3
                h /= 2
                ct = Config(:ts, 0, h, 3.0, 36, 1.5, 1.0e9)
                setprecision(BigFloat, 192) do
                    ts = kernel_phi(BigFloat(r.d), BigFloat(r.dp), ct)
                    r = Row(r.index, r.d, r.dp, r.gl1, r.gl2, ts)
                end
                println("row ", p, " tanh-sinh h = ", h, ": spread ", Float64(spread(r)[1]))
            end
            rows[p] = r
        end
        misses = [p for p in sort!(collect(keys(rows))) if !accepted(rows[p])]
        println("rows still missing after the rerun: ", misses)
    end
    isempty(misses) || exit(1)
    open(OUT, "w") do io
        println(io, "# index d d' phi(d, d'): vdW-DF1 kernel, 40 significant digits; Gauss-Legendre and tanh-sinh agree to 1e-30.")
        for p in sort!(collect(keys(rows)))
            println(io, p, ' ', rows[p].d, ' ', rows[p].dp, ' ', digits40(rows[p]))
        end
    end
    println("wrote ", OUT)
end

abspath(PROGRAM_FILE) == (@__FILE__) && main("--rerun" in ARGS)
