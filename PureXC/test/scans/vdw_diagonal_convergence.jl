# Convergence of the vdW-DF1 order-0 nonlocal energy under grid refinement, with the cell-average
# diagonal (a) and with the diagonal omitted (b), on the molecular-like grids of `bench/nlc_grid.jl`.
#
#     julia --project=PureXC/test PureXC/test/scans/vdw_diagonal_convergence.jl run NRAD NANG
#         appends one row to `data/vdw_diagonal_convergence.txt`:
#         nrad nang points typical_spacing E_a E_b E_diag
#     julia --project=PureXC/test PureXC/test/scans/vdw_diagonal_convergence.jl fit
#         fits E(h) = E_inf + c h^p to each column and prints the table.
#
# Both energies come from one pair sum: E_a is `nlc_evaluate!` at order 0, E_diag is the contribution of
# the j == i terms (the same weights and scale), and E_b = E_a - E_diag. The typical spacing is the cube
# root of the median quadrature weight.
module VdWDiagonalConvergence

using PureXC, Printf, Statistics
using StrictMode: @strict_policy
include(joinpath(@__DIR__, "..", "..", "bench", "nlc_grid.jl"))

const DATA = joinpath(@__DIR__, "data", "vdw_diagonal_convergence.txt")

# (E_a, E_diag) of the vdW-DF1 term on `grid`.
function energies(grid)
    term = PureXC.vdw_df1()
    N = length(grid)
    ws = nlc_workspace(term, N)
    out = (; e = zeros(N), vrho = zeros(N), vsigma = zeros(N))
    Ea = nlc_evaluate!(out, ws, term, Val(0), grid.r, grid.w, grid.n, grid.sigma)
    return Ea, diagonal_energy(term, ws)
end

# Σ_s w_s n_s (scale/2) q_s Φ_ss over the kept points of a prepared workspace.
function diagonal_energy(term, ws)
    _, _, _, qs, ps = PureXC._nlc_views(ws)
    scale = PureXC._nlc_scale(term)
    E = 0.0
    for s in eachindex(qs)
        w = qs[s] / ws.n[s]
        p = ntuple(m -> ps[m][s], Val(length(ps)))
        E += w * ws.n[s] * (scale / 2) * qs[s] * PureXC._nlc_self(term, Val(0), w, p).phi
    end
    return E
end

function run_one(nrad, nang)
    grid = NLCGrid.molecular_grid(; nrad, nang)
    Ea, Ed = energies(grid)
    h = cbrt(median(grid.w))
    open(DATA, "a") do io
        @printf(io, "%d %d %d %.10e %.17g %.17g %.17g\n", nrad, nang, length(grid), h, Ea, Ea - Ed, Ed)
    end
    return nothing
end

# Least squares of E = E∞ + c h^p over the rows, at the p minimising the residual
# (a scan over p, with E∞ and c linear). Returns (E∞, c, p, rms residual).
function fit(x, E)
    best = (Inf, 0.0, 0.0, 0.0)
    for p in range(0.2, 8.0; length = 7801)
        X = [ones(length(x)) x .^ p]
        β = X \ E
        r = sqrt(sum(abs2, X * β - E) / length(E))
        r < best[1] && (best = (r, β[1], β[2], p))
    end
    return (E∞ = best[2], c = best[3], p = best[4], rms = best[1])
end

function report(io::IO)
    rows = [parse.(Float64, split(l)) for l in eachline(DATA) if !isempty(l) && !startswith(l, '#')]
    sort!(rows; by = r -> r[3])
    x = [r[4] for r in rows]
    @printf(io, "%8s %10s %18s %18s %14s\n", "points", "h", "E_a (diag)", "E_b (omitted)", "E_diag")
    for r in rows
        @printf(io, "%8d %10.5f %18.12f %18.12f %14.9f\n", r[3], r[4], r[5], r[6], r[7])
    end
    for (name, col) in (("a (cell-average diagonal)", 5), ("b (diagonal omitted)", 6))
        E = [r[col] for r in rows]
        println(io, "\n", name)
        for m in (length(rows), length(rows) - 1)
            f = fit(x[(end - m + 1):end], E[(end - m + 1):end])
            @printf(io, "  last %d points: E_inf = %.10f, c = %.4g, p = %.3f, rms residual = %.3g\n", m, f.E∞, f.c, f.p, f.rms)
        end
        for (i, r) in enumerate(rows)
            f = fit(x, E)
            @printf(io, "  N = %6d: E - E_inf(fit to all points) = %+.3e\n", r[3], E[i] - f.E∞)
        end
    end
    return nothing
end

@strict_policy (:typestable, :noboxing)

end

if abspath(PROGRAM_FILE) == (@__FILE__)
    cmd = ARGS[1]
    cmd == "run" && VdWDiagonalConvergence.run_one(parse(Int, ARGS[2]), parse(Int, ARGS[3]))
    cmd == "fit" && VdWDiagonalConvergence.report(stdout)
end
