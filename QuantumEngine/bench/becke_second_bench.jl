# The Becke weight terms of `xc_hessian_fixed!` per grid point: `DFT._hessian_weights!` against the
# loop around the six-variable series of `test/scans/becke_second_series.jl` that it replaces, on the
# level-1 grid of a case, over batches spread across the grid, interleaved in one warm process.
# Prints one JSON line with the medians per point, the speed-up (series / present) and the largest
# difference of the two arms' Hessian term.
#
#     julia --project=QuantumEngine/bench -t 1 QuantumEngine/bench/becke_second_bench.jl <case> [rounds]

include(joinpath(@__DIR__, "common.jl"))

med(v) = (s = sort(v); n = length(s); isodd(n) ? s[(n + 1) ÷ 2] : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2)
using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCSecondWorkspace, _becke_refresh!, BeckeWorkspace,
    _becke_inverse_distances!
using StrictModeTest: test_signatures
include(joinpath(PROJECT_DIR, "test", "scans", "becke_second_series.jl"))

module BeckeSecondBench

    using StrictMode: @strict_policy
    using QuantumEngine.DFT: MolecularGrid, _XCSecondWorker, _XCSecondJob, _hessian_weights!, _becke_load_point!, _becke_point!
    using ..BeckeSecondSeries: Work, weight_second!

    sample(idx::Vector{Int}, i::Int) = idx[i]

    # `_hessian_weights!` with the series in place of `_becke_second!`.
    function series_weights!(s::Work{T}, Hb::Array{T, 3}, Wd::Matrix{T}, grid::MolecularGrid{T}, r::UnitRange{Int}, h::Int, e::Matrix{T}) where {T}
        n3 = 3 * s.bw.natoms
        for (p, ip) in enumerate(r)
            for x in 1:n3
                Wd[p, x] = zero(T)
            end
            wp = grid.weights[ip]
            iszero(wp) && continue
            _becke_load_point!(s.bw, grid.points, ip)
            _becke_point!(s.bw, 3, true)
            wH = weight_second!(s, h)
            c = wp / wH
            ce = c * e[1, p]
            for y in 1:n3
                (y - 1) ÷ 3 + 1 == h && continue
                Wd[p, y] = c * s.dw[y]
                for x in 1:n3
                    (x - 1) ÷ 3 + 1 == h && continue
                    Hb[x, y, 3] += ce * s.S2[x, y]
                end
            end
        end
        return nothing
    end

    function series_loop!(s::Work{T}, Hb::Array{T, 3}, Wd::Matrix{T}, grid::MolecularGrid{T}, idx::Vector{Int}, e::Matrix{T}) where {T}
        fill!(Hb, zero(T))
        for i in eachindex(idx)
            r = grid.batches[sample(idx, i)]
            series_weights!(s, Hb, Wd, grid, r, grid.atom_of_point[first(r)], e)
        end
        return nothing
    end

    function present_loop!(w::_XCSecondWorker{T}, job::_XCSecondJob{T}, idx::Vector{Int}, o::NamedTuple{(:e,), Tuple{Matrix{T}}}) where {T}
        fill!(w.Hb, zero(T))
        grid = job.grid
        for i in eachindex(idx)
            r = grid.batches[sample(idx, i)]
            _hessian_weights!(w, job, r, grid.atom_of_point[first(r)], o)
        end
        return nothing
    end

    @strict_policy (:typestable, :noboxing)

end

case = ARGS[1]
rounds = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 11
mol = case_molecule(case)
bs = build_basis(mol, "6-31g")
grid = build_grid(mol, bs, grid_level_spec(1))
ws = XCSecondWorkspace{Float64}(resolve_functional(Val(:pbe), Float64), grid, bs, mol)
job = ws.job
w = job.workers[1]
nat = length(mol.atoms)
_becke_refresh!(w.bw, mol)
_becke_inverse_distances!(w.bw)
s = BeckeSecondSeries.Work{Float64}(BeckeWorkspace{Float64}(nat))
_becke_refresh!(s.bw, mol)
mb = grid.max_batch
e = fill(0.37, 1, mb)
o = (; e)
Hb = zeros(3nat, 3nat, 3)
Wd = zeros(mb, 3nat)
nb = length(grid.batches)
idx = unique!(round.(Int, range(1, nb; length = min(nb, 40))))
npoints = sum(length(grid.batches[i]) for i in idx)
sigs = Any[
    (BeckeSecondBench.series_loop!, typeof.((s, Hb, Wd, grid, idx, e))),
    (BeckeSecondBench.present_loop!, typeof.((w, job, idx, o))),
]
all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing))) || error("bench: a bench loop is not type-stable")
BeckeSecondBench.present_loop!(w, job, idx, o)
BeckeSecondBench.series_loop!(s, Hb, Wd, grid, idx, e)
diff = maximum(abs, w.Hb[:, :, 3] .- Hb[:, :, 3])
scale = maximum(abs, Hb[:, :, 3])
tp = Float64[]
ts = Float64[]
for _ in 1:rounds
    b = @be BeckeSecondBench.series_loop!($s, $Hb, $Wd, $grid, $idx, $e) evals = 1 samples = 1 seconds = Inf
    push!(ts, b.samples[1].time / npoints * 1.0e9)
    b = @be BeckeSecondBench.present_loop!($w, $job, $idx, $o) evals = 1 samples = 1 seconds = Inf
    push!(tp, b.samples[1].time / npoints * 1.0e9)
end
println(json_line((; run_meta()..., case, natoms = nat, points = npoints, series_median_ns = med(ts), present_median_ns = med(tp), speedup = med(ts) / med(tp), series_samples_ns = ts, present_samples_ns = tp, max_abs_diff = diff, max_abs_term = scale)))
