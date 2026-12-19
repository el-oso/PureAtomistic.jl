# Point counts and the time of the exchange-correlation energy and potential on the atomic grids of
# Mura-Knowles level 1 and (99, 590), nwchem_default, sg2_like and sg3_like, for water in 6-31G with
# the converged Hartree-Fock density and PBE. One process; the rounds interleave the grids, and each
# round takes the median of its Chairmarks samples; the report is the median over the rounds, with the
# raw per-round medians kept in the output file.
#
# Usage: julia --project=QuantumEngine/bench -t N bench/grid_xc_time.jl OUT.json [ROUNDS]
# Run through `xcjob submit --timing`; N workers evaluate the XC batches.

include(joinpath(@__DIR__, "common.jl"))
using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFOptions, total_density
using QuantumEngine.DFT: build_grid, AtomicGridSpec, grid_level_spec, nwchem_default, sg2_like_specs, sg3_like_specs,
    resolve_functional, XCWorkspace, xc_energy_potential!
using Printf

med(v) = (s = sort(v); s[cld(length(s), 2)])

function main(out, rounds)
    mol = case_molecule("water")
    bs = QuantumEngine.Basis.build_basis(mol, "6-31g")
    P = total_density(run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10)))
    nworkers = Threads.nthreads()
    grids = (
        "mk_level1" => grid_level_spec(1), "mk_99_590" => AtomicGridSpec(99, 590), "nwchem_default" => AtomicGridSpec(75, 434; pruning = nwchem_default()),
        "sg2_like" => sg2_like_specs(), "sg3_like" => sg3_like_specs(),
    )
    method = resolve_functional(Val(:pbe), Float64)
    built = [(name, build_grid(mol, bs, spec; nworkers)) for (name, spec) in grids]
    times = Dict(name => Float64[] for (name, _) in built)
    for round in 1:rounds
        for (name, g) in built
            ws = XCWorkspace{Float64}(method, g, bs; nworkers)
            try
                V = zeros(bs.nao, bs.nao)
                xc_energy_potential!(V, ws, P)
                b = @be xc_energy_potential!(V, ws, P) evals = 1 samples = 50 seconds = Inf
                push!(times[name], med([s.time for s in b.samples]))
            finally
                close(ws)
            end
        end
    end
    open(out, "w") do io
        for (name, g) in built
            t = med(times[name])
            @printf("%-16s %8d points  XC %9.3f ms (median of %d rounds)\n", name, size(g.points, 2), 1.0e3 * t, rounds)
            println(io, "{\"grid\":\"", name, "\",\"points\":", size(g.points, 2), ",\"threads\":", nworkers, ",\"median_s\":", t, ",\"rounds_s\":", times[name], "}")
        end
    end
    return nothing
end

main(ARGS[1], length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 7)
