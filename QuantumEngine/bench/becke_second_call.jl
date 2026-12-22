# `xc_hessian_fixed!` (PBE, 6-31G, grid level 1, one thread) on the cases given: the time of the first
# call in this process (it compiles the whole call, so run one process per measurement), then the
# median of `calls` warm calls. One JSON line per case.
#
#     julia --project=QuantumEngine/bench -t 1 QuantumEngine/bench/becke_second_call.jl <calls> <case>...

include(joinpath(@__DIR__, "common.jl"))

med(v) = (s = sort(v); n = length(s); isodd(n) ? s[(n + 1) ÷ 2] : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2)
using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCSecondWorkspace, xc_hessian_fixed!
using QuantumEngine.SCF: SCFOptions, HartreeFock, PackedJK, RestrictedReference, run_scf, total_density

calls = parse(Int, ARGS[1])
println(json_line(run_meta()))
for case in ARGS[2:end]
    mol = case_molecule(case)
    bs = build_basis(mol, "6-31g")
    grid = build_grid(mol, bs, grid_level_spec(1))
    P = total_density(run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()); options = SCFOptions(energy_tol = 1.0e-10)))
    ws = XCSecondWorkspace{Float64}(resolve_functional(Val(:pbe), Float64), grid, bs, mol)
    H = zeros(3 * length(mol.atoms), 3 * length(mol.atoms))
    first_s = @elapsed xc_hessian_fixed!(H, ws, P)
    warm = Float64[]
    for _ in 1:calls
        fill!(H, 0.0)
        push!(warm, @elapsed xc_hessian_fixed!(H, ws, P))
    end
    println(json_line((; case, points = length(grid.weights), first_call_s = first_s, warm_median_s = med(warm), warm_samples_s = warm, max_abs_H = maximum(abs, H))))
    close(ws)
end
