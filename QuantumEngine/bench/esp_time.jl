# The time of the charges fitted to the electrostatic potential beside that of the SCF they stand on: `esp_charges` at the points of
# CHELPG and of Merz and Kollman on water and benzene, RHF/6-31G, at the thread count Julia was started with. The oracle has no such
# charges, so the times stand alone. Prints one JSON line per cell with the raw samples.
#
#     julia --project=QuantumEngine/bench -t N,0 --gcthreads=1,0 QuantumEngine/bench/esp_time.jl

include(joinpath(@__DIR__, "common.jl"))
using QuantumEngine.SCF: CHELPG, MerzKollman, esp_charges, run_scf, RestrictedReference, HartreeFock, PackedJK, SCFOptions

iszero(Base.JLOptions().check_bounds) || error("bench: run with --check-bounds=auto")
for case in ("water", "benzene")
    mol, nworkers = case_molecule(case), Threads.nthreads()
    bs = build_basis(mol, "6-31g")
    options = SCFOptions(energy_tol = 1.0e-9)
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()); options)
    for (kernel, call) in (
            ("scf_rhf", () -> run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()); options)),
            ("chelpg", () -> esp_charges(CHELPG(), r, bs, mol; nworkers)), ("merz_kollman", () -> esp_charges(MerzKollman(), r, bs, mol; nworkers)),
        )
        _, median_ns = time_calls(call, 15)
        println(json_line((; kernel, case, threads = nworkers, median_ns, samples_ns = copy(LAST_SAMPLES))))
    end
end
