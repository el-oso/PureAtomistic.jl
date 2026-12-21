# `eri_hessian_contract!` timed against the two-electron Hessian of the route-B probe
# (`test/scans/ad_scf_probe_b.jl`, `eri_hessian`) at the probe's energy (`exx = 1`, the total
# density of the converged RHF), on water RHF/STO-3G at its minimum, water RHF/6-31G and benzene
# RHF/6-31G, with `eri_gradient_contract!` at the same density for scale; the serial contraction and,
# at the thread count Julia was started with, the threaded one. For each case it also records the
# unique shell quartets kept by the screens, by their number of distinct atoms; the largest difference
# from the probe's Hessian; the contribution the screens drop, against the contraction with every
# screen off; and the bytes of the workspace. Writes
# `bench/results/second_contract_t<threads>_<date>.json`.
#
#     julia --project=QuantumEngine/bench -t N,0 --gcthreads=1,0 QuantumEngine/bench/second_contract_bench.jl

include(joinpath(@__DIR__, "common.jl"))
using QuantumEngine.Integrals: MDEngine, IntegralThresholds, ERIHessianWorkspace, eri_hessian_contract!, ERIGradientWorkspace,
    eri_gradient_contract!, pair_index, _distinct, _JKScreen, _pmax, _density_max!, _buffer_bytes, _ERIHessScratch, _HESS_SCREEN
using QuantumEngine.SCF: SCFOptions, HartreeFock, PackedJK, RestrictedReference, run_scf
using LinearAlgebra: norm
include(joinpath(PROJECT_DIR, "test", "scans", "ad_scf_probe_b.jl"))

const REPS = 7

"""The unique shell quartets the screens of `eng` keep at the density `P`, by number of distinct atoms."""
function kept_quartets(eng, P)
    shells = eng.basis.shells
    Q = eng.pairs.Q
    th = eng.thresholds
    cut_s, cut_d = min(th.schwarz, _HESS_SCREEN), min(th.density, _HESS_SCREEN)
    pm = _density_max!(zeros(length(shells), length(shells)), shells, (P,))
    counts = zeros(Int, 4)
    for a in eachindex(shells), b in 1:a, c in 1:a, d in 1:(c == a ? b : c)
        q = Q[a, b] * Q[c, d]
        (q < cut_s || q * _pmax(_JKScreen(), pm, a, b, c, d) < cut_d) && continue
        counts[_distinct((shells[a].atom, shells[b].atom, shells[c].atom, shells[d].atom))[2]] += 1
    end
    return counts
end

function case_row(case, basis)
    mol = case_molecule(case)
    natom = length(mol.atoms)
    bs = build_basis(mol, basis)
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()); options = SCFOptions(; energy_tol = 1.0e-10))
    C = r.mo_coefficients[1]
    nocc = r.n_alpha
    P = 2 * C[:, 1:nocc] * C[:, 1:nocc]'
    eng = MDEngine(bs)
    ws = ERIHessianWorkspace(eng)
    H = zeros(3natom, 3natom)
    serial = time_calls(() -> fill!(H, 0.0), H -> eri_hessian_contract!(H, ws, eng, (P,); exx = 1), REPS)
    serial_samples = copy(LAST_SAMPLES)
    threaded = nothing
    threaded_samples = Int[]
    nt = Threads.nthreads(:default)
    if nt > 1
        wst = ERIHessianWorkspace(eng; nworkers = nt)
        Ht = zeros(3natom, 3natom)
        threaded = time_calls(() -> fill!(Ht, 0.0), Ht -> eri_hessian_contract!(Ht, wst, eng, (P,); exx = 1), REPS)
        threaded_samples = copy(LAST_SAMPLES)
        close(wst)
    end
    Hpr = Ref(zeros(0, 0))
    probe = time_calls(() -> (Hpr[] = ADSCFProbeB.eri_hessian(bs, P, natom)), 3)
    probe_samples = copy(LAST_SAMPLES)
    Hp = Hpr[]
    engd = MDEngine(bs; deriv_order = 1)
    gws = ERIGradientWorkspace(engd)
    G = zeros(natom, 3)
    gradient = time_calls(() -> fill!(G, 0.0), G -> eri_gradient_contract!(G, gws, engd, (P,); exx = 1), REPS)
    fill!(H, 0.0)
    eri_hessian_contract!(H, ws, eng, (P,); exx = 1)
    ref = MDEngine(bs; thresholds = IntegralThresholds{Float64}(schwarz = 0.0, density = 0.0))
    H0 = eri_hessian_contract!(zeros(3natom, 3natom), ERIHessianWorkspace(ref), ref, (P,); exx = 1)
    dropped = maximum(abs.(H .- H0))
    row = (
        case, basis, threads = nt, nao = bs.nao, nshells = length(bs.shells),
        kept_quartets_by_atoms = kept_quartets(eng, P), screened = ws.nschwarz + ws.ndensity,
        serial_median_ns = serial[2], serial_samples_ns = serial_samples,
        threaded_median_ns = isnothing(threaded) ? nothing : threaded[2], threaded_samples_ns = threaded_samples,
        probe_median_ns = probe[2], probe_samples_ns = probe_samples, speedup_vs_probe = probe[2] / serial[2],
        gradient_median_ns = gradient[2], hessian_over_gradient = serial[2] / gradient[2],
        max_diff_vs_probe = maximum(abs.(H .- Hp)), max_abs_H = maximum(abs, H),
        screen_dropped = dropped, screen_dropped_over_eps_normH = dropped / (eps(Float64) * norm(H0)),
        workspace_bytes = Base.summarysize(ws), scratch_bytes = _buffer_bytes(_ERIHessScratch{Float64}(bs, eng.thresholds)),
    )
    println(json_line(row))
    flush(stdout)
    return row
end

function main()
    rows = [case_row("water_min", "sto-3g"), case_row("water", "6-31g"), case_row("benzene", "6-31g")]
    path = write_results(
        "second_contract_t$(Threads.nthreads(:default))", (
            meta = run_meta(), reps = REPS, statistic = "median per-call time; the probe 3 samples, or one when a call exceeds 2 s",
            rows,
        )
    )
    return println(stderr, "wrote ", path)
end

main()
