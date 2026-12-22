# The checks of "ccsd: threads", run as a script with four default threads and no interactive one (`JULIA_NUM_THREADS=4,0`), since each of
# the three workers of a four-chunk workspace needs a thread of its own:
#
#   JULIA_NUM_THREADS=4,0 julia --project=<test environment> post_hf_threads_child.jl
#
# Prints `FAIL post-hf threads: <check>` for each check that fails and `DONE post-hf threads` at its end.
module PostHFThreadsChild

using StrictMode: @strict_policy
using QuantumEngine
using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, PackedJK, SCFOptions
using QuantumEngine.Integrals: RIContext
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, FrozenCore, MOIntegrals, DRPAWorkspace, drpa_energy!, drpa, bws2, ccsd, ccsd_t,
    CCSDWorkspace, ccsd_residual!, MP2BlocksWorkspace, _mp2_blocks!, MP2Evaluator
using QuantumEngine.Gradients: Evaluator

const SECTION = "post-hf threads"
const FAILS = String[]
function check(ok::Bool, what::String)
    ok || push!(FAILS, "FAIL " * SECTION * ": " * what)
    return nothing
end
drpa_bytes(ws, mo, ε, f) = @allocated drpa_energy!(ws, mo, ε, f)
residual_bytes(r1, r2, ws, mo, t1, t2, F) = @allocated ccsd_residual!(r1, r2, ws, mo, t1, t2, F)
blocks_bytes(ws, ovm, mo, ε) = @allocated _mp2_blocks!(ws, ovm, mo, ε)

# The policy checks the helpers above.
@strict_policy (:typestable, :noboxing)

check(Threads.nthreads(:default) == 4, "the child runs 4 default threads")
opts = SCFOptions(energy_tol = 1.0e-10, max_iterations = 200)
water = Molecule(
    [
        Atom("O", [0.0, 0.0, 0.1173] .* ANGSTROM_TO_BOHR),
        Atom("H", [0.0, 0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
        Atom("H", [0.0, -0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
    ]
)
o2 = Molecule([Atom("O", [0.0, 0.0, 0.0] .* ANGSTROM_TO_BOHR), Atom("O", [1.208, 0.0, 0.0] .* ANGSTROM_TO_BOHR)]; multiplicity = 3)
close_to(a, b) = abs(a - b) < 1.0e-12
# Two runs of the same computation: only the order of a few sums may differ.
same(a, b) = isapprox(a, b; rtol = 8 * eps())

for (mol, ref) in ((water, RestrictedReference()), (o2, UnrestrictedReference()))
    name = string(nameof(typeof(ref)))
    bs = build_basis(mol, "6-31g")
    r = run_scf(ref, mol, bs, HartreeFock(PackedJK()); options = opts)
    ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
    fc = frozen_core(mol)
    ns = ref isa RestrictedReference ? (r.n_alpha,) : (r.n_alpha, r.n_beta)
    mos = Tuple(ri_mo_integrals(ctx, r.mo_coefficients[s], ns[s], bs.nao - ns[s]; blocks = (:ov, :oo, :vv), frozen = fc) for s in eachindex(ns))
    mo, ε = length(mos) == 1 ? (mos[1], r.mo_energies[1]) : (mos, r.mo_energies)
    # The integrands are added in frequency order: equal for any number of workers.
    check(same(drpa(r, mo; frozen = fc), drpa(r, mo; frozen = fc, nworkers = 4)), "$name: drpa does not depend on the workers")
    ws = DRPAWorkspace{Float64}(mo; nworkers = 4)
    drpa_energy!(ws, mo, ε, fc)
    check(iszero(drpa_bytes(ws, mo, ε, fc)), "$name: a threaded drpa_energy! allocates nothing")
    close(ws)
    for variant in (:bws2, :pair)
        a, b, c = (bws2(r, mo; frozen = fc, variant, nworkers) for nworkers in (1, 4, 4))
        check(same(b.E_corr, c.E_corr) && close_to(a.E_corr, b.E_corr) && close_to(a.E_bw2, b.E_bw2), "$name: bws2 $variant with 4 workers")
    end
    full = Tuple(ri_mo_integrals(ctx, r.mo_coefficients[s], ns[s], bs.nao - ns[s]) for s in eachindex(ns))
    flat(m) = reshape(m.ov, size(m.ov, 1) * size(m.ov, 2), size(m.ov, 3))
    ovm = length(full) == 1 ? (flat(full[1]), flat(full[1])) : map(flat, full)
    f = length(full) == 1 ? full[1] : full
    w1, w4 = MP2BlocksWorkspace{Float64}(f, fc), MP2BlocksWorkspace{Float64}(f, fc; nworkers = 4)
    E1, E4 = _mp2_blocks!(w1, ovm, f, ε), _mp2_blocks!(w4, ovm, f, ε)
    check(close_to(E1, E4) && all(s -> maximum(abs, w1.vv[s] - w4.vv[s]; init = 0.0) < 1.0e-13, eachindex(full)), "$name: MP2 blocks with 4 workers")
    check(iszero(blocks_bytes(w4, ovm, f, ε)), "$name: threaded _mp2_blocks! allocates nothing")
    close(w4)
    # The gradient with four workers in the response and the derivative integrals: measured 0 and 7.7e-15.
    (Ea, Ga), (Eb, Gb) = (MP2Evaluator(Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = SCFOptions(energy_tol = 1.0e-10, commutator_tol = 1.0e-9), nworkers))(mol) for nworkers in (1, 4))
    check(abs(Ea - Eb) < 1.0e-12 && maximum(abs, Ga - Gb) < 1.0e-12, "$name: the MP2 gradient with 4 workers")

    ref isa RestrictedReference || continue

    cc = [ccsd(r, mo; frozen = fc, nworkers) for nworkers in (1, 4, 4)]
    check(same(cc[2].E_corr, cc[3].E_corr) && all(same.(cc[2].t2, cc[3].t2)), "ccsd: two runs with 4 workers agree")
    check(abs(cc[1].E_corr - cc[2].E_corr) < 1.0e-11, "ccsd: 1 and 4 workers")
    check(same(ccsd_t(cc[1], r, mo; frozen = fc), ccsd_t(cc[1], r, mo; frozen = fc, nworkers = 4)), "ccsd_t does not depend on the workers")
    wc = CCSDWorkspace{Float64}(mo; nworkers = 4)
    nv, no, _ = size(mo.ov)
    F = zeros(no + nv, no + nv)
    r1, r2 = zeros(nv, no), zeros(nv, no, nv, no)
    ccsd_residual!(r1, r2, wc, mo, cc[1].t1, cc[1].t2, F)
    check(iszero(residual_bytes(r1, r2, wc, mo, cc[1].t1, cc[1].t2, F)), "a threaded ccsd_residual! allocates nothing")
    close(wc)
end

foreach(println, FAILS)
println("DONE $SECTION")
flush(stdout)

end
