# The checks of "mp2: determinism", run as a script with four default threads and no interactive
# one (`JULIA_NUM_THREADS=4,0`), since each of the three workers of a four-chunk workspace needs a
# thread of its own:
#
#   JULIA_NUM_THREADS=4,0 julia --project=<test environment> correlation_threads_child.jl
#
# Prints `FAIL mp2 threads: <check>` for each check that fails and `DONE mp2 threads` at its end.
module CorrelationThreadsChild

using StrictMode: @strict_policy
using QuantumEngine
using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, PackedJK, SCFOptions
using QuantumEngine.Integrals: RIContext
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, MP2Workspace, mp2_energy!, mp2

const SECTION = "mp2 threads"
const FAILS = String[]
function check(ok::Bool, what::String)
    ok || push!(FAILS, "FAIL " * SECTION * ": " * what)
    return nothing
end
allocated(ws, mo, ε, f) = @allocated mp2_energy!(ws, mo, ε, f)

# The policy checks the two helpers above.
@strict_policy (:typestable, :noboxing)

check(Threads.nthreads(:default) == 4, "the child runs 4 default threads")
opts = SCFOptions(energy_tol = 1.0e-10, max_iterations = 200)

# Water (restricted) and the O2 triplet (unrestricted), 6-31G with def2-universal-jkfit.
water = Molecule(
    [
        Atom("O", [0.0, 0.0, 0.1173] .* ANGSTROM_TO_BOHR),
        Atom("H", [0.0, 0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
        Atom("H", [0.0, -0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
    ]
)
o2 = Molecule([Atom("O", [0.0, 0.0, 0.0] .* ANGSTROM_TO_BOHR), Atom("O", [1.208, 0.0, 0.0] .* ANGSTROM_TO_BOHR)]; multiplicity = 3)

for (mol, ref) in ((water, RestrictedReference()), (o2, UnrestrictedReference()))
    bs = build_basis(mol, "6-31g")
    r = run_scf(ref, mol, bs, HartreeFock(PackedJK()); options = opts)
    ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
    fc = frozen_core(mol)
    ns = ref isa RestrictedReference ? (r.n_alpha,) : (r.n_alpha, r.n_beta)
    mos = Tuple(ri_mo_integrals(ctx, r.mo_coefficients[s], ns[s], bs.nao - ns[s]; frozen = fc) for s in eachindex(ns))
    mo = length(mos) == 1 ? mos[1] : mos
    ε = length(mos) == 1 ? r.mo_energies[1] : r.mo_energies
    e1 = mp2(r, mo; frozen = fc)
    ws = MP2Workspace{Float64}(mo; nworkers = 4)
    a = mp2_energy!(ws, mo, ε, fc)
    b = mp2_energy!(ws, mo, ε, fc)
    check(a == b, "$(nameof(typeof(ref))): two calls at 4 workers are ==")
    # The 1- and 4-worker sums differ in summation order only.
    check(abs(a.E_corr - e1.E_corr) < 1.0e-13, "$(nameof(typeof(ref))): 4 workers within 1e-13 of 1, got $(a.E_corr - e1.E_corr)")
    check(iszero(allocated(ws, mo, ε, fc)), "$(nameof(typeof(ref))): a threaded call allocates nothing")
    close(ws)
    check(mp2(r, mo; frozen = fc, nworkers = 4) == a, "$(nameof(typeof(ref))): mp2 with 4 workers equals the workspace's call")
end

foreach(println, FAILS)
println("DONE $SECTION")
flush(stdout)

end
