# The two-worker checks of "input: J/K path workers", run as a script with two default threads and
# no interactive one (`JULIA_NUM_THREADS=2,0`), since each worker needs a thread of its own:
#
#   JULIA_NUM_THREADS=2,0 julia --project=<test environment> input_jk_child.jl
#
# Prints `FAIL input J/K workers: <check>` for each check that fails and `DONE input J/K workers` at
# its end.
module InputJKChild

using StrictMode: @strict_policy
using QuantumEngine
using QuantumEngine.Input: InputFile
using QuantumEngine.SCF: scf_from_input
using QuantumEngine.Integrals: _packed_eri_bytes
using QuantumEngine.IO: Logger, Normal
using QuantumEngine.Units: ANGSTROM_TO_BOHR

const SECTION = "input J/K workers"
const FAILS = String[]
function check(ok::Bool, what::String)
    ok || push!(FAILS, "FAIL " * SECTION * ": " * what)
    return nothing
end

"The text an input run of `inp` at two workers and `lim` bytes logs at `Normal`."
function logged(inp::InputFile, lim::Int)
    mol = molecule(inp)
    bs = build_basis(mol, inp.basis)
    io = IOBuffer()
    scf_from_input(_ -> nothing, inp, mol, bs, Logger(io, devnull; verbosity = Normal); memory_limit_bytes = lim, nworkers = 2)
    return String(take!(io))
end

# The policy checks the two helpers above.
@strict_policy (:typestable, :noboxing)

check(Threads.nthreads(:default) == 2, "the child runs 2 default threads")
mol = Molecule(
    [
        Atom("O", [0.0, 0.0, 0.1173] .* ANGSTROM_TO_BOHR),
        Atom("H", [0.0, 0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
        Atom("H", [0.0, -0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
    ]
)
inp = InputFile(; atoms = mol.atoms, charge = mol.charge, multiplicity = mol.multiplicity, basis = "6-31g", scf_convergence = 1.0e-10)
nao = build_basis(mol, "6-31g").nao
# At two workers the workspace's buffers count with the packed store. When both fit exactly the path
# is `PackedJK`; one byte short of them selects the integral-direct path, whose two-worker workspace
# does not fit either, so the run throws. A worker count that did not reach the options would select
# `PackedJK` and run.
fit = Int(_packed_eri_bytes(Float64, nao)) + 10 * nao^2 * sizeof(Float64)
log = logged(inp, fit)
check(occursin("scf: J/K path PackedJK\n", log) && !occursin("DirectJK", log), "PackedJK when the store and the buffers fit")
short = try
    logged(inp, fit - 1)
    ""
catch e
    sprint(showerror, e)
end
check(occursin("integrals: JKWorkspace needs", short), "one byte short of the buffers throws")

foreach(println, FAILS)
println("DONE $SECTION")
flush(stdout)

end
