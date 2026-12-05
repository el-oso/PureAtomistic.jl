# The checks of "ri: no pool after a workspace refusal", run as a script with two default threads and
# no interactive one (`JULIA_NUM_THREADS=2,0`), because the refusal under test depends on the thread
# count:
#
#   JULIA_NUM_THREADS=2,0 julia --project=<test environment> scf_ri_threads_child.jl
#
# Each section prints `FAIL <section>: <check>` for each check that fails and `DONE <section>` when
# it has run to its end; the item reads these lines.
using QuantumEngine
using QuantumEngine.SCF: HartreeFock, RIJ, RIK, RestrictedReference, fock_builder
using QuantumEngine.Integrals: overlap, core_hamiltonian, _HELD_THREADS

const FAILS = String[]
check(section, ok::Bool, what) = (ok || push!(FAILS, "FAIL $section: $what"); nothing)
function message(f)
    try
        f()
    catch e
        return sprint(showerror, e)
    end
    return ""
end
finish(section) = (foreach(println, FAILS); empty!(FAILS); println("DONE $section"); flush(stdout))

benzene() = Molecule(only(read_xyz(IOBuffer(read(joinpath(pkgdir(QuantumEngine), "test", "oracle", "inputs", "examples", "benzene.xyz"), String)))).atoms)

# Benzene/6-31G with def2-universal-jkfit: at a limit between the RI-K exchange scratch and the packed
# three-center tensor the context is direct, and with two workers it would keep the one thread
# besides the calling one that the workspace's worker needs. The builder refuses with the
# workspace's thread message before the context opens its pool, so no thread stays held.
let section = "ri threads: direct context and workspace threads"
    check(section, Threads.nthreads(:default) == 2, "the child runs 2 default threads")
    mol = benzene()
    bs, aux = build_basis(mol, "6-31g"), build_basis(mol, "def2-universal-jkfit")
    S, H = overlap(bs), core_hamiltonian(bs, mol)
    n, naux, m = bs.nao, aux.nao, nalpha(mol)
    scratch = (n * naux * m + n * naux + n * m + n^2) * 8
    packed = (n * (n + 1) ÷ 2) * naux * 8
    check(section, scratch < packed, "the scratch is below the packed tensor")
    lim = scratch + (packed - scratch) ÷ 2
    msg = "integrals: 2 receiver chunks need 1 worker threads besides the calling one, and 0 are free: Julia runs 2 default threads, the calling task holds 1 and other ChunkWorkers hold 1."
    for path in (RIJ(aux), RIK(aux))
        held = _HELD_THREADS[]
        got = message(() -> fock_builder(HartreeFock(path), RestrictedReference(), bs, mol, S, H; nworkers = 2, memory_limit_bytes = lim))
        check(section, occursin(msg, got), "$(nameof(typeof(path))) refuses with the workspace's thread message, got: $got")
        check(section, _HELD_THREADS[] == held, "$(nameof(typeof(path))) leaves no thread held")
    end
    finish(section)
end

# With an in-core context, which keeps no thread after its constructor, the same builders open the
# workspace's pool, which `close` releases.
let section = "ri threads: in-core context"
    mol = Molecule(
        [
            Atom("O", [0.0, 0.0, 0.1173] .* QuantumEngine.Units.ANGSTROM_TO_BOHR),
            Atom("H", [0.0, 0.7572, -0.4692] .* QuantumEngine.Units.ANGSTROM_TO_BOHR),
            Atom("H", [0.0, -0.7572, -0.4692] .* QuantumEngine.Units.ANGSTROM_TO_BOHR),
        ]
    )
    bs, aux = build_basis(mol, "6-31g"), build_basis(mol, "def2-universal-jkfit")
    S, H = overlap(bs), core_hamiltonian(bs, mol)
    for path in (RIJ(aux), RIK(aux))
        held = _HELD_THREADS[]
        b = fock_builder(HartreeFock(path), RestrictedReference(), bs, mol, S, H; nworkers = 2, memory_limit_bytes = 10^8)
        check(section, b.ctx.in_core, "the context is in core")
        check(section, _HELD_THREADS[] == held + 1, "the workspace's worker holds one thread")
        close(b)
        check(section, _HELD_THREADS[] == held, "close releases it")
    end
    finish(section)
end
