# The checks of the "threads:" items of `scf_threads_tests.jl`, run as a script with four default
# threads and no interactive one, because every worker of a pool needs a thread of its own:
#
#   JULIA_NUM_THREADS=4,0 julia --project=<test environment> scf_threads_child.jl [section ...]
#
# With section names as arguments only those sections run, otherwise all but "threads: rij split".
# Each section prints `FAIL <section>: <check>` for each check that fails and `DONE <section>` when
# it has run to its end; the items read these lines.
using QuantumEngine
using QuantumEngine.SCF: SCFState, SCFOptions, run_scf, RestrictedReference, HartreeFock, DirectJK, PackedJK, RIJ, RIJK, RIK, DensityGuess, fock_builder
using QuantumEngine.Integrals: MDEngine, JKWorkspace, RIContext, overlap, core_hamiltonian, boys!, _HELD_THREADS
using QuantumEngine.IO: Logger, Normal
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using LinearAlgebra: BLAS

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

water() = Molecule(
    [
        Atom("O", [0.0, 0.0, 0.1173] .* ANGSTROM_TO_BOHR),
        Atom("H", [0.0, 0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
        Atom("H", [0.0, -0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
    ]
)
benzene() = Molecule(only(read_xyz(IOBuffer(read(joinpath(pkgdir(QuantumEngine), "test", "oracle", "inputs", "examples", "benzene.xyz"), String)))).atoms)

const R = RestrictedReference()

# Whether no pool holds a thread and a new four-worker workspace on `eng` opens; it is closed again.
function pools_free(eng)
    _HELD_THREADS[] == 0 || return false
    ws = JKWorkspace(eng; nworkers = 4)
    ok = _HELD_THREADS[] == 3
    close(ws)
    return ok && _HELD_THREADS[] == 0
end

# `run_scf` at four workers returns, and throws `SCFNotConverged`, `SCFCancelled` and the floor
# error; after each, no pool holds a thread.
function pools_released()
    s = "threads: pools released"
    mol = water()
    bs = build_basis(mol, "6-31g")
    eng = MDEngine(bs)
    m = HartreeFock(DirectJK())
    r = run_scf(R, mol, bs, m; options = SCFOptions(nworkers = 4))
    check(s, r.energy < -75.9, "the run converges")
    check(s, pools_free(eng), "pools free after a return")
    got = message(() -> run_scf(R, mol, bs, m; options = SCFOptions(nworkers = 4, max_iterations = 1)))
    check(s, occursin("scf: not converged after 1 iterations", got), "SCFNotConverged, got: $got")
    check(s, pools_free(eng), "pools free after SCFNotConverged")
    got = message(() -> run_scf(R, mol, bs, m; options = SCFOptions(nworkers = 4), cancel = Threads.Atomic{Bool}(true)))
    check(s, occursin("scf: cancelled before iteration 1", got), "SCFCancelled, got: $got")
    check(s, pools_free(eng), "pools free after SCFCancelled")
    got = message(() -> run_scf(R, mol, bs, m; options = SCFOptions(nworkers = 4, energy_tol = 1.0e-15)))
    check(s, occursin("scf: energy_tol = 1.0e-15 is below the resolvable floor", got), "the floor error, got: $got")
    check(s, pools_free(eng), "pools free after the floor error")
    return println("DONE ", s)
end

# RIJ at four workers with S, H given, so no one-electron workspace opens. Water/6-31G with
# `memory_limit_bytes = 0`: the context is direct, so the workspace takes 2 of the 4 workers, and
# the builder refuses the workspace's buffers before the context opens a pool. Benzene/6-31G at a
# limit between the workspace's buffers and the packed three-center tensor, with an outside pool
# keeping one thread: the workspace's 1 worker, counted with the 2 threads the direct context would
# keep, finds none free, and the builder refuses with the thread message before the context opens.
# After each, no pool of the builder holds a thread and a new workspace opens.
function constructor_throw()
    s = "threads: constructor throw releases"
    mol = water()
    bs, aux = build_basis(mol, "6-31g"), build_basis(mol, "def2-universal-jkfit")
    S, H = overlap(bs), core_hamiltonian(bs, mol)
    eng = MDEngine(bs)
    m = HartreeFock(RIJ(aux))
    got = message(() -> SCFState(R, mol, bs, m; options = SCFOptions(nworkers = 4, memory_limit_bytes = 0), S, H))
    check(s, occursin("integrals: JKWorkspace needs", got) && occursin("for 2 workers", got), "the workspace's memory refusal, got: $got")
    check(s, pools_free(eng), "pools free after the memory refusal")
    mol = benzene()
    bs, aux = build_basis(mol, "6-31g"), build_basis(mol, "def2-universal-jkfit")
    S, H = overlap(bs), core_hamiltonian(bs, mol)
    lim = (bs.nao * (bs.nao + 1) ÷ 2) * aux.nao * 8 - 1
    outside = JKWorkspace(eng; nworkers = 2)
    got = message(() -> SCFState(R, mol, bs, HartreeFock(RIJ(aux)); options = SCFOptions(nworkers = 4, memory_limit_bytes = lim), S, H))
    check(s, occursin("integrals: 2 receiver chunks need 1 worker threads besides the calling one, and 0 are free", got), "the workspace's thread refusal, got: $got")
    check(s, _HELD_THREADS[] == 1, "only the outside pool holds a thread")
    close(outside)
    check(s, pools_free(eng), "pools free after the thread refusal")
    # A builder whose split cannot be logged (a closed stream) is closed before the error
    # propagates: water/6-31G RIJ at two workers below the packed tensor, a direct context of 2
    # workers and a serial workspace.
    mol = water()
    bs, aux = build_basis(mol, "6-31g"), build_basis(mol, "def2-universal-jkfit")
    closed = IOBuffer()
    close(closed)
    o = SCFOptions(nworkers = 2, memory_limit_bytes = 50_000)
    got = message(() -> SCFState(R, mol, bs, HartreeFock(RIJ(aux)); options = o, logger = Logger(closed, devnull; verbosity = Normal)))
    check(s, !isempty(got), "the closed logger throws")
    check(s, _HELD_THREADS[] == 0, "the builder is closed after the log throws")
    # When closing after an error throws too, the first error stays first.
    ctx = RIContext(bs, aux)
    @atomic ctx.busy = true
    e = try
        QuantumEngine.SCF._close_after(ctx, ErrorException("first"))
    catch err
        err
    end
    check(s, e isa CompositeException && e.exceptions[1] == ErrorException("first") && occursin("is in use", sprint(showerror, e.exceptions[2])), "the cleanup error follows the first, got: $e")
    @atomic ctx.busy = false
    close(ctx)
    return println("DONE ", s)
end

# A workspace whose worker does not start: a task spinning on the one thread the context's two
# workers leave free keeps the workspace's worker from starting, so `JKWorkspace` throws after its
# time limit, with the context's pool open; the builder closes that pool before the error
# propagates. Benzene/6-31G at a limit between the workspace's buffers and the packed three-center
# tensor, so the context is direct. The spinner stops after 120 s whatever happens, so the child cannot hang
# on it.
function start_failure()
    s = "threads: worker start failure"
    mol = benzene()
    bs, aux = build_basis(mol, "6-31g"), build_basis(mol, "def2-universal-jkfit")
    S, H = overlap(bs), core_hamiltonian(bs, mol)
    lim = (bs.nao * (bs.nao + 1) ÷ 2) * aux.nao * 8 - 1
    started, stop = Threads.Atomic{Bool}(false), Threads.Atomic{Bool}(false)
    spinner = Threads.@spawn :default begin
        started[] = true
        t0 = time()
        while !stop[] && time() - t0 < 120
            GC.safepoint()
        end
    end
    while !started[]
        yield()
    end
    QuantumEngine.Integrals._START_SECONDS[] = 0.5
    got = try
        message(() -> fock_builder(HartreeFock(RIJ(aux)), R, bs, mol, S, H; nworkers = 4, memory_limit_bytes = lim))
    finally
        QuantumEngine.Integrals._START_SECONDS[] = 30.0
        stop[] = true
        wait(spinner)
    end
    check(s, occursin("integrals: 1 chunk workers did not all start within 0.5 s", got), "the start failure, got: $got")
    check(s, pools_free(MDEngine(bs)), "pools free after the start failure")
    return println("DONE ", s)
end

# RIJ on benzene/6-31G at four workers with a direct context: the context takes 3 workers and the
# workspace 2, and the split is logged. The limit is one byte below the packed three-center tensor,
# 11567952 bytes; the workspace's buffers for 2 workers are 634784 bytes and the one-electron
# workspace's for 4 workers 157992 bytes. Water/6-31G has no such limit: its tensor, 96824 bytes,
# is below the workspace's 286360.
function rij_split()
    s = "threads: rij split"
    mol = benzene()
    bs, aux = build_basis(mol, "6-31g"), build_basis(mol, "def2-universal-jkfit")
    n, naux = bs.nao, aux.nao
    packed = (n * (n + 1) ÷ 2) * naux * 8
    jk_bytes = parse(Int, match(r"needs (\d+) bytes", message(() -> JKWorkspace(MDEngine(bs); nworkers = 2, memory_limit_bytes = 0))).captures[1])
    one_bytes = parse(Int, match(r"needs (\d+) bytes", message(() -> QuantumEngine.Integrals.OneElectronWorkspace(bs; nworkers = 4, memory_limit_bytes = 0))).captures[1])
    println("threads: rij split, JK buffers $jk_bytes, one-electron buffers $one_bytes, packed tensor $packed bytes")
    m = packed - 1
    check(s, jk_bytes <= m && one_bytes <= m, "the window exists")
    buf = IOBuffer()
    st = SCFState(R, mol, bs, HartreeFock(RIJ(aux)); options = SCFOptions(nworkers = 4, memory_limit_bytes = m), logger = Logger(buf, devnull; verbosity = Normal))
    r = try
        check(s, !st.builder.ctx.in_core, "the context is direct")
        check(s, _HELD_THREADS[] == 3, "the two pools hold three threads")
        QuantumEngine.SCF.resume_scf(st)
    finally
        close(st)
    end
    check(s, r.energy < -230.0, "the run converges")
    logged = String(take!(buf))
    check(s, occursin("scf: worker split: RI 3, J/K 2\n", logged), "the split is logged, got: $(first(logged, 300))")
    check(s, _HELD_THREADS[] == 0, "close releases the threads")
    return println("DONE ", s)
end

# S and H of the threaded one-electron workspace are `==` to `overlap` and `core_hamiltonian`. The
# state computes them on a four-worker pool: the Boys function it passes records the threads held
# while it runs, three for that pool's workers (the J/K engine, which calls it too, is built
# before the J/K workspace opens its pool). A molecule whose atoms are not a
# `Vector{Atom{Float64}}` is refused before the workspace opens.
const HELD_SEEN = Threads.Atomic{Int}(0)
held_boys!(F, nmax, t) = (Threads.atomic_max!(HELD_SEEN, _HELD_THREADS[]); boys!(F, nmax, t))
function one_electron_order()
    s = "threads: one-electron order"
    mol = water()
    bs = build_basis(mol, "6-31g")
    HELD_SEEN[] = 0
    st = SCFState(R, mol, bs, HartreeFock(DirectJK()); options = SCFOptions(nworkers = 4), boys = held_boys!)
    check(s, HELD_SEEN[] == 3, "the one-electron integrals run on a four-worker pool, saw $(HELD_SEEN[]) held threads")
    close(st)
    check(s, st.S == overlap(bs), "S")
    check(s, st.H == core_hamiltonian(bs, mol), "H")
    vmol = Molecule(view(mol.atoms, :))
    got = message(() -> close(SCFState(R, vmol, bs, HartreeFock(DirectJK()); options = SCFOptions(nworkers = 4))))
    check(s, occursin("integrals: a threaded OneElectronWorkspace takes a Molecule{Float64, Vector{Atom{Float64}}}", got), "the molecule type, got: $got")
    check(s, _HELD_THREADS[] == 0, "no pool holds a thread")
    return println("DONE ", s)
end

# Refused configurations throw before any one-electron integral: the Boys function the state passes
# to its one-electron workspace counts its calls, and stays at zero through each refusal, while a
# state that is built calls it. Water/6-31G with S or H not given: PackedJK at four workers, a
# PackedERI store above the limit, a four-worker J/K workspace above the limit (the one-electron
# workspace, 24008 bytes, fits 100000), an RI-K exchange scratch above the limit, a DensityGuess of
# two spin channels and one of size 12, and a given H that is not finite with S computed.
const BOYS_CALLS = Ref(0)
counting_boys!(F, nmax, t) = (BOYS_CALLS[] += 1; boys!(F, nmax, t))
function refusal_first()
    s = "threads: refusal before one-electron work"
    mol = water()
    bs, aux = build_basis(mol, "6-31g"), build_basis(mol, "def2-universal-jkfit")
    two = DensityGuess((zeros(13, 13), zeros(13, 13)), (zeros(13, 13), zeros(13, 13)), (zeros(13), zeros(13)))
    small = DensityGuess((zeros(12, 12),), (zeros(12, 12),), (zeros(12),))
    cases = (
        (HartreeFock(PackedJK()), SCFOptions(nworkers = 4, memory_limit_bytes = 33488), "integrals: PackedJKWorkspace needs", (;)),
        (HartreeFock(PackedJK()), SCFOptions(memory_limit_bytes = 1000), "integrals: PackedERI needs", (;)),
        (HartreeFock(DirectJK()), SCFOptions(nworkers = 4, memory_limit_bytes = 100_000), "integrals: JKWorkspace needs", (;)),
        (HartreeFock(RIK(aux)), SCFOptions(memory_limit_bytes = 1000), "scf: RI exchange scratch needs", (;)),
        (HartreeFock(DirectJK()), SCFOptions(nworkers = 4), "scf: a DensityGuess of 2 spin channels for a reference of 1", (; guess = two)),
        (HartreeFock(DirectJK()), SCFOptions(nworkers = 4), "scf: a DensityGuess of size 12 for a basis of 13 functions", (; guess = small)),
        (HartreeFock(DirectJK()), SCFOptions(nworkers = 4), "numerical: fock_builder needs a finite H", (; H = fill(NaN, 13, 13))),
    )
    for (m, o, msg, kw) in cases
        BOYS_CALLS[] = 0
        got = message(() -> close(SCFState(R, mol, bs, m; options = o, boys = counting_boys!, kw...)))
        check(s, occursin(msg, got), "$msg, got: $got")
        check(s, BOYS_CALLS[] == 0, "$msg: no one-electron work, got $(BOYS_CALLS[]) Boys calls")
        check(s, _HELD_THREADS[] == 0, "$msg: no pool holds a thread")
    end
    BOYS_CALLS[] = 0
    close(SCFState(R, mol, bs, HartreeFock(DirectJK()); options = SCFOptions(nworkers = 4), boys = counting_boys!))
    check(s, BOYS_CALLS[] > 0, "a built state calls the Boys function")
    return println("DONE ", s)
end

# Two runs at four workers give `==` energies and densities, with BLAS on four threads.
function repeatable()
    s = "threads: repeatable"
    mol = water()
    bs = build_basis(mol, "6-31g")
    o = SCFOptions(nworkers = 4)
    r1 = run_scf(R, mol, bs, HartreeFock(DirectJK()); options = o)
    r2 = run_scf(R, mol, bs, HartreeFock(DirectJK()); options = o)
    check(s, r1.energy == r2.energy, "energies")
    check(s, r1.density == r2.density, "densities")
    return println("DONE ", s)
end

# One and four workers, both at energy_tol = 1e-10: the J/K sums differ in order only. Class (c):
# measured E(1) − E(4) = −5.7e-14 Ha (BLAS on four threads); the bound is about 18 times that.
const WORKER_BOUND = 1.0e-12
function worker_counts()
    s = "threads: worker counts agree"
    mol = water()
    bs = build_basis(mol, "6-31g")
    r1 = run_scf(R, mol, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10))
    r4 = run_scf(R, mol, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10, nworkers = 4))
    println("threads: worker counts, E(1) − E(4) = $(r1.energy - r4.energy)")
    check(s, abs(r1.energy - r4.energy) <= WORKER_BOUND, "energies within $(WORKER_BOUND)")
    return println("DONE ", s)
end

# `PackedJK` at four workers: the builder holds a threaded `PackedJKWorkspace`, no pool holds a thread
# after the run or after `close`, the energy agrees with one worker within `WORKER_BOUND`, and two
# runs at four workers give `==` energies and densities.
function packed_workers()
    s = "threads: packed J/K"
    mol = water()
    bs = build_basis(mol, "6-31g")
    m = HartreeFock(PackedJK())
    r1 = run_scf(R, mol, bs, m; options = SCFOptions(energy_tol = 1.0e-10))
    o = SCFOptions(energy_tol = 1.0e-10, nworkers = 4)
    r4 = run_scf(R, mol, bs, m; options = o)
    r4b = run_scf(R, mol, bs, m; options = o)
    println("threads: packed J/K, E(1) − E(4) = $(r1.energy - r4.energy)")
    check(s, abs(r1.energy - r4.energy) <= WORKER_BOUND, "energies within $(WORKER_BOUND)")
    check(s, r4.energy == r4b.energy && r4.density == r4b.density, "two runs at four workers are ==")
    check(s, iszero(_HELD_THREADS[]), "no pool holds a thread after the runs")
    st = SCFState(R, mol, bs, m; options = o)
    try
        check(s, st.builder.jk isa QuantumEngine.Integrals.PackedJKWorkspace && st.builder.jk.nworkers == 4, "a threaded packed workspace")
        check(s, _HELD_THREADS[] == 3, "the builder holds three threads")
    finally
        close(st)
    end
    check(s, iszero(_HELD_THREADS[]), "no pool holds a thread after close")
    return println("DONE ", s)
end

# On the direct and the RI-JK path, a four-worker gradient workspace opens after `close` of the
# converged state and its gradient agrees with the serial one; on the direct path, whose parked
# workers hold three threads, it is refused before that. No thread stays held. The evaluator closes its state first, so it
# runs at the full worker count.
function gradient_after_state()
    s = "threads: gradient after a converged state"
    mol = water()
    bs = build_basis(mol, "6-31g")
    aux = build_basis(mol, "def2-universal-jkfit")
    for method in (HartreeFock(DirectJK()), HartreeFock(RIJK(aux)))
        what = typeof(method)
        st = SCFState(R, mol, bs, method; options = SCFOptions(nworkers = 4, energy_tol = 1.0e-10))
        held = _HELD_THREADS[]
        try
            r = QuantumEngine.SCF.resume_scf(st)
            # The parked workers of the converged state sleep and keep the threads the builder opened
            # with; a workspace of several workers opens only after the state is closed.
            check(s, _HELD_THREADS[] == held, "$what: parking keeps the $held threads of the builder, holds $(_HELD_THREADS[])")
            method isa HartreeFock{DirectJK} && check(s, held == 3, "$what: the direct builder holds three threads")
            if held > 0
                check(s, occursin("worker threads", message(() -> QuantumEngine.Gradients.GradientWorkspace(mol, bs, st.builder; nworkers = 4))), "$what: a four-worker gradient refuses while the state holds threads")
                check(s, _HELD_THREADS[] == held, "$what: the refused workspace holds no thread")
            end
            g1 = QuantumEngine.Gradients.gradient(mol, bs, r, st.builder; nworkers = 1).total
            close(st)
            check(s, iszero(_HELD_THREADS[]), "$what: close frees the threads of the builder")
            gws = QuantumEngine.Gradients.GradientWorkspace(mol, bs, st.builder; nworkers = 4)
            try
                check(s, _HELD_THREADS[] == 3, "$what: the gradient workspace holds three threads, holds $(_HELD_THREADS[])")
                res = QuantumEngine.Gradients.GradientResult{Float64}(3)
                QuantumEngine.Gradients.gradient!(res, gws, r)
                println("threads: gradient after state, $what, max |G(1) − G(4)| = $(maximum(abs, g1 .- res.total))")
                check(s, all(isfinite, res.total), "$what: the gradient is finite")
                check(s, maximum(abs, g1 .- res.total) <= WORKER_BOUND, "$what: four workers agree with one")
            finally
                close(gws)
            end
        finally
            close(st)
        end
        check(s, iszero(_HELD_THREADS[]), "$what: no pool holds a thread after close")
    end
    # The evaluator runs its gradient at the requested worker count: it closes its state first.
    o = SCFOptions(energy_tol = 1.0e-10)
    E1, G1 = QuantumEngine.Gradients.Evaluator(HartreeFock(DirectJK()), "6-31g"; scf_options = o)(mol)
    E4, G4 = QuantumEngine.Gradients.Evaluator(HartreeFock(DirectJK()), "6-31g"; scf_options = o, nworkers = 4)(mol)
    println("threads: evaluator, max |G(1) − G(4)| = $(maximum(abs, G1 .- G4))")
    check(s, abs(E1 - E4) <= WORKER_BOUND && maximum(abs, G1 .- G4) <= WORKER_BOUND, "the evaluator at four workers agrees with one")
    check(s, iszero(_HELD_THREADS[]), "the evaluator holds no thread after the call")
    return println("DONE ", s)
end

# Runs one section; an error ends the section as a failing check of it.
function section(f, s)
    try
        f()
    catch e
        push!(FAILS, "FAIL $s: " * replace(sprint(showerror, e, catch_backtrace()), '\n' => " | "))
    end
    return nothing
end

const SECTIONS = [
    "threads: pools released" => pools_released,
    "threads: constructor throw releases" => constructor_throw,
    "threads: worker start failure" => start_failure,
    "threads: one-electron order" => one_electron_order,
    "threads: refusal before one-electron work" => refusal_first,
    "threads: repeatable" => repeatable,
    "threads: worker counts agree" => worker_counts,
    "threads: packed J/K" => packed_workers,
    "threads: gradient after a converged state" => gradient_after_state,
    "threads: rij split" => rij_split,
]

check("child", Threads.nthreads(:default) == 4 && Threads.nthreads(:interactive) == 0, "the child runs 4 default threads and no interactive one")
BLAS.set_num_threads(4)
for (name, f) in SECTIONS
    (isempty(ARGS) ? name != "threads: rij split" : name in ARGS) && section(f, name)
end
foreach(println, FAILS)
