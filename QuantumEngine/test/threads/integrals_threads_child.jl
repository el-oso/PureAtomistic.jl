# The checks of the "integrals threads:" items, run as a script with `JULIA_NUM_THREADS=4`
# because every worker of a threaded workspace needs a thread of its own:
#
#   JULIA_NUM_THREADS=4 julia --project=<test environment> integrals_threads_child.jl
#
# Each section prints `FAIL <section>: <check>` for each check that fails and `DONE <section>` when
# it has run to its end; the items read these lines.
using QuantumEngine
using QuantumEngine.Basis: ncart, ao_range
using QuantumEngine.Integrals: MDEngine, JKWorkspace, IntegralThresholds, OneElectronWorkspace, jk!,
    coulomb!, exchange!, eri_shell_quartet!, overlap, overlap!, kinetic, kinetic!, nuclear_attraction,
    nuclear_attraction!, RIContext, ri_coulomb!, ri_exchange!, three_center!, ERIWorkspace
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using OffsetArrays: OffsetArray
using Random: MersenneTwister

const FAILS = String[]
check(section, ok::Bool, what) = (ok || push!(FAILS, "FAIL $section: $what"); nothing)
function throws(f, msg)
    try
        f()
    catch e
        return occursin(msg, sprint(showerror, e))
    end
    return false
end

water() = Molecule(
    [
        Atom("O", [0.0, 0.0, 0.1173] .* ANGSTROM_TO_BOHR),
        Atom("H", [0.0, 0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
        Atom("H", [0.0, -0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
    ]
)

symmetric_random(rng, n) = (A = 2 .* rand(rng, n, n) .- 1; (A .+ A') ./ 2)

# `G[μ, ν, λ, σ] = (μν|λσ)` over every ordered shell quartet, and the number of ordered quartets
# with a nonzero integral.
function eri_tensor(eng)
    sh = eng.basis.shells
    n = eng.basis.nao
    G = zeros(n, n, n, n)
    Nq = 0
    for a in eachindex(sh), b in eachindex(sh), c in eachindex(sh), d in eachindex(sh)
        buf = zeros(ncart(sh[a].l), ncart(sh[b].l), ncart(sh[c].l), ncart(sh[d].l))
        eri_shell_quartet!(buf, eng.workspaces[1], eng, a, b, c, d)
        any(!iszero, buf) && (Nq += 1)
        G[ao_range(sh[a]), ao_range(sh[b]), ao_range(sh[c]), ao_range(sh[d])] = buf
    end
    return G, Nq
end

# The class (b) bounds of the spec per entry: `8 eps · Nq · Σ_λσ |(μν|λσ) P_λσ|` for J and
# `8 eps · Nq · Σ_νσ |(μν|λσ) P_νσ|` for K.
function rounding_bounds(G, Nq, P)
    n = size(P, 1)
    SJ = zeros(n, n)
    SK = zeros(n, n)
    for σ in 1:n, λ in 1:n, ν in 1:n, μ in 1:n
        SJ[μ, ν] += abs(G[μ, ν, λ, σ] * P[λ, σ])
        SK[μ, λ] += abs(G[μ, ν, λ, σ] * P[ν, σ])
    end
    c = 8 * eps(Float64) * Nq
    return c .* SJ, c .* SK
end

# Every J/K entry of a threaded workspace against the serial one: one and two densities, without
# K, `coulomb!` and `exchange!`, within the class (b) bound of the spec, `8 eps · N_q · Σ|terms|`.
function matches_serial()
    s = "jk threads: matches serial"
    bs = build_basis(water(), "6-31g")
    eng = MDEngine(bs; thresholds = IntegralThresholds{Float64}(schwarz = 0.0, density = 0.0, primitive = 0.0))
    n = bs.nao
    rng = MersenneTwister(31)
    Pa, Pb = symmetric_random(rng, n), symmetric_random(rng, n)
    G, Nq = eri_tensor(eng)
    serial = JKWorkspace(eng)
    ws = JKWorkspace(eng; nworkers = 4)
    check(s, ws.nworkers == 4 && length(ws.workers.pool.tasks) == 3, "four chunks on three workers")
    J0, K0, J1, K1, J, K, J2, K2 = (zeros(n, n) for _ in 1:8)
    for (P, Q) in ((Pa, Pb), (Pb, Pa))
        bJ, bK = rounding_bounds(G, Nq, P)
        bJ2, bK2 = rounding_bounds(G, Nq, Q)
        jk!((J0,), (K0,), serial, eng, (P,))
        jk!((J,), (K,), ws, eng, (P,))
        check(s, all(abs.(J .- J0) .<= bJ) && all(abs.(K .- K0) .<= bK), "jk! one density")
        jk!((J0, J1), (K0, K1), serial, eng, (P, Q))
        jk!((J, J2), (K, K2), ws, eng, (P, Q))
        check(s, all(abs.(J .- J0) .<= bJ) && all(abs.(J2 .- J1) .<= bJ2), "jk! two densities, J")
        check(s, all(abs.(K .- K0) .<= bK) && all(abs.(K2 .- K1) .<= bK2), "jk! two densities, K")
        Kfill = fill(7.0, n, n)
        jk!((J,), (Kfill,), ws, eng, (P,); want_K = false)
        check(s, all(abs.(J .- J0) .<= bJ) && all(==(7.0), Kfill), "jk! without K")
        coulomb!(J, ws, eng, P)
        check(s, all(abs.(J .- J0) .<= bJ), "coulomb!")
        exchange!(K, ws, eng, P)
        check(s, all(abs.(K .- K0) .<= bK), "exchange!")
    end
    check(s, maximum(abs, J0) > 0.1 && maximum(abs, K0) > 0.1, "nonzero J and K")
    # Generic indexing: offset and view outputs and densities.
    O = OffsetArray(zeros(n, n), 0:(n - 1), -2:(n - 3))
    OP = OffsetArray(copy(Pa), 3:(n + 2), 1:n)
    jk!((J0,), (K0,), serial, eng, (Pa,))
    jk!((O,), (view(K, :, :),), ws, eng, (OP,))
    jk!((J,), (K2,), ws, eng, (Pa,))
    check(s, parent(O) == J && K == K2, "generic indexing")
    close(ws)
    # The screen counts are summed over the chunks.
    eng6 = MDEngine(build_basis(water(), "6-31g*"))
    P6 = symmetric_random(MersenneTwister(5), eng6.basis.nao) .* 1.0e-9
    s6, t6 = JKWorkspace(eng6), JKWorkspace(eng6; nworkers = 3)
    M6 = zeros(eng6.basis.nao, eng6.basis.nao)
    jk!((M6,), (copy(M6),), s6, eng6, (P6,))
    jk!((M6,), (copy(M6),), t6, eng6, (P6,))
    check(s, (s6.nschwarz, s6.ndensity) == (t6.nschwarz, t6.ndensity) && s6.ndensity > 0, "screen counts")
    close(t6)
    return println("DONE ", s)
end

# Two calls on one threaded workspace, and calls on a second one with as many workers, give the
# same bits.
function repeatable()
    s = "jk threads: repeatable"
    bs = build_basis(water(), "6-31g")
    eng = MDEngine(bs)
    n = bs.nao
    P = symmetric_random(MersenneTwister(7), n)
    ws = JKWorkspace(eng; nworkers = 4)
    J1, K1, J2, K2, J3, K3 = (zeros(n, n) for _ in 1:6)
    jk!((J1,), (K1,), ws, eng, (P,))
    jk!((J2,), (K2,), ws, eng, (P,))
    check(s, J1 == J2 && K1 == K2, "two calls")
    close(ws)
    other = JKWorkspace(eng; nworkers = 4)
    jk!((J3,), (K3,), other, eng, (P,))
    check(s, J1 == J3 && K1 == K3, "a second workspace")
    close(other)
    return println("DONE ", s)
end

# The bytes of the first call on a new threaded workspace (its workers already run, started by
# the constructor) and the fewest of five later calls, measured inside a function so that the
# caller's dispatch is not counted.
first_and_later(f!) = (@allocated(f!()), minimum(_ -> @allocated(f!()), 1:5))

function allocations()
    s = "jk threads: allocations"
    for T in (Float64, Float32)
        bs = build_basis(water(), "6-31g", T)
        eng = MDEngine(bs)
        n = bs.nao
        P = T.(symmetric_random(MersenneTwister(3), n))
        J, K, J2, K2 = (zeros(T, n, n) for _ in 1:4)
        for f! in (
                ws -> jk!((J,), (K,), ws, eng, (P,)), ws -> jk!((J, J2), (K, K2), ws, eng, (P, P)),
                ws -> jk!((J,), (K,), ws, eng, (P,); want_K = false), ws -> coulomb!(J, ws, eng, P),
                ws -> exchange!(K, ws, eng, P),
            )
            ws = JKWorkspace(eng; nworkers = 4)
            first, later = first_and_later(() -> f!(ws))
            println("BYTES jk ", T, " ", first, " ", later)
            check(s, first <= FIRST_BOUND, "first call $T: $first bytes")
            check(s, later == 0, "later calls $T: $later bytes")
            close(ws)
        end
    end
    return println("DONE ", s)
end

# A call started on another task while one runs throws, and the running call is unharmed.
function busy()
    s = "jk threads: busy workspace"
    bs = build_basis(water(), "cc-pvtz")
    eng = MDEngine(bs)
    n = bs.nao
    P = symmetric_random(MersenneTwister(9), n)
    ws = JKWorkspace(eng; nworkers = 2)
    J, K, J0, K0, M = (zeros(n, n) for _ in 1:5)
    jk!((J0,), (K0,), ws, eng, (P,))
    t = Threads.@spawn :default jk!((J,), (K,), ws, eng, (P,))
    while !(@atomic ws.busy) && !istaskdone(t)
        yield()
    end
    msg = "integrals: the JKWorkspace is in use by another call; a workspace serves one call at a time"
    check(s, !istaskdone(t), "the first call ran long enough to be seen")
    check(s, throws(() -> coulomb!(M, ws, eng, P), msg), "a second call throws")
    check(s, throws(() -> close(ws), msg), "close during a call throws")
    wait(t)
    check(s, J == J0 && K == K0, "the first call is unharmed")
    close(ws)
    close(ws)
    closed = "integrals: these ThreadedChunks are closed"
    check(s, throws(() -> jk!((J,), (K,), ws, eng, (P,)), closed), "a closed workspace throws")
    close(JKWorkspace(eng))
    return println("DONE ", s)
end

# The memory check counts every buffer the threaded workspace holds.
function memory()
    s = "jk threads: memory check"
    eng = MDEngine(build_basis(water(), "6-31g*"))
    ws = JKWorkspace(eng; nworkers = 3)
    held = sizeof(ws.pmax) + sizeof(ws.counts) + sum(sizeof, ws.blocks) + sum(sizeof, ws.accJ) +
        sum(sizeof, ws.accK) + sum(sizeof, ws.dens)
    for e in ws.eris, f in fieldnames(typeof(e))
        x = getfield(e, f)
        x isa Array && (held += sizeof(x))
    end
    close(ws)
    close(JKWorkspace(eng; nworkers = 3, memory_limit_bytes = held))
    msg = "integrals: JKWorkspace needs $held bytes for 3 workers, above memory_limit_bytes = $(held - 1)"
    check(s, throws(() -> JKWorkspace(eng; nworkers = 3, memory_limit_bytes = held - 1), msg), "one byte below")
    bs = eng.basis
    ow = OneElectronWorkspace(bs; nworkers = 3)
    held1 = sum(sizeof, ow.acc)
    for w in (ow, ow.scratch...), f in (:R, :Fm, :W, :block, :comp, :scale)
        held1 += sizeof(getfield(w, f))
    end
    for w in (ow, ow.scratch...), e in w.E
        held1 += sizeof(e)
    end
    close(ow)
    close(OneElectronWorkspace(bs; nworkers = 3, memory_limit_bytes = held1))
    msg1 = "integrals: OneElectronWorkspace needs $held1 bytes for 3 workers, above memory_limit_bytes = $(held1 - 1)"
    check(s, throws(() -> OneElectronWorkspace(bs; nworkers = 3, memory_limit_bytes = held1 - 1), msg1), "one-electron, one byte below")
    return println("DONE ", s)
end

# The one-electron matrices of a threaded workspace equal the serial ones, through offset and view
# outputs as well; repeated calls allocate nothing; and its errors.
function one_electron()
    s = "one-electron threads: matches serial"
    mol = water()
    for T in (Float64, Float32)
        bs = build_basis(mol, "6-31g*", T)
        n = bs.nao
        ws = OneElectronWorkspace(bs; nworkers = 4)
        refs = (overlap(bs), kinetic(bs), nuclear_attraction(bs, mol))
        fills = (M -> overlap!(M, bs, ws), M -> kinetic!(M, bs, ws), M -> nuclear_attraction!(M, bs, mol, ws))
        for (f!, ref) in zip(fills, refs)
            M = zeros(T, n, n)
            check(s, f!(M) === M && M == ref, "$T plain")
            O = OffsetArray(zeros(T, n, n), 0:(n - 1), 0:(n - 1))
            check(s, f!(O) === O && parent(O) == ref, "$T offset")
            v = view(fill(T(NaN), n + 2, n + 3), 2:(n + 1), 3:(n + 2))
            check(s, f!(v) === v && v == ref, "$T view")
            first, later = first_and_later(() -> f!(M))
            println("BYTES one-electron ", T, " ", first, " ", later)
            check(s, first <= FIRST_BOUND && later == 0, "$T bytes $first, $later")
        end
        h2 = build_basis(Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.4])]), "6-31g*", T)
        check(s, throws(() -> overlap!(zeros(T, h2.nao, h2.nao), h2, ws), "integrals: the threaded workspace holds $n functions, the basis has $(h2.nao)"), "$T nao")
        mol32 = Molecule([Atom(a.symbol, Float32.(a.position)) for a in mol.atoms])
        check(s, throws(() -> nuclear_attraction!(zeros(T, n, n), bs, mol32, ws), "integrals: a threaded OneElectronWorkspace takes a Molecule{Float64, Vector{Atom{Float64}}}"), "$T molecule type")
        busy = "integrals: the OneElectronWorkspace is in use by another call; a workspace serves one call at a time"
        @atomic ws.busy = true
        check(s, throws(() -> overlap!(zeros(T, n, n), bs, ws), busy) && throws(() -> close(ws), busy), "$T busy")
        @atomic ws.busy = false
        close(ws)
        close(ws)
        check(s, throws(() -> kinetic!(zeros(T, n, n), bs, ws), "integrals: these ThreadedChunks are closed"), "$T closed")
        close(OneElectronWorkspace(bs))
    end
    return println("DONE ", s)
end

# A threaded workspace that becomes unreachable without `close` stops its workers and frees their
# threads: the pool's job holds no threaded workspace, so nothing the workers keep refers to it.
function unreachable()
    s = "integrals threads: unreachable workspaces"
    W = QuantumEngine.Integrals
    mol = water()
    bs = build_basis(mol, "6-31g")
    eng = MDEngine(bs)
    n = bs.nao
    function use_and_drop()
        ws = JKWorkspace(eng; nworkers = 3)
        ow = OneElectronWorkspace(bs; nworkers = 2)
        P = symmetric_random(MersenneTwister(2), n)
        jk!((zeros(n, n),), (zeros(n, n),), ws, eng, (P,))
        nuclear_attraction!(zeros(n, n), bs, mol, ow)
        check(s, W._HELD_THREADS[] == 3, "the open workspaces hold three threads")
        return nothing
    end
    use_and_drop()
    deadline = time() + 30
    while W._HELD_THREADS[] != 0 && time() < deadline
        GC.gc(true)
        sleep(0.05)
    end
    check(s, W._HELD_THREADS[] == 0, "the threads are free")
    return println("DONE ", s)
end

# The direct context on four chunks against the serial one: the entries each chunk writes alone
# (`γ` and the half-transformed tensor, so K) are `==`, the chunk-ordered J is within the class (b)
# bound of `ri: in-core equals direct` and repeatable; an in-core context builds `B` on a pool it
# stops, `==` to the serial `B`.
function ri_threads()
    s = "ri threads: matches serial"
    W = QuantumEngine.Integrals
    mol = water()
    bs = build_basis(mol, "6-31g")
    aux = build_basis(mol, "def2-universal-jkfit")
    n = bs.nao
    rng = MersenneTwister(17)
    P = symmetric_random(rng, n)
    C = 2 .* rand(rng, n, 5) .- 1
    held = W._HELD_THREADS[]
    ic1 = RIContext(bs, aux)
    ic4 = RIContext(bs, aux; nworkers = 4)
    check(s, ic4.workers === nothing && W._HELD_THREADS[] == held, "an in-core context keeps no workers")
    check(s, ic4.B == ic1.B, "in-core B")
    d1 = RIContext(bs, aux; memory_limit_bytes = 0)
    d4 = RIContext(bs, aux; memory_limit_bytes = 0, nworkers = 4)
    check(s, length(d4.workers.pool.tasks) == 3 && W._HELD_THREADS[] == held + 3, "four chunks on three workers")
    J1, J4, J4b, K1, K4 = (zeros(n, n) for _ in 1:5)
    ri_coulomb!(J1, d1, P)
    ri_coulomb!(J4, d4, P)
    ri_coulomb!(J4b, d4, P)
    check(s, d4.gamma == d1.gamma, "γ")
    check(s, J4 == J4b, "repeatable J")
    # The class (b) bound 8 eps · naux · cond_kept · Σ|(μν|A)| |V⁺_AB| |(λσ|B) P_λσ|.
    np = n * (n + 1) ÷ 2
    B = three_center!(zeros(np, aux.nao), ERIWorkspace(d1.eng, aux), d1.eng, aux)
    Pp = [μ == ν ? abs(P[μ, ν]) : 2abs(P[μ, ν]) for μ in 1:n for ν in 1:μ]
    Vp = d1.metric_vectors * (d1.inv_metric .* d1.metric_vectors')
    h = abs.(B) * (abs.(Vp) * (abs.(B)' * Pp))
    λ = d1.metric_values
    c = maximum(λ) / minimum(filter(>(W.RI_J_METRIC_CUTOFF), λ))
    bound = 8 * eps(Float64) * aux.nao * c .* h
    check(s, all(μ -> all(ν -> abs(J4[μ, ν] - J1[μ, ν]) <= bound[μ * (μ - 1) ÷ 2 + ν], 1:μ), 1:n), "J within the bound")
    ri_exchange!(K1, d1, C)
    ri_exchange!(K4, d4, C)
    check(s, K4 == K1, "K")
    close(d4)
    close(d4)
    check(s, W._HELD_THREADS[] == held, "close frees the threads")
    check(s, throws(() -> ri_coulomb!(J4, d4, P), "integrals: these ThreadedChunks are closed"), "a closed context throws")
    return println("DONE ", s)
end

# Every call of a threaded direct context allocates 0 bytes, the first included.
function ri_allocations()
    s = "ri threads: allocations"
    for T in (Float64, Float32)
        mol = water()
        bs = build_basis(mol, "6-31g", T)
        aux = build_basis(mol, "oracle-def2-svp-jkfit", T; paths = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")])
        n = bs.nao
        P = T.(symmetric_random(MersenneTwister(4), n))
        C = T.(rand(MersenneTwister(5), n, 5))
        J, K = zeros(T, n, n), zeros(T, n, n)
        for f! in (ctx -> ri_coulomb!(J, ctx, P), ctx -> ri_exchange!(K, ctx, C))
            ctx = RIContext(bs, aux; memory_limit_bytes = 0, nworkers = 4)
            first, later = first_and_later(() -> f!(ctx))
            println("BYTES ri ", T, " ", first, " ", later)
            check(s, first <= FIRST_BOUND && later == 0, "$T bytes $first, $later")
            close(ctx)
        end
    end
    return println("DONE ", s)
end

# The first threaded call may allocate when a thread first runs a function in a task (an entry
# in the runtime's method cache); measured 0 bytes in every case on Linux x86_64, Julia 1.13, and
# the bound is twice that.
const FIRST_BOUND = 0

# Runs one section; an error ends the section as a failing check of it.
function section(f, s)
    try
        f()
    catch e
        push!(FAILS, "FAIL $s: " * replace(sprint(showerror, e, catch_backtrace()), '\n' => " | "))
    end
    return nothing
end

section(matches_serial, "jk threads: matches serial")
section(repeatable, "jk threads: repeatable")
section(allocations, "jk threads: allocations")
section(busy, "jk threads: busy workspace")
section(memory, "jk threads: memory check")
section(one_electron, "one-electron threads: matches serial")
section(unreachable, "integrals threads: unreachable workspaces")
section(ri_threads, "ri threads: matches serial")
section(ri_allocations, "ri threads: allocations")
foreach(println, FAILS)
