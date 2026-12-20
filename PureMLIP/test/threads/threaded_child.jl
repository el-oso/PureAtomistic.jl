# The cases of the items "forces: threaded chunks give the serial chunk result" and "PureBLAS:
# threaded chunks give the serial chunk result", and the child process that evaluates them with
# a `ThreadedChunks`. The test process runs one thread, so the items start this file as a script
# under `julia -t 4,0`; they include it too, for the cases.
#
#   julia -t 4,0 --project=<test environment> threaded_child.jl <checkpoint> [pureblas]
#
# With `pureblas`, the child activates PureBLAS first. For each case the child prints the bits of
# `mace_energy_forces!(…, tc)` and of the energy of `mace_energy!(…, tc)` with `tc` a
# `ThreadedChunks` of the case's workspace, whether a second threaded evaluation gave the same
# bits, and for each entry point the fewest bytes one of five further evaluations allocated. Then
# it prints, for each precision and 2 and 4 chunks, the bytes the first evaluation with a new
# `ThreadedChunks` allocated, and the message of the constructor for 5 chunks, one more than the
# four threads give workers. Then, in Float64, it prints the threaded results on the LAMMPS
# reference structures and the threaded forces and energies of the finite-difference checks.
using PureMLIP, LinearAlgebra

include(joinpath(@__DIR__, "..", "reference", "structures.jl"))

# (name, T, nchunks, positions, cell, atomic_numbers). cu_bench(2) has 32 atoms in one receiver
# block: 1 chunk runs no worker, 4 chunks use every thread of the child. The mixed structure has
# three elements and a vacancy, so its chunks differ in species and edge count. The last case is
# one atom without edges in 4 chunks, so three of them hold no atom.
function threaded_cases()
    cu = cu_bench(2)
    P, C = Matrix(cu.positions'), Matrix(cu.cell')
    keep = [i for i in axes(P, 2) if i != 5]
    mixed = (P[:, keep], C, [(29, 28, 13)[mod1(i, 3)] for i in eachindex(keep)])
    atom = (zeros(3, 1), Matrix(20.0I, 3, 3), [29])
    cases = []
    for T in (Float64, Float32)
        conv((P, C, Z)) = (Matrix{T}(P), Matrix{T}(C), Z)
        for nchunks in (1, 2, 3, 4)
            push!(cases, ("cu_bench(2)", T, nchunks, conv((P, C, cu.atomic_numbers))...))
        end
        push!(cases, ("mixed", T, 3, conv(mixed)...))
        push!(cases, ("one atom", T, 4, conv(atom)...))
    end
    return cases
end

# The receiver chunks of the threaded evaluations of the LAMMPS reference structures and of the
# finite-difference checks.
const REFERENCE_CHUNKS = 3

# The finite-difference checks: (structure, atoms), every Cartesian component of each atom, and the
# step. Atom 2 of multi_element is H, where the ZBL pair term is active.
const FD_ATOMS = (("cu_vacancy", (1, 7)), ("multi_element", (2,)))
const FD_STEP = 1.0e-4

# The chunk counts of the first-evaluation allocation rows.
const FIRST_CALL_CHUNKS = (2, 4)

# One more chunk than the four threads of the child give workers.
const TOO_MANY_CHUNKS = 5

hexbits(x::AbstractFloat) = string(reinterpret(Unsigned, x); base = 16)
hexbits(A::AbstractArray) = join(map(hexbits, vec(A)), ",")
frombits(::Type{T}, s::AbstractString) where {T} = reinterpret(T, parse(Base.uinttype(T), s; base = 16))
frombits(::Type{T}, s::AbstractString, dims) where {T} =
    reshape(T[frombits(T, x) for x in split(s, ',') if !isempty(x)], dims)

# A threaded evaluation on a workspace of its own, whose workers are stopped after it.
function threaded_forces(m::MACEModel{T}, P, C, Z, nchunks) where {T}
    nl = neighbor_list(P, C, m.r_max)
    n = nl.n_atoms
    ws = MACEWorkspace{T}(m, n, nl.n_edges; nchunks, elements = Z)
    tc = ThreadedChunks(ws)
    r = mace_energy_forces!(MACEResult{T}(n), ws, m, P, C, Z, nl, tc)
    close(tc)
    return r
end

# The bytes the first evaluation with a new `ThreadedChunks` allocates. Its constructor starts the
# workers, so with OpenBLAS there are none; with PureBLAS there is each worker's task-local
# matrix-product scratch. The `@allocated` is inside this function, so the caller's dispatch is not
# charged to the callee. It returns the bytes of the first evaluation, and of the first with a
# `ThreadedChunks` made after `close` of the one before.
function first_call_bytes(m::MACEModel{T}, P, C, Z, nchunks, energy_only::Bool) where {T}
    nl = neighbor_list(P, C, m.r_max)
    n = nl.n_atoms
    ws = MACEWorkspace{T}(m, n, nl.n_edges; nchunks, elements = Z)
    res = MACEResult{T}(n)
    evaluate(tc) = energy_only ? mace_energy!(res, ws, m, P, C, Z, nl, tc) : mace_energy_forces!(res, ws, m, P, C, Z, nl, tc)
    tc = ThreadedChunks(ws)
    first = @allocated evaluate(tc)
    close(tc)
    tc = ThreadedChunks(ws)
    restart = @allocated evaluate(tc)
    close(tc)
    return (first, restart)
end

function child_main(checkpoint, blas)
    BLAS.set_num_threads(1)
    if blas == "pureblas"
        pb = Base.require(Main, :PureBLAS)
        Base.invokelatest(pb.activate)
        Base.invokelatest(pb.is_active) || error("PureBLAS did not become active")
        BLAS.set_num_threads(1)
        println("PUREBLAS_THREADS\t", Base.invokelatest(pb.get_num_threads))
    end
    println("NTHREADS\t", Threads.nthreads())
    ck = load_mace_checkpoint(checkpoint)
    models = Dict(T => MACEModel{T}(ck) for T in (Float64, Float32))
    for (k, (_, T, nchunks, P, C, Z)) in enumerate(threaded_cases())
        m = models[T]
        nl = neighbor_list(P, C, m.r_max)
        n = nl.n_atoms
        ws = MACEWorkspace{T}(m, n, nl.n_edges; nchunks, elements = Z)
        tc = ThreadedChunks(ws)
        r = mace_energy_forces!(MACEResult{T}(n), ws, m, P, C, Z, nl, tc)
        r2 = mace_energy_forces!(MACEResult{T}(n), ws, m, P, C, Z, nl, tc)
        same = all(f -> isequal(getfield(r, f), getfield(r2, f)), fieldnames(MACEResult))
        # The runtime occasionally adds an entry to its method cache when a thread first runs a
        # function in a task (up to 192 bytes seen); the least of five evaluations leaves it out.
        bytes = minimum(_ -> @allocated(mace_energy_forces!(r2, ws, m, P, C, Z, nl, tc)), 1:5)
        re = mace_energy!(MACEResult{T}(n), ws, m, P, C, Z, nl, tc)
        bytes_energy = minimum(_ -> @allocated(mace_energy!(re, ws, m, P, C, Z, nl, tc)), 1:5)
        close(tc)
        println(
            "CASE\t", k, "\t", hexbits(r.energy), "\t", hexbits(r.node_energies), "\t", hexbits(r.forces), "\t",
            hexbits(r.virial), "\t", hexbits(r.stress), "\t", hexbits(re.energy), "\t", same, "\t", bytes, "\t", bytes_energy
        )
    end
    cu = cu_bench(2)
    # Compiles the restart path, which no earlier case runs, so that its bytes are not counted.
    for T in (Float64, Float32), energy_only in (false, true)
        first_call_bytes(models[T], Matrix{T}(cu.positions'), Matrix{T}(cu.cell'), cu.atomic_numbers, 2, energy_only)
    end
    for T in (Float64, Float32), nchunks in FIRST_CALL_CHUNKS
        P, C = Matrix{T}(cu.positions'), Matrix{T}(cu.cell')
        forces = first_call_bytes(models[T], P, C, cu.atomic_numbers, nchunks, false)
        energy = first_call_bytes(models[T], P, C, cu.atomic_numbers, nchunks, true)
        println("FIRST\t", T, "\t", nchunks, "\t", forces[1], "\t", energy[1], "\t", forces[2], "\t", energy[2])
    end
    let m = models[Float64], P = Matrix(cu.positions'), C = Matrix(cu.cell')
        nl = neighbor_list(P, C, m.r_max)
        ws = MACEWorkspace{Float64}(m, nl.n_atoms, nl.n_edges; nchunks = TOO_MANY_CHUNKS, elements = cu.atomic_numbers)
        msg = try
            close(ThreadedChunks(ws))
            "no error"
        catch err
            sprint(showerror, err)
        end
        println("LIMIT\t", msg)
    end
    m = models[Float64]
    structures = reference_structures()
    for s in structures
        r = threaded_forces(m, Matrix(s.positions'), Matrix(s.cell'), s.atomic_numbers, REFERENCE_CHUNKS)
        println("LAMMPS\t", s.name, "\t", hexbits(r.energy), "\t", hexbits(r.forces), "\t", hexbits(r.virial))
    end
    for (name, atoms) in FD_ATOMS
        s = structures[findfirst(s -> s.name == name, structures)]
        P, C, Z = Matrix(s.positions'), Matrix(s.cell'), s.atomic_numbers
        F = threaded_forces(m, P, C, Z, REFERENCE_CHUNKS).forces
        for a in atoms, d in 1:3
            Pp = copy(P); Pp[d, a] += FD_STEP
            Pm = copy(P); Pm[d, a] -= FD_STEP
            Ep = threaded_forces(m, Pp, C, Z, REFERENCE_CHUNKS).energy
            Em = threaded_forces(m, Pm, C, Z, REFERENCE_CHUNKS).energy
            println("FD\t", name, "\t", a, "\t", d, "\t", hexbits(F[d, a]), "\t", hexbits(Ep), "\t", hexbits(Em))
        end
    end
    return
end

if abspath(PROGRAM_FILE) == @__FILE__
    child_main(ARGS[1], get(ARGS, 2, "openblas"))
end
