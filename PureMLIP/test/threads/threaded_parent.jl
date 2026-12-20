# The checks of the output of `threaded_child.jl`, shared by the items that run it with OpenBLAS and
# with PureBLAS. The serial evaluations here use the BLAS of the test process, which must be the
# child's. `lammps` is the LAMMPS-MACE reference `mpa0_f64` as `LammpsReference.load` returns it,
# and `structure` is `LammpsReference.structure`.
using Test, LinearAlgebra, PureMLIP

# The bytes the first evaluation with a new `ThreadedChunks` allocates, and the first with one made
# after `close` of the one before, for `mace_energy_forces!` and `mace_energy!`, on cu_bench(2)
# with 4 threads (see docs/src/model.md).
#
# OpenBLAS: none, on every platform; the constructor of the `ThreadedChunks` starts the workers.

# PureBLAS: the scratch each worker retains is the same every time, but the total of an
# evaluation with `mace_energy_forces!` varies between processes (Float64, 4 chunks: 23.4 to 37.6
# MB; 8 chunks: 31.4 to 45.1 MB). These are the largest totals seen by (precision, entry, chunks),
# for the first evaluation and the one after `close`, over 8 processes of the child; the gate is
# 1.4 times them
# for `mace_energy_forces!` and 1.5 times for `mace_energy!`, whose totals did not vary, and at
# least 512 KiB, which shows the scratch was allocated. The range is a stand-in for an exact
# figure while PureBLAS keeps its scratch per task.
const PUREBLAS_LARGEST = Dict(
    (Float64, :forces, 2) => 12_138_688, (Float64, :forces, 4) => 37_570_144, (Float64, :forces, 8) => 45_137_120,
    (Float32, :forces, 2) => 6_072_848, (Float32, :forces, 4) => 17_864_288, (Float32, :forces, 8) => 15_672_048,
    (Float64, :energy, 2) => 1_652_896, (Float64, :energy, 4) => 4_212_224, (Float64, :energy, 8) => 8_446_480,
    (Float32, :energy, 2) => 829_600, (Float32, :energy, 4) => 2_135_552, (Float32, :energy, 8) => 4_203_024,
)
const PUREBLAS_MIN = 512 * 1024

# Whether the figures above were measured on this platform.
const MEASURED_PLATFORM = Sys.isapple() && Sys.ARCH === :aarch64


function check_pureblas_bytes(bytes, T, entry, nchunks)
    largest = PUREBLAS_LARGEST[(T, entry, nchunks)]
    return if MEASURED_PLATFORM
        @test PUREBLAS_MIN <= bytes <= ceil(Int, (entry === :forces ? 1.4 : 1.5) * largest)
    else
        @test bytes <= 2 * largest
    end
end

function check_threaded_child(lines, ck, lammps, structure; pureblas::Bool = false)
    @test any(==("NTHREADS\t4"), lines)
    rows(tag) = [f for f in (split(l, '\t') for l in lines) if f[1] == tag]
    cases = threaded_cases()
    case_rows = Dict(parse(Int, f[2]) => f for f in rows("CASE"))
    @test sort(collect(keys(case_rows))) == eachindex(cases)
    models = Dict(T => MACEModel{T}(ck) for T in (Float64, Float32))
    for (k, (name, T, nchunks, P, C, Z)) in enumerate(cases)
        f = case_rows[k]
        m = models[T]
        nl = neighbor_list(P, C, m.r_max)
        n = nl.n_atoms
        r = mace_energy_forces!(MACEResult{T}(n), MACEWorkspace{T}(m, n, nl.n_edges; nchunks, elements = Z), m, P, C, Z, nl)
        @testset "$name, $T, $nchunks chunks" begin
            @test frombits(T, f[3]) == r.energy
            @test frombits(T, f[4], n) == r.node_energies
            @test frombits(T, f[5], (3, n)) == r.forces
            @test frombits(T, f[6], (3, 3)) == r.virial
            @test frombits(T, f[7], (3, 3)) == r.stress
            @test frombits(T, f[8]) == r.energy           # mace_energy! with a ThreadedChunks
            @test f[9] == "true"                           # a second threaded evaluation, same bits
            # The constructor of the ThreadedChunks started the workers; evaluations hand them
            # their phases through condition variables of the OS and allocate nothing.
            @test parse(Int, f[10]) == 0                   # mace_energy_forces!
            @test parse(Int, f[11]) == 0                   # mace_energy!
            if name == "one atom"
                @test nl.n_edges == 0
                @test r.energy == m.e0[findfirst(==(29), m.z_table)]   # no edges: E0 exactly
                @test r.forces == zeros(T, 3, 1) && r.virial == zeros(T, 3, 3)
            else
                ref = mace_energy_forces!(MACEResult{T}(n), MACEWorkspace{T}(m, n, nl.n_edges; elements = Z), m, P, C, Z, nl)
                # Rounding bound 10·eps(T)·N relative to the largest magnitude of each quantity,
                # with N = 1280 the largest inner dimension of any matrix product in the model.
                tol = 10 * eps(T) * 1280
                @test abs(r.energy - ref.energy) <= tol * abs(ref.energy)
                @test maximum(abs, r.node_energies - ref.node_energies) <= tol * maximum(abs, ref.node_energies)
                @test maximum(abs, r.forces - ref.forces) <= tol * maximum(abs, ref.forces)
                @test maximum(abs, r.virial - ref.virial) <= tol * maximum(abs, ref.virial)
            end
        end
    end
    first_rows = rows("FIRST")
    @test length(first_rows) == 2 * length(FIRST_CALL_CHUNKS)
    for f in first_rows
        T, nchunks = f[2] == "Float64" ? Float64 : Float32, parse(Int, f[3])
        @testset "first evaluation, $T, $nchunks chunks" begin
            rows_bytes = ((:forces, parse(Int, f[4]), parse(Int, f[6])), (:energy, parse(Int, f[5]), parse(Int, f[7])))
            for (entry, first_bytes, restart_bytes) in rows_bytes
                if pureblas
                    check_pureblas_bytes(first_bytes, T, entry, nchunks)
                    check_pureblas_bytes(restart_bytes, T, entry, nchunks)
                else
                    @test first_bytes == 0
                    @test restart_bytes == 0
                end
            end
        end
    end
    # Five chunks under four threads: the constructor names the bound and the thread counts.
    @test [f[2] for f in rows("LIMIT")] == [
        "ArgumentError: model: 5 receiver chunks need 4 worker threads besides the calling one, and 3 are free: Julia runs 4 default threads, the calling task holds 1 and other ThreadedChunks hold 0. Use at most 4 chunks, or start Julia with more threads (-t)",
    ]
    # The LAMMPS-MACE references, with the targets of "forces and virial match LAMMPS-MACE".
    lammps_rows = rows("LAMMPS")
    @test length(lammps_rows) == length(lammps["structures"])
    for f in lammps_rows
        s = structure(lammps, f[2])
        n = length(s.atomic_numbers)
        @testset "LAMMPS $(f[2])" begin
            @test abs(frombits(Float64, f[3]) - s.energy) <= 1.0e-6
            @test maximum(abs, frombits(Float64, f[4], (3, n)) - s.forces; init = 0.0) <= 1.0e-6
            @test maximum(abs, frombits(Float64, f[5], (3, 3)) - s.virial) <= 1.0e-6
        end
    end
    # Forces against central differences of the threaded energy. Measured margin: the largest
    # |F + ΔE/2h| over these nine components is 5.2e-7 eV/Å
    # (multi_element atom 2, x; the others are below 1e-8); tol_fd is 19 times that.
    fd_rows = rows("FD")
    @test length(fd_rows) == sum(((_, atoms),) -> 3 * length(atoms), FD_ATOMS)
    tol_fd = 1.0e-5
    for f in fd_rows
        F, Ep, Em = frombits(Float64, f[5]), frombits(Float64, f[6]), frombits(Float64, f[7])
        @test abs(F + (Ep - Em) / (2 * FD_STEP)) <= tol_fd
    end
    return nothing
end
