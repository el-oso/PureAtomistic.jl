# Acceptance runs of the open-shell SCF on the Cu and Zn cluster models, one run per process.
#
#     julia --project=bench -t 4 bench/acceptance/open_shell.jl <case> <variant> [<key>=<value> ...]
#
# Cases: `cu2_triplet`, `cu2_singlet` (broken symmetry, spin +1 on the first Cu and -1 on the second),
# `zn4o` (`bench/acceptance/inputs/<case>.inp`). Variants: `uhf`, `rohf`, `rhf` (Hartree-Fock) and `uks`,
# `roks`, `rks` (Kohn-Sham with PBE). Options:
#     jk=packed|direct      the J and K path (packed by default; `direct` for Zn4O, whose in-core store does not fit)
#     newton=<x>            `newton_below` of the open-shell Hartree-Fock runs (1e-2 by default; RHF and Kohn-Sham runs take none)
#     grid=770              a 75-shell, 770-point atomic grid for the Kohn-Sham runs (default: grid level 1)
#     start=770             the Kohn-Sham run starts from its own converged density on the 770-point grid
#     stab=1                the stability analysis of the converged Hartree-Fock state
#     probe=<n>             cancel the run after `n` iterations (n >= 2); prints the seconds to the first iteration,
#                           the seconds per later iteration and the peak memory
# The start is the superposition of atomic densities with M2+ on every Cu and Zn (the configuration table has no
# anions), spin +1 / +1 on the Cu atoms of the triplet and +1 / -1 on those of the singlet; the restricted open-shell
# runs use the default guess because the superposition refuses them. The thresholds are `energy_tol = 1e-8` and the
# defaults derived from it. Prints one TOML table.
using QuantumEngine
using QuantumEngine: Basis, Integrals, Input
using QuantumEngine.SCF: SCFOptions, run_scf, UnrestrictedReference, RestrictedReference, RestrictedOpenReference,
    HartreeFock, KohnSham, DirectJK, PackedJK, SADGuess, DefaultGuess, DensityGuess, spin_contamination, stability
using QuantumEngine.DFT: resolve_functional, grid_level_spec, AtomicGridSpec
using QuantumEngine.IO: Logger, Normal, Silent
using QuantumEngine.Errors: SCFNotConverged
using Printf

const INPUTS = joinpath(@__DIR__, "inputs")

function shell_population(P, S, bs, a, l)
    n = 0.0
    for sh in bs.shells
        (sh.atom == a && sh.l == l) || continue
        for i in Basis.ao_range(sh)
            n += sum(P[i, j] * S[i, j] for j in axes(P, 2))
        end
    end
    return n
end

# A log sink that stamps the time of each finished `SCF iter` line and sets `cancel` after `limit` of them.
mutable struct IterClock <: IO
    limit::Int
    cancel::Threads.Atomic{Bool}
    line::Vector{UInt8}
    stamps::Vector{Float64}
end
IterClock(limit, cancel) = IterClock(limit, cancel, UInt8[], Float64[])
function Base.write(c::IterClock, b::UInt8)
    if b == UInt8('\n')
        if startswith(String(copy(c.line)), "SCF iter")
            push!(c.stamps, time())
            length(c.stamps) >= c.limit && (c.cancel[] = true)
        end
        empty!(c.line)
    else
        push!(c.line, b)
    end
    return 1
end
function Base.unsafe_write(c::IterClock, p::Ptr{UInt8}, n::UInt)
    for i in 1:n
        write(c, unsafe_load(p, i))
    end
    return n
end

const REFERENCES = Dict(
    "uhf" => UnrestrictedReference(), "uks" => UnrestrictedReference(),
    "rohf" => RestrictedOpenReference(), "roks" => RestrictedOpenReference(),
    "rhf" => RestrictedReference(), "rks" => RestrictedReference(),
)

function run_case(case, variant, opts)
    haskey(REFERENCES, variant) || error("open_shell: unknown variant '$variant'")
    kohn_sham = variant in ("uks", "roks", "rks")
    inp = Input.parse_inp(read(joinpath(INPUTS, case * ".inp"), String); source = case * ".inp").input
    mol = Input.molecule(inp)
    bs = Basis.build_basis(mol, inp.basis)
    S = Integrals.overlap(bs)
    ref = REFERENCES[variant]
    jk = get(opts, "jk", "packed") == "direct" ? DirectJK() : PackedJK()
    grid = get(opts, "grid", "") == "770" ? AtomicGridSpec(75, 770) : grid_level_spec(1)
    method = kohn_sham ? KohnSham(resolve_functional(Val(:pbe), Float64), jk; grid) : HartreeFock(jk)
    metals = [i for (i, at) in enumerate(mol.atoms) if at.symbol in ("Cu", "Zn")]
    charges = [at.symbol in ("Cu", "Zn") ? 2 : 0 for at in mol.atoms]
    spins = zeros(Int, length(mol.atoms))
    if startswith(case, "cu2")
        cus = [i for (i, at) in enumerate(mol.atoms) if at.symbol == "Cu"]
        spins[cus[1]] = 1
        spins[cus[2]] = case == "cu2_singlet" ? -1 : 1
    end
    guess = ref isa RestrictedOpenReference ? DefaultGuess() : SADGuess(; charges, spins)
    open_shell = !(ref isa RestrictedReference)
    newton = kohn_sham || !open_shell ? 0.0 : parse(Float64, get(opts, "newton", "1e-2"))
    probe = parse(Int, get(opts, "probe", "0"))
    verbose = Logger(stdout, devnull; verbosity = Normal)
    quiet = Logger(devnull, devnull; verbosity = Silent)
    # One worker per thread on the direct path (the in-core path runs serially); the in-core store of
    # Cu2(HCOO)4 (5.5 GB) must fit the limit.
    mkopts(n) = SCFOptions{Float64}(;
        energy_tol = 1.0e-8, max_iterations = n, newton_below = newton, nworkers = jk isa DirectJK ? Threads.nthreads() : 1,
        memory_limit_bytes = 7_500_000_000,
    )
    @printf("[[run]]\ncase = %s\nvariant = %s\nnao = %d\nthreads = %d\njk = %s\n", case, variant, bs.nao, Threads.nthreads(), nameof(typeof(jk)))
    flush(stdout)
    if probe > 0
        # The run is cancelled after `probe` logged iterations; the clock stamps each iteration line.
        cancel = Threads.Atomic{Bool}(false)
        clock = IterClock(probe, cancel)
        t0 = time()
        try
            run_scf(ref, mol, bs, method; options = mkopts(200), guess, S, logger = Logger(clock, devnull; verbosity = Normal), cancel)
        catch e
            e isa QuantumEngine.Errors.SCFCancelled || rethrow()
        end
        s = clock.stamps .- t0
        @printf("seconds_to_iteration_1 = %.1f\n", s[1])
        @printf("seconds_per_iteration = %.1f\nprobe_iterations = %d\n", (s[end] - s[1]) / (length(s) - 1), length(s))
        @printf("peak_rss_mib = %.0f\n\n", Sys.maxrss() / 2^20)
        return
    end
    if get(opts, "start", "") == "770"
        # The start is the converged density of the same run on the 770-point grid.
        method770 = KohnSham(resolve_functional(Val(:pbe), Float64), jk; grid = AtomicGridSpec(75, 770))
        r770 = run_scf(ref, mol, bs, method770; options = mkopts(400), guess, S, logger = quiet)
        @printf("start_grid_770_iterations = %d\nstart_grid_770_energy = %.10f\n", r770.iterations, r770.energy)
        guess = DensityGuess(r770.density, r770.mo_coefficients, r770.occupations)
    end
    t0 = time()
    try
        res = run_scf(ref, mol, bs, method; options = mkopts(200), guess, S, logger = verbose)
        @printf("converged = true\niterations = %d\nenergy = %.10f\n", res.iterations, res.energy)
        @printf("final_commutator = %.3e\nscf_wall_seconds = %.1f\n", res.history[end].commutator, time() - t0)
        ref isa RestrictedReference || @printf("s2_excess = %.6f\n", spin_contamination(res, S))
        P = sum(res.density)
        for a in metals
            @printf("d_population_atom%d = %.4f\n", a, shell_population(P, S, bs, a, 2))
        end
        if get(opts, "stab", "0") == "1"
            try
                rep = stability(res, mol, bs, method; options = mkopts(200))
                @printf("stable = %s\nlowest_eigenvalue = %.6e\nstability_products = %d\n", rep.stable, minimum(rep.eigenvalues), rep.products)
            catch e
                e isa QuantumEngine.Errors.NumericalError || rethrow()
                @printf("stable = \"not decided\"\nstability_message = %s\n", repr(sprint(showerror, e)))
            end
        end
    catch e
        e isa SCFNotConverged || rethrow()
        @printf("converged = false\nmessage = %s\n", replace(repr(sprint(showerror, e)), "\\\$" => "\$"))
    end
    @printf("wall_seconds = %.1f\npeak_rss_mib = %.0f\n\n", time() - t0, Sys.maxrss() / 2^20)
    return
end

run_case(ARGS[1], ARGS[2], Dict(split(a, "="; limit = 2) |> p -> p[1] => p[2] for a in ARGS[3:end]))
