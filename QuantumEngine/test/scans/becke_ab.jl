# One arm of the A/B of the Becke weight-derivative contraction (`test/scans/becke_ab.sh` runs the
# arms in interleaved fresh processes): on water and benzene (`bench/oracle_cases`), 1000 points in
# the box of the nuclei grown by 4 bohr, each with a random host among the atoms whose weight there is
# at least 1e-14, the per-call times of `becke_weights!` and `becke_weight_gradient_contract!`
# (Chairmarks, one evaluation per sample, 200 samples). Prints one line per
# molecule, `mol <name> weights_ns <median> contract_ns <median>` (per call), and appends the raw
# per-call samples to the file `ARGS[1]`, each line headed by the label `ARGS[2]`. The module holds
# the computation; the file input and output stay at the top level of the script.
#
#     julia -t 1 --check-bounds=auto --project=QuantumEngine/bench \
#         QuantumEngine/test/scans/becke_ab.jl <samples file> <label>
module BeckeAB

    using StrictMode: @strict_policy
    using Random: Xoshiro
    using QuantumEngine: Molecule
    using QuantumEngine.IO: read_xyz
    using QuantumEngine.DFT: BeckeWorkspace, becke_weights!

    const NPTS = 1000
    const REPS = 200

    # The molecule of the xyz text `text` (Å, converted to bohr); the text holds one frame.
    function case_molecule(text::String, source::String)
        frames = read_xyz(IOBuffer(text); source)
        length(frames) == 1 || throw(ArgumentError("becke_ab: $source holds $(length(frames)) frames, not 1"))
        return Molecule(frames[1].atoms)
    end

    # The points, hosts and coefficients of the case: `c = q w_host` with `q` uniform in [-½, ½).
    function ab_case(mol::Molecule, seed::Int)
        N = length(mol.atoms)
        lo = fill(Inf, 3)
        hi = fill(-Inf, 3)
        for a in mol.atoms, q in 1:3
            lo[q] = min(lo[q], a.position[q] - 4)
            hi[q] = max(hi[q], a.position[q] + 4)
        end
        X = lo .+ (hi .- lo) .* rand(Xoshiro(seed), 3, NPTS)
        w = zeros(N, NPTS)
        becke_weights!(w, mol, X, BeckeWorkspace(mol))
        rng = Xoshiro(seed + 100)
        hosts = [rand(rng, findall(>=(1.0e-14), w[:, p])) for p in 1:NPTS]
        c = [(rand(rng) - 0.5) * w[hosts[p], p] for p in 1:NPTS]
        return X, hosts, c
    end

    function median_ns(v::Vector{Int})
        s = sort(v)
        n = length(s)
        return isodd(n) ? s[n ÷ 2 + 1] : (s[n ÷ 2] + s[n ÷ 2 + 1]) ÷ 2
    end

    @strict_policy (:typestable, :noboxing)

end

using Chairmarks: @be
using QuantumEngine.DFT: BeckeWorkspace, becke_weights!, becke_weight_gradient_contract!

if abspath(PROGRAM_FILE) == (@__FILE__)
    iszero(Base.JLOptions().check_bounds) || error("becke_ab: run with --check-bounds=auto")
    Threads.nthreads() == 1 || error("becke_ab: run with -t 1")
    open(ARGS[1], "a") do io
        for name in ("water", "benzene")
            path = joinpath(@__DIR__, "..", "..", "bench", "oracle_cases", name * ".xyz")
            mol = BeckeAB.case_molecule(read(path, String), path)
            N = length(mol.atoms)
            X, hosts, c = BeckeAB.ab_case(mol, 5)
            ws = BeckeWorkspace(mol)
            w = zeros(N, BeckeAB.NPTS)
            G = zeros(N, 3)
            bw = @be becke_weights!(w, mol, X, ws) evals = 1 samples = BeckeAB.REPS seconds = Inf
            bc = @be becke_weight_gradient_contract!(G, mol, X, hosts, c, ws) evals = 1 samples = BeckeAB.REPS seconds = Inf
            sw = [round(Int, s.time * 1.0e9) for s in bw.samples]
            sc = [round(Int, s.time * 1.0e9) for s in bc.samples]
            println("mol $name weights_ns $(BeckeAB.median_ns(sw)) contract_ns $(BeckeAB.median_ns(sc))")
            println(io, ARGS[2], " ", name, " weights ", join(sw, ","))
            println(io, ARGS[2], " ", name, " contract ", join(sc, ","))
        end
    end
end
