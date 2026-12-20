# Point counts and the time of the exchange-correlation energy and potential on the atomic grids of
# Mura-Knowles level 1, nwchem_default, sg2_like and sg3_like, for water, the O2 triplet and benzene in
# 6-31G with the converged Hartree-Fock density (restricted, unrestricted for O2) and each method of the
# reference set. The method's own XC spec is timed; for a double hybrid that is its Kohn-Sham part.
# One process; the rounds interleave the grids, and each round takes the median of its Chairmarks samples
# (one evaluation each); the report is the median over the rounds, with the raw per-round medians kept in
# the output file, one JSON line per cell. The grid set `tuned` times benzene on sg2_like and sg3_like and on
# the same grids with the full rule (302 or 590 points) replaced by the tuned rule of bench/grid_fit/tuned_rules.jl.
#
# Usage: julia --project=QuantumEngine/bench -t N bench/grid_xc_time.jl OUT.jsonl [ROUNDS [pruned|tuned]]
# Run through `xcjob submit --timing`; N workers evaluate the XC batches.

include(joinpath(@__DIR__, "common.jl"))
using QuantumEngine: build_basis, Atom, Molecule
using QuantumEngine.IO: read_xyz
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK, SCFOptions, total_density,
    alpha_density, beta_density
using QuantumEngine.DFT: DFT, build_grid, AtomicGridSpec, grid_level_spec, nwchem_default, sg2_like_specs, sg3_like_specs,
    resolve_functional, XCWorkspace, xc_energy_potential!, ShellPartition, DE2Radial
using Printf

const METHODS = (:lda, :pbe, :blyp, :b3lyp, :pbe0, :b2plyp, :dsd_pbep86, :tpss)
const ORACLE_INPUTS = joinpath(pkgdir(QuantumEngine), "test", "oracle", "inputs")

med(v) = (s = sort(v); s[cld(length(s), 2)])

# The geometries of test/reference/dft: water examples/h2o_631g_sp.inp, O2 examples/o2_triplet.inp (Å),
# benzene examples/benzene.xyz.
function molecule(name)
    name == "water" && return Molecule(
        [
            Atom("O", [0.0, 0.0, 0.1173] .* ANGSTROM_TO_BOHR), Atom("H", [0.0, 0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
            Atom("H", [0.0, -0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
        ]
    )
    name == "o2" && return Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("O", [1.208, 0.0, 0.0] .* ANGSTROM_TO_BOHR)]; multiplicity = 3)
    name == "benzene" && return Molecule(only(open(read_xyz, joinpath(ORACLE_INPUTS, "examples", "benzene.xyz"))).atoms)
    throw(ArgumentError("grid_xc_time: unknown molecule $name"))
end

# Densities of the converged Hartree-Fock run: (P,) restricted, (Pα, Pβ) unrestricted.
function densities(mol, bs)
    opts = SCFOptions(energy_tol = 1.0e-10)
    if mol.multiplicity == 1
        return (total_density(run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = opts)),)
    end
    res = run_scf(UnrestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = opts)
    return (alpha_density(res), beta_density(res))
end

evaluate!(V, ws, P::Tuple{Any}) = xc_energy_potential!(V[1], ws, P[1])
evaluate!(V, ws, P::Tuple{Any, Any}) = xc_energy_potential!(V[1], V[2], ws, P[1], P[2])

# The SG-like table with its full rule `parent` replaced by the rule of `order` points on the same shells.
function replaced_specs(table, nradial, parent, order)
    specs = Dict{Int, AtomicGridSpec}()
    for (Z, (a, runs)) in table
        r2 = [(o == parent ? order : o, c) for (o, c) in runs]
        specs[Z] = AtomicGridSpec(nradial, order; pruning = ShellPartition(Symbol(:replaced_, order), r2), radial = DE2Radial(nradial, a))
    end
    return specs
end

const PRUNED_GRIDS = (
    "mk_level1" => grid_level_spec(1), "nwchem_default" => AtomicGridSpec(75, 434; pruning = nwchem_default()),
    "sg2_like" => sg2_like_specs(), "sg3_like" => sg3_like_specs(),
)

# The SG-like grids and the same with the tuned rules of bench/grid_fit/tuned_rules.jl; built after
# `register_tuned_rules!()`.
tuned_grids() = (
    "sg2_like" => sg2_like_specs(), "sg2_tuned218" => replaced_specs(DFT.SG2_LIKE_TABLE, 75, 302, 218),
    "sg3_like" => sg3_like_specs(), "sg3_tuned458" => replaced_specs(DFT.SG3_LIKE_TABLE, 99, 590, 458),
)

function time_molecule(io, molname, rounds, nworkers, grids)
    mol = molecule(molname)
    bs = build_basis(mol, "6-31g")
    P = densities(mol, bs)
    V = map(_ -> zeros(bs.nao, bs.nao), P)
    built = [(name, build_grid(mol, bs, spec; nworkers)) for (name, spec) in grids]
    for method in METHODS
        spec = resolve_functional(Val(method), Float64)
        times = Dict(name => Float64[] for (name, _) in built)
        for round in 1:rounds, (name, g) in built
            ws = XCWorkspace{Float64}(spec, g, bs; nworkers)
            try
                evaluate!(V, ws, P)
                b = @be evaluate!(V, ws, P) evals = 1 samples = 20 seconds = Inf
                push!(times[name], med([s.time for s in b.samples]))
            finally
                close(ws)
            end
        end
        for (name, g) in built
            t = med(times[name])
            @printf("%-8s %-11s %-16s %8d points  XC %9.3f ms (median of %d rounds)\n", molname, method, name, size(g.points, 2), 1.0e3 * t, rounds)
            println(io, "{\"mol\":\"", molname, "\",\"method\":\"", method, "\",\"grid\":\"", name, "\",\"points\":", size(g.points, 2), ",\"threads\":", nworkers, ",\"median_s\":", t, ",\"rounds_s\":", times[name], "}")
        end
        flush(io)
    end
    return nothing
end

function main(out, rounds, set)
    nworkers = Threads.nthreads()
    molecules, grids = if set == "pruned"
        ("water", "o2", "benzene"), PRUNED_GRIDS
    elseif set == "tuned"
        include(joinpath(@__DIR__, "grid_fit", "tuned_rules.jl"))
        Base.invokelatest(register_tuned_rules!)
        ("benzene",), tuned_grids()
    else
        throw(ArgumentError("grid_xc_time: the grid set is pruned or tuned, not $set"))
    end
    open(out, "w") do io
        for molname in molecules
            time_molecule(io, molname, rounds, nworkers, grids)
        end
    end
    return nothing
end

main(ARGS[1], length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 7, length(ARGS) >= 3 ? ARGS[3] : "pruned")
