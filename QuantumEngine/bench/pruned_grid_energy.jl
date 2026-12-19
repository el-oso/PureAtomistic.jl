# Kohn-Sham energies of the reference set on the unpruned level-1 grid, nwchem_default, sg2_like, sg3_like
# and the unpruned limit grid, 6-31G, one JSON line per cell.
#
#   julia --project=QuantumEngine/bench QuantumEngine/bench/pruned_grid_energy.jl energies MOL OUT.jsonl METHOD,METHOD,... [GRID,GRID,...]
#   julia --project=QuantumEngine/bench QuantumEngine/bench/pruned_grid_energy.jl diag MOL OUT.jsonl
#
# MOL is water, o2 (triplet, unrestricted) or benzene. `energies` runs every method on every grid (or the
# listed ones); a cell whose SCF throws is written with its error text and no energy. `diag` separates the
# radial grid from the pruning: PBE energies and the electron-count error of the Hartree-Fock density on the
# unpruned and pruned grids with the Mura-Knowles and the double-exponential radial rules.

using QuantumEngine
using QuantumEngine: build_basis, Atom, Molecule
using QuantumEngine.IO: read_xyz
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.SCF: KohnSham, PackedJK, RestrictedReference, UnrestrictedReference, run_scf, SCFOptions, HartreeFock, DirectJK, total_density
using QuantumEngine.DFT: resolve_functional, AtomicGridSpec, grid_level_spec, nwchem_default, sg2_like_specs, sg3_like_specs,
    build_grid, DE2Radial, ShellPartition, AOBatch, evaluate_aos!, density!, batch_rho
using Printf

const OPTIONS = SCFOptions(energy_tol = 1.0e-10, max_iterations = 100)
const ORACLE_INPUTS = joinpath(pkgdir(QuantumEngine), "test", "oracle", "inputs")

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
    throw(ArgumentError("pruned_grid_energy: unknown molecule $name"))
end

grids() = (
    "level1" => grid_level_spec(1),
    "nwchem_default" => AtomicGridSpec(75, 434; pruning = nwchem_default()),
    "sg2_like" => sg2_like_specs(),
    "sg3_like" => sg3_like_specs(),
    "limit" => AtomicGridSpec(150, 770),
    "mk_75_434" => AtomicGridSpec(75, 434),    # the unpruned grid nwchem_default prunes
)

function ks_energy(mol, bs, method, spec)
    ref = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference()
    m = KohnSham(resolve_functional(Val(method), Float64), PackedJK(); grid = spec)
    return run_scf(ref, mol, bs, m; options = OPTIONS)
end

function energies(molname, out, methods, only_grids)
    mol = molecule(molname)
    bs = build_basis(mol, "6-31g")
    open(out, "w") do io
        for (gname, spec) in grids()
            gname in only_grids || continue
            npoints = size(build_grid(mol, bs, spec).points, 2)
            for method in methods
                t = @elapsed res = try
                    ks_energy(mol, bs, Symbol(method), spec)
                catch err
                    sprint(showerror, err)
                end
                if res isa String
                    @printf(io, "{\"mol\":\"%s\",\"method\":\"%s\",\"grid\":\"%s\",\"points\":%d,\"error\":\"%s\"}\n", molname, method, gname, npoints, escape_string(res))
                else
                    @printf(io, "{\"mol\":\"%s\",\"method\":\"%s\",\"grid\":\"%s\",\"points\":%d,\"energy\":%.15g,\"iterations\":%d,\"seconds\":%.3f}\n", molname, method, gname, npoints, res.energy, res.iterations, t)
                end
                flush(io)
            end
        end
    end
    return nothing
end

# ∫ρ over the grid for the total density P.
function electrons(mol, bs, spec, P)
    g = build_grid(mol, bs, spec)
    b = AOBatch{Float64}(bs.nao, g.max_batch)
    total = 0.0
    for (r, list) in zip(g.batches, g.shell_lists)
        evaluate_aos!(b, bs, g.points, r, list)
        density!(b, P)
        total += sum(g.weights[r] .* batch_rho(b, Val(1)))
    end
    return total
end

# Per element, the unpruned grid of `n` double-exponential shells and `order` points with the parameter `a` of
# the table, and the same with the Mura-Knowles radial rule and the table's angular partition.
function variants(table, name, n, order)
    Zs = (1, 6, 8)
    return (
        "$name: mk unpruned" => AtomicGridSpec(n, order),
        "$name: de2 unpruned" => Dict(Z => AtomicGridSpec(n, order; radial = DE2Radial(n, table[Z][1])) for Z in Zs),
        "$name: mk + partition" => Dict(Z => AtomicGridSpec(n, order; pruning = ShellPartition(Symbol(name), table[Z][2])) for Z in Zs),
        "$name: de2 + partition (as $name)" => name == "sg2_like" ? sg2_like_specs() : sg3_like_specs(),
    )
end

function diag(molname, out)
    mol = molecule(molname)
    mol.multiplicity == 1 || throw(ArgumentError("pruned_grid_energy: diag uses a restricted density, $molname has multiplicity $(mol.multiplicity)"))
    bs = build_basis(mol, "6-31g")
    P = total_density(run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10)))
    limit = ks_energy(mol, bs, :pbe, AtomicGridSpec(150, 770)).energy
    cells = (
        variants(QuantumEngine.DFT.SG2_LIKE_TABLE, "sg2_like", 75, 302)..., variants(QuantumEngine.DFT.SG3_LIKE_TABLE, "sg3_like", 99, 590)...,
        "level1" => grid_level_spec(1), "limit" => AtomicGridSpec(150, 770),
    )
    open(out, "w") do io
        for (name, spec) in cells
            npoints = size(build_grid(mol, bs, spec).points, 2)
            e = ks_energy(mol, bs, :pbe, spec).energy
            @printf(io, "{\"grid\":\"%s\",\"points\":%d,\"pbe_energy\":%.15g,\"pbe_error_vs_limit\":%.4e,\"electron_error\":%.4e}\n", name, npoints, e, e - limit, electrons(mol, bs, spec, P) - sum(a -> a.Z, mol.atoms))
            flush(io)
        end
    end
    return nothing
end

if ARGS[1] == "energies"
    energies(ARGS[2], ARGS[3], split(ARGS[4], ','), length(ARGS) >= 5 ? split(ARGS[5], ',') : first.(grids()))
elseif ARGS[1] == "diag"
    diag(ARGS[2], ARGS[3])
else
    throw(ArgumentError("pruned_grid_energy: the mode is energies or diag, not $(ARGS[1])"))
end
