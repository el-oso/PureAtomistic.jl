# The QuantumEngine arm of the solvation rows of `oracle_gate.jl`, with the oracle's C-PCM defaults
# (ε 78.39, Bondi radii times 1.2, 110 points per sphere, the hard cavity).

using QuantumEngine.SCF: SolvationOptions, WithSolvation
using QuantumEngine.Solvation: CavityOptions, build_cavity, CPCM, solve_charges!, solvation_workspace, solvation_fock!, solvation_gradient!, surface_areas, surface_area_gradient!, AreaWorkspace
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.Integrals: PotentialWorkspace

# The oracle's SMD radii (Å) of the elements of the cases, and its Å per bohr (solvation/smd.rs:24, :358-388).
const ORACLE_SMD_RADII = Dict("H" => 1.2, "C" => 1.85, "O" => 1.52)
const ORACLE_ANGSTROM_PER_BOHR = 0.529177249

"""
    solvation_kernel(kernel, mol, bs, P, S, H, conv, threads, reps) -> (min_ns, median_ns, count, checks)

Time the QuantumEngine kernel `kernel` of `QE_SOLVATION_KERNELS`; `count` is the number of surface points.

- `pcm_setup`: the cavity, its matrix and the factorization. The check is the total charge at unit
  potential, `Σ_ij B_ij` of the oracle's `B = −f A⁻¹`.
- `pcm_first`: the potential integrals of every point, the potential of the density `P` and the charges;
  the check is the solvation energy.
- `pcm_iter`: with the integrals in core, the potential, the charges and the Fock contribution; the check
  is its sum of squares.
- `g_pcm`: the gradient of the solvation energy at `P`, the charges solved for in each call; the check is
  its sum of squares.
- `sasa`: the exposed areas of the hard cut on the oracle's SMD radii plus its probe of 0.4 Å; `count` is the number of
  atoms, the check the total area with the oracle's 0.529177249 Å per bohr.
- `cds_gradient`: the analytic gradient of `Σ_k σ_k A_k` for the smooth areas of the same spheres.
- `scf_pcm`: one whole restricted Hartree–Fock run from the given `S` and `H`; the check is its energy.
"""
function solvation_kernel(kernel::AbstractString, mol, bs, P, S, H, conv::Float64, threads::Int, reps::Int)
    if kernel in ("sasa", "cds_gradient")
        radii = [ORACLE_SMD_RADII[a.symbol] + 0.4 for a in mol.atoms] ./ ORACLE_ANGSTROM_PER_BOHR
        natom = length(radii)
        if kernel == "sasa"
            local A
            mn, md = time_calls(() -> (A = surface_areas(mol, radii, 110)), reps)
            return mn, md, natom, (; check = sum(A) * (ORACLE_ANGSTROM_PER_BOHR * ANGSTROM_TO_BOHR)^2)
        end
        ws = AreaWorkspace(110, natom, Float64)
        G, σ = zeros(natom, 3), ones(natom)
        mn, md = time_calls(() -> (fill!(G, 0.0); surface_area_gradient!(G, σ, mol, radii, ws)), reps)
        return mn, md, natom, (; check = sum_squares(G))
    end
    cavity = CavityOptions()
    setup() = CPCM(build_cavity(mol, cavity), 78.39; nworkers = threads)
    pcm = setup()
    n = length(pcm.q)
    F = zeros(bs.nao, bs.nao)
    if kernel == "pcm_setup"
        local p
        mn, md = time_calls(() -> (p = setup()), reps)
        solve_charges!(p, ones(n))
        return mn, md, n, (; check = sum(p.q))
    elseif kernel == "pcm_first"
        local E
        mn, md = time_calls(reps) do
            ws = solvation_workspace(pcm, bs; nworkers = threads)
            E = solvation_fock!(F, pcm, bs, P, mol, ws)
        end
        return mn, md, n, (; check = E)
    elseif kernel == "pcm_iter"
        ws = solvation_workspace(pcm, bs; nworkers = threads)
        mn, md = time_calls(() -> (fill!(F, 0.0); solvation_fock!(F, pcm, bs, P, mol, ws)), reps)
        return mn, md, n, (; check = sum_squares(F))
    elseif kernel == "g_pcm"
        G = zeros(length(mol.atoms), 3)
        ws = PotentialWorkspace(bs, n; nworkers = threads, memory_limit_bytes = 0)
        try
            mn, md = time_calls(() -> (fill!(G, 0.0); solvation_gradient!(G, pcm, bs, P, mol, ws)), reps)
            return mn, md, n, (; check = sum_squares(G))
        finally
            close(ws)
        end
    elseif kernel == "scf_pcm"
        method = WithSolvation(HartreeFock(PackedJK()), SolvationOptions(; model = :cpcm, cavity))
        options = SCFOptions(energy_tol = conv, nworkers = threads)
        local r
        mn, md = time_calls(() -> (r = run_scf(RestrictedReference(), mol, bs, method; options, S, H)), reps)
        return mn, md, n, (; check = r.energy, iterations = r.iterations)
    end
    throw(ArgumentError("bench: unknown solvation kernel $kernel"))
end
