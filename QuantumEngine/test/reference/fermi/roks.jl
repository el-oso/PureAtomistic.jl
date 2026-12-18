# Independent restricted open-shell Kohn-Sham (ROKS) energies, by direct minimization.
#
# Run from QuantumEngine/ with (optionally followed by case-name prefixes)
#   julia -t 3,0 --project=test/reference/fermi test/reference/fermi/roks.jl
# The ROKS energy is the unrestricted Kohn-Sham energy expression of the densities P_a = C_a C_a',
# P_b = C_b C_b' of one orthonormal orbital set C = C0 exp(K), minimized over the rotations K of
# rohf.jl (whose functions this script reuses): the classical terms (core, Coulomb and the exact
# exchange scaled by the functional's fraction) from libcint integrals through GaussianBasis, the
# exchange-correlation energy and potential from QuantumEngine's molecular grid, atomic orbitals
# and PureXC. The gradient of the classical terms and of tr(V_sigma P_sigma(x)) with the potential
# V_sigma held at the current rotation is one first-order directional derivative per rotation
# parameter on PureTaylor numbers. The exchange-correlation evaluation is shared with QuantumEngine:
# this reference checks the effective Fock operator and the SCF algorithm, not that evaluation.
# Writes the table `roks` of energies.toml next to this script.
import QuantumEngine
using Fermi, GaussianBasis, LinearAlgebra, Optim, Pkg, Printf, PureTaylor, TOML

include(joinpath(@__DIR__, "rohf.jl"))

using QuantumEngine.DFT: build_grid, AtomicGridSpec, XCWorkspace, xc_energy_potential!, resolve_functional, exx

# (case name, rohf.jl case name, functional, radial shells, Lebedev points). The linear OH radical has a
# degenerate pi pair: its energy ripple under a rotation about the bond axis on 302 points is 1e-8 Ha,
# on 770 points 5e-11 Ha, so OH uses 770.
const KS_CASES = [
    ("o2_triplet_631g_pbe", "o2_triplet_631g", :pbe, 75, 302),
    ("o2_triplet_631g_b3lyp", "o2_triplet_631g", :b3lyp, 75, 302),
    ("oh_radical_631g_pbe", "oh_radical_631g", :pbe, 75, 770),
    ("oh_radical_631g_b3lyp", "oh_radical_631g", :b3lyp, 75, 770),
]
# A bent water for the check of the orbital order of QuantumEngine against GaussianBasis.
const WATER_ANGSTROM = "O 0.0 0.1 0.0\nH 0.8 0.5 0.2\nH -0.7 0.6 -0.3"
# The programs convert angstrom to bohr with constants that differ at the 1e-9 relative level, which
# moves S and H entries by up to 7e-9 (measured on the bent water below).
const ORDER_TOL = 3.0e-8
# After the per-orbital scaling the overlap and core Hamiltonian of the two programs agree to
# rounding and to the libcint/QuantumEngine integral accuracy.
const SCALE_TOL = ORDER_TOL

# `scale[i]` is the factor by which QuantumEngine's i-th atomic orbital exceeds GaussianBasis's: the
# two normalize contracted functions with constants that differ at the 1e-10 level, which does not
# change a Hartree-Fock energy but changes the exchange-correlation energy on the grid. A density
# P of the GaussianBasis orbitals is P ./ (scale * scale') in QuantumEngine's.
struct KSProblem
    pr::Problem
    ax::Float64
    ws::XCWorkspace{Float64}
    pairs::Vector{NTuple{2, Int}}
    scale::Vector{Float64}
end

densities(na, nb, C) = (C[:, 1:na] * C[:, 1:na]', C[:, 1:nb] * C[:, 1:nb]')

# The core, Coulomb and scaled exact-exchange terms plus the nuclear repulsion; generic in the
# element type of C, so it runs on PureTaylor numbers.
function classical_energy(pr::Problem, ax, C::AbstractMatrix)
    Pa, Pb = densities(pr.na, pr.nb, C)
    vP = vec(Pa + Pb)
    return sum(pr.H .* (Pa + Pb)) + (vP' * (pr.Gj * vP)) / 2 -
        ax * (vec(Pa)' * (pr.Gk * vec(Pa)) + vec(Pb)' * (pr.Gk * vec(Pb))) / 2 + pr.enuc
end

function xc_at(ks::KSProblem, Pa, Pb)
    n = size(Pa, 1)
    Va, Vb = zeros(n, n), zeros(n, n)
    W = ks.scale * ks.scale'
    E = xc_energy_potential!(Va, Vb, ks.ws, Pa ./ W, Pb ./ W)
    return E, Va ./ W, Vb ./ W
end

function energy_at(ks::KSProblem, C0, x)
    C = C0 * expm(antisym(x, ks.pairs, size(C0, 1)))
    Pa, Pb = densities(ks.pr.na, ks.pr.nb, C)
    return classical_energy(ks.pr, ks.ax, C) + xc_at(ks, Pa, Pb)[1]
end

function energy_gradient(ks::KSProblem, C0, x)
    pr = ks.pr
    n = size(C0, 1)
    C = C0 * expm(antisym(x, ks.pairs, n))
    _, Va, Vb = xc_at(ks, densities(pr.na, pr.nb, C)...)
    m = length(x)
    g = zeros(m)
    C0t = convert.(TV, C0)
    for j in 1:m
        xt = [variable(Val(1), Val(1), Val(1), x[i], i == j ? 1.0 : 0.0) for i in 1:m]
        Ct = C0t * expm(antisym(xt, ks.pairs, n))
        Pat, Pbt = densities(pr.na, pr.nb, Ct)
        e = classical_energy(pr, ks.ax, Ct) + sum(Va .* Pat) + sum(Vb .* Pbt)
        g[j] = derivatives(e, (1.0,))[2]
    end
    return g
end

# QuantumEngine's molecule of a geometry text in `unit` (rohf.jl's parse_input form).
function qe_molecule(unit, text, mult, charge)
    f = unit == "angstrom" ? QuantumEngine.Units.ANGSTROM_TO_BOHR : 1.0
    atoms = map(split(text, '\n')) do line
        w = split(line)
        QuantumEngine.System.Atom(String(w[1]), parse.(Float64, w[2:4]) .* f)
    end
    return QuantumEngine.System.Molecule(atoms; charge, multiplicity = mult)
end

# The atomic orbitals of QuantumEngine and GaussianBasis must agree entry for entry (order, signs,
# normalization): checked on an asymmetric molecule, where a permuted or flipped p function changes
# the overlap and the core Hamiltonian.
function check_orbital_order()
    gb = GaussianBasis.BasisSet("6-31g", WATER_ANGSTROM)
    mol = qe_molecule("angstrom", WATER_ANGSTROM, 1, 0)
    bs = QuantumEngine.build_basis(mol, "6-31g")
    S, H = QuantumEngine.Integrals.overlap(bs), QuantumEngine.Integrals.core_hamiltonian(bs, mol)
    Sg, Hg = GaussianBasis.overlap(gb), GaussianBasis.kinetic(gb) + GaussianBasis.nuclear(gb)
    dS, dH = maximum(abs, S - Sg), maximum(abs, H - Hg)
    # Control: the oxygen 2p functions (AOs 3 to 5) with x and z exchanged must be told apart.
    perm = [1, 2, 5, 4, 3, (6:size(S, 1))...]
    cS, cH = maximum(abs, S - Sg[perm, perm]), maximum(abs, H - Hg[perm, perm])
    @printf("orbital order check on bent water: max|dS| = %.2e, max|dH| = %.2e; control (2p x and z exchanged) %.2e, %.2e\n", dS, dH, cS, cH)
    (dS < ORDER_TOL && dH < ORDER_TOL) || error("QuantumEngine and GaussianBasis orbitals differ: dS = $dS, dH = $dH")
    (cS > 1.0e3 * ORDER_TOL && cH > 1.0e3 * ORDER_TOL) || error("the orbital order check does not tell an exchanged p pair apart")
    return max(dS, dH)
end

function run_ks_case(name, rohf_name, functional, nradial, nangular, order_check)
    oc, mult, charge = only([(oc, mult, ch) for (n, oc, mult, ch) in CASES if n == rohf_name])
    if oc == ""
        unit, bname, text = "angstrom", "6-31g", OH_GEOMETRY
    else
        c = refs[oc]
        unit, bname, text = parse_input(c["input"])
        bname = get(BASIS, bname, bname)
    end
    same_basis_data("6-31g.gbs", bname) || error("$name: basis data differ from 6-31g.gbs")
    Fermi.Options.reset()
    Fermi.Options.set("molstring", String(text))
    Fermi.Options.set("unit", String(unit))
    Fermi.Options.set("basis", String(bname))
    Fermi.Options.set("charge", charge)
    Fermi.Options.set("multiplicity", mult)
    Fermi.Options.set("scf_max_iter", 200)
    Fermi.Options.set("oda", false)
    Fermi.Options.set("scf_e_conv", E_CONV)
    Fermi.Options.set("scf_max_rms", RMS_CONV)
    wfn = redirect_stdout(devnull) do
        Fermi.HartreeFock.UHF()
    end
    bs = GaussianBasis.BasisSet(wfn.orbitals.basis, wfn.molecule.atoms)
    S = GaussianBasis.overlap(bs)
    g = GaussianBasis.ERI_2e4c(bs)
    n = size(S, 1)
    na, nb = wfn.molecule.Nα, wfn.molecule.Nβ
    enuc = Fermi.Molecules.nuclear_repulsion(wfn.molecule.atoms)
    pr = Problem(
        GaussianBasis.kinetic(bs) + GaussianBasis.nuclear(bs), reshape(g, n^2, n^2),
        reshape(permutedims(g, (1, 3, 2, 4)), n^2, n^2), enuc, na, nb, rotation_pairs(nb, na, n),
    )
    mol = qe_molecule(unit, text, mult, charge)
    qbs = QuantumEngine.build_basis(mol, bname)
    qbs.nao == n || error("$name: $(qbs.nao) QuantumEngine orbitals against $n of GaussianBasis")
    # QuantumEngine's orbitals are those of GaussianBasis times a factor each (a different
    # normalization constant): S and H agree after that scaling, which this checks.
    Sq, Hq = QuantumEngine.Integrals.overlap(qbs), QuantumEngine.Integrals.core_hamiltonian(qbs, mol)
    scale = sqrt.(diag(Sq) ./ diag(S))
    dS = maximum(abs, Sq - scale .* S .* scale')
    dH = maximum(abs, Hq - scale .* pr.H .* scale')
    @printf("%s: orbital scale factors %.3e to %.3e (QuantumEngine / GaussianBasis); residual of S %.2e, of H %.2e\n", name, minimum(scale), maximum(scale), dS, dH)
    (dS < SCALE_TOL && dH < SCALE_TOL) || error("$name: overlap or core Hamiltonian are not a per-orbital scaling of GaussianBasis's (residuals $dS, $dH)")
    grid = build_grid(mol, qbs, AtomicGridSpec(nradial, nangular))
    spec = resolve_functional(Val(functional), Float64)
    ws = XCWorkspace{Float64}(spec, grid, qbs; nworkers = 1)
    ks = KSProblem(pr, Float64(exx(spec)), ws, pr.pairs, scale)
    try
        Ca, Cb = wfn.orbitals.Cα[:, 1:na], wfn.orbitals.Cβ[:, 1:nb]
        C0 = start_orbitals(S, Ca * Ca' + Cb * Cb')
        C, gnorm = minimize_rohf(ks, C0)
        nrot = length(ks.pairs)
        e = energy_at(ks, C, zeros(nrot))
        start_energy = e
        converged = [e]
        for s in 1:NRESTARTS
            Cs = C0 * expm(antisym([0.3 * sin(7.3j + 1.7s) for j in 1:nrot], ks.pairs, n))
            Cr, gr = minimize_rohf(ks, Cs)
            er = energy_at(ks, Cr, zeros(nrot))
            @printf("  restart %d: E = %.12f  |g| = %.2e\n", s, er, gr)
            gr < GRAD_TOL && push!(converged, er)
            if gr < GRAD_TOL && er < e - 1.0e-9
                C, gnorm, e = Cr, gr, er
            end
        end
        orth = norm(C' * S * C - I)
        @printf("%s: ROKS %.12f  |g| %.3e  orthonormality %.2e\n", name, e, gnorm, orth)
        length(converged) > 1 || error("$name: no restart converged")
        return Dict(
            "roks_total_energy" => e, "gradient_norm" => gnorm, "orthonormality" => orth,
            "start_stationary_energy" => start_energy, "restarts_converged" => length(converged) - 1,
            "restart_spread" => maximum(converged[2:end]) - minimum(converged[2:end]),
            "exact_exchange" => ks.ax, "grid_radial" => nradial, "grid_angular" => nangular, "functional" => String(functional),
            "nalpha" => na, "nbeta" => nb, "nao" => n, "nrotations" => nrot,
        )
    finally
        close(ws)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    order = check_orbital_order()
    # Command-line arguments are case-name prefixes (`oh_` runs the OH cases only); the other cases of the table are kept.
    selected = isempty(ARGS) ? KS_CASES : filter(c -> any(p -> startswith(c[1], p), ARGS), KS_CASES)
    results = Dict(name => run_ks_case(name, rn, f, nr, na, order) for (name, rn, f, nr, na) in selected)
    out = isfile(joinpath(HERE, "energies.toml")) ? TOML.parsefile(joinpath(HERE, "energies.toml")) : Dict{String, Any}()
    merge!(results, Dict(k => v for (k, v) in get(out, "roks", Dict{String, Any}()) if !haskey(results, k)))
    meta = out["roks_meta"] = Dict{String, Any}()
    meta["optim_version"] = pkgversion_of("Optim")
    meta["puretaylor_version"] = pkgversion_of("PureTaylor")
    meta["roks_gradient_tolerance"] = GRAD_TOL
    meta["orbital_order_max_difference"] = order
    out["roks"] = results
    open(joinpath(HERE, "energies.toml"), "w") do io
        TOML.print(io, out; sorted = true)
    end
end
