# Independent restricted open-shell Hartree-Fock (ROHF) energies, by direct minimization.
#
# Run from QuantumEngine/ with
#   julia -t 3,0 --project=test/reference/fermi test/reference/fermi/rohf.jl
# The ROHF energy is the UHF energy expression of the densities P_a = C_a C_a', P_b = C_b C_b'
# of one orthonormal orbital set C = C0 exp(K) whose first n_b columns are the doubly occupied
# (core) orbitals, the next n_a - n_b the singly occupied (open) ones. K is antisymmetric over the
# core-open, core-virtual and open-virtual pairs (the rotations that change the determinant).
# The energy is minimized by Optim's LBFGS; its gradient is one first-order directional derivative
# of the energy per rotation parameter, evaluated on PureTaylor numbers. The orbital start is the
# natural orbitals of Fermi.jl's UHF total density. Integrals (S, T, V, ERI) come from
# GaussianBasis (libcint) and the nuclear repulsion from Fermi. Only basis sets without d shells
# are used, as in rhf.jl. Writes the table `rohf` of energies.toml next to this script.
using Fermi, GaussianBasis, LinearAlgebra, Optim, Pkg, Printf, PureTaylor, TOML

include(joinpath(@__DIR__, "common.jl"))

# (case name, oracle case supplying geometry and basis or "" for OH_GEOMETRY, multiplicity, charge)
const OH_GEOMETRY = "O 0.0 0.0 0.0\nH 0.0 0.0 0.96966"  # r_e of OH X 2Pi, Huber & Herzberg 1979 (NIST WebBook)
const CASES = [
    ("o2_triplet_631g", "o2_uhf_631g", 3, 0),
    ("oh_radical_631g", "", 2, 0),
]
const NRESTARTS = 6
const GRAD_TOL = 1.0e-10   # Euclidean norm of the energy gradient over the rotation parameters

const TV = typeof(variable(Val(1), Val(1), Val(1), 0.0, 0.0))

struct Problem
    H::Matrix{Float64}
    Gj::Matrix{Float64}   # (mn|ls) as [(m,n),(l,s)]
    Gk::Matrix{Float64}   # (ml|ns) as [(m,n),(l,s)]
    enuc::Float64
    na::Int
    nb::Int
    pairs::Vector{NTuple{2, Int}}
end

# Rotation pairs (p < q) of the core-open, core-virtual and open-virtual blocks.
function rotation_pairs(nb, na, n)
    pairs = NTuple{2, Int}[]
    for p in 1:nb, q in (nb + 1):n
        push!(pairs, (p, q))
    end
    for p in (nb + 1):na, q in (na + 1):n
        push!(pairs, (p, q))
    end
    return pairs
end

function rohf_energy(pr::Problem, C::AbstractMatrix)
    Ca = C[:, 1:pr.na]
    Cb = C[:, 1:pr.nb]
    Pa = Ca * Ca'
    Pb = Cb * Cb'
    P = Pa + Pb
    vP = vec(P)
    return sum(pr.H .* P) + (vP' * (pr.Gj * vP)) / 2 -
        (vec(Pa)' * (pr.Gk * vec(Pa)) + vec(Pb)' * (pr.Gk * vec(Pb))) / 2 + pr.enuc
end

# exp of a (small) square matrix by scaling and squaring of the Taylor series; generic in the
# element type, so it runs on PureTaylor numbers.
function expm(K::AbstractMatrix{T}) where {T}
    n = size(K, 1)
    nrm = maximum(sum(abs ∘ value, K; dims = 1))
    s = nrm > 0.25 ? ceil(Int, log2(nrm / 0.25)) : 0
    A = K .* (0.5^s)
    Id = [i == j ? one(T) : zero(T) for i in 1:n, j in 1:n]
    term = Id
    E = Id
    for k in 1:20
        term = (term * A) ./ k
        E = E + term
    end
    for _ in 1:s
        E = E * E
    end
    return E
end

function antisym(x::AbstractVector{T}, pairs, n) where {T}
    K = zeros(T, n, n)
    for (j, (p, q)) in enumerate(pairs)
        K[p, q] = x[j]
        K[q, p] = -x[j]
    end
    return K
end

energy_at(pr, C0, x) = rohf_energy(pr, C0 * expm(antisym(x, pr.pairs, size(C0, 1))))

function energy_gradient(pr, C0, x)
    m = length(x)
    g = zeros(m)
    for j in 1:m
        xt = [variable(Val(1), Val(1), Val(1), x[i], i == j ? 1.0 : 0.0) for i in 1:m]
        e = energy_at(pr, convert.(TV, C0), xt)
        g[j] = derivatives(e, (1.0,))[2]
    end
    return g
end

# Natural orbitals of the UHF total density in the S metric, ordered core, open, virtual.
function start_orbitals(S, Pt)
    sv = eigen(Symmetric(S))
    Sh = sv.vectors * Diagonal(sqrt.(sv.values)) * sv.vectors'
    Sih = sv.vectors * Diagonal(1 ./ sqrt.(sv.values)) * sv.vectors'
    ev = eigen(Symmetric(Sh * Pt * Sh))
    order = sortperm(ev.values; rev = true)
    return Sih * ev.vectors[:, order]
end

function minimize_rohf(pr, C0)
    n = size(C0, 1)
    m = length(pr.pairs)
    gnorm = Inf
    for outer in 1:50
        # Re-center on the current orbitals until the gradient at zero rotation is small.
        f(x) = energy_at(pr, C0, x)
        g!(G, x) = (G .= energy_gradient(pr, C0, x))
        res = Optim.optimize(f, g!, zeros(m), LBFGS(), Optim.Options(g_abstol = 1.0e-12, iterations = 2000, show_trace = false))
        C0 = C0 * expm(antisym(Optim.minimizer(res), pr.pairs, n))
        g = energy_gradient(pr, C0, zeros(m))
        gnorm = norm(g)
        @printf("  outer %d: E = %.14f  |g| = %.3e  (LBFGS iterations %d)\n", outer, energy_at(pr, C0, zeros(m)), gnorm, Optim.iterations(res))
        gnorm < GRAD_TOL && break
    end
    gnorm < GRAD_TOL || error("ROHF minimization did not reach |g| < $GRAD_TOL (|g| = $gnorm)")
    return C0, gnorm
end

function pkgversion_of(name)
    return string(only(filter(p -> p.name == name, collect(values(Pkg.dependencies())))).version)
end

function run_case(name, oracle_case, mult, charge)
    if oracle_case == ""
        unit, bname, mol = "angstrom", "6-31g", OH_GEOMETRY
    else
        c = refs[oracle_case]
        unit, bname, mol = parse_input(c["input"])
        bname = get(BASIS, bname, bname)
    end
    same_basis_data("6-31g.gbs", bname) || error("$name: basis data differ from 6-31g.gbs")
    Fermi.Options.reset()
    Fermi.Options.set("molstring", String(mol))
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
    T = GaussianBasis.kinetic(bs)
    V = GaussianBasis.nuclear(bs)
    g = GaussianBasis.ERI_2e4c(bs)
    n = size(S, 1)
    na, nb = wfn.molecule.Nα, wfn.molecule.Nβ
    enuc = Fermi.Molecules.nuclear_repulsion(wfn.molecule.atoms)
    Gj = reshape(g, n^2, n^2)
    Gk = reshape(permutedims(g, (1, 3, 2, 4)), n^2, n^2)
    pr = Problem(T + V, Gj, Gk, enuc, na, nb, rotation_pairs(nb, na, n))
    Ca = wfn.orbitals.Cα[:, 1:na]
    Cb = wfn.orbitals.Cβ[:, 1:nb]
    Pa, Pb = Ca * Ca', Cb * Cb'
    # The UHF energy of Fermi's densities from these integrals checks the integrals and the
    # energy expression against Fermi's own energy.
    e_uhf_here = sum(pr.H .* (Pa + Pb)) + (vec(Pa + Pb)' * (Gj * vec(Pa + Pb))) / 2 -
        (vec(Pa)' * (Gk * vec(Pa)) + vec(Pb)' * (Gk * vec(Pb))) / 2 + enuc
    @printf("%s: Fermi UHF %.12f, same densities here %.12f (diff %+.2e)\n", name, wfn.energy, e_uhf_here, e_uhf_here - wfn.energy)
    abs(e_uhf_here - wfn.energy) < 1.0e-9 || error("$name: energy expression does not reproduce Fermi's UHF energy")
    C0 = start_orbitals(S, Pa + Pb)
    C, gnorm = minimize_rohf(pr, C0)
    e = energy_at(pr, C, zeros(length(pr.pairs)))
    length(pr.pairs) > 0 || error("no rotation parameters")
    # Restarts from rotated starting orbitals: the lowest stationary point found is the reference.
    nrot = length(pr.pairs)
    start_energy = e
    converged = [e]
    for s in 1:NRESTARTS
        Cs = C0 * expm(antisym([0.3 * sin(7.3j + 1.7s) for j in 1:nrot], pr.pairs, n))
        Cr, gr = minimize_rohf(pr, Cs)
        er = energy_at(pr, Cr, zeros(nrot))
        @printf("  restart %d: E = %.12f  |g| = %.2e\n", s, er, gr)
        gr < GRAD_TOL && push!(converged, er)
        if gr < GRAD_TOL && er < e - 1.0e-9
            C, gnorm, e = Cr, gr, er
        end
    end
    orth = norm(C' * S * C - I)
    @printf("%s: ROHF %.12f  |g| %.3e  orthonormality %.2e  ROHF - UHF %+.3e\n", name, e, gnorm, orth, e - wfn.energy)
    e >= wfn.energy - 1.0e-10 || error("$name: ROHF energy below UHF energy")
    length(converged) > 1 || error("$name: no restart converged")
    return Dict(
        "rohf_total_energy" => e, "fermi_uhf_total_energy" => wfn.energy, "gradient_norm" => gnorm,
        "uhf_check_difference" => e_uhf_here - wfn.energy, "orthonormality" => orth,
        "start_stationary_energy" => start_energy, "restarts_converged" => length(converged) - 1,
        "restart_spread" => maximum(converged[2:end]) - minimum(converged[2:end]),
        "nalpha" => na, "nbeta" => nb, "nao" => n, "nrotations" => length(pr.pairs),
    )
end

# `roks.jl` includes this file for the functions above and runs only its own cases.
if abspath(PROGRAM_FILE) == @__FILE__
    results = Dict(name => run_case(name, oc, mult, ch) for (name, oc, mult, ch) in CASES)

    out = isfile(joinpath(HERE, "energies.toml")) ? TOML.parsefile(joinpath(HERE, "energies.toml")) : Dict{String, Any}()
    meta = out["rohf_meta"] = Dict{String, Any}()
    meta["optim_version"] = pkgversion_of("Optim")
    meta["puretaylor_version"] = pkgversion_of("PureTaylor")
    meta["rohf_gradient_tolerance"] = GRAD_TOL
    out["rohf"] = results
    open(joinpath(HERE, "energies.toml"), "w") do io
        TOML.print(io, out; sorted = true)
    end
end
