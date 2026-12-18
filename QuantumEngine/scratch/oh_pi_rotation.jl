# The restricted open-shell Kohn–Sham (B3LYP, 6-31G) run of the OH radical stalls at a commutator
# near 1e-7. A rotation of the whole density about the bond axis is a symmetry of the exact
# functional, so the energy along it is flat up to the ripple of the atom-centered angular grid.
# This script takes the state a stalled run ends on and, without iterating, (1) rotates only the
# closed πx and open πy orbitals into each other by θ (a symmetry rotation only when the two
# orbitals have the same shape) and (2) rotates the px, py AO coefficients of every orbital by φ
# (the rigid rotation). For both it compares the energy, the effective-Fock gradient contracted
# with the rotation's tangent and the central-difference slope of the energy, on several grids,
# and it splits the residual gradient into its orbital-pair blocks and its component along the
# rigid-rotation tangent.
#
#     julia -t 1 --project=QuantumEngine/test QuantumEngine/scratch/oh_pi_rotation.jl
module OHPiRotation

using QuantumEngine
using QuantumEngine.Basis: ao_range
using QuantumEngine.DFT: AtomicGridSpec, resolve_functional
using QuantumEngine.Integrals: overlap, core_hamiltonian
using QuantumEngine.SCF: SCFState, KohnSham, DirectJK, RestrictedOpenReference, UnrestrictedReference, EigenWorkspace,
    fock_builder, fock!, rohf_fock!, rohf_gradient!, scf_step!, resume_scf, IterationRecord
using LinearAlgebra: dot
using StrictMode: @strict_policy

"A fixed-orbital case: the unrestricted Kohn–Sham builder on one grid and the open-shell counts."
struct Case{B}
    bs::BasisSet{Float64}
    S::Matrix{Float64}
    H::Matrix{Float64}
    b::B
    n::Int
    nc::Int
    no::Int
end

"The orbitals the next iteration takes as input and that iteration's record, for a state that has stopped."
function final_input(st::SCFState, converged::Bool)
    Cin = copy(st.C[1])
    rec = converged ? st.history[end] : scf_step!(st)
    return (; Cin, rec)
end

"`C` with columns `k` and `l` rotated by `t`: `C_k cos t − C_l sin t`, `C_k sin t + C_l cos t`."
function rotated(C::Matrix{Float64}, k::Int, l::Int, t::Float64)
    Base.require_one_based_indexing(C)
    D = copy(C)
    s, co = sincos(t)
    for i in axes(C, 1)
        D[i, k] = co * C[i, k] - s * C[i, l]
        D[i, l] = s * C[i, k] + co * C[i, l]
    end
    return D
end

"The electronic energy of the restricted open-shell densities of `C` and the two Fock matrices."
function energy_fock(c::Case, C::Matrix{Float64})
    Base.require_one_based_indexing(C)
    n, na, nb = c.n, c.nc + c.no, c.nc
    Ca, Cb = C[:, 1:na], C[:, 1:nb]
    Pa, Pb = Ca * transpose(Ca), Cb * transpose(Cb)
    oa = [k <= na ? 1.0 : 0.0 for k in 1:n]
    ob = [k <= nb ? 1.0 : 0.0 for k in 1:n]
    Fa, Fb = zeros(n, n), zeros(n, n)
    ec = fock!((Fa, Fb), c.b, (Pa, Pb), (C, C), (oa, ob))
    return (dot(c.H, Pa) + dot(c.H, Pb) + ec.coulomb + ec.exchange + ec.xc, Fa, Fb)
end

energy_at(c::Case, C::Matrix{Float64}, k::Int, l::Int, t::Float64) = energy_fock(c, rotated(C, k, l, t))[1]

"The antisymmetric orbital gradient (blocks of the effective Fock matrix) of `C`, as `rohf_gradient!`."
function orbital_gradient(c::Case, C::Matrix{Float64}, Fa::Matrix{Float64}, Fb::Matrix{Float64}, ws::EigenWorkspace{Float64})
    n = c.n
    FR, R, E = zeros(n, n), zeros(n, n), zeros(n, n)
    rohf_fock!(FR, R, Fa, Fb, C, c.S * C, c.nc, c.no, (0.5, 0.5, 0.5), ws)
    rohf_gradient!(E, R, c.nc, c.no)
    return E
end

"Per orbital, the Mulliken weight on the px and py functions: 1 for a π orbital about z, 0 for a σ orbital."
function pi_weights(c::Case, C::Matrix{Float64})
    Base.require_one_based_indexing(C)
    SC = c.S * C
    w = zeros(c.n)
    for sh in c.bs.shells
        sh.l == 1 || continue
        for (i, μ) in enumerate(ao_range(sh))
            i == 3 && continue
            for k in eachindex(w)
                w[k] += C[μ, k] * SC[μ, k]
            end
        end
    end
    return w
end

"The closed π orbital (largest π weight among the closed ones), the open orbital, and the weights."
function pi_pair(c::Case, C::Matrix{Float64})
    c.no == 1 || throw(ArgumentError("one open orbital expected, got $(c.no)"))
    w = pi_weights(c, C)
    k = 1
    for j in 1:c.nc
        w[j] > w[k] && (k = j)
    end
    return (k, c.nc + 1, w)
end

"""
One row of the scan at angle `θ`: `E(θ) − E0`, the pair component `−2 R[k, l]` of the effective-Fock gradient,
the central-difference slope of the energy (h, h/2 Richardson) and the norm of the full gradient.
"""
function scan_row(c::Case, C0::Matrix{Float64}, k::Int, l::Int, θ::Float64, E0::Float64, h::Float64, ws::EigenWorkspace{Float64})
    Cθ = rotated(C0, k, l, θ)
    E, Fa, Fb = energy_fock(c, Cθ)
    G = orbital_gradient(c, Cθ, Fa, Fb, ws)
    Dh = (energy_at(c, C0, k, l, θ + h) - energy_at(c, C0, k, l, θ - h)) / (2h)
    Dh2 = (energy_at(c, C0, k, l, θ + h / 2) - energy_at(c, C0, k, l, θ - h / 2)) / h
    slope = (4Dh2 - Dh) / 3
    return (E - E0, -2 * G[k, l], slope, Dh, sqrt(sum(abs2, G)))
end

"The squared norms of the c–o, o–v and c–v blocks of the gradient `E` (each pair once)."
function block_norms2(c::Case, E::Matrix{Float64})
    co = ov = cv = 0.0
    for l in 1:c.n, k in 1:(l - 1)
        sk = k <= c.nc ? 1 : (k <= c.nc + c.no ? 2 : 3)
        sl = l <= c.nc ? 1 : (l <= c.nc + c.no ? 2 : 3)
        sk == sl && continue
        v = E[k, l]^2
        if sk == 1 && sl == 2
            co += v
        elseif sk == 2
            ov += v
        else
            cv += v
        end
    end
    return (co, ov, cv)
end

space_of(c::Case, k::Int) = k <= c.nc ? 1 : (k <= c.nc + c.no ? 2 : 3)

"`C` with the coefficients of every px, py pair of AOs rotated by `φ`: the rigid rotation of the orbitals about z."
function rigid_rotated(c::Case, C::Matrix{Float64}, φ::Float64)
    Base.require_one_based_indexing(C)
    D = copy(C)
    s, co = sincos(φ)
    for sh in c.bs.shells
        sh.l == 1 || continue
        x = first(ao_range(sh))
        y = x + 1
        for k in axes(C, 2)
            D[x, k] = co * C[x, k] - s * C[y, k]
            D[y, k] = s * C[x, k] + co * C[y, k]
        end
    end
    return D
end

"`M[k, l] = C_kᵀ S dC_l/dφ` of the rigid rotation: the orbital-pair rotation parameters of its tangent."
function rigid_mode(c::Case, C::Matrix{Float64})
    Base.require_one_based_indexing(C)
    DC = zeros(c.n, c.n)
    for sh in c.bs.shells
        sh.l == 1 || continue
        x = first(ao_range(sh))
        y = x + 1
        for k in axes(C, 2)
            DC[x, k] = -C[y, k]
            DC[y, k] = C[x, k]
        end
    end
    return transpose(C) * (c.S * DC)
end

"`dE/dφ` along the tangent `M` from the gradient `G`: `−2 M[k,l] R[k,l]` (c–o, o–v), `−4 M[k,l] R[k,l]` (c–v)."
function predicted_slope(c::Case, M::Matrix{Float64}, G::Matrix{Float64})
    s = 0.0
    for l in 1:c.n, k in 1:(l - 1)
        sk, sl = space_of(c, k), space_of(c, l)
        sk == sl && continue
        s -= (sk == 1 && sl == 3 ? 4.0 : 2.0) * M[k, l] * G[k, l]
    end
    return s
end

"The squared cosine between `G` and `M` over the orbital pairs of different spaces, and the norm of that part of `M`."
function mode_cosine2(c::Case, M::Matrix{Float64}, G::Matrix{Float64})
    gm = gg = mm = 0.0
    for l in 1:c.n, k in 1:(l - 1)
        space_of(c, k) == space_of(c, l) && continue
        gm += G[k, l] * M[k, l]
        gg += G[k, l]^2
        mm += M[k, l]^2
    end
    return (gm^2 / (gg * mm), sqrt(mm))
end

"The row of the rigid rotation at `φ`: `E − E0`, predicted slope, central-difference slope, ‖G‖, the orthonormality defect."
function rigid_row(c::Case, C0::Matrix{Float64}, φ::Float64, E0::Float64, h::Float64, ws::EigenWorkspace{Float64})
    Cφ = rigid_rotated(c, C0, φ)
    E, Fa, Fb = energy_fock(c, Cφ)
    G = orbital_gradient(c, Cφ, Fa, Fb, ws)
    pred = predicted_slope(c, rigid_mode(c, Cφ), G)
    ef(t) = energy_fock(c, rigid_rotated(c, C0, t))[1]
    Dh = (ef(φ + h) - ef(φ - h)) / (2h)
    Dh2 = (ef(φ + h / 2) - ef(φ - h / 2)) / h
    n = c.n
    defect = 0.0
    CSC = transpose(Cφ) * (c.S * Cφ)
    for j in 1:n, i in 1:n
        defect = max(defect, abs(CSC[i, j] - (i == j ? 1.0 : 0.0)))
    end
    return (E - E0, pred, (4Dh2 - Dh) / 3, sqrt(sum(abs2, G)), defect)
end

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end

using QuantumEngine
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.DFT: AtomicGridSpec, grid_level_spec
using QuantumEngine.SCF: GWHGuess, CoreGuess, EigenWorkspace, SCFState, KohnSham, DirectJK, RestrictedOpenReference, UnrestrictedReference, fock_builder, resume_scf
using QuantumEngine.DFT: resolve_functional
using QuantumEngine.Integrals: overlap, core_hamiltonian
using StrictModeTest: test_signatures
using Printf

const P = OHPiRotation

# The constructors of the library's builder and state return a union of the types with and without
# a worker pool, and `resume_scf` is wrapped in a try/catch for the non-convergence error: both stay
# here, outside the module, as thin calls; every function of the module is concrete.
function make_case(mol, grid::AtomicGridSpec)
    bs = build_basis(mol, "6-31g")
    S, H = overlap(bs), core_hamiltonian(bs, mol)
    method = KohnSham(resolve_functional(Val(:b3lyp), Float64), DirectJK(); grid)
    b = fock_builder(method, UnrestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
    return P.Case(bs, S, H, b, bs.nao, nbeta(mol), nalpha(mol) - nbeta(mol))
end

function make_state(mol, guess, opts, grid::AtomicGridSpec)
    bs = build_basis(mol, "6-31g")
    method = KohnSham(resolve_functional(Val(:b3lyp), Float64), DirectJK(); grid)
    return SCFState(RestrictedOpenReference(), mol, bs, method; options = opts, guess)
end

function iterate_quietly!(st)
    try
        resume_scf(st)
        return true
    catch err
        err isa SCFNotConverged || rethrow()
        return false
    end
end

function oh_molecule()
    return Molecule(
        [Atom("O", [0.0, 0.0, 0.0] .* ANGSTROM_TO_BOHR), Atom("H", [0.0, 0.0, 0.96966] .* ANGSTROM_TO_BOHR)];
        multiplicity = 2,
    )
end

# The module's functions on their concrete signatures, before any run.
function check_signatures(mol)
    g1 = grid_level_spec(1)
    opts = SCFOptions(energy_tol = 2.0e-12, commutator_tol = 1.0e-7, density_tol = 1.0e-7, max_iterations = 5)
    st = make_state(mol, GWHGuess(), opts, g1)
    c = make_case(mol, g1)
    M, W = Matrix{Float64}, EigenWorkspace{Float64}
    sigs = Any[
        (P.final_input, (typeof(st), Bool)),
        (P.rotated, (M, Int, Int, Float64)),
        (P.energy_fock, (typeof(c), M)),
        (P.energy_at, (typeof(c), M, Int, Int, Float64)),
        (P.orbital_gradient, (typeof(c), M, M, M, W)),
        (P.pi_weights, (typeof(c), M)),
        (P.pi_pair, (typeof(c), M)),
        (P.scan_row, (typeof(c), M, Int, Int, Float64, Float64, Float64, W)),
        (P.block_norms2, (typeof(c), M)),
        (P.space_of, (typeof(c), Int)),
        (P.rigid_rotated, (typeof(c), M, Float64)),
        (P.rigid_mode, (typeof(c), M)),
        (P.predicted_slope, (typeof(c), M, M)),
        (P.mode_cosine2, (typeof(c), M, M)),
        (P.rigid_row, (typeof(c), M, Float64, Float64, Float64, W)),
    ]
    close(st)
    close(c.b)
    results = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    for r in results
        r.status === :pass || println("STRICT FINDING: ", r)
    end
    all(r -> r.status === :pass, results) || exit(1)
    println("strict: ", length(results), " signatures pass (:typestable, :noboxing)")
    return nothing
end

function describe_residual(c, C0, k, l, w, E)
    n2 = sum(abs2, E) / 2
    co, ov, cv = P.block_norms2(c, E)
    @printf("  residual ‖G‖ = %.4e (all entries); pair-norm² shares: c–o %.4f, o–v %.4f, c–v %.4f\n", sqrt(2n2), co / n2, ov / n2, cv / n2)
    @printf("  π weights of orbitals: %s\n", join((@sprintf("%.3f", x) for x in w), " "))
    @printf("  π pair: closed orbital %d, open orbital %d; component R[k,l] = %.4e; share of ‖G‖²: %.6f (norm share %.6f)\n",
        k, l, E[k, l], E[k, l]^2 / n2, abs(E[k, l]) / sqrt(n2))
    entries = [(abs(E[a, b]), a, b) for b in 1:c.n for a in 1:(b - 1) if abs(E[a, b]) > 0]
    sort!(entries; rev = true)
    for (v, a, b) in first(entries, 6)
        @printf("    |G[%d,%d]| = %.4e  (π weights %.3f, %.3f)\n", a, b, v, w[a], w[b])
    end
    return nothing
end

function scan_grid(label, mol, Cin, grid, k, l, ws)
    c = make_case(mol, grid)
    E0 = P.energy_fock(c, Cin)[1]
    h = 0.01
    θs = range(0.0, π / 2; length = 24)
    println("grid $(label) = $(grid)")
    println("   j      θ(rad)      E−E0 (Ha)       g=−2R[k,l]      slope(h,h/2)    slope(h)        g−slope        ‖G‖")
    rows = [P.scan_row(c, Cin, k, l, θ, E0, h, ws) for θ in θs]
    for (j, θ) in enumerate(θs)
        r = rows[j]
        @printf("  %2d  %10.6f  %14.6e  %14.6e  %14.6e  %14.6e  %12.3e  %10.3e\n", j, θ, r[1], r[2], r[3], r[4], r[2] - r[3], r[5])
    end
    p2p = maximum(r -> r[1], rows) - minimum(r -> r[1], rows)
    maxg = maximum(r -> abs(r[2]), rows)
    maxd = maximum(r -> abs(r[2] - r[3]), rows)
    @printf("  E(θ) peak-to-peak %.4e, max|g| %.4e, max|g − slope| %.4e\n", p2p, maxg, maxd)
    E, Fa, Fb = P.energy_fock(c, Cin)
    G0 = P.orbital_gradient(c, Cin, Fa, Fb, ws)
    describe_residual(c, Cin, k, l, P.pi_weights(c, Cin), G0)
    cos2, mnorm = P.mode_cosine2(c, P.rigid_mode(c, Cin), G0)
    @printf("  rigid-rotation tangent: ‖M‖ over inter-space pairs %.4f, cos² between G and M = %.6f\n", mnorm, cos2)
    println("  rigid rotation of all px,py AO coefficients (the symmetry mode):")
    println("   j      φ(rad)      E−E0 (Ha)       pred dE/dφ      slope(h,h/2)    pred−slope     ‖G‖           ‖CᵀSC−I‖")
    rrows = [P.rigid_row(c, Cin, φ, E0, h, ws) for φ in θs]
    for (j, φ) in enumerate(θs)
        r = rrows[j]
        @printf("  %2d  %10.6f  %14.6e  %14.6e  %14.6e  %12.3e  %10.3e  %9.2e\n", j, φ, r[1], r[2], r[3], r[2] - r[3], r[4], r[5])
    end
    @printf("  rigid E(φ) peak-to-peak %.4e, max|pred − slope| %.4e\n", maximum(r -> r[1], rrows) - minimum(r -> r[1], rrows), maximum(r -> abs(r[2] - r[3]), rrows))
    close(c.b)
    return nothing
end

function main()
    mol = oh_molecule()
    check_signatures(mol)
    g1 = grid_level_spec(1)
    others = [("level 2 (more radial)", grid_level_spec(2)), ("level 1 radial, 770-point Lebedev", AtomicGridSpec(75, 770))]
    stall = SCFOptions(energy_tol = 2.0e-12, commutator_tol = 1.0e-7, density_tol = 1.0e-7, max_iterations = 999)
    for (gname, guess) in (("GWH", GWHGuess()), ("core", CoreGuess()))
        st = make_state(mol, guess, stall, g1)
        converged = iterate_quietly!(st)
        Cin, rec = P.final_input(st, converged)
        close(st)
        println("=== $(gname) guess: converged within 999 iterations = $(converged); iteration $(rec.iter): E = $(rec.energy), ΔE = $(rec.dE), ‖[F,P]‖ = $(rec.commutator), max|ΔP| = $(rec.dP)")
        converged && continue
        c1 = make_case(mol, g1)
        ws = EigenWorkspace{Float64}(c1.n)
        k, l, w = P.pi_pair(c1, Cin)
        close(c1.b)
        scan_grid("level 1 (test grid)", mol, Cin, g1, k, l, ws)
        for (lab, g) in others
            scan_grid(lab, mol, Cin, g, k, l, ws)
        end
        # Does the stall persist on the other grids?
        for (lab, g) in others
            s2 = make_state(mol, guess, stall, g)
            conv2 = iterate_quietly!(s2)
            _, r2 = P.final_input(s2, conv2)
            close(s2)
            println("  run on $(lab): converged within 999 = $(conv2); iteration $(r2.iter): E = $(r2.energy), ‖[F,P]‖ = $(r2.commutator), max|ΔP| = $(r2.dP)")
        end
    end
    return nothing
end

main()
