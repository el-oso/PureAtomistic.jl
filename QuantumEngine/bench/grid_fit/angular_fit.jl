# Angular rules with the octahedral orbits of a Lebedev rule, fitted to molecular exchange-correlation
# energies instead of to spherical-harmonic exactness.
#
# A tuned rule replaces the full rule of an SG-like partition (302 points in SG-2-like, 590 in SG-3-like) on
# the radial shells that carry it. Its orbits are those of a smaller Lebedev rule (194 or 434 points) plus
# one orbit (a, a, b); the start is that Lebedev rule with the extra orbit at the middle of the widest gap
# between its parameters `a`. The data are the XC energies of those shells on the converged Hartree–Fock
# density of the training molecules (water, O2) for LDA, PBE, BLYP and TPSS; the reference energy of a
# shell is that of the 770-point Lebedev rule on the same shell. At fixed orbit parameters a shell's
# energy is linear in the orbit weights, so the weights are the least-squares solution with the sum of
# the weights fixed at 1, and Levenberg–Marquardt with forward-difference Jacobians moves the parameters.
# Benzene is held out: it is never in the fit.
#
#   julia --project=QuantumEngine/bench angular_fit.jl fit OUT.jsonl ITERATIONS
#       fits both rules, writes tuned_rules.jl next to this file and one JSON line per
#       (molecule, functional, rule) with the shell errors at the Hartree–Fock density
#   julia --project=QuantumEngine/bench angular_fit.jl energies MOL OUT.jsonl
#       Kohn–Sham energies of MOL on the SG-like grids with the full rule replaced by the tuned rule
#       and by the Lebedev rule its orbits start from

module AngularFit

    using StrictMode: @strict_policy
    using QuantumEngine: Molecule, basis_element
    using QuantumEngine.DFT: DFT, MolecularGrid, BeckeWorkspace, XCWorkspace, AtomicGridSpec, orbit_points!, orbit_size

    export Shells, target_shells, nparams, rule_points!, orbit_grid, orbit_sums!, constrained_weights, ridge, levenberg_marquardt

    # The radial shells of a molecule that carry the full rule: nucleus, atom, radius and radial weight.
    struct Shells
        centers::Matrix{Float64}
        atom::Vector{Int}
        r::Vector{Float64}
        wr::Vector{Float64}
    end

    # The shells of `mol` whose rule in the grid table `specs` has `parent` points.
    function target_shells(mol::Molecule, specs::Dict{Int, AtomicGridSpec}, parent::Int)
        centers = Float64[]
        atom = Int[]
        rs = Float64[]
        wrs = Float64[]
        for (A, at) in enumerate(mol.atoms)
            Z = basis_element(at)
            spec = specs[Z]
            r, wr = DFT._radial_nodes(spec, Z, Float64)
            orders = DFT._shell_orders(spec, Z, r)
            for i in eachindex(r, wr, orders)
                orders[i] == parent || continue
                append!(centers, (Float64(at.position[1]), Float64(at.position[2]), Float64(at.position[3])))
                push!(atom, A)
                push!(rs, r[i])
                push!(wrs, wr[i])
            end
        end
        return Shells(reshape(centers, 3, :), atom, rs, wrs)
    end

    # Free parameters of an orbit kind: none for 1–3, `a` for 4 and 5, `(a, b)` for 6.
    nparams(kind::Int) = kind <= 3 ? 0 : kind == 6 ? 2 : 1

    # Whether the parameters θ[j:...] of an orbit of `kind` give a point on the sphere.
    function admissible(kind::Int, θ::Vector{Float64}, j::Int)
        kind <= 3 && return true
        kind == 4 && return 0 < θ[j] < sqrt(0.5)
        kind == 5 && return 0 < θ[j] < 1
        return θ[j] > 0 && θ[j + 1] > 0 && θ[j]^2 + θ[j + 1]^2 < 1
    end

    # The base parameters (a, b) of an admissible orbit of `kind` from θ[j:...].
    function orbit_ab(kind::Int, θ::Vector{Float64}, j::Int)
        kind <= 3 && return (0.0, 0.0)
        kind == 4 && return (θ[j], sqrt(1 - 2 * θ[j]^2))
        kind == 5 && return (θ[j], sqrt(1 - θ[j]^2))
        return (θ[j], θ[j + 1])
    end

    # The points of the rule with orbit `kinds` and parameters θ into the columns of U, and the orbit
    # of each point into `orbit`. False when a parameter leaves the sphere.
    function rule_points!(U::Matrix{Float64}, orbit::Vector{Int}, kinds::Vector{Int}, θ::Vector{Float64})
        c = 1
        j = 1
        for k in eachindex(kinds)
            kind = kinds[k]
            admissible(kind, θ, j) || return false
            a, b = orbit_ab(kind, θ, j)
            j += nparams(kind)
            n = orbit_size(kind)
            orbit_points!(view(U, :, c:(c + n - 1)), kind, a, b)
            for p in c:(c + n - 1)
                orbit[p] = k
            end
            c += n
        end
        return true
    end

    # The grid of the shells `sh` with the angular points U, one batch per (shell, orbit), with the
    # weight 4π w_rad w_Becke and no angular weight: the energy of a batch is the orbit's sum.
    function orbit_grid(mol::Molecule, nshell::Int, sh::Shells, U::Matrix{Float64}, orbit::Vector{Int}, ws::BeckeWorkspace{Float64})
        N = size(U, 2)
        m = length(sh.r)
        pts = Matrix{Float64}(undef, 3, N * m)
        wts = Vector{Float64}(undef, N * m)
        owner = Vector{Int}(undef, N * m)
        batches = UnitRange{Int}[]
        DFT._becke_refresh!(ws, mol)
        c = 0
        for s in 1:m
            A = sh.atom[s]
            start = c + 1
            for j in 1:N
                c += 1
                for q in 1:3
                    ws.pt[q] = sh.centers[q, s] + sh.r[s] * U[q, j]
                    pts[q, c] = ws.pt[q]
                end
                DFT._becke_point!(ws, 3, true)
                wts[c] = 4 * pi * sh.wr[s] * ws.w[A]
                owner[c] = A
                if j == N || orbit[j + 1] != orbit[j]
                    push!(batches, start:c)
                    start = c + 1
                end
            end
        end
        all_shells = collect(1:nshell)
        lists = Vector{Int}[all_shells for _ in batches]
        return MolecularGrid{Float64}(pts, wts, owner, batches, lists, 48)
    end

    # S[s, k] = the XC energy of orbit k on shell s, closed-shell density P.
    function orbit_sums!(S::AbstractMatrix{Float64}, ws::XCWorkspace, P::Matrix{Float64})
        job = ws.job
        w = job.workers[1]
        copyto!(job.P, P)
        norb = size(S, 2)
        for ib in eachindex(job.grid.batches)
            e0 = w.energy[1]
            DFT._xc_batch!(w, job, ib)
            S[cld(ib, norb), mod1(ib, norb)] = w.energy[1] - e0
        end
        return S
    end

    # The same with the spin densities Pα, Pβ.
    function orbit_sums!(S::AbstractMatrix{Float64}, ws::XCWorkspace, Pα::Matrix{Float64}, Pβ::Matrix{Float64})
        job = ws.job
        w = job.workers[1]
        copyto!(job.P, Pα)
        copyto!(job.Pβ, Pβ)
        norb = size(S, 2)
        for ib in eachindex(job.grid.batches)
            e0 = w.energy[1]
            DFT._xc_batch_spin!(w, job, ib)
            S[cld(ib, norb), mod1(ib, norb)] = w.energy[1] - e0
        end
        return S
    end

    # The orbit weights v minimizing ‖S v − b‖ with Σ n_k v_k = 1 (n the orbit sizes): the last weight is
    # eliminated through the constraint and the others are the least-squares solution.
    function constrained_weights(S::Matrix{Float64}, b::Vector{Float64}, n::Vector{Float64})
        K = size(S, 2)
        last = S[:, K] ./ n[K]
        A = S[:, 1:(K - 1)] .- last .* transpose(n[1:(K - 1)])
        y = householder_lsq(A, b .- last)
        return vcat(y, (1 - sum(n[1:(K - 1)] .* y)) / n[K])
    end

    # The weights and the residual of the ridge problem: the shell rows S v − b and the rows √λ (v − v₀).
    function ridge(S::Matrix{Float64}, b::Vector{Float64}, n::Vector{Float64}, λ::Float64, v0::Vector{Float64})
        K = length(n)
        D = zeros(K, K)
        for k in 1:K
            D[k, k] = sqrt(λ)
        end
        Sa = vcat(S, D)
        ba = vcat(b, sqrt(λ) .* v0)
        v = constrained_weights(Sa, ba, n)
        return v, Sa * v - ba
    end

    # The y minimizing ‖A y − c‖ for an m × p matrix A of full column rank, m ≥ p, by Householder QR.
    function householder_lsq(A::Matrix{Float64}, c::Vector{Float64})
        R = copy(A)
        q = copy(c)
        m, p = size(R)
        u = zeros(m)
        for j in 1:p
            s = 0.0
            for i in j:m
                s += R[i, j]^2
            end
            α = R[j, j] > 0 ? -sqrt(s) : sqrt(s)
            for i in j:m
                u[i] = R[i, j]
            end
            u[j] -= α
            uu = 0.0
            for i in j:m
                uu += u[i]^2
            end
            iszero(uu) && continue
            for k in j:p
                t = 0.0
                for i in j:m
                    t += u[i] * R[i, k]
                end
                t *= 2 / uu
                for i in j:m
                    R[i, k] -= t * u[i]
                end
            end
            t = 0.0
            for i in j:m
                t += u[i] * q[i]
            end
            t *= 2 / uu
            for i in j:m
                q[i] -= t * u[i]
            end
        end
        y = zeros(p)
        for j in p:-1:1
            t = q[j]
            for k in (j + 1):p
                t -= R[j, k] * y[k]
            end
            y[j] = t / R[j, j]
        end
        return y
    end

    # Levenberg–Marquardt on the residual function `f(θ) -> Vector` (an empty vector marks an inadmissible
    # θ), with a forward-difference Jacobian of step `h` (backward where the forward point is inadmissible).
    # Stops after `iters` iterations or when no step lowers ‖r‖² by more than 1e-10 relative. Returns θ and
    # the ‖r‖² after each iteration.
    function levenberg_marquardt(f::F, θ0::Vector{Float64}, iters::Int, h::Float64) where {F}
        θ = copy(θ0)
        r = f(θ)
        cost = sum(abs2, r)
        history = Float64[cost]
        μ = 1.0e-3
        for _ in 1:iters
            J = Matrix{Float64}(undef, length(r), length(θ))
            for j in eachindex(θ)
                θj = copy(θ)
                θj[j] += h
                rj = f(θj)
                s = h
                if isempty(rj)
                    θj[j] = θ[j] - h
                    rj = f(θj)
                    s = -h
                end
                isempty(rj) && throw(ArgumentError("angular_fit: no admissible difference step for parameter $j"))
                for i in eachindex(r)
                    J[i, j] = (rj[i] - r[i]) / s
                end
            end
            JtJ = J' * J
            g = J' * r
            improved = false
            for _ in 1:30
                A = JtJ + μ * maximum(abs, JtJ) * one(JtJ)
                θn = θ - A \ g
                rn = f(θn)
                cn = isempty(rn) ? Inf : sum(abs2, rn)
                if cn < cost
                    improved = (cost - cn) / cost > 1.0e-10
                    θ, r, cost = θn, rn, cn
                    μ /= 3
                    break
                end
                μ *= 4
            end
            push!(history, cost)
            improved || break
        end
        return θ, history
    end

    # Last statements: the policy checks the functions defined above it.
    @strict_policy (:typestable, :noboxing)

end # module AngularFit

using .AngularFit
using QuantumEngine
using QuantumEngine: build_basis, Atom, Molecule
using QuantumEngine.IO: read_xyz
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using QuantumEngine.SCF: KohnSham, PackedJK, RestrictedReference, UnrestrictedReference, run_scf, SCFOptions, HartreeFock, DirectJK,
    total_density, alpha_density, beta_density
using QuantumEngine.DFT: DFT, AtomicGridSpec, BeckeWorkspace, XCWorkspace, resolve_functional, sg2_like_specs, sg3_like_specs,
    ShellPartition, DE2Radial, build_grid, orbit_size
using StrictModeTest: test_signatures
using Printf

const ORACLE_INPUTS = joinpath(pkgdir(QuantumEngine), "test", "oracle", "inputs")
const FUNCTIONALS = (:lda, :pbe, :blyp, :tpss)
const TRAINING = ("water", "o2")
const HELD_OUT = ("benzene",)
const RULES_FILE = joinpath(@__DIR__, "tuned_rules.jl")

# The geometries of test/reference/dft, as in bench/pruned_grid_energy.jl.
function molecule(name)
    name == "water" && return Molecule(
        [
            Atom("O", [0.0, 0.0, 0.1173] .* ANGSTROM_TO_BOHR), Atom("H", [0.0, 0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
            Atom("H", [0.0, -0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
        ]
    )
    name == "o2" && return Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("O", [1.208, 0.0, 0.0] .* ANGSTROM_TO_BOHR)]; multiplicity = 3)
    name == "benzene" && return Molecule(only(open(read_xyz, joinpath(ORACLE_INPUTS, "examples", "benzene.xyz"))).atoms)
    throw(ArgumentError("angular_fit: unknown molecule $name"))
end

# Densities of the converged Hartree–Fock run: (P,) restricted, (Pα, Pβ) unrestricted.
function densities(mol, bs)
    opts = SCFOptions(energy_tol = 1.0e-10)
    mol.multiplicity == 1 && return (total_density(run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = opts)),)
    res = run_scf(UnrestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = opts)
    return (alpha_density(res), beta_density(res))
end

# The two fits: the SG-like table, its full rule and the Lebedev rule whose orbits the tuned rule starts from.
const CONFIGS = (
    (name = "sg2", specs = sg2_like_specs, table = DFT.SG2_LIKE_TABLE, nradial = 75, parent = 302, start = 194),
    (name = "sg3", specs = sg3_like_specs, table = DFT.SG3_LIKE_TABLE, nradial = 99, parent = 590, start = 434),
)

# Orbit kinds, parameters θ and weights v of a Lebedev rule of the table.
function lebedev_orbits(order)
    kinds = Int[]
    θ = Float64[]
    v = Float64[]
    for (kind, a, b, w) in DFT.LEBEDEV_ORBITS[order]
        push!(kinds, kind)
        push!(v, parse(Float64, w))
        kind in (4, 5) && push!(θ, parse(Float64, a))
        kind == 6 && append!(θ, (parse(Float64, a), parse(Float64, b)))
    end
    return kinds, θ, v
end

# The start of a tuned rule: the orbits of the Lebedev rule `order` and one more orbit (a, a, b) at the middle
# of the widest gap between 0, the rule's parameters a of kind 4 and 1/√2.
function start_rule(order)
    kinds, θ, _ = lebedev_orbits(order)
    as = Float64[0.0, sqrt(0.5)]
    j = 1
    for kind in kinds
        kind == 4 && push!(as, θ[j])
        j += nparams(kind)
    end
    sort!(as)
    i = argmax(diff(as))
    return vcat(kinds, 4), vcat(θ, (as[i] + as[i + 1]) / 2)
end

sizes(kinds) = Float64[orbit_size(k) for k in kinds]

# One molecule of the fit or the evaluation: its target shells for the configuration and the inputs of the sums.
function molecule_data(name, cfg)
    mol = molecule(name)
    bs = build_basis(mol, "6-31g")
    return (name = name, mol = mol, bs = bs, P = densities(mol, bs), shells = target_shells(mol, cfg.specs(), cfg.parent), becke = BeckeWorkspace(mol))
end

# The orbit sums of the rule (kinds, θ) on every (molecule, functional) of `data`, one matrix each; `nothing`
# when θ is inadmissible.
function orbit_blocks(data, kinds, θ)
    N = sum(orbit_size, kinds)
    U = Matrix{Float64}(undef, 3, N)
    orbit = Vector{Int}(undef, N)
    rule_points!(U, orbit, kinds, θ) || return nothing
    blocks = Matrix{Float64}[]
    for d in data
        g = orbit_grid(d.mol, length(d.bs.shells), d.shells, U, orbit, d.becke)
        for f in FUNCTIONALS
            ws = XCWorkspace{Float64}(resolve_functional(Val(f), Float64), g, d.bs)
            push!(blocks, orbit_sums!(zeros(length(d.shells.r), length(kinds)), ws, d.P...))
        end
    end
    return blocks
end

# The shell energies of a Lebedev rule of the table on every (molecule, functional) of `data`.
function lebedev_energies(data, order)
    kinds, θ, v = lebedev_orbits(order)
    return [S * v for S in orbit_blocks(data, kinds, θ)]
end

# The StrictModeTest proof of the module's functions at the argument types of this run (every training
# molecule, so both the closed-shell and the spin methods of orbit_sums!).
function prove(data, kinds, θ)
    N = sum(orbit_size, kinds)
    U = Matrix{Float64}(undef, 3, N)
    orbit = Vector{Int}(undef, N)
    rule_points!(U, orbit, kinds, θ)
    sigs = Any[
        (rule_points!, (Matrix{Float64}, Vector{Int}, Vector{Int}, Vector{Float64})),
        (constrained_weights, (Matrix{Float64}, Vector{Float64}, Vector{Float64})),
        (ridge, (Matrix{Float64}, Vector{Float64}, Vector{Float64}, Float64, Vector{Float64})),
        (AngularFit.householder_lsq, (Matrix{Float64}, Vector{Float64})),
        (AngularFit.admissible, (Int, Vector{Float64}, Int)), (AngularFit.orbit_ab, (Int, Vector{Float64}, Int)), (nparams, (Int,)),
    ]
    for d in data
        g = orbit_grid(d.mol, length(d.bs.shells), d.shells, U, orbit, d.becke)
        push!(sigs, (target_shells, (typeof(d.mol), Dict{Int, AtomicGridSpec}, Int)))
        push!(sigs, (orbit_grid, (typeof(d.mol), Int, Shells, Matrix{Float64}, Vector{Int}, BeckeWorkspace{Float64})))
        for f in FUNCTIONALS
            ws = XCWorkspace{Float64}(resolve_functional(Val(f), Float64), g, d.bs)
            push!(sigs, (orbit_sums!, (Matrix{Float64}, typeof(ws), map(typeof, d.P)...)))
        end
    end
    lm_f = θ -> Float64[]
    push!(sigs, (levenberg_marquardt, (typeof(lm_f), Vector{Float64}, Int, Float64)))
    res = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    bad = filter(r -> r.status !== :pass, res)
    isempty(bad) || error("angular_fit: StrictModeTest test_signatures fails: ", bad)
    println("StrictModeTest test_signatures (:typestable, :noboxing): ", length(res), " signatures pass")
    return nothing
end

# One JSON line per (molecule, functional) with the errors of the shell energies of `E` against `Eref`.
function report(io, data, cfg, rule, npoints, E, Eref, set)
    k = 0
    for d in data, f in FUNCTIONALS
        k += 1
        e = E[k] .- Eref[k]
        @printf(
            io, "{\"config\":\"%s\",\"rule\":\"%s\",\"points\":%d,\"mol\":\"%s\",\"set\":\"%s\",\"functional\":\"%s\",\"shells\":%d,\"sum_error\":%.6e,\"max_shell_error\":%.6e,\"rms_shell_error\":%.6e}\n",
            cfg.name, rule, npoints, d.name, set, f, length(e), sum(e), maximum(abs, e), sqrt(sum(abs2, e) / length(e))
        )
    end
    return nothing
end

orbit_string(x) = @sprintf("%.17e", x)

# The orbit table of a fitted rule in the format of DFT.LEBEDEV_ORBITS: (kind, a, b, v), with b of kinds 4 and 5
# from a and the unit length.
function orbit_table(kinds, θ, v)
    rows = Tuple{Int, String, String, String}[]
    j = 1
    for (kind, w) in zip(kinds, v)
        a, b = kind <= 3 ? (0.0, 0.0) : kind == 4 ? (θ[j], sqrt(1 - 2 * θ[j]^2)) : kind == 5 ? (θ[j], sqrt(1 - θ[j]^2)) : (θ[j], θ[j + 1])
        j += nparams(kind)
        push!(rows, (kind, orbit_string(a), orbit_string(b), orbit_string(w)))
    end
    return rows
end

# Ridge weights λ tried: the penalty λ ‖v − v₀‖² pulls the orbit weights toward the start rule's (0 for the
# added orbit); λ = 0 is the plain fit.
const LAMBDAS = (0.0, 1.0e-14, 1.0e-13, 1.0e-12, 1.0e-11, 1.0e-10, 1.0e-9, 1.0e-8)

# Fits the parameters θ (from θ0) and the weights of the rule `kinds` on `train` with ridge weight λ.
function fit_rule(train, kinds, θ0, λ, v0, iters)
    b = reduce(vcat, lebedev_energies(train, 770))
    n = sizes(kinds)
    function resid(θ)
        blocks = orbit_blocks(train, kinds, θ)
        isnothing(blocks) && return Float64[]
        return ridge(reduce(vcat, blocks), b, n, λ, v0)[2]
    end
    θ, history = levenberg_marquardt(resid, θ0, iters, 1.0e-6)
    v = ridge(reduce(vcat, orbit_blocks(train, kinds, θ)), b, n, λ, v0)[1]
    return θ, v, history
end

# Σ over the shells of `data` of the squared error of the rule (kinds, θ, v) against the 770-point rule.
function shell_cost(data, kinds, θ, v)
    ref = lebedev_energies(data, 770)
    return sum(sum(abs2, S * v - r) for (S, r) in zip(orbit_blocks(data, kinds, θ), ref))
end

function fit(out, iters)
    rules = Dict{Int, Vector{Tuple{Int, String, String, String}}}()
    open(out, "w") do io
        for cfg in CONFIGS
            train = [molecule_data(n, cfg) for n in TRAINING]
            held = [molecule_data(n, cfg) for n in HELD_OUT]
            kinds, θ0 = start_rule(cfg.start)
            npts = sum(orbit_size, kinds)
            haskey(DFT.LEBEDEV_ORBITS, npts) && error("angular_fit: a tuned rule of $npts points would shadow the Lebedev rule")
            prove(train, kinds, θ0)
            v0 = vcat(lebedev_orbits(cfg.start)[3], 0.0)
            sk, sθ, sv = lebedev_orbits(cfg.start)
            println(io, "{\"config\":\"", cfg.name, "\",\"kind\":\"cv_start_rule\",\"points\":", cfg.start, ",\"validation_cost\":", shell_cost(train, sk, sθ, sv), "}")
            # λ by two-fold cross-validation within the training set (fit on one molecule, score on the other).
            cv = map(LAMBDAS) do λ
                c = 0.0
                for (fi, vi) in ((1, 2), (2, 1))
                    θf, vf, _ = fit_rule(train[fi:fi], kinds, θ0, λ, v0, iters)
                    c += shell_cost(train[vi:vi], kinds, θf, vf)
                end
                println(io, "{\"config\":\"", cfg.name, "\",\"kind\":\"cv\",\"lambda\":", λ, ",\"validation_cost\":", c, "}")
                @printf("%s: λ = %.0e, two-fold validation ‖r‖² %.4e\n", cfg.name, λ, c)
                c
            end
            λ = LAMBDAS[argmin(cv)]
            t = @elapsed θ, v, history = fit_rule(train, kinds, θ0, λ, v0, iters)
            @printf(
                "%s: %d points, %d parameters, λ = %.0e, ‖r‖² %.4e -> %.4e in %d iterations, %.0f s; min weight %.3e\n",
                cfg.name, npts, length(θ), λ, history[1], history[end], length(history) - 1, t, minimum(v)
            )
            println(
                io, "{\"config\":\"", cfg.name, "\",\"kind\":\"fit\",\"points\":", npts, ",\"parameters\":", length(θ), ",\"lambda\":", λ,
                ",\"seconds\":", t, ",\"cost_history\":", history, ",\"min_weight\":", minimum(v), "}"
            )
            rules[npts] = orbit_table(kinds, θ, v)
            for (set, data) in (("training", train), ("held-out", held))
                Eref = lebedev_energies(data, 770)
                report(io, data, cfg, "tuned", npts, [S * v for S in orbit_blocks(data, kinds, θ)], Eref, set)
                for order in (cfg.start, cfg.parent)
                    report(io, data, cfg, "lebedev", order, lebedev_energies(data, order), Eref, set)
                end
            end
            flush(io)
        end
    end
    open(RULES_FILE, "w") do io
        println(io, "# Tuned angular rules written by angular_fit.jl (fit mode): orbit tables (kind, a, b, v) in the format of")
        println(io, "# DFT.LEBEDEV_ORBITS, keyed by the number of points. `register_tuned_rules!()` adds them to that table so that")
        println(io, "# AtomicGridSpec and ShellPartition accept their sizes; it refuses a size the table already has.")
        println(io, "const TUNED_ORBITS = Dict{Int, Vector{Tuple{Int, String, String, String}}}(")
        for npts in sort!(collect(keys(rules)))
            println(io, "    $npts => [")
            for row in rules[npts]
                println(io, "        ", repr(row), ",")
            end
            println(io, "    ],")
        end
        println(io, ")")
        println(io, "")
        println(io, "function register_tuned_rules!()")
        println(io, "    for (n, orbits) in TUNED_ORBITS")
        println(io, "        haskey(QuantumEngine.DFT.LEBEDEV_ORBITS, n) && error(\"tuned_rules: the table already has a rule of \$n points\")")
        println(io, "        QuantumEngine.DFT.LEBEDEV_ORBITS[n] = orbits")
        println(io, "    end")
        println(io, "    return nothing")
        println(io, "end")
    end
    return nothing
end

# The SG-like grid table of `cfg` with its full rule replaced by the rule of `order` points.
function replaced_specs(cfg, order)
    specs = Dict{Int, AtomicGridSpec}()
    for (Z, (a, runs)) in cfg.table
        r2 = [(o == cfg.parent ? order : o, c) for (o, c) in runs]
        specs[Z] = AtomicGridSpec(cfg.nradial, order; pruning = ShellPartition(Symbol(cfg.name, "_", order), r2), radial = DE2Radial(cfg.nradial, a))
    end
    return specs
end

# The size of the tuned rule of a configuration.
tuned_size(cfg) = sum(orbit_size, start_rule(cfg.start)[1])

function energies(molname, out)
    include(RULES_FILE)
    Base.invokelatest(register_tuned_rules!)
    mol = molecule(molname)
    bs = build_basis(mol, "6-31g")
    ref = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference()
    methods = (:lda, :pbe, :blyp, :b3lyp, :pbe0, :b2plyp, :dsd_pbep86, :tpss)
    open(out, "w") do io
        for cfg in CONFIGS
            for (gname, spec) in (
                    "$(cfg.name)_like" => cfg.specs(), "$(cfg.name)_tuned$(tuned_size(cfg))" => replaced_specs(cfg, tuned_size(cfg)),
                    "$(cfg.name)_lebedev$(cfg.start)" => replaced_specs(cfg, cfg.start),
                )
                npoints = size(build_grid(mol, bs, spec).points, 2)
                for method in methods
                    m = KohnSham(resolve_functional(Val(method), Float64), PackedJK(); grid = spec)
                    t = @elapsed res = run_scf(ref, mol, bs, m; options = SCFOptions(energy_tol = 1.0e-10, max_iterations = 100))
                    @printf(
                        io, "{\"mol\":\"%s\",\"method\":\"%s\",\"grid\":\"%s\",\"points\":%d,\"energy\":%.15g,\"iterations\":%d,\"seconds\":%.3f}\n",
                        molname, method, gname, npoints, res.energy, res.iterations, t
                    )
                    flush(io)
                end
            end
        end
    end
    return nothing
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    if ARGS[1] == "fit"
        fit(ARGS[2], parse(Int, ARGS[3]))
    elseif ARGS[1] == "energies"
        energies(ARGS[2], ARGS[3])
    else
        throw(ArgumentError("angular_fit: the mode is fit or energies, not $(ARGS[1])"))
    end
end
