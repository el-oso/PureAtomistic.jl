# The PureQP benchmark gate of the constrained geometry step: every candidate solves
#
#     min ½ dᵀ H d + gᵀ d   subject to   C d = −r
#
# on the problems of `problems()` (water, benzene, tetraglycine; the Lindh model Hessian and a
# Hessian after three BFGS updates on a Morse run; 1, 3, 6 and 12 constraint rows), and the verdict
# of `verdict` says which solver the constrained step ships with.
#
#     julia -t N --check-bounds=auto --project=QuantumEngine/bench/geometry_qp \
#         QuantumEngine/bench/geometry_qp/gate.jl time [--arms a,b,…] [--out file]
#     julia --project=QuantumEngine/bench/geometry_qp QuantumEngine/bench/geometry_qp/gate.jl verdict file…
#
# `time` runs one warm process: for each problem the arms in 7 interleaved rounds (a warm-up call and
# the per-call times of `time_calls` in each), prints one JSON line per cell with the raw
# `samples_ns` of every arm and writes them to `--out`; `verdict` pools the lines of one run per
# thread count, prints the table and the verdict of the rule below. An arm whose kernel fails its
# StrictModeTest proof is not timed.
#
# The rule: a candidate replaces PureQP only if on every cell its median is below the faster PureQP
# algorithm's by more than the A/A noise band of that PureQP arm on that cell; otherwise the faster
# PureQP algorithm ships. The band of a cell is the relative difference of the medians of two
# identical arms run in the same rounds.

module GeometryQPGate

    include(joinpath(@__DIR__, "..", "common.jl"))
    include(joinpath(@__DIR__, "peptide.jl"))
    include(joinpath(@__DIR__, "..", "..", "test", "scans", "constrained_step_scan.jl"))

    using .ConstrainedStepScan
    using .Tetraglycine
    using LinearAlgebra: cond, norm, rank
    using PureTaylor: derivatives, variable
    using QuantumEngine.Geometry: Bend, Stretch, Torsion, bmatrix!, internals, model_hessian
    using StrictModeTest: test_signatures

    # --- the molecules ---------------------------------------------------------------------------------

    const MOLECULES = ("water", "benzene", "tetraglycine")
    const MORSE = (De = 0.2, a = 1.1, re = 2.3)   # Ha, 1/bohr, bohr: the model of `test/geometry_models.jl`

    function molecule(name::AbstractString)
        name == "tetraglycine" || return case_molecule(name)
        return Molecule(only(read_xyz(IOBuffer(Tetraglycine.xyz()); source = "tetraglycine")).atoms)
    end

    coordinates(mol::Molecule) = Float64[mol.atoms[i].position[k] for k in 1:3, i in eachindex(mol.atoms)]

    # --- the Morse run that supplies the second Hessian -------------------------------------------------

    # The sum over atom pairs of De (1 − exp(−a (r − re)))² and its 3 × natom gradient; the derivative
    # of a pair term with respect to r is the first-order PureTaylor series of the term.
    function morse(X::Matrix{Float64})
        n = size(X, 2)
        E = 0.0
        G = zeros(3, n)
        for j in 1:n, i in 1:(j - 1)
            d = X[:, i] - X[:, j]
            r = norm(d)
            t = MORSE.De * (1 - exp(-MORSE.a * (variable(Val(1), Val(1), Val(1), r) - MORSE.re)))^2
            e, dedr = derivatives(t, (1.0,))
            E += e
            G[:, i] .+= (dedr / r) .* d
            G[:, j] .-= (dedr / r) .* d
        end
        return E, G
    end

    """
        morse_run(X, H0; updates = 3, cap = 0.1) -> (X, G, H)

    Three steps `s = −H⁻¹ g` of the Morse run from `X`, each scaled so that no atom moves more than `cap`
    bohr, with the damped BFGS update of `H` (Nocedal and Wright, eq. 18.2) after each: the damping keeps
    `H` positive definite where the curvature `sᵀy` is not positive. Returns the last geometry, its
    gradient and the updated `H`.
    """
    function morse_run(X::Matrix{Float64}, H0::Matrix{Float64}; updates::Int = 3, cap::Float64 = 0.1)
        H = copy(H0)
        _, G = morse(X)
        for _ in 1:updates
            s = -(H \ vec(G))
            step = maximum(norm, eachcol(reshape(s, 3, :)))
            step > cap && (s .*= cap / step)
            X1 = X + reshape(s, 3, :)
            _, G1 = morse(X1)
            y = vec(G1) - vec(G)
            Hs = H * s
            sHs = s' * Hs
            θ = s' * y >= 0.2 * sHs ? 1.0 : 0.8 * sHs / (sHs - s' * y)
            y = θ * y + (1 - θ) * Hs
            H = H - (Hs * Hs') / sHs + (y * y') / (s' * y)
            X, G = X1, G1
        end
        return X, G, H
    end

    # --- the problems --------------------------------------------------------------------------------------

    """
        Problem

    One cell's data: `H` (`n × n`, positive definite), `g`, `C` (`m × n`, full row rank) and `r`, with the
    names of its molecule and Hessian.
    """
    struct Problem
        molecule::String
        hessian::String
        H::Matrix{Float64}
        g::Vector{Float64}
        C::Matrix{Float64}
        r::Vector{Float64}
    end

    Base.nameof(p::Problem) = string(p.molecule, "/", p.hessian, "/m", length(p.r))
    dimension(p::Problem) = length(p.g)

    const PATTERN = (Stretch, Bend, Torsion)

    # The `m_int` primitives of `prims` that a problem constrains: the kinds in the order of `PATTERN`
    # in turn, each kind spaced evenly through its primitives. `nothing` where there are too few.
    function pick_primitives(prims, m_int::Int)
        bykind = [findall(p -> p.kind === k, prims) for k in PATTERN]
        taken = zeros(Int, 3)
        chosen = Int[]
        while length(chosen) < m_int
            progressed = false
            for k in 1:3
                length(chosen) < m_int || break
                idx = bykind[k]
                taken[k] < length(idx) || continue
                stride = max(length(idx) ÷ max(1, min(length(idx), cld(m_int, 3))), 1)
                push!(chosen, idx[min(1 + taken[k] * stride, length(idx))])
                taken[k] += 1
                progressed = true
            end
            progressed || return nothing
        end
        return length(unique(chosen)) == m_int ? chosen : nothing
    end

    # The `m` constraint rows over the B-matrix `B` of primitives `prims`: three unit rows of atom 1
    # when `m ≥ 6`, the rest rows of internal primitives. `nothing` when there are too few primitives
    # or the rows are dependent.
    function constraint_matrix(prims, B::Matrix{Float64}, m::Int)
        frozen = m >= 6
        chosen = pick_primitives(prims, m - (frozen ? 3 : 0))
        isnothing(chosen) && return nothing
        C = zeros(m, size(B, 2))
        row = 0
        if frozen
            for k in 1:3
                C[row += 1, k] = 1.0
            end
        end
        for c in chosen
            C[row += 1, :] = B[c, :]
        end
        return rank(C) == m ? C : nothing
    end

    # The right-hand side of `m` rows: alternating in sign, 5e-3 to 1.5e-2 in size.
    residual(m::Int) = [(isodd(i) ? 1 : -1) * 5.0e-3 * (1 + (i - 1) % 3) for i in 1:m]

    const ROWS = (1, 3, 6, 12)

    """
        problems() -> Vector{Problem}

    The cells of the gate: for each molecule the Lindh model Hessian at its geometry, and the Hessian of
    three BFGS updates on a Morse run with the gradient and the constraint rows at the last geometry of
    the run, each with every number of rows in `ROWS` for which the molecule has enough primitives (12
    rows are a frozen atom and nine internal rows).
    """
    function problems()
        out = Problem[]
        for name in MOLECULES
            mol = molecule(name)
            ri = internals(mol)
            X0 = coordinates(mol)
            H0 = model_hessian(mol, Val(:lindh_simplified))
            _, G0 = morse(X0)
            X3, G3, H3 = morse_run(X0, H0)
            bmatrix!(ri, X3)
            B3 = copy(ri.B)
            bmatrix!(ri, X0)
            B0 = copy(ri.B)
            for (hname, H, G, B) in (("lindh", H0, G0, B0), ("bfgs", H3, G3, B3)), m in ROWS
                C = constraint_matrix(ri.primitives, B, m)
                isnothing(C) || push!(out, Problem(name, hname, H, vec(G), C, residual(m)))
            end
        end
        return out
    end

    # --- the arms ----------------------------------------------------------------------------------------------

    const ALL_ARMS = ("daqp", "ipm", "kkt_getrf", "kkt_lu", "kkt_bk", "ipnewton")
    const KKT_ARMS = ("kkt_getrf", "kkt_lu", "kkt_bk")

    # The arms `names` of a problem, each as `name => call`; `call()` writes the step into the arm's own
    # buffer and returns it. `aa_daqp` and `aa_ipm` are second instances of the PureQP arms (A/A).
    function arms(p::Problem, names)
        n = dimension(p)
        H, g, C, r = p.H, p.g, p.C, p.r
        out = Pair{String, Any}[]
        for name in names
            dx = zeros(n)
            if name in ("daqp", "aa_daqp")
                w = daqp_workspace(H, g, C, r)
                push!(out, name => () -> daqp_step(dx, w, H, g, C, r))
            elseif name in ("ipm", "aa_ipm")
                w = ipm_workspace(H, g, C, r)
                push!(out, name => () -> ipm_step(dx, w, H, g, C, r))
            elseif name == "ipnewton"
                push!(out, name => () -> ipnewton_step(dx, H, g, C, r))
            elseif name in KKT_ARMS
                ws = KKTWorkspace{Float64}(n, length(r))
                f = name == "kkt_getrf" ? kkt_getrf_step! : name == "kkt_lu" ? kkt_lu_step : kkt_bk_step
                push!(out, name => () -> f(dx, ws, H, g, C, r))
            else
                throw(ArgumentError("gate: unknown arm $name"))
            end
        end
        return out
    end

    # The condition number of the KKT matrix of the problem.
    function kkt_condition(p::Problem)
        ws = KKTWorkspace{Float64}(dimension(p), length(p.r))
        kkt_assemble!(ws, p.H, p.g, p.C, p.r)
        return cond(ws.K)
    end

    """
        agreement(p::Problem, names) -> (; kappa, arms)

    For each arm in `names` (`arms[name]`) the difference `‖dx − dx_ref‖∞` of its step from the
    `kkt_getrf` step and the residual `‖C dx + r‖∞`, both in units of `κ eps`, with `κ` the condition
    number of the KKT matrix.
    """
    function agreement(p::Problem, names)
        κ = kkt_condition(p)
        ref = copy(last(only(arms(p, ("kkt_getrf",))))())
        out = Dict{String, NamedTuple{(:deviation, :residual), Tuple{Float64, Float64}}}()
        for (name, call) in arms(p, names)
            dx = call()
            out[name] = (; deviation = norm(dx - ref, Inf) / (κ * eps()), residual = norm(p.C * dx + p.r, Inf) / (κ * eps()))
        end
        return (; kappa = κ, arms = out)
    end

    # The constant `c` of the class (b) bound `c κ(KKT) eps` on the difference of a step from the
    # `kkt_getrf` step and on its residual. Measured on the 22 cells: PureDAQP at most 0.42, PureIPM at most
    # 1.63 (at the tolerance 1e-12), the Bunch–Kaufman arm 0.42, the `lu!` arm 0 (the same factorization
    # as `kkt_getrf`), in units of κ eps (κ from 40 to 460); the power of ten above the largest. Fixed.
    const AGREEMENT_C = 10.0

    accurate(a) = a.deviation <= AGREEMENT_C && a.residual <= AGREEMENT_C

    # --- the proofs ----------------------------------------------------------------------------------------------

    """
        arm_proof(name, p::Problem) -> Union{Nothing, String}

    `nothing` if the kernel of the arm passes `test_signatures` for `(:typestable, :noboxing)` (and
    `:noalloc` for a name ending in `!`) on its concrete signature for `p`; otherwise the finding.
    """
    function arm_proof(name::AbstractString, p::Problem)
        V, M = Vector{Float64}, Matrix{Float64}
        sigs = if name == "daqp"
            [(daqp_step, (V, typeof(daqp_workspace(p.H, p.g, p.C, p.r)), M, V, M, V))]
        elseif name == "ipm"
            [(ipm_step, (V, typeof(ipm_workspace(p.H, p.g, p.C, p.r)), M, V, M, V))]
        elseif name == "ipnewton"
            [(ipnewton_step, (V, M, V, M, V))]
        elseif name == "kkt_getrf"
            [(kkt_getrf_step!, (V, KKTWorkspace{Float64}, M, V, M, V))]
        elseif name == "kkt_lu"
            [(kkt_lu_step, (V, KKTWorkspace{Float64}, M, V, M, V))]
        elseif name == "kkt_bk"
            [(kkt_bk_step, (V, KKTWorkspace{Float64}, M, V, M, V))]
        else
            throw(ArgumentError("gate: unknown arm $name"))
        end
        guarantees = name == "kkt_getrf" ? (:typestable, :noboxing, :noalloc) : (:typestable, :noboxing)
        try
            results = test_signatures(sigs; guarantees)
            failed = [r for r in results if r.status !== :pass]
            return isempty(failed) ? nothing : join((sprint(show, r) for r in failed), "; ")
        catch e
            return first(sprint(showerror, e), 700)
        end
    end

    """
        require_proofs(names, p::Problem)

    Throws unless the kernel of every arm in `names` passes `arm_proof`: an arm that fails is not timed.
    """
    function require_proofs(names, p::Problem)
        for nm in names
            finding = arm_proof(nm, p)
            isnothing(finding) || error("gate: arm $nm fails its StrictModeTest proof, so it is not timed: $finding")
        end
        return nothing
    end

    # --- timing ------------------------------------------------------------------------------------------------------

    const ROUNDS = 7

    # The calls one round times of an arm: about 0.1 s of calls, from 5 to 400.
    function round_reps(call)
        call()
        t = time_ns()
        call()
        return clamp(round(Int, 1.0e8 / max(time_ns() - t, 1)), 5, 400)
    end

    """
        time_cell(p::Problem, names) -> NamedTuple

    The raw per-call times (ns) and medians of the arms `names` and of an A/A arm (`aa_<name>`, a second
    instance) of each PureQP arm among them, on `p`, in 7 rounds in which every arm is timed in turn
    with its warm-up call. The `agreement` of the arms comes first: any arm but `ipnewton` outside
    `AGREEMENT_C` stops the run.
    """
    function time_cell(p::Problem, names)
        check = agreement(p, names)
        for (name, a) in check.arms
            accurate(a) || name == "ipnewton" ||
                error("gate: arm $name on $(nameof(p)) differs from the KKT step by $(a.deviation) κ eps, residual $(a.residual) κ eps (bound $(AGREEMENT_C))")
        end
        calls = arms(p, (names..., ("aa_" * nm for nm in PUREQP if nm in names)...))
        reps = Dict(name => round_reps(call) for (name, call) in calls)
        samples = Dict(name => Int[] for (name, _) in calls)
        for _ in 1:ROUNDS, (name, call) in calls
            time_calls(call, reps[name])
            append!(samples[name], LAST_SAMPLES)
        end
        return (;
            problem = nameof(p), molecule = p.molecule, hessian = p.hessian, n = dimension(p), m = length(p.r),
            kappa = check.kappa,
            arms = Dict(
                name => (;
                    median_ns = sorted_median(sort(s)), samples_ns = s,
                    deviation = haskey(check.arms, name) ? check.arms[name].deviation : 0.0,
                    residual = haskey(check.arms, name) ? check.arms[name].residual : 0.0,
                ) for (name, s) in samples
            ),
        )
    end

    # --- the verdict ------------------------------------------------------------------------------------------------------

    const PUREQP = ("daqp", "ipm")

    # The median of an arm of a cell (a `to_julia` of its JSON line).
    arm_median(cell, name) = Float64(cell["arms"][name]["median_ns"])

    """
        cell_row(cell) -> NamedTuple

    The comparison of one cell: the faster PureQP arm `ref` and its time `t_ref`, the A/A band of that
    arm (`|aa − arm| / arm`), the PureQP medians, and for the best KKT arm and for `ipnewton` (`NaN` for
    an arm not timed) its time, the ratio candidate / PureQP (the plan's speed-up) and its reciprocal,
    whether its step agrees with the KKT step within `AGREEMENT_C κ eps`, and whether it is accurate and
    below the PureQP arm by more than the band.
    """
    function cell_row(cell)
        present(name) = haskey(cell["arms"], name)
        pq = [nm for nm in PUREQP if present(nm)]
        isempty(pq) && throw(ArgumentError("gate: cell $(cell["problem"]) has no PureQP arm"))
        ref = pq[argmin([arm_median(cell, nm) for nm in pq])]
        t_ref = arm_median(cell, ref)
        band = abs(arm_median(cell, "aa_" * ref) - t_ref) / t_ref
        kkt = [nm for nm in KKT_ARMS if present(nm)]
        t_kkt = isempty(kkt) ? NaN : minimum(arm_median(cell, nm) for nm in kkt)
        t_ipn = present("ipnewton") ? arm_median(cell, "ipnewton") : NaN
        ok(name) = !present(name) || (cell["arms"][name]["deviation"] <= AGREEMENT_C && cell["arms"][name]["residual"] <= AGREEMENT_C)
        cand(t, accurate) = (; time_ns = t, ratio = t / t_ref, speedup = t_ref / t, accurate, wins = accurate && t < t_ref * (1 - band))
        return (;
            problem = cell["problem"], ref, t_ref, band, kkt = cand(t_kkt, all(ok, KKT_ARMS)), ipnewton = cand(t_ipn, ok("ipnewton")),
            daqp = present("daqp") ? arm_median(cell, "daqp") : NaN, ipm = present("ipm") ? arm_median(cell, "ipm") : NaN,
        )
    end

    """
        verdict(rows) -> NamedTuple

    The decision of the rule over the `cell_row`s of every cell and thread count: a candidate (`kkt`,
    `ipnewton`) wins only if its `wins` holds on every row; of two winners the one with the smaller
    geometric mean of the time ratio ships; with none, the PureQP algorithm with the smaller geometric
    mean of its time over the rows ships. `undecided` lists the candidates not timed on every row.
    """
    function verdict(rows)
        isempty(rows) && throw(ArgumentError("gate: no cells"))
        complete(c) = all(r -> !isnan(getproperty(r, c).time_ns), rows)
        undecided = [c for c in (:kkt, :ipnewton) if !complete(c)]
        gm(f) = exp(sum(r -> log(f(r)), rows) / length(rows))
        winners = [c for c in (:kkt, :ipnewton) if complete(c) && all(r -> getproperty(r, c).wins, rows)]
        ipm_timed = all(r -> !isnan(r.ipm), rows)
        pureqp = ipm_timed ? (gm(r -> r.daqp) <= gm(r -> r.ipm) ? "PureDAQP" : "PureIPM") : "PureDAQP"
        ships = isempty(winners) ? pureqp : string(winners[argmin([gm(r -> getproperty(r, c).ratio) for c in winners])])
        return (; ships, winners, undecided, pureqp, ipm_timed)
    end

    # --- the driver ---------------------------------------------------------------------------------------------------------

    function main(args)
        mode = isempty(args) ? "" : args[1]
        if mode == "time"
            iszero(Base.JLOptions().check_bounds) || error("gate: run with --check-bounds=auto")
            BLAS.set_num_threads(Threads.nthreads())
            names = Tuple(split(getopt(args, "arms", join(ALL_ARMS, ",")), ","))
            # `--arms` defaults to every arm, so a default run stops at the first arm whose proof fails.
            ps = problems()
            require_proofs(names, first(ps))
            out = getopt(args, "out", "")
            meta = run_meta()
            io = isempty(out) ? devnull : open(out, "w")
            for p in ps
                line = json_line((; meta, cell = time_cell(p, names)))
                println(line)
                println(io, line)
            end
            close(io)
        elseif mode == "verdict"
            lines = [to_julia(parse_json_value(l)) for f in args[2:end] for l in eachline(f) if startswith(l, '{')]
            rows = [(; threads = l["meta"]["julia_threads"], cell_row(l["cell"])...) for l in lines]
            for r in rows
                println(
                    r.threads, " ", r.problem, " ref=", r.ref, " band=", round(r.band; digits = 3),
                    " kkt/pureqp=", round(r.kkt.ratio; digits = 3), " ipnewton/pureqp=", round(r.ipnewton.ratio; digits = 3),
                )
            end
            println(verdict(rows))
        else
            error("gate: usage: gate.jl time [--arms …] [--out file] | verdict file…")
        end
        return nothing
    end

end

if abspath(PROGRAM_FILE) == @__FILE__
    GeometryQPGate.main(ARGS)
end
