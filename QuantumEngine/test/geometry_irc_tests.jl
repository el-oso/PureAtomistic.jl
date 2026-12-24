# The intrinsic reaction coordinate `irc`, its step `irc_step!` and its files, on the analytic models of
# `GeometryModels` and on H₃ UHF/STO-3G.

@testmodule IRCCheck begin
    using QuantumEngine.System: Atom, Molecule

    export with_masses

    "`mol` with the mass `m[a]` on atom `a`."
    function with_masses(mol::Molecule{T}, m) where {T}
        atoms = [Atom{T}(a.Z, a.symbol, a.position, a.ghost, T(m[i])) for (i, a) in enumerate(mol.atoms)]
        return Molecule(atoms; charge = mol.charge, multiplicity = mol.multiplicity)
    end
end

@testitem "irc: quartic" setup = [GeometryModels, IRCCheck] begin
    using .GeometryModels: quartic_problem, hessian
    using .IRCCheck: with_masses
    using QuantumEngine.Geometry: irc, IRCResult
    using LinearAlgebra: norm
    for T in (Float64, Float32)
        # `c = 1` puts the minima at ±0.5 u, five steps of 0.1 from the saddle; the path stays on `u`.
        p = quartic_problem(T; c = 1, seed = 20)
        mol = with_masses(p.mol0, ones(4))
        hev = m -> hessian(p.model, m)
        step = T(0.1)
        r = irc(p.model, hev, mol; rule = :euler, step)
        @test r isa IRCResult{T}
        u = copy(p.u)
        u[argmax(abs.(u))] < 0 && (u .*= -1)
        a = T(0.5)
        # The forward branch ends at `+a u` (the largest component of `u` positive), the backward at `-a u`.
        @test r.ts_index == 6 && length(r.s) == 11 && r.reasons == (:gradient, :gradient)
        @test norm(vec(r.geometries[end] - p.X0) - a * u) <= step
        @test norm(vec(r.geometries[1] - p.X0) + a * u) <= step
        # `s` advances by `step` to 8 eps, symmetric about the saddle.
        @test all(abs.(diff(r.s) .- step) .<= 8 * eps(T))
        @test iszero(r.s[r.ts_index]) && GeometryModels.same(r.s, -reverse(r.s))
        @test GeometryModels.same(r.geometries[r.ts_index], p.X0)
        # Energies decrease from the saddle along both branches up to the stopping point.
        @test all(diff(r.energies[r.ts_index:end]) .< 0) && all(diff(r.energies[1:r.ts_index]) .> 0)
        @test GeometryModels.same(r.energies[r.ts_index], p.model(mol)[1])
        @test issorted(r.eigenvalues) && r.eigenvalues[1] < 0 && all(>(0), r.eigenvalues[2:end])
        # Single branches are the halves of the path.
        f = irc(p.model, hev, mol; rule = :euler, step, direction = :forward)
        @test f.ts_index == 1 && f.reasons == (:none, :gradient) && GeometryModels.same(f.s, r.s[r.ts_index:end]) && GeometryModels.same(f.geometries, r.geometries[r.ts_index:end])
        bk = irc(p.model, hev, mol; rule = :euler, step, direction = :backward)
        @test bk.ts_index == length(bk.s) && bk.reasons == (:gradient, :none) && GeometryModels.same(bk.s, r.s[1:r.ts_index])
        # The step limit.
        m = irc(p.model, hev, mol; rule = :euler, step, max_points = 2)
        @test m.reasons == (:max_points, :max_points) && length(m.s) == 5
        # The model Hessian (positive definite) takes its lowest mode without the index test.
        pm = quartic_problem(T; c = 1, seed = 20, lindh = true)
        rm = irc(pm.model, nothing, with_masses(pm.mol0, ones(4)); rule = :euler, step, hessian = :model, max_points = 2)
        @test rm.ts_index == 3 && length(rm.s) == 5
    end
end

@testitem "irc: mass weighting" setup = [GeometryModels, IRCCheck] begin
    using .GeometryModels: quartic_problem, hessian
    using .IRCCheck: with_masses
    using QuantumEngine.Geometry: irc, irc_step!, IRCWorkspace
    using LinearAlgebra: Symmetric, dot, eigen, norm
    for T in (Float64, Float32)
        m = T[1.008, 12.011, 14.007, 2.014]
        sq = sqrt.(m)
        # `irc_step!`: the step has the mass-weighted length `s` and the direction `M^(-1) g`.
        G = T[0.3 -0.1 0.2 0.05; 0.1 0.4 -0.2 0.1; -0.2 0.3 0.1 0.6]
        X = T[0.0 1.8 0.4 -0.3; 0.0 0.2 2.0 0.5; 0.0 0.1 -0.3 1.9]
        X1 = irc_step!(copy(X), IRCWorkspace{T}(4), G, sq, T(0.1))
        d = X1 - X
        @test abs(norm(d .* sq') - T(0.1)) <= 8 * eps(T)
        @test norm(d + T(0.1) * (G ./ m') / norm(G ./ sq')) <= 8 * eps(T)
        # A whole path: every step has the mass-weighted length `step`, to the rounding of the position
        # differences, `2 eps √m_max ‖X‖`; the first forward step is `step M^(-1/2) v` with `v` the unit
        # eigenvector of the negative eigenvalue of `M^(-1/2) K M^(-1/2)` (the rigid motions have none).
        p = quartic_problem(T; c = 1, seed = 21)
        mol = with_masses(p.mol0, m)
        r = irc(p.model, mm -> hessian(p.model, mm), mol; rule = :euler, step = T(0.1), max_points = 6)
        @test length(r.s) >= 5
        for k in 1:(length(r.s) - 1)
            δ = r.geometries[k + 1] - r.geometries[k]
            tol = 2 * eps(T) * maximum(sq) * norm(r.geometries[k + 1])
            k == r.ts_index - 1 || @test abs(norm(δ .* sq') - T(0.1)) <= tol
        end
        δ = r.geometries[r.ts_index + 1] - p.X0
        S = repeat(1 ./ sqrt.(m), inner = 3)
        v = eigen(Symmetric(Float64.(S .* hessian(p.model, p.mol0) .* S'))).vectors[:, 1]
        @test abs(abs(dot(vec(δ .* sq'), v)) - T(0.1)) <= 2 * eps(T) * maximum(sq) * norm(r.geometries[r.ts_index + 1])
    end
    @test_throws "geometry: the mass-weighted gradient has the norm 0.0" irc_step!(zeros(3, 2), IRCWorkspace{Float64}(2), zeros(3, 2), ones(2), 0.1)
    @test_throws "geometry: the IRC step length must be positive" irc_step!(zeros(3, 2), IRCWorkspace{Float64}(2), ones(3, 2), ones(2), 0.0)
    @test_throws "geometry: the IRC step is for 3 atoms" irc_step!(zeros(3, 2), IRCWorkspace{Float64}(2), ones(3, 2), ones(3), 0.1)
    @test_throws "geometry: the IRC workspace needs at least 0 atoms" IRCWorkspace{Float64}(-1)
end

@testitem "irc: energy-rise stop" setup = [GeometryModels, IRCCheck] begin
    using .GeometryModels: quartic_problem, hessian
    using .IRCCheck: with_masses
    using QuantumEngine.Geometry: irc
    using QuantumEngine.Units: HARTREE_TO_KCAL
    rise = 0.1 / HARTREE_TO_KCAL
    # Along `u` the energy is `-t²/2 + c t⁴` with its minimum at `t = a = 1/(2√c)`; point `k` lies at `t = 0.1 k` or at
    # the point the steepest-descent Euler step returns to. With `a = 0.45` the fifth point lies above the fourth by more
    # than `rise`, which is where the rule first applies.
    p = quartic_problem(Float64; c = 1 / (4 * 0.45^2), seed = 22)
    mol = with_masses(p.mol0, ones(4))
    r = irc(p.model, m -> hessian(p.model, m), mol; rule = :euler)
    i = r.ts_index
    @test r.reasons == (:energy_rise, :energy_rise) && length(r.s) == 11
    @test r.energies[i + 5] - r.energies[i + 4] > rise && all(r.energies[(i + 2):(i + 4)] .< r.energies[(i + 1):(i + 3)])
    # With `a = 0.15` point 2 lies above point 1 by more than `rise` and the path goes on: point 3 returns to point 1's
    # energy and point 4 is the first at which the rule stops it.
    p = quartic_problem(Float64; c = 1 / (4 * 0.15^2), seed = 22)
    mol = with_masses(p.mol0, ones(4))
    r = irc(p.model, m -> hessian(p.model, m), mol; rule = :euler)
    i = r.ts_index
    @test r.energies[i + 2] - r.energies[i + 1] > rise
    @test r.reasons == (:energy_rise, :energy_rise) && length(r.s) == 9
    @test r.energies[i + 4] - r.energies[i + 3] > rise && r.energies[i + 3] - r.energies[i + 2] < 0
end

@testitem "irc: bad start" setup = [GeometryModels, IRCCheck] begin
    using .GeometryModels: quartic_problem, hessian, displaced
    using .IRCCheck: with_masses
    using QuantumEngine.Geometry: irc, OptimizationStepError
    using LinearAlgebra: Symmetric, eigen
    p = quartic_problem(Float64; c = 1, seed = 23)
    calls = Ref(0)
    counted(m) = (calls[] += 1; p.model(m))
    hev = m -> hessian(p.model, m)
    # A minimum: every curvature positive.
    minimum_mol = with_masses(displaced(Float64, p.X0, 0.5 .* p.u), ones(4))
    @test_throws "geometry: irc needs a start whose reduced mass-weighted Hessian has an eigenvalue below" irc(counted, hev, minimum_mol)
    # A Hessian whose only negative curvature is a translation: the reduction removes it.
    t = zeros(length(p.X0))
    t[1:3:end] .= 0.5
    pos = Matrix(Symmetric(3 .* (p.Q * p.Q') - 5 .* (t * t')))
    @test minimum(eigen(Symmetric(pos)).values) < -1
    @test_throws "geometry: irc needs a start" irc(counted, m -> pos, with_masses(p.mol0, ones(4)))
    @test iszero(calls[])
    # Arguments and failures.
    mol = with_masses(p.mol0, ones(4))
    @test_throws "geometry: direction must be :both, :forward or :backward, got :up" irc(p.model, hev, mol; direction = :up)
    @test_throws "geometry: rule must be :quadratic or :euler, got :rk4" irc(p.model, hev, mol; rule = :rk4)
    @test_throws "geometry: hessian_every must be at least 0, got -1" irc(p.model, hev, mol; hessian_every = -1)
    @test_throws "geometry: hessian must be :exact or :model, got :lindh" irc(p.model, hev, mol; hessian = :lindh)
    @test_throws "geometry: the IRC step must be positive and finite" irc(p.model, hev, mol; step = 0.0)
    @test_throws "geometry: grad_tol must be positive and finite" irc(p.model, hev, mol; grad_tol = -1.0)
    @test_throws "geometry: max_points must be at least 1" irc(p.model, hev, mol; max_points = 0)
    @test_throws "geometry: the masses must be positive" irc(p.model, hev, with_masses(p.mol0, [1.0, 1.0, 1.0, 0.0]))
    err = try
        irc(p.model, nothing, mol)
    catch e
        e
    end
    @test err isa OptimizationStepError && err.cause isa ArgumentError && occursin("failed at the Hessian", err.failure.msg)
    # The fourth call is the second point of the first (backward) branch.
    n = Ref(0)
    bad(m) = (n[] += 1; n[] == 4 ? error("evaluator failed") : p.model(m))
    err = try
        irc(bad, hev, mol)
    catch e
        e
    end
    @test err isa OptimizationStepError && occursin("failed at point 3 of the backward branch", err.failure.msg)
    @test err.cause isa ErrorException && err.cause.msg == "evaluator failed"
end

@testitem "irc: symmetric start" setup = [GeometryModels, IRCCheck] begin
    using QuantumEngine: Geometry
    using LinearAlgebra: I, norm
    using .GeometryModels: quartic_problem, hessian
    using .IRCCheck: with_masses
    using QuantumEngine.Geometry: irc
    using Random: Xoshiro, randn
    # A collinear symmetric triatomic whose transition vector is the antisymmetric stretch: the components of atoms 1 and 3 have
    # equal magnitude and opposite sign up to rounding. The forward branch moves atom 1 toward +z whatever the
    # rounding of the Hessian is.
    # The tie width is above the noise of Float64 Hessians only: for Float32, `sqrt(eps)` is above the width. A vector with
    # a clear largest component keeps its sign when it is positive and is negated when it is negative; a tie is decided by the
    # first of the tied components.
    tv(x) = Geometry._transition_vector!(zeros(3), Matrix(1.0I, 3, 3), reshape([x; zeros(6)], 3, 3))
    @test GeometryModels.same(tv([0.3, 0.9, -0.2] ./ norm([0.3, 0.9, -0.2])), [0.3, 0.9, -0.2] ./ norm([0.3, 0.9, -0.2]))
    @test GeometryModels.same(tv([0.3, -0.9, 0.2] ./ norm([0.3, -0.9, 0.2])), [-0.3, 0.9, -0.2] ./ norm([0.3, -0.9, 0.2]))
    @test tv([-0.7, 0.7 + 1.0e-5, 0.1])[1] > 0 && tv([0.7, -0.7 - 1.0e-5, 0.1])[1] > 0
    for T in (Float64,)
        X0 = T[0 0 0; 0 0 0; -1.7 0 1.7]
        u = zeros(T, 9)
        u[3] = -1 / sqrt(T(2))
        u[9] = 1 / sqrt(T(2))
        p = quartic_problem(T; X0, lead = reshape(u, :, 1), c = 1, seed = 24)
        mol = with_masses(p.mol0, fill(1.008, 3))
        rng = Xoshiro(7)
        moves = map(1:40) do _
            E = randn(rng, T, 9, 9)
            noise = T(1.0e-6) .* (E + E') ./ 2
            r = irc(p.model, m -> hessian(p.model, m) + noise, mol; max_points = 2)
            r.geometries[r.ts_index + 1][3, 1] > X0[3, 1]
        end
        @test all(moves)
    end
end

@testitem "irc: generic" setup = [GeometryModels, IRCCheck] begin
    using .GeometryModels: quartic_problem, hessian
    using .IRCCheck: with_masses
    using OffsetArrays: OffsetArray, OffsetVector
    using QuantumEngine.Geometry: irc
    using QuantumEngine.System: Molecule
    p = quartic_problem(Float64; c = 1, seed = 25)
    mol = with_masses(p.mol0, [1.0, 2.0, 3.0, 4.0])
    hev = m -> hessian(p.model, m)
    base = irc(p.model, hev, mol; max_points = 3)
    for other in (Molecule(OffsetVector(mol.atoms, -3:0)), Molecule(view([mol.atoms; mol.atoms], 1:4)))
        r = irc(p.model, hev, other; max_points = 3)
        @test GeometryModels.same(r.s, base.s) && GeometryModels.same(r.energies, base.energies) && GeometryModels.same(r.geometries, base.geometries) && GeometryModels.same(r.gnorms, base.gnorms)
    end
    offset_ev(m) = (r = p.model(m); (r[1], OffsetArray(r[2], 0:2, 0:3)))
    offset_hev(m) = OffsetArray(hev(m), 0:11, 0:11)
    r = irc(offset_ev, offset_hev, mol; max_points = 3)
    @test GeometryModels.same(r.s, base.s) && GeometryModels.same(r.energies, base.energies) && GeometryModels.same(r.geometries, base.geometries)
end

@testmodule IRCCapture begin
    using QuantumEngine
    using QuantumEngine.Units: BOHR_TO_ANGSTROM
    using QuantumEngine.Geometry: IRCResult
    using QuantumEngine.System: Atom, Molecule

    export capture_path, CAPTURED

    const CAPTURED = joinpath(pkgdir(QuantumEngine), "test", "oracle", "captured")

    # The path of the capture `h3_irc_sto3g` read from its files (the molecule is its transition state, the fourth frame): the frames of the xyz (Å to bohr) and the columns of the CSV.
    function capture_path()
        rows = [split(l, ',') for l in readlines(joinpath(CAPTURED, "h3_irc_sto3g.irc_profile.csv"))[2:end]]
        s = [parse(Float64, r[2]) for r in rows]
        E = [parse(Float64, r[3]) for r in rows]
        g = [parse(Float64, r[5]) for r in rows]
        lines = readlines(joinpath(CAPTURED, "h3_irc_sto3g.irc_path.xyz"))
        n = parse(Int, lines[1])
        X = [
            [parse(Float64, split(lines[(k - 1) * (n + 2) + 2 + i])[1 + c]) / BOHR_TO_ANGSTROM for c in 1:3, i in 1:n]
                for k in eachindex(rows)
        ]
        mol = Molecule([Atom("H", X[4][:, a]) for a in 1:n]; multiplicity = 2)
        return IRCResult{Float64}(s, E, g, X, 4, (:energy_rise, :energy_rise), Float64[]), mol
    end
end

@testitem "irc: files" setup = [IRCCapture] begin
    using QuantumEngine: Vibrations
    using QuantumEngine.Input: InputFile, parse_inp
    using QuantumEngine.Geometry: write_irc_xyz, write_irc_csv, IRCResult
    using QuantumEngine.System: Molecule
    using .IRCCapture: capture_path, CAPTURED
    r, mol = capture_path()
    # The writers reproduce the oracle's files byte for byte from the values the files hold.
    @test sprint(write_irc_csv, r) == read(joinpath(CAPTURED, "h3_irc_sto3g.irc_profile.csv"), String)
    @test sprint(write_irc_xyz, r, mol) == read(joinpath(CAPTURED, "h3_irc_sto3g.irc_path.xyz"), String)
    # The settings that `irc_from_input` reads from the input.
    for (word, direction) in (("forward", :forward), ("backward", :backward), ("both", :both))
        inp = parse_inp("run irc\nirc_step 0.05\nirc_points 3\nirc_direction $word\nbasis sto-3g\nmethod hf\ngeometry bohr\nH 0 0 0\nH 0 0 1.4\nend\n"; source = "a.inp").input
        @test Vibrations._irc_settings(inp) == (; step = 0.05, max_points = 3, direction)
        @test sprint(log -> Vibrations._log_irc_settings(Vibrations._run_logger(log, inp), inp)) ==
            "Step size (mass-weighted): 0.0500 amu^1/2 Bohr\nMax points per direction:  3\nDirection:                $(titlecase(word))\n\n"
    end
    # The end of `irc_from_input`: both files, then the energy of the transition state and their names in the log.
    cd(mktempdir()) do
        log = IOBuffer()
        Vibrations._write_path(Vibrations._run_logger(log, InputFile()), r, mol, "a.xyz", "a.csv", 3)
        @test read("a.csv", String) == sprint(write_irc_csv, r) && read("a.xyz", String) == sprint(write_irc_xyz, r, mol)
        text = String(take!(log))
        @test occursin("FINAL RESULTS", text) && endswith(text, "\n  Worker threads: 3\n✓ Wrote a.xyz\n✓ Wrote a.csv\n")
        @test parse(Float64, match(r"^  Total Energy: +(\S+) Hartree$"m, text)[1]) == r.energies[r.ts_index]
        # The table of the profile is the oracle's, line by line.
        profile(lines) = (i = findfirst(contains("COORDINATE PROFILE"), lines); lines[(i - 1):(i + 11)])
        @test profile(split(text, '\n')) == profile(readlines(joinpath(CAPTURED, "h3_irc_sto3g.log")))
    end
    @test_throws "geometry: the path point 1 must be 3 × 2 for 2 atoms" write_irc_xyz(IOBuffer(), r, Molecule(mol.atoms[1:2]; multiplicity = 2))
    short = IRCResult{Float64}(r.s, r.energies[1:6], r.gnorms, r.geometries, r.ts_index, r.reasons, r.eigenvalues)
    @test_throws "geometry: the path arrays must have one length, got 7 coordinates, 6 energies" write_irc_csv(IOBuffer(), short)
    @test_throws "geometry: the path arrays must have one length" write_irc_xyz(IOBuffer(), short, mol)
end

@testitem "irc: h3" tags = [:checks] setup = [Fixtures, H3Band, H3Search] begin
    using .H3Search: bonds, h3_at
    using QuantumEngine.Geometry: saddle_point, irc, OptimizationOptions
    using QuantumEngine.Vibrations: Vibrations
    # The saddle of the exact-Hessian search from the oracle's start, then the path from it with the exact UHF Hessian
    # and a new evaluator per branch.
    hev = H3Band.evaluator()
    hessian_of(m) = Vibrations.hessian(hev, m).hessian
    sp = saddle_point(
        H3Band.evaluator(), hessian_of, Fixtures.h3_ts_guess(); hessian = :exact,
        options = OptimizationOptions{Float64}(; max_steps = 50),
    )
    @test sp.converged
    ts = h3_at(sp.geometry)
    # By the Euler rule: at the default step of 0.1 the energy rises at some points before the stop rule ends the branch; it falls at each of the
    # first 40 points at a step of 0.02. That path stops before the asymptote. The default step's path is printed, not tested.
    dflt = irc(H3Band.evaluator(), hessian_of, ts; rule = :euler, hessian = :exact, branch_evaluator = H3Band.evaluator)
    println("irc: h3: default step: points = ", (dflt.ts_index - 1, length(dflt.energies) - dflt.ts_index), ", reasons = ", dflt.reasons, ", end energies = ", (dflt.energies[1], dflt.energies[end]))
    r = irc(H3Band.evaluator(), hessian_of, ts; rule = :euler, hessian = :exact, branch_evaluator = H3Band.evaluator, step = 0.02, max_points = 40)
    i, n = r.ts_index, length(r.energies)
    println("irc: h3: points backward = ", i - 1, ", forward = ", n - i, ", reasons = ", r.reasons, ", E(ts) = ", r.energies[i], ", end energies = ", (r.energies[1], r.energies[end]), ", s range = ", (r.s[1], r.s[end]))
    println("irc: h3: energies = ", r.energies)
    @test i - 1 >= 2 && n - i >= 2
    @test all(k -> r.energies[k] < r.energies[k + 1], 1:(i - 1))
    @test all(k -> r.energies[k] > r.energies[k + 1], i:(n - 1))
    d0 = bonds(r.geometries[i])
    back, fwd = bonds(r.geometries[1]), bonds(r.geometries[end])
    println("irc: h3: H-H distances at the saddle ", d0, ", backward end ", back, ", forward end ", fwd)
    # Each branch lengthens one H–H distance and shortens the other; the branches lengthen different ones.
    @test (back[1] - d0[1]) * (back[2] - d0[2]) < 0 && (fwd[1] - d0[1]) * (fwd[2] - d0[2]) < 0
    @test sign(back[1] - d0[1]) == -sign(fwd[1] - d0[1])
    # The quadratic rule at the defaults: the energy falls at every point, both branches end by the gradient rule, one H–H
    # distance is that of the optimized H₂ (1.346 bohr) and the atom has left.
    q = irc(H3Band.evaluator(), hessian_of, ts; hessian = :exact, branch_evaluator = H3Band.evaluator)
    println("irc: h3: quadratic rule: points = ", (q.ts_index - 1, length(q.energies) - q.ts_index), ", end energies = ", (q.energies[1], q.energies[end]), ", H-H distances = ", (bonds(q.geometries[1]), bonds(q.geometries[end])))
    @test q.reasons == (:gradient, :gradient)
    @test all(diff(q.energies[1:q.ts_index]) .> 0) && all(diff(q.energies[q.ts_index:end]) .< 0)
    for X in (q.geometries[1], q.geometries[end])
        near, far = minmax(bonds(X)...)
        @test abs(near - 1.346) < 2.0e-3 && far > 4.5
    end
end

@testitem "irc: oracle" tags = [:checks] setup = [H3Band, IRCCapture] begin
    using TOML
    using QuantumEngine.Geometry: irc
    using QuantumEngine.Units: HARTREE_TO_KCAL
    using .IRCCapture: capture_path
    # The capture's path is not a reaction path (its first step moves only the middle atom along a degenerate mode of the
    # Lindh model, `parity.md` row "the IRC transition vector"), so the comparison is limited to what does not depend on the
    # transition vector: the energy and the mass-weighted gradient norm at the saddle. The file formats are item "irc: files".
    cap, mol = capture_path()
    r = irc(H3Band.evaluator(), nothing, mol; rule = :euler, hessian = :model, max_points = 3)
    i, ic = r.ts_index, cap.ts_index
    Eref = TOML.parsefile(joinpath(H3Band.ORACLE, "references.toml"))["case"]["h3_irc_sto3g"]["irc_energies"][ic]
    println("irc: oracle: E(ts) - E_capture = ", r.energies[i] - Eref, ", |g_mw| = ", r.gnorms[i], " (capture ", cap.gnorms[ic], ")")
    println("irc: oracle: energies above the saddle (kcal/mol) = ", (r.energies .- r.energies[i]) .* HARTREE_TO_KCAL, ", reasons = ", r.reasons)
    # The UHF energy parity of 1e-7 Ha; measured 7.3e-10.
    @test abs(r.energies[i] - Eref) <= 1.0e-7
    # The row `gradient.norm` of `tolerances.toml` (5e-5 Ha/bohr); measured 3.30e-6.
    @test abs(r.gnorms[i] - cap.gnorms[ic]) <= 5.0e-5
end

@testitem "irc_step!: allocation-free" tags = [:checks] begin
    using StrictModeTest: @test_noalloc
    using QuantumEngine.Geometry: irc_step!, IRCWorkspace
    for T in (Float64, Float32)
        X = T[0.0 1.8 0.4; 0.0 0.2 2.0; 0.0 0.1 -0.3]
        G = T[0.3 -0.1 0.2; 0.1 0.4 -0.2; -0.2 0.3 0.1]
        ws = IRCWorkspace{T}(3)
        sq = T[1, 2, 3]
        irc_step!(copy(X), ws, G, sq, T(0.1))
        Y = copy(X)
        @test (@test_noalloc irc_step!(Y, ws, G, sq, T(0.1))) isa AbstractMatrix{T}
    end
end

@testitem "irc: branch state" setup = [GeometryModels, IRCCheck] begin
    using .GeometryModels: quartic_problem, hessian, positions
    using .IRCCheck: with_masses
    using QuantumEngine.Geometry: irc
    p = quartic_problem(Float64; c = 1, seed = 26)
    mol = with_masses(p.mol0, ones(4))
    hev = m -> hessian(p.model, m)
    base = irc(p.model, hev, mol)
    # An evaluator with state: after a point farther than 0.25 bohr from the saddle in any coordinate it returns the
    # energy of a higher state, 0.01 Ha above. The energies it returns at the saddle are collected in `at_saddle`.
    at_saddle = Float64[]
    function make()
        far = Ref(false)
        return function (m)
            X = positions(Float64, m)
            E, G = p.model(m)
            far[] |= maximum(abs, X - p.X0) > 0.25
            GeometryModels.same(X, p.X0) && push!(at_saddle, far[] ? E + 0.01 : E)
            return far[] ? E + 0.01 : E, G
        end
    end
    # Without state the energy before the second branch is the saddle's: one extra evaluation, the same path.
    plain(m) = (X = positions(Float64, m); r = p.model(m); GeometryModels.same(X, p.X0) && push!(at_saddle, r[1]); r)
    r = irc(plain, hev, mol)
    @test length(at_saddle) == 2 && GeometryModels.same(at_saddle[1], at_saddle[2])
    @test GeometryModels.same(r.s, base.s) && GeometryModels.same(r.energies, base.energies) && GeometryModels.same(r.geometries, base.geometries)
    # One evaluator whose state the first branch changed: the second branch is refused.
    empty!(at_saddle)
    @test_throws "geometry: the energy at the transition state of the forward branch is" irc(make(), hev, mol)
    @test length(at_saddle) == 2 && at_saddle[2] - at_saddle[1] ≈ 0.01
    # A new evaluator for each branch: every branch starts at the saddle's energy and the path is the stateless one.
    empty!(at_saddle)
    r = irc(make(), hev, mol; branch_evaluator = make)
    @test length(at_saddle) == 3 && all(E -> GeometryModels.same(E, at_saddle[1]), at_saddle)
    # The gradient does not depend on the state, so the geometries are the stateless ones; the energies carry the 0.01 offset of the far points.
    @test GeometryModels.same(r.s, base.s) && GeometryModels.same(r.geometries, base.geometries)
    empty!(at_saddle)
    r = irc(make(), hev, mol; branch_evaluator = make, direction = :forward)
    @test length(at_saddle) == 2 && GeometryModels.same(r.s, base.s[base.ts_index:end])
    @test_throws "geometry: energy_tol must be positive and finite" irc(plain, hev, mol; energy_tol = 0.0)
end

@testitem "irc: float32 energy offset" setup = [GeometryModels, IRCCheck] begin
    using .GeometryModels: quartic_problem, hessian, positions
    using .IRCCheck: with_masses
    using QuantumEngine.Geometry: irc
    # At |E| = 1000 Ha the spacing of Float32 is 6.1e-5. A repeated evaluation of the saddle that differs by 3 spacings
    # (1.8e-4 Ha, above the default `energy_tol` of 1e-6) is accepted because the tolerance has the rounding floor
    # `8 eps max(1, |E|)` (4.9e-4); one that differs by 2e-3 is refused.
    p = quartic_problem(Float32; c = 1, seed = 27)
    mol = with_masses(p.mol0, ones(4))
    hev = m -> hessian(p.model, m)
    function repeating(delta)
        calls = Ref(0)
        return function (m)
            E, G = p.model(m)
            GeometryModels.same(positions(Float32, m), p.X0) && (calls[] += 1)
            return E + 1000.0f0 + (calls[] > 1 ? delta : 0.0f0), G
        end
    end
    r = irc(repeating(3 * eps(1000.0f0)), hev, mol; max_points = 2)
    @test length(r.s) == 5 && GeometryModels.same(r.energies[r.ts_index], p.model(mol)[1] + 1000.0f0)
    @test_throws "geometry: the energy at the transition state of the forward branch is" irc(repeating(2.0f-3), hev, mol; max_points = 2)
end

@testitem "irc: quadratic parameter" begin
    using QuantumEngine.Geometry: _quadratic_parameter, _model_gnorm
    for T in (Float64, Float32)
        tol = 64 * eps(T)
        # The Gauss–Legendre panels integrate a whole decay to a relative 5.6e-8 (measured, Float64).
        arc_tol = max(tol, T(2.0e-7))
        # One mode: `s = g t` without curvature, `s = (g / b)(1 − exp(−b t))` with it, of either sign.
        t, l = _quadratic_parameter(T[2], T[0], T(0.5))
        @test t ≈ T(0.25) rtol = tol
        @test l ≈ T(0.5) rtol = 8 * eps(T)
        for b in (T(3), T(-3), T(1.0e-3), T(300))
            g, t0 = T(0.7), T(0.4) / abs(b)
            s = -g * expm1(-b * t0) / b
            t, l = _quadratic_parameter(T[g], T[b], s)
            @test t ≈ t0 rtol = tol
            @test l ≈ s rtol = 8 * eps(T)
        end
        # A positive curvature ends the path at `g / b`.
        t, l = _quadratic_parameter(T[0.7], T[3], T(0.3))
        @test isinf(t)
        @test l ≈ T(0.7) / 3 rtol = arc_tol
        # A mode without a gradient component does not matter, however negative its curvature.
        t, l = _quadratic_parameter(T[0.7, 0], T[3, -50], T(0.3))
        @test isinf(t)
        @test l ≈ T(0.7) / 3 rtol = arc_tol
    end
    # A stiff and a soft mode, four orders of magnitude apart, and a growing one, against a midpoint sum of the speed.
    for (g, b, t) in (([0.1, 1.0e-3], [5.0, 5.0e-4], 60.0), ([0.1, 1.0e-3, 2.0e-4], [5.0, 0.02, -0.03], 40.0))
        n = 400_000
        s = sum(k -> _model_gnorm(g, b, (k - 0.5) * t / n), 1:n) * t / n
        @test _quadratic_parameter(g, b, s)[1] ≈ t rtol = 1.0e-6
    end
end

@testitem "irc: quadratic quartic" setup = [GeometryModels, IRCCheck] begin
    using .GeometryModels: quartic_problem, hessian
    using .IRCCheck: with_masses
    using QuantumEngine.Geometry: irc
    using LinearAlgebra: norm
    for T in (Float64, Float32)
        # Every step lies on the line through the saddle and the minima at `±a u`, so `s` is the sum of the distances between
        # the points, also where a step ends at the minimum of the model and is shorter than `step`.
        p = quartic_problem(T; c = 1, seed = 20)
        mol = with_masses(p.mol0, ones(4))
        r = irc(p.model, m -> hessian(p.model, m), mol; step = T(0.15))
        u = copy(p.u)
        u[argmax(abs.(u))] < 0 && (u .*= -1)
        a = T(0.5)
        @test r.reasons == (:gradient, :gradient)
        @test norm(vec(r.geometries[end] - p.X0) - a * u) <= 1.0e-3 && norm(vec(r.geometries[1] - p.X0) + a * u) <= 1.0e-3
        for k in 1:(length(r.s) - 1)
            @test abs(r.s[k + 1] - r.s[k] - norm(r.geometries[k + 1] - r.geometries[k])) <= max(64 * eps(T), T(1.0e-6))
        end
        @test r.s[end] < (length(r.s) - r.ts_index) * T(0.15) - T(0.01)
        @test all(diff(r.energies[r.ts_index:end]) .< 0) && all(diff(r.energies[1:r.ts_index]) .> 0)
        @test all(<=(T(0.15) + 8 * eps(T)), diff(r.s))
        # One Hessian at the saddle and one at every second point of a branch that is not its last: no step of 0.05 is rejected.
        hessians = Ref(0)
        e = irc(p.model, m -> (hessians[] += 1; hessian(p.model, m)), mol; step = T(0.05), max_points = 7, hessian_every = 2)
        @test e.reasons == (:max_points, :max_points) && hessians[] == 1 + 2 * 3
        # A Hessian that stays that of the saddle does not cure the rise: the branch ends at the point before it.
        w = irc(p.model, _ -> hessian(p.model, p.mol0), mol; step = T(0.15))
        @test w.reasons == (:energy_rise, :energy_rise)
        @test all(diff(w.energies[w.ts_index:end]) .< 0) && all(diff(w.energies[1:w.ts_index]) .> 0)
        # From the Lindh model no exact Hessian replaces the updated one: the rejected steps are repeated shorter.
        pm = quartic_problem(T; c = 1, seed = 20, lindh = true)
        calls = Ref(0)
        rm = irc(m -> (calls[] += 1; pm.model(m)), nothing, with_masses(pm.mol0, ones(4)); step = T(0.15), hessian = :model)
        # Each point once, the saddle twice, and the rejected points.
        @test calls[] > length(rm.s) + 1
        @test all(diff(rm.energies[(rm.ts_index + 1):end]) .< 0) && all(diff(rm.energies[1:(rm.ts_index - 1)]) .> 0)
        println("irc: quadratic quartic: model start: reasons = ", rm.reasons, ", s = ", (rm.s[1], rm.s[end]))
    end
end

@testitem "irc: quadratic step" setup = [GeometryModels, IRCCheck] begin
    using .GeometryModels: MorsePairs
    using .IRCCheck: with_masses
    using QuantumEngine.Geometry: irc_quadratic_step!, irc_step!, IRCQuadraticWorkspace, IRCWorkspace, _QuadraticRun, _quadratic_start!, _quadratic_advance!
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Vibrations: Vibrations
    using LinearAlgebra: norm
    # A path of mass-weighted length 0.4 on a pair potential with unequal masses, from a stretched and bent
    # geometry, by the quadratic step with the exact Hessian at each point and by Euler steps. The reference is the Euler path of
    # step 1e-5.
    m = [12.0, 14.0, 1.0]
    X0 = [0.0 0.0 1.9; 0.0 2.5 0.9; 0.0 0.0 0.0]
    model = MorsePairs{Float64}(0.2, 1.0, 2.0)
    at(X) = with_masses(Molecule([Atom("H", X[:, a]) for a in 1:3]; multiplicity = 2), m)
    # The model in the number type of the positions, for the Hessian by automatic differentiation.
    lifted(mol) = MorsePairs{eltype(first(mol.atoms).position)}(0.2, 1.0, 2.0)(mol)
    function path(n, quadratic)
        X, s = copy(X0), 0.4 / n
        ws, ew, sq = IRCQuadraticWorkspace{Float64}(3), IRCWorkspace{Float64}(3), sqrt.(m)
        for _ in 1:n
            G = Matrix(model(at(X))[2])
            if quadratic
                @test irc_quadratic_step!(X, ws, Matrix(Vibrations.hessian(lifted, at(X)).hessian), G, m, s) ≈ s rtol = 8 * eps()
            else
                irc_step!(X, ew, G, sq, s)
            end
        end
        return X
    end
    ref = path(40_000, false)
    q4, q8, q16 = (norm(path(n, true) - ref) for n in (4, 8, 16))
    e8 = norm(path(8, false) - ref)
    println("irc: quadratic step: errors ", (q4, q8, q16), ", Euler ", e8)
    # Second order: halving the step divides the error by about 4.
    @test q4 / q8 > 3 && q8 / q16 > 3
    @test q8 < e8 / 5
    # Between two points the Hessian takes the Bofill update, so it maps the step on the change of the gradient; a fresh one stays.
    H0 = Matrix(Vibrations.hessian(lifted, at(X0)).hessian)
    G0 = Matrix(model(at(X0))[2])
    for fresh in (false, true)
        run = _quadratic_start!(_QuadraticRun{Float64}(3), H0, X0, G0)
        X1 = irc_step!(copy(X0), IRCWorkspace{Float64}(3), G0, sqrt.(m), 0.1)
        G1 = Matrix(model(at(X1))[2])
        s, y = vec(X1 - X0), vec(G1 - G0)
        _quadratic_advance!(run, copy(X1), G1, m, 0.1, fresh)
        @test all(isapprox.(run.H, H0; rtol = 8 * eps())) == fresh
        @test (norm(run.H * s - y) <= 1.0e-12) == !fresh
    end
    ws = IRCQuadraticWorkspace{Float64}(3)
    H = zeros(9, 9)
    @test_throws "geometry: the IRC step needs a gradient of nonzero, finite norm" irc_quadratic_step!(copy(X0), ws, H, zeros(3, 3), m, 0.1)
    @test_throws "geometry: the IRC step must be positive and finite" irc_quadratic_step!(copy(X0), ws, H, ones(3, 3), m, 0.0)
    @test_throws "geometry: the IRC step is for 3 atoms" irc_quadratic_step!(copy(X0), ws, H, ones(3, 2), m, 0.1)
    @test_throws "geometry: the IRC workspace needs at least 0 atoms" IRCQuadraticWorkspace{Float64}(-1)
end

@testitem "irc: hcn" tags = [:checks] begin
    using QuantumEngine.Geometry: irc, saddle_point, OptimizationOptions
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using QuantumEngine.Vibrations: hessian
    # HCN to HNC, RHF/STO-3G: a curved path with unequal masses, whose C–N and X–H stretches are stiff beside the bend it
    # follows. At the defaults the energy falls at every point and both branches end by the gradient rule at a linear molecule.
    start = Molecule([Atom("C", [0.0, 0.0, 0.0]), Atom("N", [0.0, 0.0, 1.22] .* ANGSTROM_TO_BOHR), Atom("H", [1.132, 0.0, 0.397] .* ANGSTROM_TO_BOHR)])
    make() = Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = SCFOptions(; energy_tol = 1.0e-8))
    calls = Ref(0)
    hev(m) = (calls[] += 1; hessian(make(), m; dipole = false).hessian)
    sp = saddle_point(make(), hev, start; options = OptimizationOptions{Float64}(; max_steps = 40))
    @test sp.converged
    ts = Molecule([Atom(a.symbol, sp.geometry[:, k]) for (k, a) in enumerate(start.atoms)])
    calls[] = 0
    r = irc(make(), hev, ts; branch_evaluator = make, max_points = 60)
    i, n = r.ts_index, length(r.s)
    println("irc: hcn: points = ", (i - 1, n - i), ", reasons = ", r.reasons, ", end energies = ", (r.energies[1], r.energies[n]), ", Hessians = ", calls[])
    @test r.reasons == (:gradient, :gradient)
    @test all(diff(r.energies[1:i]) .> 0) && all(diff(r.energies[i:n]) .< 0)
    # One Hessian at the transition state and one at every tenth point that is not the last.
    @test calls[] == 1 + (i - 2) ÷ 10 + (n - i - 1) ÷ 10
    # Without the interval the updated Hessian overshoots both minima; the rejected points cost one Hessian and one evaluation each.
    calls[] = 0
    evaluations = Ref(0)
    counted() = (ev = make(); m -> (evaluations[] += 1; ev(m)))
    r0 = irc(make(), hev, ts; branch_evaluator = counted, max_points = 60, hessian_every = 0)
    @test r0.reasons == (:gradient, :gradient) && all(diff(r0.energies[1:r0.ts_index]) .> 0) && all(diff(r0.energies[r0.ts_index:end]) .< 0)
    @test calls[] == 3 && evaluations[] == length(r0.s) - 1 + 2 + 2
    # The backward end is HCN and the forward end HNC, each linear: the outer distance is the sum of the two bonds.
    d(X, a, b) = sqrt(sum(abs2, X[:, a] - X[:, b]))
    hcn, hnc = r.geometries[1], r.geometries[n]
    @test d(hcn, 1, 3) < d(hcn, 2, 3) && d(hnc, 2, 3) < d(hnc, 1, 3)
    @test abs(d(hcn, 2, 3) - d(hcn, 1, 2) - d(hcn, 1, 3)) < 5.0e-3 && abs(d(hnc, 1, 3) - d(hnc, 1, 2) - d(hnc, 2, 3)) < 5.0e-3
    @test r.energies[1] < r.energies[n]
end
