# The reduction to the space orthogonal to the rigid motions and the constraints, the transition-state
# search `saddle_point` and `lst_maximum` of `Geometry`, on the analytic models of `GeometryModels`
# and on H₃ UHF/STO-3G.

@testmodule SaddleCheck begin
    using QuantumEngine: Geometry, Input
    using QuantumEngine.Geometry: Constraint
    using QuantumEngine.System: Molecule

    export constraint, rigid_columns

    "The constraint of kind `kind` on `atoms`, held at the value of `mol`."
    constraint(kind, atoms, mol) = Constraint(Input.Constraint(kind, atoms, nothing), mol)

    "The rigid-motion columns (`3N × 6`) of `X`, each row scaled by `√m` of its atom."
    function rigid_columns(X::Matrix{T}, m) where {T}
        R = zeros(T, 3 * size(X, 2), 6)
        Geometry._rigid_motions!(R, X)
        for a in axes(X, 2), k in 1:3
            R[3 * (a - 1) + k, :] .*= sqrt(m[a])
        end
        return R
    end
end

@testitem "models: hessians" setup = [GeometryModels, FDHessian] begin
    using .GeometryModels: quartic_problem, hessian, displaced
    using .FDHessian: fd_hessian, fd_reference
    using LinearAlgebra: norm, opnorm
    # The gradient is cubic in the coordinates, so a central difference is `H + c₂ s²` with no `s⁴` term and the
    # Richardson extrapolate is exact: the bound is the rounding term of `fd_reference`.
    for negative in (1, 2)
        p = quartic_problem(Float64; negative, seed = 3)
        N = length(p.X0)
        ζ = 0.2 .* sin.(1.0:N)
        mol = displaced(Float64, p.X0, ζ)
        h = 1.0e-2
        D = [fd_hessian(p.model, mol; h = s * h)[1] for s in (1, 2, 4)]
        # A gradient component is a sum of N + 8 terms, each rounded to eps, of magnitude at most
        # ‖K‖∞ (|ζ|∞ + 4h) plus 8 c t³ with `t` bounding `uᵀζ` over the offsets.
        t = norm(ζ) + 4h * sqrt(N)
        δ = (N + 8) * eps() * (opnorm(p.K, Inf) * (maximum(abs, ζ) + 4h) + 8 * p.c * t^3)
        R, bound = fd_reference(D..., δ, h)
        @test all(abs.(hessian(p.model, mol) .- R) .<= bound)
        @test maximum(bound) < 1.0e-10
    end
end

@testitem "saddle: reduction" setup = [GeometryModels, SaddleCheck] begin
    using .GeometryModels: quartic_problem, hessian
    using .SaddleCheck: constraint, rigid_columns
    using QuantumEngine: Input
    using QuantumEngine.Geometry: Geometry, ReducedWorkspace, _reduced_eigen!, Constraint
    using LinearAlgebra: Diagonal, I, Symmetric, eigen, norm, pinv
    for T in (Float64, Float32)
        p = quartic_problem(T; seed = 2)
        N = length(p.X0)
        H = hessian(p.model, p.mol0)
        m = T[1, 4, 9, 16]
        # With masses: the eigenvalues are those of M^(-1/2) H M^(-1/2) on the complement of the
        # √m-scaled rigid motions, the six zeros of that complement's projector dropped.
        ws = ReducedWorkspace{T}(4, 0)
        b, V, Z = _reduced_eigen!(ws, H, p.X0, m, Constraint{T}[])
        @test length(b) == 6 && size(V) == (6, 6) && size(Z) == (N, 6)
        s = repeat(1 ./ sqrt.(m), inner = 3)
        Hm = Float64.(s .* H .* s')
        Rm = Float64.(rigid_columns(p.X0, m))
        P = Matrix{Float64}(I, N, N) - Rm * pinv(Rm)
        ev = eigen(Symmetric(P * Hm * P)).values
        keep = sort(ev[sortperm(abs.(ev))[7:end]])
        @test maximum(abs.(b .- keep)) <= 64 * eps(T) * maximum(abs, ev)
        @test norm(Z' * Z - I) <= 16 * eps(T)
        @test norm(Rm' * Z) <= 64 * eps(T) * norm(Rm)
        Hz = Z' * (s .* H .* s') * Z
        @test norm(Hz * V - V * Diagonal(b)) <= 64 * eps(T) * maximum(abs, b)
    end
    # The rank counts the rigid motions: five for three collinear atoms, six for a bent triatomic, three
    # (translations) for a frozen atom, and a row removes one dimension.
    lin = quartic_problem(Float64; X0 = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 1.9 4.1])
    @test length(_reduced_eigen!(ReducedWorkspace{Float64}(3, 0), hessian(lin.model, lin.mol0), lin.X0, ones(3), Constraint{Float64}[])[1]) == 4
    bent = quartic_problem(Float64; X0 = [0.0 0.2 0.1; 0.0 0.1 1.9; 0.0 1.9 4.1])
    @test length(_reduced_eigen!(ReducedWorkspace{Float64}(3, 0), hessian(bent.model, bent.mol0), bent.X0, ones(3), Constraint{Float64}[])[1]) == 3
    p = quartic_problem(Float64; seed = 4)
    H = hessian(p.model, p.mol0)
    frozen = [constraint(Input.FreezeAtom, (1, 0, 0, 0), p.mol0)]
    @test length(_reduced_eigen!(ReducedWorkspace{Float64}(4, 3), H, p.X0, ones(4), frozen)[1]) == 9
    bond = [constraint(Input.FreezeBond, (1, 2, 0, 0), p.mol0)]
    cws = Geometry.ConstraintWorkspace{Float64}(4, 1)
    b, V, Z = _reduced_eigen!(ReducedWorkspace{Float64}(4, 1), H, p.X0, ones(4), bond)
    Geometry.constraint_rows!(cws.Bc, cws.r, bond, p.X0)
    @test length(b) == 5 && norm(cws.Bc * Z) <= 64 * eps()
    # Unequal masses with a frozen bond: the constraint rows act on mass-weighted displacements `M^(-1/2) Z v`, so
    # they are scaled by `M^(-1/2)` and the columns of `Z` stay orthogonal to the rigid motions scaled by `√m`.
    m = [1.008, 12.011, 14.007, 2.014]
    b, V, Z = _reduced_eigen!(ReducedWorkspace{Float64}(4, 1), H, p.X0, m, bond)
    s = repeat(1 ./ sqrt.(m), inner = 3)
    @test length(b) == 5 && norm(cws.Bc * (s .* Z)) <= 64 * eps()
    @test norm(rigid_columns(p.X0, m)' * Z) <= 64 * eps() * norm(rigid_columns(p.X0, m))
    ws = ReducedWorkspace{Float64}(4, 0)
    @test_throws "geometry: the reduction is for 4 atoms and 0 constraint rows" _reduced_eigen!(ws, H, p.X0, ones(3), Constraint{Float64}[])
    @test_throws "geometry: the masses must be positive" _reduced_eigen!(ws, H, p.X0, [1.0, 0.0, 1.0, 1.0], Constraint{Float64}[])
    @test_throws "geometry: the reduction workspace needs sizes of at least 0" ReducedWorkspace{Float64}(-1, 0)
end

@testitem "saddle: quartic" setup = [GeometryModels] begin
    using .GeometryModels: quartic_problem, hessian, displaced
    using QuantumEngine.Geometry: saddle_point, SaddleResult, OptimizationOptions
    using LinearAlgebra: norm
    for T in (Float64, Float32), hess in (:exact, :model)
        p = quartic_problem(T; lindh = hess === :model, seed = 5)
        w = p.Q[:, 2] - p.u * (p.u' * p.Q[:, 2])
        w ./= norm(w)
        mol = displaced(T, p.X0, T(0.2) .* p.u .+ T(0.05) .* w)
        res = saddle_point(p.model, m -> hessian(p.model, m), mol; hessian = hess)
        @test res isa SaddleResult{T}
        @test res.converged && res.reason === :converged
        @test res.negative_eigenvalues == 1
        o = OptimizationOptions{T}()
        # `g = Kζ` up to the cubic term and no internal curvature of `K` is below `|k_u| = 1` in magnitude, so
        # `‖Qᵀζ‖ ≤ ‖g‖ ≤ √N max|g|`; the step leaves the flat rigid directions of `K` free.
        @test norm(p.Q' * vec(res.geometry - p.X0)) <= sqrt(length(p.X0)) * o.grad_tol * (1 + 1.0e-3)
        @test res.steps == length(res.energies) == length(res.gnorms) == res.evaluations
        @test size(res.hessian) == (12, 12) && GeometryModels.same(res.hessian, res.hessian')
        @test abs(res.energy) <= 2.0e-6
    end
end

@testitem "saddle: index threshold" setup = [GeometryModels, SaddleCheck] begin
    using .GeometryModels: quartic_problem, hessian
    using .SaddleCheck: constraint
    using QuantumEngine: Input
    using QuantumEngine.Geometry: Constraint, ReducedWorkspace, _reduced_eigen!, SADDLE_TAU_FACTOR
    # The model Hessian at the saddle of 6 atoms with one frozen atom has three modes without curvature (the
    # rotations about it). Over 40 seeded models in both precisions their residual eigenvalues are at most
    # 3.54 eps max|b|; the threshold of the index is `SADDLE_TAU_FACTOR eps max|b|`.
    X0 = [0.0 1.8 0.4 -0.3 1.1 2.2; 0.0 0.2 2.0 0.5 -1.3 0.9; 0.0 0.1 -0.3 1.9 0.7 -1.1]
    worst = Ref(0.0)
    for T in (Float64, Float32), seed in 1:20
        p = quartic_problem(T; X0, seed)
        c = [constraint(Input.FreezeAtom, (1, 0, 0, 0), p.mol0)]
        b, = _reduced_eigen!(ReducedWorkspace{T}(6, 3), hessian(p.model, p.mol0), p.X0, ones(T, 6), c)
        @test length(b) == 15
        r = sort(abs.(b))[1:3] ./ (eps(T) * maximum(abs, b))
        worst[] = max(worst[], Float64(maximum(r)))
        @test maximum(r) <= SADDLE_TAU_FACTOR
    end
    println("index threshold: worst residual / (eps max|b|) = ", worst[])
end

@testitem "saddle: start at a minimum" setup = [GeometryModels] begin
    using .GeometryModels: quartic_problem, hessian, displaced
    using QuantumEngine.Geometry: saddle_point, OptimizationOptions
    using LinearAlgebra: norm
    p = quartic_problem(Float64; seed = 6)
    # The minimum on the side of the saddle to which the followed vector, with its largest component positive,
    # points. The evaluator rounds the gradient to 1e-12, so the start is an exact stationary point.
    u = copy(p.u)
    u[argmax(abs.(u))] < 0 && (u .*= -1)
    a = sqrt(-p.curvatures[1] / (4 * p.c))
    mol = displaced(Float64, p.X0, -a .* u)
    rounded(m) = (r = p.model(m); (r[1], round.(r[2]; digits = 12)))
    res = saddle_point(rounded, m -> hessian(p.model, m), mol)
    @test res.converged && res.negative_eigenvalues == 1 && res.steps > 2
    @test res.energies[2] > res.energies[1]
    @test norm(p.Q' * vec(res.geometry - p.X0)) <= sqrt(12) * 4.5e-4 * 1.01
end

@testitem "saddle: from index two" setup = [GeometryModels] begin
    using .GeometryModels: quartic_problem, hessian, displaced
    using QuantumEngine.Geometry: saddle_point, OptimizationOptions
    for T in (Float64, Float32)
        p = quartic_problem(T; negative = 2, seed = 7)
        mol = displaced(T, p.X0, T(0.3) .* p.U[:, 1] .+ T(0.3) .* p.U[:, 2])
        res = saddle_point(p.model, m -> hessian(p.model, m), mol; options = OptimizationOptions{T}(max_steps = 200))
        @test res.converged && res.negative_eigenvalues == 1
        # The followed mode is the lower one (`U[:, 2]`, curvature −1.5 after the quartic term); `U[:, 1]` is
        # minimized to its own minimum at `±a`.
        a = sqrt(-p.curvatures[1] / (4 * p.c))
        t = p.U' * vec(res.geometry - p.X0)
        @test abs(t[2]) <= sqrt(12) * 4.5e-4 * 1.01
        @test abs(abs(t[1]) - a) <= sqrt(12) * 4.5e-4 * 1.01 / 2
        # `mode = 2` follows the other negative direction (`U[:, 1]`) from the start and keeps it by overlap while the
        # order of the eigenvalues changes; `U[:, 2]` is minimized to its own minimum at `±b`.
        two = saddle_point(p.model, m -> hessian(p.model, m), mol; mode = 2, options = OptimizationOptions{T}(max_steps = 200))
        b = sqrt(-p.curvatures[2] / (4 * p.c))
        s = p.U' * vec(two.geometry - p.X0)
        @test two.converged && two.negative_eigenvalues == 1
        @test abs(s[1]) <= sqrt(12) * 4.5e-4 * 1.01 && abs(abs(s[2]) - b) <= sqrt(12) * 4.5e-4 * 1.01 / 3
        # Exactly at the second-order saddle the gradient is zero in every mode and no step can leave it.
        at = saddle_point(p.model, m -> hessian(p.model, m), GeometryModels.molecule(T, p.X0))
        @test !at.converged && at.reason === :wrong_index && at.steps == 1 && at.negative_eigenvalues == 2
    end
end

@testitem "saddle: linear model" setup = [GeometryModels] begin
    using .GeometryModels: quartic_model, QuarticSaddle, molecule, hessian, displaced
    using QuantumEngine.Geometry: saddle_point, ReducedWorkspace, _reduced_eigen!, Constraint
    using LinearAlgebra: norm
    X0 = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 1.9 4.1]
    # The antisymmetric and the symmetric stretch carry the first two curvatures, the two bends the others.
    u = zeros(9)
    u[[3, 9]] = [1, -1] ./ sqrt(2)
    s = zeros(9)
    s[[3, 6, 9]] = [1, -2, 1] ./ sqrt(6)
    for T in (Float64, Float32)
        K, U = quartic_model(T, X0, [-1.0, 3.0, 2.6, 3.2]; lead = hcat(u, s))
        model = QuarticSaddle{T}(K, U[:, 1], T(0.5), T.(X0))
        reduced_dim(H, X) = length(_reduced_eigen!(ReducedWorkspace{T}(3, 0), H, X, ones(T, 3), Constraint{T}[])[1])
        @test reduced_dim(hessian(model, molecule(T, X0)), T.(X0)) == 4
        res = saddle_point(model, m -> hessian(model, m), displaced(T, X0, T(0.2) .* u .+ T(0.05) .* s))
        @test res.converged && res.negative_eigenvalues == 1
        @test norm(res.geometry - T.(X0)) <= 3 * 4.5e-4
        # No bend is followed or counted: the geometry stays collinear to rounding and its reduced space 4-dimensional.
        @test maximum(abs, res.geometry[1:2, :]) <= 64 * eps(T)
        @test reduced_dim(res.hessian, res.geometry) == 4
        # A geometry bent by 0.03 bohr has a sixth rigid motion whose weight is far above rounding, so the rank cutoff
        # counts six and the space has three dimensions; the exactly collinear one has four.
        bent = T.(X0); bent[2, 2] = T(0.03)
        @test reduced_dim(hessian(model, molecule(T, bent)), bent) == 3
    end
end

@testitem "saddle: constraints" setup = [GeometryModels, SaddleCheck] begin
    using .GeometryModels: quartic_problem, hessian, displaced
    using .SaddleCheck: constraint
    using QuantumEngine: Input
    using QuantumEngine.Geometry: Geometry, saddle_point, OptimizationOptions, constraint_rows!, ConstraintWorkspace
    using StaticArrays: SVector
    using LinearAlgebra: norm
    p = quartic_problem(Float64; seed = 8)
    w = p.Q[:, 2] - p.u * (p.u' * p.Q[:, 2])
    w ./= norm(w)
    mol = displaced(Float64, p.X0, 0.2 .* p.u .+ 0.05 .* w)
    hev = m -> hessian(p.model, m)
    opts = OptimizationOptions{Float64}(max_steps = 200)
    bond = [constraint(Input.FreezeBond, (1, 2, 0, 0), mol)]
    res = saddle_point(p.model, hev, mol; constraints = bond, options = opts)
    cws = ConstraintWorkspace{Float64}(4, 1)
    constraint_rows!(cws.Bc, cws.r, bond, res.geometry)
    @test res.converged
    @test abs(cws.r[1]) <= 1.0e-6
    frozen = [constraint(Input.FreezeAtom, (1, 0, 0, 0), mol)]
    res = saddle_point(p.model, hev, mol; constraints = frozen, options = opts)
    @test res.converged
    @test maximum(abs, res.geometry[:, 1] - Geometry._coordinates(mol)[:, 1]) <= 1.0e-7
    outside = [Geometry.Constraint{Float64}(Input.FreezeAtom, (9, 0, 0, 0), 0.0, SVector(0.0, 0.0, 0.0))]
    @test_throws "geometry: constraint atom 9 is outside the molecule of 4 atoms" saddle_point(p.model, hev, mol; constraints = outside)
end

@testitem "saddle: model start at a minimum" setup = [GeometryModels] begin
    using .GeometryModels: quartic_problem, hessian, displaced
    using QuantumEngine.Geometry: saddle_point
    # The Lindh model has index zero at a minimum, and no step is taken along a mode with zero gradient.
    for T in (Float64, Float32)
        p = quartic_problem(T; seed = 6)
        u = copy(p.u)
        u[argmax(abs.(u))] < 0 && (u .*= -1)
        a = sqrt(-p.curvatures[1] / (4 * p.c))
        mol = displaced(T, p.X0, -T(a) .* u)
        rounded(m) = (r = p.model(m); (r[1], round.(r[2]; digits = 5)))
        res = saddle_point(rounded, m -> hessian(p.model, m), mol; hessian = :model)
        @test !res.converged && res.reason === :wrong_index
        @test res.steps == 1 && res.negative_eigenvalues == 0 && length(res.energies) == 1
        @test GeometryModels.same(res.geometry, [mol.atoms[i].position[k] for k in 1:3, i in 1:4])
    end
end

@testitem "saddle: symmetric start" setup = [GeometryModels] begin
    using .GeometryModels: quartic_problem, hessian, displaced
    using QuantumEngine.Geometry: saddle_point, OptimizationOptions
    using LinearAlgebra: Symmetric, eigen, norm
    # The energy `k t²/2 + c t⁴` along `u` with `k > 0` and `c < 0` has index zero at `t = 0` and its saddles at
    # `t = ±a`. The start is displaced along another eigenvector of `K` only, so the gradient along `u` is at
    # rounding level: the symmetry in `t` is kept until the gradient has converged, and only then is the kick taken.
    for T in (Float64, Float32)
        p = quartic_problem(T; curvatures = [1.0, 2.5, 2.6, 2.7, 2.8, 2.9], c = -0.5, seed = 12)
        a = sqrt(p.curvatures[1] / (-4 * p.c))
        w = T.(eigen(Symmetric(Float64.(p.K))).vectors[:, end])
        mol = displaced(T, p.X0, T(0.1) .* w)
        hev = m -> hessian(p.model, m)
        early = saddle_point(p.model, hev, mol; options = OptimizationOptions{T}(max_steps = 2))
        @test early.negative_eigenvalues == 0 && !early.converged
        @test abs(p.u' * vec(early.geometry - p.X0)) <= 64 * eps(T)
        res = saddle_point(p.model, hev, mol; options = OptimizationOptions{T}(max_steps = 300))
        @test res.converged && res.negative_eigenvalues == 1
        @test abs(abs(p.u' * vec(res.geometry - p.X0)) - a) <= 2.0e-3
    end
end

@testitem "saddle: frozen atom at a minimum" setup = [GeometryModels, SaddleCheck] begin
    using .GeometryModels: quartic_problem, hessian, displaced
    using .SaddleCheck: constraint
    using QuantumEngine: Input
    using QuantumEngine.Geometry: Geometry, saddle_point, OptimizationOptions
    # The three rotations about the frozen atom stay in the reduced space with curvature at rounding level;
    # the followed mode is the lowest with curvature, never one of them.
    p = quartic_problem(Float64; seed = 6)
    u = copy(p.u)
    u[argmax(abs.(u))] < 0 && (u .*= -1)
    a = sqrt(-p.curvatures[1] / (4 * p.c))
    mol = displaced(Float64, p.X0, -a .* u)
    frozen = [constraint(Input.FreezeAtom, (1, 0, 0, 0), mol)]
    rounded(m) = (r = p.model(m); (r[1], round.(r[2]; digits = 12)))
    hev = m -> hessian(p.model, m)
    # The model is not rotation invariant away from its center, so only the first steps are compared: they climb
    # the followed mode, not a rotation (whose curvature and gradient are zero), and keep the atom in place.
    opts = OptimizationOptions{Float64}(max_steps = 3)
    res = saddle_point(rounded, hev, mol; constraints = frozen, options = opts)
    @test res.steps == 4 && issorted(res.energies)
    @test res.energies[2] - res.energies[1] > 1.0e-3
    @test maximum(abs, res.geometry[:, 1] - Geometry._coordinates(mol)[:, 1]) <= 1.0e-7
    model = saddle_point(rounded, hev, mol; constraints = frozen, hessian = :model, options = opts)
    @test !model.converged && model.reason === :wrong_index && model.steps == 1 && model.negative_eigenvalues == 0
end

@testitem "saddle: dimension change" setup = [GeometryModels] begin
    using .GeometryModels: quartic_model, QuarticSaddle, molecule, hessian
    using QuantumEngine.Geometry: saddle_point, ReducedWorkspace, _reduced_eigen!, Constraint, OptimizationOptions
    using LinearAlgebra: norm
    # The model is centered on a bent triatomic; the start is collinear (four reduced dimensions) and the first
    # steps bend it (three), so the overlap with the followed mode is taken between spaces of different dimension.
    X0 = [0.0 0.0 0.0; 0.0 0.45 0.0; 0.0 1.9 4.1]
    start = copy(X0)
    start[2, :] .= 0
    for T in (Float64, Float32)
        K, U = quartic_model(T, X0, [-1.0, 2.6, 3.2])
        model = QuarticSaddle{T}(K, U[:, 1], T(0.5), T.(X0))
        dim(H, X) = length(_reduced_eigen!(ReducedWorkspace{T}(3, 0), H, X, ones(T, 3), Constraint{T}[])[1])
        @test dim(hessian(model, molecule(T, start)), T.(start)) == 4
        res = saddle_point(model, m -> hessian(model, m), molecule(T, start); options = OptimizationOptions{T}(max_steps = 300))
        @test dim(res.hessian, res.geometry) == 3
        @test res.converged && res.negative_eigenvalues == 1
        @test norm(res.geometry - T.(X0)) <= 2
    end
end

@testitem "saddle: bytes" setup = [GeometryModels] begin
    using .GeometryModels: quartic_problem
    using QuantumEngine.Geometry: Geometry, PRFOWorkspace, ReducedWorkspace, ModelHessianWorkspace
    # The memory bound covers the workspaces `saddle_point` allocates and the Hessian copied into the result.
    for T in (Float64, Float32), withmodel in (true, false)
        n = 4
        N = 3n
        held = Base.summarysize(ReducedWorkspace{T}(n, 0)) + Base.summarysize(PRFOWorkspace{T}(N)) +
            Base.summarysize(PRFOWorkspace{T}(N - 6)) + 2 * Base.summarysize(zeros(T, N, N)) +
            (withmodel ? Base.summarysize(ModelHessianWorkspace{T}(n)) : 0)
        @test Geometry._saddle_bytes(T, n, 0) >= held
    end
end

@testitem "saddle: gradient noise" tags = [:checks] setup = [GeometryModels] begin
    using .GeometryModels: quartic_problem, hessian, displaced
    using QuantumEngine.Geometry: saddle_point, OptimizationOptions
    using LinearAlgebra: Symmetric, eigen, norm
    # An SCF gradient carries asymmetry of the order of its convergence error. A noise component along the followed
    # mode, at 1.7e-7 Ha/bohr and either sign, is below the gradient threshold: it counts as zero, so both signs
    # give the same path and the noise does not turn into a full trust step.
    function path(p, mol, noise, T; steps = 3)
        noisy(m) = (r = p.model(m); (r[1], r[2] .+ T(noise) .* reshape(p.noisevec, 3, 4)))
        hev = m -> hessian(p.model, m)
        return saddle_point(noisy, hev, mol; options = OptimizationOptions{T}(max_steps = steps))
    end
    for T in (Float64, Float32), degenerate in (false, true)
        curvatures = degenerate ? [1.0, 1.0, 2.6, 2.7, 2.8, 2.9] : [1.0, 2.5, 2.6, 2.7, 2.8, 2.9]
        p = quartic_problem(T; curvatures, c = -0.5, seed = 12)
        ev = eigen(Symmetric(Float64.(p.K)))
        w = T.(ev.vectors[:, end])
        # The noise lies along `u` (non-degenerate) or along the sum of the degenerate pair (the followed mode is then
        # an arbitrary combination of the pair).
        v2 = T.(ev.vectors[:, end - 4])
        noisevec = degenerate ? (p.u .+ v2) ./ sqrt(T(2)) : p.u
        p = merge(p, (; noisevec))
        mol = displaced(T, p.X0, T(0.1) .* w)
        clean = path(p, mol, 0.0, T)
        for s in (1, -1)
            noisy = path(p, mol, s * 1.7e-7, T)
            @test noisy.steps == clean.steps
            @test norm(noisy.geometry - clean.geometry) <= 1.0e-4
        end
    end
    # A followed component just above the threshold is a gradient: the step climbs the mode by the trust radius.
    p = quartic_problem(Float64; curvatures = [1.0, 2.5, 2.6, 2.7, 2.8, 2.9], c = -0.5, seed = 12)
    o = OptimizationOptions{Float64}()
    for s in (1, -1)
        mol = displaced(Float64, p.X0, (s * 2 * o.grad_tol) .* p.u)
        res = saddle_point(p.model, m -> hessian(p.model, m), mol; options = OptimizationOptions{Float64}(max_steps = 1))
        t = p.u' * vec(res.geometry - p.X0)
        @test s * t > 0.05
    end
end

@testitem "saddle: failures" setup = [GeometryModels] begin
    using .GeometryModels: quartic_problem, hessian, displaced
    using QuantumEngine.Geometry: saddle_point, OptimizationOptions, OptimizationStepError
    p = quartic_problem(Float64; seed = 9)
    mol = displaced(Float64, p.X0, 0.2 .* p.u)
    hev = m -> hessian(p.model, m)
    # An evaluator that throws at its third call fails the third step.
    calls = Ref(0)
    bad(m) = (calls[] += 1; calls[] == 3 ? throw(ErrorException("evaluator failed")) : p.model(m))
    err = try
        saddle_point(bad, hev, mol)
    catch e
        e
    end
    @test err isa OptimizationStepError
    @test occursin("failed at step 3", err.failure.msg) && err.cause isa ErrorException && err.cause.msg == "evaluator failed"
    # A Hessian evaluator that throws, and one that returns the wrong size, fail the first step.
    err = try
        saddle_point(p.model, nothing, mol)
    catch e
        e
    end
    @test err isa OptimizationStepError && err.cause isa ArgumentError
    @test occursin("geometry: hessian = :exact needs a hessian evaluator, got nothing", err.cause.msg)
    err = try
        saddle_point(p.model, m -> error("no hessian"), mol)
    catch e
        e
    end
    @test err isa OptimizationStepError && occursin("failed at step 1", err.failure.msg)
    err = try
        saddle_point(p.model, m -> zeros(3, 3), mol)
    catch e
        e
    end
    @test err isa OptimizationStepError && err.cause isa DimensionMismatch && occursin("the Hessian must be 12 × 12", err.cause.msg)
    err = try
        saddle_point(m -> (NaN, zeros(3, 4)), hev, mol)
    catch e
        e
    end
    @test err isa OptimizationStepError && err.cause isa ArgumentError
    # The step limit: not converged, the last point filled.
    res = saddle_point(p.model, hev, mol; options = OptimizationOptions{Float64}(max_steps = 2))
    @test !res.converged && res.reason === :max_steps && res.steps == 3 && length(res.energies) == 3
    @test GeometryModels.same(res.energy, res.energies[end]) && !GeometryModels.same(res.geometry, p.X0)
    # Arguments.
    @test_throws "geometry: hessian must be :exact or :model, got :lindh" saddle_point(p.model, hev, mol; hessian = :lindh)
    @test_throws "geometry: mode must be at most the number of modes with curvature, 6, got 7" saddle_point(p.model, hev, mol; mode = 7)
    @test_throws "geometry: mode must be at most the number of modes with curvature, 0, got 1" saddle_point(p.model, m -> zeros(12, 12), mol)
    @test_throws "geometry: mode must be at least 1" saddle_point(p.model, hev, mol; mode = 0)
    @test_throws "geometry: the trust radii must satisfy" saddle_point(p.model, hev, mol; trust = 0.5)
    @test_throws "geometry: saddle_point needs" saddle_point(p.model, hev, mol; memory_limit_bytes = 10)
end

@testitem "saddle: generic" setup = [GeometryModels] begin
    using .GeometryModels: quartic_problem, hessian, displaced
    using OffsetArrays: OffsetArray, OffsetVector
    using QuantumEngine.Geometry: saddle_point
    using QuantumEngine.System: Molecule
    p = quartic_problem(Float64; seed = 10)
    mol = displaced(Float64, p.X0, 0.2 .* p.u)
    hev = m -> hessian(p.model, m)
    base = saddle_point(p.model, hev, mol)
    for other in (Molecule(OffsetVector(mol.atoms, -3:0)), Molecule(view([mol.atoms; mol.atoms], 1:4)))
        res = saddle_point(p.model, hev, other)
        @test GeometryModels.same(res.geometry, base.geometry) && GeometryModels.same(res.energies, base.energies) && res.steps == base.steps
        @test GeometryModels.same(res.hessian, base.hessian)
    end
    # A gradient and a Hessian with other axes give the same result.
    offset_ev(m) = (r = p.model(m); (r[1], OffsetArray(r[2], 0:2, 0:3)))
    offset_hev(m) = OffsetArray(hev(m), 0:11, 0:11)
    res = saddle_point(offset_ev, offset_hev, mol)
    @test GeometryModels.same(res.geometry, base.geometry) && GeometryModels.same(res.energies, base.energies)
end

@testitem "lst maximum: model" setup = [GeometryModels] begin
    using .GeometryModels: quartic_problem, displaced
    using QuantumEngine.Geometry: lst_maximum
    for T in (Float64, Float32)
        p = quartic_problem(T; seed = 11)
        a = sqrt(-p.curvatures[1] / (4 * p.c))
        reactant = displaced(T, p.X0, -T(a) .* p.u)
        product = displaced(T, p.X0, T(a) .* p.u)
        mol, E, index = lst_maximum(p.model, reactant, product; npoints = 11)
        @test index == 6
        @test GeometryModels.same(E, p.model(mol)[1]) && E > p.model(reactant)[1]
        @test maximum(abs, [mol.atoms[i].position[k] - p.X0[k, i] for k in 1:3, i in 1:4]) <= 8 * eps(T)
        # The default has an even number of points: the maximum is one of the two nearest the middle.
        @test lst_maximum(p.model, reactant, product)[3] in (5, 6)
        @test_throws "geometry: a band needs at least 3 images" lst_maximum(p.model, reactant, product; npoints = 2)
        @test_throws "geometry: the evaluator returned the energy NaN at point 2" lst_maximum(m -> (NaN, nothing), reactant, product)
        # An energy that rises monotonically has its global maximum at the product, outside the interior points.
        rising(m) = (m.atoms[1].position[1] - p.X0[1, 1], nothing)
        far = displaced(T, p.X0, T(0.5) .* [1; zeros(11)])
        mol, E, index = lst_maximum(rising, displaced(T, p.X0, zeros(12)), far; npoints = 6)
        @test index == 5 && E < rising(far)[1]
    end
end

@testmodule H3Search begin
    using QuantumEngine
    using QuantumEngine.Geometry: saddle_point, OptimizationOptions
    using QuantumEngine.System: Atom, Molecule
    using StaticArrays: SVector
    export counted, displaced_start, bonds, h3_at, search, cold_iterations

    # `evaluator` with the SCF iteration count of each call pushed on `iters` and the geometry on `geoms`.
    function counted(evaluator, iters, geoms)
        return function (mol)
            push!(geoms, [mol.atoms[a].position[k] for k in 1:3, a in 1:3])
            r = evaluator(mol)
            push!(iters, evaluator.iterations)
            return r
        end
    end

    # The H₃ doublet at the columns of `X`.
    h3_at(X) = Molecule([Atom("H", X[:, a]) for a in 1:3]; multiplicity = 2)

    # The guess with the second atom moved by `d/2` along z, so that `d12 − d23` is `d`.
    function displaced_start(base::Molecule, d)
        atoms = copy(base.atoms)
        a = atoms[2]
        atoms[2] = Atom{Float64}(a.Z, a.symbol, a.position + SVector(0.0, 0.0, d / 2), a.ghost, a.mass)
        return Molecule(atoms; charge = base.charge, multiplicity = base.multiplicity)
    end

    # The bond lengths `(d12, d23)` of a `3 × 3` geometry.
    bonds(X) = (sqrt(sum(abs2, X[:, 1] - X[:, 2])), sqrt(sum(abs2, X[:, 2] - X[:, 3])))

    # The SCF iteration counts of cold starts (a new evaluator per geometry) at the `3 × 3` geometries `geoms`,
    # -1 where the cold SCF does not converge.
    function cold_iterations(evaluator, geoms)
        cold = Int[]
        for (k, g) in enumerate(geoms)
            ev = evaluator()
            n = try
                ev(h3_at(g))
                ev.iterations
            catch err
                err isa ErrorException || err isa QuantumEngine.Errors.QuantumEngineError || rethrow()
                -1
            end
            push!(cold, n)
            n < 0 && println("  cold SCF fails at call $(k): ", g)
        end
        return cold
    end

    # A model-Hessian search from `start` and a printed record of it: its end, the
    # points where the gradient may meet `grad_tol` with the index there, the SCF iterations of each call and, for the same
    # geometries, those of a cold start (-1 where the cold SCF does not converge).
    function search(evaluator, start, label; kw...)
        iters, geoms = Int[], Matrix{Float64}[]
        options = OptimizationOptions{Float64}(; max_steps = 50, kw...)
        res = saddle_point(counted(evaluator(), iters, geoms), nothing, start; hessian = :model, options)
        a, b = bonds(res.geometry)
        println(label, ": reason = $(res.reason), steps = $(res.steps), negative = $(res.negative_eigenvalues), |d12 - d23| = $(abs(a - b)), E = $(res.energy), final |g| = $(res.gnorms[end])")
        # The gradient test needs max|g| and rms|g| below `grad_tol`, so `‖g‖` below `3 grad_tol` is necessary
        # (nine components): those points, and the index of the Hessian model at each.
        for k in findall(<(3 * options.grad_tol), res.gnorms)
            at = saddle_point(evaluator(), nothing, start; hessian = :model, options = OptimizationOptions{Float64}(; max_steps = k - 1, kw...))
            println("  point ", k, ": |g| = ", res.gnorms[k], ", E = ", res.energies[k], ", negative eigenvalues of the Hessian model = ", at.negative_eigenvalues)
        end
        println("  warm SCF iterations per call: ", iters)
        println("  cold SCF iterations at the same geometries: ", cold_iterations(evaluator, geoms))
        return res, iters
    end
end

@testitem "saddle: h3 model hessian" tags = [:checks] setup = [Fixtures, H3Band, H3Search] begin
    using .H3Search: displaced_start, bonds, search
    # d12 − d23 = 0.1 bohr: the second atom is moved by 0.05 bohr along z.
    start = displaced_start(Fixtures.h3_ts_guess(), 0.1)
    d12, d23 = bonds([start.atoms[a].position[k] for k in 1:3, a in 1:3])
    @test d12 - d23 ≈ 0.1 atol = 1.0e-12
    for require_all in (true, false)
        res, iters = search(H3Band.evaluator, start, "h3 model hessian, require_all = $(require_all)"; require_all)
        @test all(isfinite, res.geometry) && all(isfinite, res.energies) && all(isfinite, res.hessian)
        @test res.reason in (:converged, :max_steps, :wrong_index)
        @test res.steps == length(iters)
    end
end

@testitem "saddle: oracle" tags = [:checks] setup = [Fixtures, H3Band, H3Search, OracleHarness] begin
    using .H3Search: bonds, search
    # The oracle's search uses the model Hessian from the symmetric climbing image and stops at `‖g‖ < 4.5e-4`:
    # 19 steps, E = −1.5471221048 Ha, final gradient norm 4.85e-4. QuantumEngine's `:model` run ends where the
    # Bofill-updated Lindh model has index zero with a converged gradient, so its reason is `:wrong_index`; its
    # energy is at the oracle's saddle and its step count is not comparable to the oracle's 19 (printed below).
    case = "h3_ts_sto3g"
    res, iters = search(H3Band.evaluator, Fixtures.h3_ts_guess(), "h3 oracle model run"; require_all = false)
    Eref = OracleHarness.reference(case, "opt_energy")
    println("saddle: oracle: steps = $(res.steps) (capture 19), E = $(res.energy), E - E_capture = $(res.energy - Eref), final |g| = $(res.gnorms[end]) (capture 4.85e-4), reason = $(res.reason)")
    a, b = bonds(res.geometry)
    @test res.reason === :wrong_index && !res.converged && res.negative_eigenvalues == 0
    @test abs(res.energy - Eref) <= 1.0e-6
    @test abs(a - b) < 1.0e-6
end

@testitem "saddle: h3 exact hessian" tags = [:checks] setup = [Fixtures, H3Band, H3Search, OracleHarness] begin
    using .H3Search: counted, displaced_start, bonds, h3_at, cold_iterations
    using QuantumEngine.Geometry: saddle_point, OptimizationOptions
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using QuantumEngine.Vibrations: Vibrations
    # The oracle's `h3_ts_sto3g` ends at E = −1.5471221048 Ha, `‖g‖` = 4.85e-4, at the geometry written into the input of
    # `h3_irc_sto3g` (z in Å). QuantumEngine's energy there and at its own saddle is compared to the capture's; the search
    # runs at the default criteria with the exact UHF Hessian.
    Eref = OracleHarness.reference("h3_ts_sto3g", "opt_energy")
    Eband, _ = H3Band.captured_band()
    Xcap = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.514879 1.42877847 2.34267794] .* ANGSTROM_TO_BOHR
    Ecap = H3Band.evaluator()(h3_at(Xcap))[1]
    println("saddle: h3 exact hessian: E(QE at the capture's final geometry) - E_capture = ", Ecap - Eref)
    @test abs(Ecap - Eref) <= 1.0e-6
    hev = H3Band.evaluator()
    for (label, start) in (("symmetric start", Fixtures.h3_ts_guess()), ("displaced start", displaced_start(Fixtures.h3_ts_guess(), 0.1)))
        iters, geoms = Int[], Matrix{Float64}[]
        t = @elapsed res = saddle_point(
            counted(H3Band.evaluator(), iters, geoms), m -> Vibrations.hessian(hev, m).hessian, start;
            hessian = :exact, options = OptimizationOptions{Float64}(; max_steps = 50),
        )
        a, b = bonds(res.geometry)
        println(label, ": reason = ", res.reason, ", steps = ", res.steps, ", evaluations = ", res.evaluations, ", E = ", res.energy, ", E - E_capture = ", res.energy - Eref, ", |d12 - d23| = ", abs(a - b), ", time = ", t, " s")
        println("  warm SCF iterations per call: ", iters)
        println("  cold SCF iterations at the same geometries: ", cold_iterations(H3Band.evaluator, geoms))
        @test res.converged && res.negative_eigenvalues == 1
        @test abs(a - b) < 1.0e-3
        X = res.geometry
        u = (X[:, 3] - X[:, 1]) / sqrt(sum(abs2, X[:, 3] - X[:, 1]))
        d = X[:, 2] - X[:, 1]
        @test maximum(abs, d - u * sum(u .* d)) < 1.0e-3
        @test res.energy > max(Eband[1], Eband[end])
        @test res.energy - Eref <= 1.0e-6
        mol = h3_at(res.geometry)
        an = Vibrations.analyze(Vibrations.hessian(hev, mol).hessian, mol)
        @test length(an.frequencies_cm) == 4 && count(<(0), an.frequencies_cm) == 1
    end
end

@testitem "saddle: index threshold h3" tags = [:checks] setup = [Fixtures, H3Band, H3Search] begin
    using .H3Search: h3_at
    using QuantumEngine.Geometry: Constraint, ReducedWorkspace, _reduced_eigen!, SADDLE_TAU_FACTOR
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using QuantumEngine.Vibrations: Vibrations
    # The reduced exact Hessian (unit masses) of H3 at the oracle's saddle has four modes, one negative and three
    # positive, none within the threshold `SADDLE_TAU_FACTOR eps max|b|` of zero.
    Xcap = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.514879 1.42877847 2.34267794] .* ANGSTROM_TO_BOHR
    mol = h3_at(Xcap)
    H = Vibrations.hessian(H3Band.evaluator(), mol).hessian
    b, = _reduced_eigen!(ReducedWorkspace{Float64}(3, 0), H, Xcap, ones(3), Constraint{Float64}[])
    τ = SADDLE_TAU_FACTOR * eps() * maximum(abs, b)
    println("index threshold h3: reduced eigenvalues = ", b, ", tau = ", τ, ", min|b|/tau = ", minimum(abs, b) / τ)
    @test length(b) == 4
    @test count(<(-τ), b) == 1 && count(>(τ), b) == 3
end

@testitem "reduced: allocation-free" tags = [:checks] setup = [GeometryModels, SaddleCheck] begin
    using StrictModeTest: @test_noalloc
    using .GeometryModels: quartic_problem, hessian
    using .SaddleCheck: constraint
    using QuantumEngine: Input
    using QuantumEngine.Geometry: Geometry, ReducedWorkspace, _reduced_eigen!, Constraint
    for T in (Float64, Float32)
        p = quartic_problem(T; seed = 12)
        H = hessian(p.model, p.mol0)
        m = ones(T, 4)
        for cs in (Constraint{T}[], [constraint(Input.FreezeBond, (1, 2, 0, 0), p.mol0)], [constraint(Input.FreezeAtom, (1, 0, 0, 0), p.mol0)])
            ws = ReducedWorkspace{T}(4, Geometry._row_count(cs))
            _reduced_eigen!(ws, H, p.X0, m, cs)
            @test (@test_noalloc _reduced_eigen!(ws, H, p.X0, m, cs))[1] isa AbstractVector{T}
        end
    end
end
