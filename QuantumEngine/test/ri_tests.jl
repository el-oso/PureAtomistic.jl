# Density fitting in `Integrals`: the metric and its two cutoffs, the in-core and direct contexts,
# `ri_exchange!` against its formula, the fit against exact Coulomb, Float32, generic indexing,
# errors and allocation.

# Explicit sums and class (b) bounds of density fitting.
@testmodule RIRef begin
    using QuantumEngine
    using QuantumEngine.Integrals: Integrals, RIContext, three_center!, ERIWorkspace, eri_shell_quartet!, ri_coulomb!, ri_exchange!
    using QuantumEngine.Basis: ncart, ao_range

    export orc_paths, eri_tensor, three_center_tensor, vplus, cond_kept, bound_J, bound_K, explicit_K, symmetric_random, Watched

    """The search path of the vendored placeholder of the oracle's def2-SVP-JKFIT."""
    orc_paths() = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")]

    """
        three_center_tensor(ctx) -> G3

    `G3[μ, ν, A] = (μν|A)` from `three_center!`, unpacked symmetrically, in Float64.
    """
    function three_center_tensor(ctx)
        eng, aux = ctx.eng, ctx.aux
        n = eng.basis.nao
        B = zeros(eltype(ctx.Vinvhalf), n * (n + 1) ÷ 2, aux.nao)
        three_center!(B, ERIWorkspace(eng, aux), eng, aux)
        G3 = zeros(n, n, aux.nao)
        for A in 1:aux.nao
            p = 0
            for μ in 1:n, ν in 1:μ
                p += 1
                G3[μ, ν, A] = G3[ν, μ, A] = B[p, A]
            end
        end
        return G3
    end

    """
        eri_tensor(eng) -> (G, Nq)

    `G[μ, ν, λ, σ] = (μν|λσ)` over every ordered shell quartet, and the number of ordered quartets
    with a nonzero integral.
    """
    function eri_tensor(eng)
        sh = eng.basis.shells
        n = eng.basis.nao
        G = zeros(n, n, n, n)
        Nq = 0
        for a in eachindex(sh), b in eachindex(sh), c in eachindex(sh), d in eachindex(sh)
            buf = zeros(ncart(sh[a].l), ncart(sh[b].l), ncart(sh[c].l), ncart(sh[d].l))
            eri_shell_quartet!(buf, eng.workspaces[1], eng, a, b, c, d)
            any(!iszero, buf) && (Nq += 1)
            G[ao_range(sh[a]), ao_range(sh[b]), ao_range(sh[c]), ao_range(sh[d])] = buf
        end
        return G, Nq
    end

    """`V⁺ = U diag(inv_metric) Uᵀ` of the context, in Float64."""
    vplus(ctx) = Float64.(ctx.metric_vectors) * (Float64.(ctx.inv_metric) .* transpose(Float64.(ctx.metric_vectors)))

    """The ratio of the largest eigenvalue of the context's metric to the smallest above `cut`."""
    function cond_kept(ctx, cut)
        λ = Float64.(ctx.metric_values)
        return maximum(λ) / minimum(filter(>(cut), λ))
    end

    """
        bound_J(G3, Vp, P, T, c) -> Matrix

    The class (b) bound `8 eps(T) · naux · c · Σ|terms|` per entry of `J_μν = Σ (μν|A) V⁺_AB (λσ|B) P_λσ`,
    `Σ|terms| = Σ |(μν|A)| |V⁺_AB| |(λσ|B)| |P_λσ|`.
    """
    function bound_J(G3, Vp, P, T, c)
        n, naux = size(G3, 1), size(G3, 3)
        g = [sum(abs(G3[λ, σ, B] * P[λ, σ]) for λ in 1:n, σ in 1:n) for B in 1:naux]
        h = abs.(Vp) * g
        S = [sum(abs(G3[μ, ν, A]) * h[A] for A in 1:naux) for μ in 1:n, ν in 1:n]
        return 8 * eps(T) * naux * c .* S
    end

    """
        explicit_K(G3, W, C) -> (K, Kabs)

    `K_μν = Σ_i Σ_A B̃_{μi,A} B̃_{νi,A}` with `B̃_{μi,A} = Σ_C Σ_λ (μλ|C) C_λi W_CA`, and the same sum
    over the absolute values of every factor.
    """
    function explicit_K(G3, W, C)
        n, naux = size(G3, 1), size(G3, 3)
        o = size(C, 2)
        X = zeros(n, o, naux)
        Xa = zeros(n, o, naux)
        for A in 1:naux, i in 1:o, λ in 1:n, μ in 1:n
            X[μ, i, A] += G3[μ, λ, A] * C[λ, i]
            Xa[μ, i, A] += abs(G3[μ, λ, A] * C[λ, i])
        end
        Bt = reshape(reshape(X, n * o, naux) * W, n, o, naux)
        Ba = reshape(reshape(Xa, n * o, naux) * abs.(W), n, o, naux)
        K = zeros(n, n)
        Ka = zeros(n, n)
        for A in 1:naux, i in 1:o, ν in 1:n, μ in 1:n
            K[μ, ν] += Bt[μ, i, A] * Bt[ν, i, A]
            Ka[μ, ν] += Ba[μ, i, A] * Ba[ν, i, A]
        end
        return K, Ka
    end

    """The class (b) bound `8 eps(T) · naux · c · Σ|terms|` per entry of K, from `Kabs`."""
    bound_K(Kabs, naux, T, c) = 8 * eps(T) * naux * c .* Kabs

    symmetric_random(rng, n) = (A = 2 .* rand(rng, n, n) .- 1; (A .+ A') ./ 2)

    # Zeros that count the reads and writes made while the device `d` was not claimed.
    struct Watched{D} <: AbstractMatrix{Float64}
        d::D
        n::Int
        unclaimed::Base.RefValue{Int}
    end
    Base.size(w::Watched) = (w.n, w.n)
    note(w::Watched) = (w.unclaimed[] += !(@atomic w.d.busy); nothing)
    Base.getindex(w::Watched, ::Int, ::Int) = (note(w); 0.0)
    Base.setindex!(w::Watched, v, ::Int, ::Int) = (note(w); v)
end

@testitem "ri: metric" setup = [Fixtures, RIRef, Throws] begin
    using QuantumEngine.Integrals: RIContext, two_center, RI_J_METRIC_CUTOFF, RI_INVSQRT_CUTOFF, RI_RELATIVE_CUTOFF
    using QuantumEngine.Basis: Shell
    using LinearAlgebra: Symmetric, eigvals
    @test RI_J_METRIC_CUTOFF === 1.0e-10
    @test RI_INVSQRT_CUTOFF === 1.0e-12
    @test RI_RELATIVE_CUTOFF === 1.0e-10
    bad_cutoff = [bad for bad in (-1.0, Inf) if !Throws.raises("integrals: relative_cutoff must be finite and ≥ 0", () -> RIContext(build_basis(Fixtures.water(), "6-31g"), build_basis(Fixtures.water(), "def2-universal-jkfit"); relative_cutoff = bad))]
    @test isempty(bad_cutoff)
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    aux = build_basis(mol, "def2-universal-jkfit")
    # The second set: a copy of the first O s shell with its exponents scaled by 1 + 3e-4. Measured
    # (water/def2-universal-jkfit, Float64): its lowest metric eigenvalue is 3.0e-13 (it grows as the
    # square of the scale offset; rounding moves it by about 1e-15), the next 1.46e-9, so it drops
    # one positive eigenvalue under each cutoff. Without the copy no eigenvalue is at or below 1e-10
    # (the smallest is 1.46e-9).
    s = aux.shells[findfirst(x -> x.atom == 1 && x.l == 0, aux.shells)]
    dup = Shell(s.center, s.atom, 0, s.exponents .* (1 + 3.0e-4), s.coefficients, aux.nao)
    aux2 = BasisSet([aux.shells; dup], aux.nao + 1, "def2-universal-jkfit + near copy")
    for (a, dropped) in ((aux, false), (aux2, true))
        V = two_center(a)
        @test V == V'
        λ = eigvals(Symmetric(V))
        # `relative_cutoff = 0`: the absolute cutoffs alone.
        ctx = RIContext(bs, a; relative_cutoff = 0.0)
        @test count(!iszero, ctx.inv_metric) == count(>(RI_J_METRIC_CUTOFF), λ)
        @test all(k -> iszero(ctx.inv_metric[k]) == !(ctx.metric_values[k] > RI_J_METRIC_CUTOFF), eachindex(λ))
        W = ctx.Vinvhalf
        U = ctx.metric_vectors
        kept = ctx.metric_values .> RI_INVSQRT_CUTOFF
        @test count(kept) == count(>(RI_INVSQRT_CUTOFF), λ)
        # The eigenvalues W is built from: the diagonal of Uᵀ W U is λ^{-1/2} ≥ λ_max^{-1/2} on the kept
        # ones and rounding noise (below 1e-9 · λ_max^{-1/2} here) on the others.
        D = U' * W * U
        @test count(k -> abs(D[k, k]) * sqrt(maximum(λ)) > 0.5, eachindex(λ)) == count(>(RI_INVSQRT_CUTOFF), λ)
        if dropped
            @test count(<=(RI_INVSQRT_CUTOFF), λ) >= 1
            @test 0 < minimum(ctx.metric_values) <= RI_INVSQRT_CUTOFF / 2
            @test count(<=(RI_J_METRIC_CUTOFF), λ) >= 1
        end
        # W V W is the projector onto the kept eigenvectors, within the class (b) bound
        # 8 eps · naux · cond_kept (cond_kept = 4.63e11 for def2-universal-jkfit on water,
        # Float64, 133 functions).
        Pk = U[:, kept] * U[:, kept]'
        c = cond_kept(ctx, RI_INVSQRT_CUTOFF)
        @test maximum(abs, W * V * W - Pk) <= 8 * eps(Float64) * a.nao * c
        # The default relative cutoff acts on `V^{-1/2}` alone: `V⁺` is the same, and `W` drops the
        # eigenvalues at or below `RI_RELATIVE_CUTOFF · λ_max`.
        ctxr = RIContext(bs, a)
        @test ctxr.inv_metric == ctx.inv_metric
        cutK = max(RI_INVSQRT_CUTOFF, RI_RELATIVE_CUTOFF * maximum(λ))
        keptr = ctxr.metric_values .> cutK
        @test count(keptr) == count(>(cutK), λ)
        @test count(keptr) < count(kept)
        Pr = U[:, keptr] * U[:, keptr]'
        cr = cond_kept(ctxr, cutK)
        @test cr < c
        @test maximum(abs, ctxr.Vinvhalf * V * ctxr.Vinvhalf - Pr) <= 8 * eps(Float64) * a.nao * cr
    end
end

@testitem "ri: in-core equals direct" setup = [Fixtures, RIRef] begin
    using QuantumEngine.Integrals: RIContext, ri_coulomb!, ri_exchange!, RI_J_METRIC_CUTOFF, RI_INVSQRT_CUTOFF
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    aux = build_basis(mol, "def2-universal-jkfit")
    ic = RIContext(bs, aux)
    dc = RIContext(bs, aux; memory_limit_bytes = 0)
    @test ic.in_core && !dc.in_core
    @test size(dc.B) == (0, 0)
    @test size(ic.B) == (bs.nao * (bs.nao + 1) ÷ 2, aux.nao)
    n = bs.nao
    rng = MersenneTwister(12)
    P = symmetric_random(rng, n)
    C = 2 .* rand(rng, n, 5) .- 1
    G3 = three_center_tensor(ic)
    # Same integrals, different summation order: J takes the cond_kept of RI_J_METRIC_CUTOFF and K
    # that of RI_INVSQRT_CUTOFF (both 4.63e11 here).
    bJ = bound_J(G3, vplus(ic), P, Float64, cond_kept(ic, RI_J_METRIC_CUTOFF))
    _, Ka = explicit_K(G3, ic.Vinvhalf, C)
    bK = bound_K(Ka, aux.nao, Float64, cond_kept(ic, RI_INVSQRT_CUTOFF))
    J1, J2, K1, K2 = (zeros(n, n) for _ in 1:4)
    @test ri_coulomb!(J1, ic, P) === J1
    @test ri_coulomb!(J2, dc, P) === J2
    @test all(abs.(J1 .- J2) .<= bJ)
    @test J1 == J1' && J2 == J2'
    @test ri_exchange!(K1, ic, C) === K1
    @test ri_exchange!(K2, dc, C) === K2
    @test all(abs.(K1 .- K2) .<= bK)
    @test maximum(abs, J1) > 0.1 && maximum(abs, K1) > 0.1
    # Fewer orbitals than max_occupied, and none.
    ri_exchange!(K1, ic, C[:, 1:2])
    ri_exchange!(K2, dc, C[:, 1:2])
    @test all(abs.(K1 .- K2) .<= bK)
    ri_exchange!(K1, ic, zeros(n, 0))
    @test all(iszero, K1)
    # The lower triangle only: an upper triangle of garbage changes nothing.
    Pg = copy(P)
    for j in 2:n, i in 1:(j - 1)
        Pg[i, j] = 1.0e3
    end
    ri_coulomb!(J2, ic, Pg)
    ri_coulomb!(J1, ic, P)
    @test J1 == J2
    close(ic)
    close(dc)
end

@testitem "ri: workers of the setup" setup = [Fixtures, RIRef] begin
    using QuantumEngine.Integrals: RIContext, _with_blas_threads
    using QuantumEngine.SCF: KohnSham, RIJ, RIJK, RIK, RestrictedReference, fock_builder
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.Integrals: boys!, overlap, core_hamiltonian
    using LinearAlgebra: BLAS
    Threads.nthreads(:default) >= 2 || error("this item needs two threads")
    mol = Fixtures.water()
    bs, aux = build_basis(mol, "6-31g"), build_basis(mol, "def2-universal-jkfit")
    # The number of chunks that build the tensor changes neither the tensor nor the workers of the calls.
    one, two = RIContext(bs, aux), RIContext(bs, aux; build_workers = 2)
    @test two.nworkers == 1 && length(two.eris) == 1
    @test two.B == one.B
    @test_throws "integrals: build_workers must be ≥ 1, got 0" RIContext(bs, aux; build_workers = 0)
    # The tasks that evaluate integrals of the fit while a builder with two workers is made: both, on every fitted path.
    S, H = overlap(bs), core_hamiltonian(bs, mol)
    function tasks_of(jk, name)
        seen, l = Set{UInt}(), ReentrantLock()
        watched(F, nmax, t) = (lock(() -> push!(seen, objectid(current_task())), l); boys!(F, nmax, t))
        m = KohnSham(resolve_functional(Val(name), Float64), jk)
        close(fock_builder(m, RestrictedReference(), bs, mol, S, H; nworkers = 2, memory_limit_bytes = 10^9, boys = watched, boys_eri = boys!))
        return length(seen)
    end
    @test tasks_of(RIJ(aux), :pbe) == 2
    @test tasks_of(RIK(aux), :pbe0) == 2
    @test tasks_of(RIJK(aux), :pbe0) == 2
    # The number of BLAS threads is raised for the call alone, also when it throws, and never lowered.
    before = BLAS.get_num_threads()
    try
        BLAS.set_num_threads(1)
        # The last digits of the metric depend on the number of BLAS threads, which is the same for every number of workers.
        @test RIContext(bs, aux; build_workers = 2).Vinvhalf == RIContext(bs, aux).Vinvhalf
        @test _with_blas_threads(BLAS.get_num_threads, 2) == 2
        @test BLAS.get_num_threads() == 1
        @test_throws "inside" _with_blas_threads(() -> error("inside"), 2)
        @test BLAS.get_num_threads() == 1
        BLAS.set_num_threads(2)
        @test _with_blas_threads(BLAS.get_num_threads, 1) == BLAS.get_num_threads()
        RIContext(bs, aux; build_workers = 2)
        @test BLAS.get_num_threads() == 2
    finally
        BLAS.set_num_threads(before)
    end
end

@testitem "ri: exchange against its formula" setup = [Fixtures, RIRef, HostDevices] begin
    using QuantumEngine.Integrals: Integrals, RIContext, ri_coulomb!, ri_device, ri_exchange!, RI_INVSQRT_CUTOFF
    using OffsetArrays: OffsetArray
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    for (aux, label) in ((build_basis(mol, "def2-universal-jkfit"), "universal"), (build_basis(mol, "oracle-def2-svp-jkfit"; paths = orc_paths()), "oracle"))
        ctx = RIContext(bs, aux)
        n = bs.nao
        C = 2 .* rand(MersenneTwister(4), n, 5) .- 1
        K0, Ka = explicit_K(three_center_tensor(ctx), ctx.Vinvhalf, C)
        b = bound_K(Ka, aux.nao, Float64, cond_kept(ctx, RI_INVSQRT_CUTOFF))
        K = zeros(n, n)
        ri_exchange!(K, ctx, C)
        @test all(abs.(K .- K0) .<= b)
    end
    # What a device is handed and what comes back: the lower triangle of the density, every number of orbitals, and arrays with
    # other axes.
    ctx = RIContext(bs, build_basis(mol, "oracle-def2-svp-jkfit"; paths = orc_paths()); max_occupied = 5)
    n = bs.nao
    P = symmetric_random(MersenneTwister(5), n)
    C = 2 .* rand(MersenneTwister(4), n, 5) .- 1
    noisy = [i < j ? 1.0e3 : P[i, j] for i in 1:n, j in 1:n]
    d = fitted_host_device(ctx)
    J = OffsetArray(zeros(n, n), 0:(n - 1), 2:(n + 1))
    same(x, y) = all(isapprox.(x, y; rtol = 8 * eps()))
    @test same(parent(ri_coulomb!(J, d, OffsetArray(noisy, -1:(n - 2), 0:(n - 1)))), ri_coulomb!(zeros(n, n), ctx, P))
    for nocc in (5, 1, 0)
        K = OffsetArray(fill(NaN, n, n), 0:(n - 1), 2:(n + 1))
        @test same(parent(ri_exchange!(K, d, OffsetArray(C[:, 1:nocc], 3:(n + 2), 0:(nocc - 1)))), ri_exchange!(zeros(n, n), ctx, C[:, 1:nocc]))
    end
    @test_throws "integrals: Cocc has 6 orbitals, above max_occupied = 5 of the RIContext" ri_exchange!(zeros(n, n), d, zeros(n, 6))
    # The device is claimed from the first number handed over to the last one read, so a second call in between is refused.
    w = Watched(d, n, Ref(0))
    ri_coulomb!(w, d, w)
    ri_exchange!(w, d, view(w, :, 1:5))
    @test iszero(w.unclaimed[])
    Integrals._acquire!(d)
    before = deepcopy(d.channel.host)
    @test_throws "integrals: the device is in use" ri_coulomb!(zeros(n, n), d, P)
    @test_throws "integrals: the device is in use" ri_exchange!(zeros(n, n), d, C)
    @test d.channel.host == before
    Integrals._release!(d)
    close(d)
    @test_throws "integrals: this DeviceTask is closed" ri_exchange!(zeros(n, n), d, C[:, 1:0])
    @test isempty(ri_device(nothing, ctx))
    @test_throws "integrals: a device needs a KernelAbstractions backend (load KernelAbstractions and Metal, CUDA or AMDGPU), got a value of type String" ri_device("x", ctx)
end

@testitem "ri: close to exact Coulomb" setup = [Fixtures, RIRef] begin
    using QuantumEngine.Integrals: RIContext, ri_coulomb!, MDEngine, JKWorkspace, coulomb!, IntegralThresholds,
        core_hamiltonian, overlap, RI_J_METRIC_CUTOFF
    using LinearAlgebra: Symmetric, eigen, tr
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    aux = build_basis(mol, "def2-universal-jkfit")
    n = bs.nao
    C = eigen(Symmetric(core_hamiltonian(bs, mol)), Symmetric(overlap(bs))).vectors[:, 1:5]
    P = 2 .* C * C'
    eng = MDEngine(bs; thresholds = IntegralThresholds{Float64}(schwarz = 0.0, density = 0.0, primitive = 0.0))
    J = zeros(n, n)
    coulomb!(J, JKWorkspace(eng), eng, P)
    ctx = RIContext(bs, aux)
    JR = zeros(n, n)
    ri_coulomb!(JR, ctx, P)
    EJ, EJR = tr(P * J) / 2, tr(P * JR) / 2
    # Class (c): E_J − E_J^RI measured 8.0579e-6 (E_J = 67.993919332961, E_J^RI =
    # 67.993911275017; Linux x86_64, Julia 1.13); the bound is 20 times that.
    @test abs(EJR - EJ) <= 20 * 8.0579e-6
    # The fit's error is ≥ 0 in exact arithmetic (the fitted Coulomb energy is variational from
    # below), so E_J − E_J^RI ≥ −(the rounding bound of the two energies): 8 eps · Nq Σ|terms| for
    # the exact J, the class (b) bound of `bound_J` for the fitted one, each summed with |P| / 2.
    G, Nq = eri_tensor(eng)
    SJ = [sum(abs(G[μ, ν, λ, σ] * P[λ, σ]) for λ in 1:n, σ in 1:n) for μ in 1:n, ν in 1:n]
    bexact = 8 * eps(Float64) * Nq .* SJ
    bri = bound_J(three_center_tensor(ctx), vplus(ctx), P, Float64, cond_kept(ctx, RI_J_METRIC_CUTOFF))
    bE = sum(abs.(P) .* (bexact .+ bri)) / 2
    @test EJ - EJR >= -bE
    @test EJ - EJR > 0
end

@testitem "ri: Float32" setup = [Fixtures, RIRef] begin
    using QuantumEngine.Integrals: RIContext, ri_coulomb!, RI_J_METRIC_CUTOFF
    using Random: MersenneTwister
    # The H atom with 6-31G and the placeholder of def2-SVP-JKFIT: 7 auxiliary functions,
    # cond_kept = 1.35e3 (measured, both cutoffs), so 8 eps(Float32) · naux · cond_kept = 8.98e-3,
    # below 1e-2. Measured alternatives are above it: H with def2-universal-jkfit 4.0e-2, H2 with the
    # placeholder 2.4e-2 to 4.0e-2, He and LiH with def2-universal-jkfit 1.55 and 5.5e4, water with
    # the placeholder 45.
    h = Molecule([Atom("H", [0.0, 0.0, 0.0])])
    ctx64 = RIContext(build_basis(h, "6-31g"), build_basis(h, "oracle-def2-svp-jkfit"; paths = orc_paths()))
    ctx32 = RIContext(build_basis(h, "6-31g", Float32), build_basis(h, "oracle-def2-svp-jkfit", Float32; paths = orc_paths()))
    n = ctx64.eng.basis.nao
    naux = ctx64.aux.nao
    # The Float32 context's metric is diagonalized in Float64 and converted.
    c = cond_kept(ctx32, RI_J_METRIC_CUTOFF)
    @test 8 * eps(Float32) * naux * c < 1.0e-2
    P = symmetric_random(MersenneTwister(8), n)
    J64 = zeros(n, n)
    J32 = zeros(Float32, n, n)
    ri_coulomb!(J64, ctx64, P)
    ri_coulomb!(J32, ctx32, Float32.(P))
    b = bound_J(three_center_tensor(ctx64), vplus(ctx64), P, Float32, c)
    @test all(abs.(J32 .- J64) .<= b)
    # Water with def2-universal-jkfit has cond_kept = 4.63e11: Float32 fitting has no bound there.
    w = Fixtures.water()
    msg = "integrals: the metric of the auxiliary basis def2-universal-jkfit has cond_kept = "
    @test_throws msg RIContext(build_basis(w, "6-31g", Float32), build_basis(w, "def2-universal-jkfit", Float32))
    @test_throws "density fitting in Float32 has no error bound for it; a Float64 RIContext works" RIContext(
        build_basis(w, "6-31g", Float32), build_basis(w, "def2-universal-jkfit", Float32)
    )
end

@testitem "ri: generic indexing" setup = [Fixtures, RIRef] begin
    using QuantumEngine.Integrals: RIContext, ri_coulomb!, ri_exchange!, three_center!, ERIWorkspace
    using OffsetArrays: OffsetArray
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    aux = build_basis(mol, "oracle-def2-svp-jkfit"; paths = orc_paths())
    n = bs.nao
    rng = MersenneTwister(21)
    P = symmetric_random(rng, n)
    C = 2 .* rand(rng, n, 4) .- 1
    for ctx in (RIContext(bs, aux), RIContext(bs, aux; memory_limit_bytes = 0))
        J, K = zeros(n, n), zeros(n, n)
        ri_coulomb!(J, ctx, P)
        ri_exchange!(K, ctx, C)
        OJ = OffsetArray(zeros(n, n), -1:(n - 2), 4:(n + 3))
        OP = OffsetArray(copy(P), 0:(n - 1), 2:(n + 1))
        @test ri_coulomb!(OJ, ctx, OP) === OJ
        @test parent(OJ) == J
        vJ = view(fill(NaN, n + 2, n + 1), 2:(n + 1), 1:n)
        @test ri_coulomb!(vJ, ctx, view(copy(P), :, :)) == J
        OK = OffsetArray(zeros(n, n), 3:(n + 2), 0:(n - 1))
        OC = OffsetArray(copy(C), -3:(n - 4), 7:10)
        @test ri_exchange!(OK, ctx, OC) === OK
        @test parent(OK) == K
        vK = view(fill(NaN, n + 1, n + 3), 1:n, 3:(n + 2))
        @test ri_exchange!(vK, ctx, view(hcat(C, C), :, 1:4)) == K
    end
    eng = RIContext(bs, aux).eng
    ws = ERIWorkspace(eng, aux)
    np = n * (n + 1) ÷ 2
    B = three_center!(zeros(np, aux.nao), ws, eng, aux)
    OB = OffsetArray(zeros(np, aux.nao), 0:(np - 1), -5:(aux.nao - 6))
    @test three_center!(OB, ws, eng, aux) === OB
    @test parent(OB) == B
    vB = view(fill(NaN, np + 1, aux.nao + 2), 2:(np + 1), 3:(aux.nao + 2))
    @test three_center!(vB, ws, eng, aux) == B
end

@testitem "ri: context errors" setup = [Fixtures, RIRef] begin
    using QuantumEngine.Integrals: RIContext, ri_coulomb!, ri_exchange!, three_center!, ERIWorkspace, MDEngine, two_center
    using QuantumEngine.Basis: Shell
    using StaticArrays: SVector
    mol = Fixtures.water()
    for T in (Float64, Float32)
        bs = build_basis(mol, "6-31g", T)
        aux = build_basis(mol, "oracle-def2-svp-jkfit", T; paths = orc_paths())
        n = bs.nao
        for ctx in (RIContext(bs, aux; max_occupied = 3), RIContext(bs, aux; max_occupied = 3, memory_limit_bytes = 0))
            @test_throws "integrals: Cocc has 4 orbitals, above max_occupied = 3 of the RIContext" ri_exchange!(zeros(T, n, n), ctx, zeros(T, n, 4))
            @test_throws "integrals: Cocc is 12×3, the basis has 13 functions" ri_exchange!(zeros(T, n, n), ctx, zeros(T, n - 1, 3))
            @test_throws "integrals: density 1 is 12×12, the basis has 13 functions" ri_coulomb!(zeros(T, n, n), ctx, zeros(T, n - 1, n - 1))
            @test_throws "integrals: J 1 is 13×12, the basis has 13 functions" ri_coulomb!(zeros(T, n, n - 1), ctx, zeros(T, n, n))
            @test_throws "integrals: K 1 is 14×14, the basis has 13 functions" ri_exchange!(zeros(T, n + 1, n + 1), ctx, zeros(T, n, 3))
            @atomic ctx.busy = true
            busy = "integrals: the RIContext is in use by another call; a context serves one call at a time"
            @test_throws busy ri_coulomb!(zeros(T, n, n), ctx, zeros(T, n, n))
            @test_throws busy ri_exchange!(zeros(T, n, n), ctx, zeros(T, n, 3))
            @test_throws busy close(ctx)
            @atomic ctx.busy = false
            close(ctx)
        end
        @test_throws "integrals: nworkers must be ≥ 1, got 0" RIContext(bs, aux; nworkers = 0)
        @test_throws "integrals: max_occupied must be ≥ 0, got -1" RIContext(bs, aux; max_occupied = -1)
        nt = Threads.nthreads(:default)
        @test_throws "integrals: nworkers = $(nt + 1) is above the $(nt) threads of the default pool" RIContext(bs, aux; nworkers = nt + 1)
        # The three-center integrals need a workspace of order L = 2 l + l_aux.
        eng = MDEngine(bs)
        lx = maximum(s -> s.l, aux.shells)
        np = n * (n + 1) ÷ 2
        @test_throws "integrals: ERIWorkspace is sized for L = $(1 + lx), the three-center integrals need L = $(2 + lx)" three_center!(
            zeros(T, np, aux.nao), ERIWorkspace(1 + lx, T), eng, aux
        )
        @test_throws "integrals: three-center B is $(np)×$(aux.nao - 1), the basis sets need $(np)×$(aux.nao)" three_center!(
            zeros(T, np, aux.nao - 1), ERIWorkspace(eng, aux), eng, aux
        )
        @test_throws "integrals: the ERI workspace holds l ≤ $((2 + lx) ÷ 4), the three-center integrals have a shell with l = $(lx)" three_center!(
            zeros(T, np, aux.nao), ERIWorkspace(2 + lx, T), eng, aux
        )
        # An auxiliary shell with l = 6, rejected first.
        z = SVector{3, T}(0, 0, 0)
        a6 = BasisSet([Shell(z, 1, 0, T[1], T[1], 0), Shell(z, 1, 6, T[1], T[1], 1)], 29, "t")
        for f in (() -> RIContext(bs, a6), () -> two_center(a6), () -> ERIWorkspace(eng, a6))
            @test_throws "integrals: l = 6 is above the supported l ≤ 5" f()
        end
    end
end
