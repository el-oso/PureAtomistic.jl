# The coupled-perturbed response of `SCF`: the operator against `jk!` and the fitted J and K, the
# solver against a dense solve of the orbital Hessian built column by column, restricted and
# unrestricted, the polarizability against central differences of the SCF dipole in a field, the
# first-order energy-weighted density against central differences of displaced SCFs, the restricted
# path against the unrestricted path on the same closed-shell orbitals, blocks, generic indexing
# and the errors.

@testmodule RespRef begin
    using QuantumEngine
    using QuantumEngine.SCF: SCF, SCFState, resume_scf, HartreeFock, SCFOptions, PackedJK, DirectJK,
        RestrictedReference, UnrestrictedReference, SCFResult
    using QuantumEngine.Integrals: jk!
    using LinearAlgebra: Symmetric

    export TIGHT, LOOSE, shared_state, aux_basis, g_ref, occ_virt, dense_operator, random_symmetric,
        as_unrestricted

    "The 1e-10 mapping of the SCF tolerances."
    const LOOSE = SCFOptions(; energy_tol = 1.0e-10)
    "Tighter than `LOOSE`: the spread between the two is the error of an evaluation at `LOOSE`."
    const TIGHT = SCFOptions(; energy_tol = 1.0e-12, commutator_tol = 1.0e-10, density_tol = 1.0e-10, max_iterations = 300)

    aux_basis(mol) = build_basis(mol, "oracle-def2-svp-jkfit"; paths = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")])

    const STATES = Dict{Tuple, Any}()

    """
        shared_state(name, ref, mol, path = :PackedJK) -> (r, st, bs)

    The converged STO-3G state of `mol` (`name` in the cache key) on the J/K path `path` at `TIGHT`,
    built once per test process and left open; the items read it and never close it.
    """
    function shared_state(name, ref, mol, path::Symbol = :PackedJK)
        return get!(STATES, (name, ref, path)) do
            bs = build_basis(mol, "sto-3g")
            p = path === :PackedJK ? PackedJK() : path === :DirectJK ? DirectJK() : getfield(SCF, path)(aux_basis(mol))
            st = SCFState(ref, mol, bs, HartreeFock(p); options = TIGHT)
            (resume_scf(st), st, bs)
        end
    end

    """`G[D]` of a packed-path builder `b` by `jk!`: `J − K/2` of a total density (`N = 1`), else per spin."""
    function g_ref(b, D::NTuple{N}) where {N}
        n = size(D[1], 1)
        J = ntuple(_ -> zeros(n, n), N)
        K = ntuple(_ -> zeros(n, n), N)
        jk!(J, K, b.packed[1], D)
        J, K = map(A -> Matrix(Symmetric(A, :L)), J), map(A -> Matrix(Symmetric(A, :L)), K)
        N == 1 && return (J[1] - K[1] / 2,)
        return (J[1] + J[2] - K[1], J[1] + J[2] - K[2])
    end

    """The occupied and virtual orbitals and energies of each spin of `r`."""
    function occ_virt(r)
        g = length(r.occupations) == 1 ? 2 : 1
        return map(r.mo_coefficients, r.mo_energies, r.occupations) do C, ε, occ
            o, v = findall(==(g), occ), findall(iszero, occ)
            (C[:, o], C[:, v], ε[o], ε[v])
        end
    end

    """
        dense_operator(r, b) -> Matrix
        dense_operator(r, G::Function) -> Matrix

    `(A + B)` of `r` built column by column: for each unit rotation `e_bj` of a spin, the response
    density `g (C_v e_bj C_oᵀ + h.c.)` (`g = 2` restricted) through `G` (a tuple of one matrix per
    spin to one per spin; `g_ref` of the builder `b`), projected on every spin,
    plus `ε_a − ε_i` on the diagonal. Unknowns are ordered spin by spin, each `n_v × n_o` column-major.
    """
    dense_operator(r, b) = dense_operator(r, D -> g_ref(b, D))
    function dense_operator(r, Gf::Function)
        ov = occ_virt(r)
        N = length(ov)
        g = N == 1 ? 2.0 : 1.0
        sizes = [size(Cv, 2) * size(Co, 2) for (Co, Cv) in ov]
        offs = cumsum([0; sizes])
        A = zeros(offs[end], offs[end])
        n = size(ov[1][1], 1)
        for τ in 1:N, col in 1:sizes[τ]
            Co, Cv, εo, εv = ov[τ]
            E = zeros(size(Cv, 2), size(Co, 2))
            E[col] = 1
            Y = Cv * E * Co'
            D = ntuple(σ -> σ == τ ? g * (Y + Y') : zeros(n, n), N)
            G = Gf(D)
            for σ in 1:N
                Cos, Cvs, εos, εvs = ov[σ]
                blk = Cvs' * G[σ] * Cos
                σ == τ && (blk[col] += εvs[(col - 1) % size(Cv, 2) + 1] - εos[(col - 1) ÷ size(Cv, 2) + 1])
                A[(offs[σ] + 1):offs[σ + 1], offs[τ] + col] = vec(blk)
            end
        end
        return A, offs
    end

    """A stack of `k` random symmetric `n × n` matrices."""
    function random_symmetric(rng, n, k)
        A = rand(rng, n, n, k) .- 0.5
        for x in 1:k
            A[:, :, x] .= A[:, :, x] .+ A[:, :, x]'
        end
        return A
    end

    """The closed-shell restricted result `r` as an unrestricted one on the same orbitals."""
    function as_unrestricted(r)
        h(x) = (x ./ 2, x ./ 2)
        d(x) = (x, x)
        return SCFResult(
            UnrestrictedReference(), r.energy, r.iterations, h(r.density[1]), d(r.fock[1]), d(r.mo_coefficients[1]),
            d(r.mo_energies[1]), h(r.occupations[1]), r.n_alpha, r.n_beta, r.energy_components, r.history,
        )
    end
end

@testitem "response apply: equals jk" tags = [:checks] setup = [Fixtures, RespRef] begin
    using LinearAlgebra: Symmetric
    using QuantumEngine.SCF: ResponseWorkspace, response_apply!, RestrictedReference, UnrestrictedReference
    using QuantumEngine.Integrals: ri_coulomb!, ri_exchange!
    using Random: Xoshiro
    rng = Xoshiro(7)
    water = Fixtures.water()
    cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
    # The packed path against `jk!`, restricted (total density) and unrestricted, three densities.
    for (ref, mol, N) in ((RestrictedReference(), water, 1), (UnrestrictedReference(), cation, 2))
        r, st, bs = RespRef.shared_state(:water, ref, mol)
        n = bs.nao
        D = ntuple(_ -> RespRef.random_symmetric(rng, n, 3), N)
        V = ntuple(_ -> zeros(n, n, 3), N)
        rws = ResponseWorkspace(r, st.builder; nrhs = 3, memory_limit_bytes = 2^30)
        response_apply!(V, rws, D)
        Gs = [RespRef.g_ref(st.builder, ntuple(σ -> D[σ][:, :, k], N)) for k in 1:3]
        for (k, G) in enumerate(Gs)
            for σ in 1:N
                # Measured margin: at most 15.4 eps of the largest entry over the nine comparisons.
                @test maximum(abs, V[σ][:, :, k] - G[σ]) <= 256 * eps() * maximum(abs, G[σ])
            end
        end
        # One perturbation per block, one density or one pair of spins, takes the loop of `jk!` itself, on a second set of matrices, two of each kind.
        nov = sum(((Co, Cv),) -> size(Co, 2) * size(Cv, 2), RespRef.occ_virt(r))
        rws1 = ResponseWorkspace(r, st.builder; nrhs = 3, memory_limit_bytes = sizeof(Float64) * (5 * 3 * nov + 6 * N * n^2 + 6 * n^2))
        @test rws1.v.nblock == 1
        V1 = ntuple(_ -> zeros(n, n, 3), N)
        response_apply!(V1, rws1, D)
        @test all(isapprox.(V1[σ][:, :, k], Gs[k][σ]; rtol = 8eps()) == trues(n, n) for σ in 1:N, k in 1:3)
        close(rws); close(rws1)
    end
    # The fitted paths on the density of occupied orbitals: `ri_coulomb!` and `ri_exchange!`, with the
    # exact half (`RIJ`: K, `RIK`: J) against `jk!`'s through the packed path.
    rp, stp, bs = RespRef.shared_state(:water, RestrictedReference(), water)
    n = bs.nao
    C = rp.mo_coefficients[1][:, 1:rp.n_alpha]
    P = 2 * C * C'
    for path in (:RIJ, :RIK, :RIJK)
        r, st, _ = RespRef.shared_state(:water, RestrictedReference(), water, path)
        ctx = st.builder.ctx[1]
        Jri, Kri = zeros(n, n), zeros(n, n)
        ri_coulomb!(Jri, ctx, P)
        path === :RIJ || ri_exchange!(Kri, ctx, C)
        rws = ResponseWorkspace(r, st.builder; nrhs = 1, memory_limit_bytes = 2^30)
        V = (zeros(n, n, 1),)
        response_apply!(V, rws, (reshape(P, n, n, 1),))
        # The exact J and K of the density through `jk!`, as a reference for the exact half.
        J0, K0 = zeros(n, n), zeros(n, n)
        QuantumEngine.Integrals.jk!((J0,), (K0,), stp.builder.packed[1], (P,))
        J0, K0 = Matrix(Symmetric(J0, :L)), Matrix(Symmetric(K0, :L))
        Jw = path === :RIK ? J0 : Jri
        Kw = path === :RIJ ? K0 / 2 : Kri
        # Measured margin: at most 18.0 eps of the largest J entry over the three paths.
        @test maximum(abs, V[1][:, :, 1] - (Jw - Kw)) <= 256 * eps() * maximum(abs, Jw)
        close(rws)
    end
end

# The iteration multiplies the operator with vectors down to `tol` times the right-hand side, so a product must be as accurate for a small vector as for a
# large one: `(A + B)(ε X) = ε (A + B) X`. With a fitted exchange a block of one vector forms it as the difference of two matrices of the size of `K[P]`.
# The exact term of `RIJ` and `RIK` comes from the integral-direct loop, whose density screen is an absolute threshold and drops all of a vector of 1e-12.
@testitem "response: products of small vectors" tags = [:checks] setup = [Fixtures, RespRef] begin
    using QuantumEngine.SCF: ResponseWorkspace, orbital_sum_product!, RestrictedReference
    using Random: Xoshiro
    water = Fixtures.water()
    for path in (:PackedJK, :RIJ, :RIK, :RIJK)
        r, st, _ = RespRef.shared_state(:water, RestrictedReference(), water, path)
        rws = ResponseWorkspace(r, st.builder; nrhs = 1, memory_limit_bytes = 2^30)
        X = rand(Xoshiro(3), size(rws.v.Cv[1], 2), size(rws.v.Co[1], 2), 1) .- 0.5
        Y, Z = zero(X), zero(X)
        orbital_sum_product!((Y,), rws, (X,))
        for ε in (path in (:RIJ, :RIK) ? (1.0e-6,) : (1.0e-6, 1.0e-12))
            orbital_sum_product!((Z,), rws, (ε .* X,))
            # Sums of 7 × 7 × 113 products of rounded numbers, to a tenth of the relative residual 1e-11 asked of the solver in the gradient tests.
            @test maximum(abs, Z ./ ε - Y) <= 1.0e-12 * maximum(abs, Y)
        end
        close(rws)
    end
end

# The ²Π ground state of OH has a zero mode: rotating the β hole between the two π orbitals gives
# an equivalent state, so `(A + B)` is singular along it. The right-hand sides are `(A + B) y` for
# random `y`, in the range of the operator; the solution is compared on the range, where a relative
# residual `ρ` bounds the error by `ρ ‖rhs‖ / λ₂`, `λ₂` the smallest nonzero eigenvalue.
@testitem "response: uhf" tags = [:checks] setup = [Fixtures, RespRef] begin
    using QuantumEngine.SCF: ResponseWorkspace, solve_response!, UnrestrictedReference
    using LinearAlgebra: Symmetric, eigen, norm, dot
    using Random: Xoshiro
    rng = Xoshiro(13)
    r, st, bs = RespRef.shared_state(:oh, UnrestrictedReference(), Fixtures.oh_radical())
    A, offs = RespRef.dense_operator(r, st.builder)
    e = eigen(Symmetric(A))
    # One zero eigenvalue and the rest positive: measured gap from 0.54 eps of the largest eigenvalue
    # (the zero mode) to 0.227 (the next), with the threshold between them.
    @test abs(e.values[1]) <= 1.0e3 * eps() * e.values[end] && e.values[2] > 0.1
    v = e.vectors[:, 1]
    ov = RespRef.occ_virt(r)
    shape = ntuple(σ -> (size(ov[σ][2], 2), size(ov[σ][1], 2)), 2)
    y = rand(rng, offs[end], 3) .- 0.5
    b = A * y
    rhs = ntuple(σ -> reshape(b[(offs[σ] + 1):offs[σ + 1], :], shape[σ]..., 3), 2)
    U = map(zero, rhs)
    rws = ResponseWorkspace(r, st.builder; nrhs = 3, memory_limit_bytes = 2^30)
    tol = 1.0e-10
    its, res = solve_response!(U, rws, rhs; tol)
    @test res <= tol
    for x in 1:3
        d = vcat(vec(U[1][:, :, x]), vec(U[2][:, :, x])) - y[:, x]
        d -= dot(v, d) * v
        @test norm(d) <= tol * norm(b[:, x]) / e.values[2]
    end
    close(rws)
end

@testitem "response: polarizability" tags = [:checks] setup = [Fixtures, FDHessian, RespRef] begin
    using QuantumEngine.SCF: ResponseWorkspace, solve_response!, response_rhs!, perturbed_density!,
        RestrictedReference, HartreeFock, PackedJK, WithField, run_scf, dipole_moment
    using QuantumEngine.Integrals: dipole
    using StaticArrays: SVector
    using LinearAlgebra: dot
    fd_reference, rounding_scale = FDHessian.fd_reference, FDHessian.rounding_scale
    mol = Fixtures.water()
    r, st, bs = RespRef.shared_state(:water, RestrictedReference(), mol)
    n = bs.nao
    Dk = dipole(bs)
    # The field adds Σ_k f_k D_k to the Fock matrix: F^x = D_k, S^x = 0.
    Fx = zeros(n, n, 3)
    for k in 1:3
        Fx[:, :, k] .= Dk[k]
    end
    Sx = zeros(n, n, 3)
    Co, Cv = RespRef.occ_virt(r)[1]
    Q = (zeros(size(Cv, 2), size(Co, 2), 3),)
    rws = ResponseWorkspace(r, st.builder; nrhs = 3, memory_limit_bytes = 2^30)
    response_rhs!(Q, rws, (Fx,), Sx)
    U = map(zero, Q)
    solve_response!(U, rws, map(q -> -q, Q); tol = 1.0e-10)
    Px = (zeros(n, n, 3),)
    perturbed_density!(Px, rws, U, Sx)
    close(rws)
    # α_lk = ∂μ_l/∂f_k = −tr(P^(k) D_l).
    α = [-dot(Px[1][:, :, k], Dk[l]) for l in 1:3, k in 1:3]
    μ(f, o) = collect(dipole_moment(run_scf(RestrictedReference(), mol, bs, WithField(HartreeFock(PackedJK()), SVector{3}(f)); options = o), Dk, mol))
    h = 1.0e-3
    D(s, o) = reduce(hcat, [(μ(s * (1:3 .== k), o) - μ(-s * (1:3 .== k), o)) / 2s for k in 1:3])
    δ = maximum(maximum(abs, μ(s * (1:3 .== k), RespRef.LOOSE) - μ(s * (1:3 .== k), RespRef.TIGHT)) for k in 1:3, s in (-h, 0.0, h))
    _, sμ = rounding_scale(mol, n)
    R, bound = fd_reference(D(h, RespRef.LOOSE), D(2h, RespRef.LOOSE), D(4h, RespRef.LOOSE), max(δ, sμ * eps()), h)
    @test all(abs.(α - R) .<= bound)
    @test all(abs.(α .+ 10 .* bound .- R) .> bound)
end

@testitem "response rhs: uhf equals rhf" tags = [:checks] setup = [Fixtures, RespRef] begin
    using LinearAlgebra: cond, norm
    using QuantumEngine.SCF: ResponseWorkspace, solve_response!, response_rhs!, perturbed_density!,
        energy_weighted_derivative!, RestrictedReference
    using Random: Xoshiro
    rng = Xoshiro(17)
    r, st, bs = RespRef.shared_state(:water, RestrictedReference(), Fixtures.water())
    ru = RespRef.as_unrestricted(r)
    n, nx = bs.nao, 4
    Sx = RespRef.random_symmetric(rng, n, nx)
    Fx = RespRef.random_symmetric(rng, n, nx)
    Co, Cv = RespRef.occ_virt(r)[1]
    nv, no = size(Cv, 2), size(Co, 2)
    R = ResponseWorkspace(r, st.builder; nrhs = nx, memory_limit_bytes = 2^30)
    Uw = ResponseWorkspace(ru, st.builder; nrhs = nx, memory_limit_bytes = 2^30)
    Qr = (zeros(nv, no, nx),)
    Qu = (zeros(nv, no, nx), zeros(nv, no, nx))
    response_rhs!(Qr, R, (Fx,), Sx)
    response_rhs!(Qu, Uw, (Fx, Fx), Sx)
    # One computation in two forms (the factor 2 of the total density applied in either path):
    # measured identical, compared at the 8 eps of a repeat.
    @test all(σ -> all(isapprox.(Qu[σ], Qr[1]; rtol = 8eps())), 1:2)
    Ur = (zeros(nv, no, nx),)
    Uu = (zeros(nv, no, nx), zeros(nv, no, nx))
    tol = 1.0e-10
    solve_response!(Ur, R, map(q -> -q, Qr); tol)
    solve_response!(Uu, Uw, map(q -> -q, Qu); tol)
    # Each solve is within κ tol ‖U‖ of the exact solution of the same operator, κ = cond(A + B).
    κ = cond(RespRef.dense_operator(r, st.builder)[1])
    for σ in 1:2, x in 1:nx
        @test norm(Uu[σ][:, :, x] - Ur[1][:, :, x]) <= 2κ * tol * norm(Ur[1][:, :, x]) / (1 - κ * tol)
    end
    Pr, Pu = (zeros(n, n, nx),), (zeros(n, n, nx), zeros(n, n, nx))
    Wr, Wu = (zeros(n, n, nx),), (zeros(n, n, nx), zeros(n, n, nx))
    # One orbital response for both paths, so that P^x and W^x compare at rounding.
    perturbed_density!(Pr, R, Ur, Sx)
    perturbed_density!(Pu, Uw, (Ur[1], Ur[1]), Sx)
    @test all(isapprox.(Pu[1] + Pu[2], Pr[1]; rtol = 8eps()))
    energy_weighted_derivative!(Wr, R, Pr, (Fx,))
    energy_weighted_derivative!(Wu, Uw, Pu, (Fx, Fx))
    @test all(isapprox.(Wu[1] + Wu[2], Wr[1]; rtol = 8eps()))
    close(R); close(Uw)
end

# The first-order energy-weighted density of water RHF/STO-3G against central differences of
# `W = 2 C_o ε C_oᵀ` from displaced SCFs, with `F^x` and `S^x` from the AD probe kernels. `:checks`:
# it takes about 90 s; "response: against the formulas" checks `energy_weighted_derivative!` per
# push, restricted and unrestricted, against its formula in dense matrix algebra.
@testitem "energy-weighted derivative: fd" tags = [:checks] setup = [Fixtures, FDHessian, RespRef] begin
    using QuantumEngine
    using QuantumEngine.SCF: ResponseWorkspace, solve_response!, response_rhs!, perturbed_density!,
        energy_weighted_derivative!, RestrictedReference, HartreeFock, PackedJK, run_scf
    fd_reference, with_positions = FDHessian.fd_reference, FDHessian.with_positions
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "ad_scf_probe_b.jl"))
    mol = Fixtures.water_rhf_sto3g_min()
    r, st, bs = RespRef.shared_state(:water_min, RestrictedReference(), mol)
    n, na = bs.nao, length(mol.atoms)
    N = 3na
    # S^x and h^x from the analytic first-derivative integrals, J^x[P] − ½ K^x[P] by first-order
    # Taylor centers: the route-B probe's reference kernels.
    Sx, hx = ADSCFProbeB.one_electron_first(bs, mol)
    Fx = hx + ADSCFProbeB.fock_derivative_2e(bs, r.density[1], na)
    Co, Cv = RespRef.occ_virt(r)[1]
    rws = ResponseWorkspace(r, st.builder; nrhs = N, memory_limit_bytes = 2^30)
    Q = (zeros(size(Cv, 2), size(Co, 2), N),)
    response_rhs!(Q, rws, (Fx,), Sx)
    U = map(zero, Q)
    solve_response!(U, rws, map(q -> -q, Q); tol = 1.0e-10)
    Px, Wx = (zeros(n, n, N),), (zeros(n, n, N),)
    perturbed_density!(Px, rws, U, Sx)
    energy_weighted_derivative!(Wx, rws, Px, (Fx,))
    close(rws)
    # W = 2 C_o ε_o C_oᵀ of the SCF at `o` on `m`, with the rounding of its sums of n_o terms.
    function W(m, o)
        b = build_basis(m, "sto-3g")
        s = run_scf(RestrictedReference(), m, b, HartreeFock(PackedJK()); options = o)
        Cs, ε = s.mo_coefficients[1][:, 1:s.n_alpha], s.mo_energies[1][1:s.n_alpha]
        return 2 * Cs * (ε .* Cs'), s.n_alpha * eps() * maximum(2 * abs.(Cs) * (abs.(ε) .* abs.(Cs')))
    end
    X0 = [a.position[k] for k in 1:3, a in mol.atoms]
    disp(j, s) = (X = copy(X0); X[j] += s; with_positions(mol, X))
    h = 1.0e-3
    δ = Ref(0.0)
    D = map((1, 2, 4)) do m
        s = m * h
        A = zeros(n, n, N)
        for j in 1:N
            Wp, ρp = W(disp(j, s), RespRef.LOOSE)
            Wm, ρm = W(disp(j, -s), RespRef.LOOSE)
            if m == 1
                δ[] = max(δ[], ρp, ρm, maximum(abs, Wp - W(disp(j, s), RespRef.TIGHT)[1]), maximum(abs, Wm - W(disp(j, -s), RespRef.TIGHT)[1]))
            end
            A[:, :, j] = (Wp - Wm) / 2s
        end
        A
    end
    R, bound = fd_reference(D..., δ[], h)
    @test all(abs.(Wx[1] - R) .<= bound)
    @test all(abs.(Wx[1] .+ 10 .* bound .- R) .> bound)
end

@testitem "response: generic" tags = [:checks] setup = [Fixtures, RespRef] begin
    using QuantumEngine.SCF: ResponseWorkspace, solve_response!, response_rhs!, perturbed_density!,
        energy_weighted_derivative!, response_apply!, UnrestrictedReference
    using OffsetArrays: OffsetArray
    using Random: Xoshiro
    rng = Xoshiro(19)
    cation = Molecule(Fixtures.water().atoms; charge = 1, multiplicity = 2)
    r, st, bs = RespRef.shared_state(:water, UnrestrictedReference(), cation)
    n, nx = bs.nao, 2
    ov = RespRef.occ_virt(r)
    Sx = RespRef.random_symmetric(rng, n, nx)
    Fx = (RespRef.random_symmetric(rng, n, nx), RespRef.random_symmetric(rng, n, nx))
    o(A) = OffsetArray(A, -2, 3, 5)
    vo = ntuple(σ -> zeros(size(ov[σ][2], 2), size(ov[σ][1], 2), nx), 2)
    nn = ntuple(_ -> zeros(n, n, nx), 2)
    rws = ResponseWorkspace(r, st.builder; nrhs = nx, memory_limit_bytes = 2^30)
    chain(Q, U, P, W, V, Fx, Sx) = begin
        response_rhs!(Q, rws, Fx, Sx)
        solve_response!(U, rws, Q; tol = 1.0e-10)
        perturbed_density!(P, rws, U, Sx)
        energy_weighted_derivative!(W, rws, P, Fx)
        response_apply!(V, rws, P)
        (Q, U, P, W, V)
    end
    a = chain(map(copy, vo), map(copy, vo), map(copy, nn), map(copy, nn), map(copy, nn), Fx, Sx)
    b = chain(map(o ∘ copy, vo), map(o ∘ copy, vo), map(o ∘ copy, nn), map(o ∘ copy, nn), map(o ∘ copy, nn), map(o, Fx), o(Sx))
    @test all(k -> all(σ -> all(isapprox.(parent(b[k][σ]), a[k][σ]; rtol = 8eps())), 1:2), 1:5)
    close(rws)
end

@testmodule RespKS begin
    using Test
    using QuantumEngine
    using QuantumEngine.SCF: SCFState, resume_scf, KohnSham, PackedJK, fock!, ResponseWorkspace, response_apply!,
        solve_response!
    using QuantumEngine.DFT: resolve_functional, grid_level_spec, build_grid, XCSecondWorkspace
    using LinearAlgebra: cond, norm
    using ..RespRef: TIGHT, occ_virt, dense_operator

    export ks_check

    """
        ks_check(fd_reference, method, ref, mol, rng) -> (r, st, xc)

    Kohn–Sham `method` on the level-1 grid for `mol` in STO-3G with reference `ref`: the operator of
    `response_apply!` (J, K and the exchange-correlation kernel) on two random response densities
    against central differences of the builder's Fock matrices along them (`fd_reference`), and the
    solver on two random right-hand sides against a dense solve of the operator built column by column.
    Returns the result, the state and the open kernel workspace.
    """
    function ks_check(fd_reference, method, ref, mol, rng)
        bs = build_basis(mol, "sto-3g")
        n = bs.nao
        spec = resolve_functional(Val(method), Float64)
        st = SCFState(ref, mol, bs, KohnSham(spec, PackedJK(); grid = grid_level_spec(1)); options = TIGHT)
        r = resume_scf(st)
        N = length(r.density)
        grid = build_grid(mol, bs, grid_level_spec(1))
        xc = XCSecondWorkspace{Float64}(spec, grid, bs, mol)
        rws = ResponseWorkspace(r, st.builder; nrhs = 2, memory_limit_bytes = 2^30, xc)
        ov = occ_virt(r)
        g = N == 1 ? 2.0 : 1.0
        Gr(D) = (V = ntuple(_ -> zeros(n, n, 1), N); response_apply!(V, rws, map(A -> reshape(A, n, n, 1), D)); map(A -> A[:, :, 1], V))
        # The Fock matrices at `P + s D`; their derivative at 0 is `G[D]`. `δ`, the rounding of one
        # entry, is that of the exchange-correlation potential, a sum over the grid points:
        # `npts eps` times the largest entry. Within the bound of `fd_reference` for every entry; on
        # water and its cation measured max |G − R| / bound 2.3e-5, so the rounding term dominates.
        function F(D, s)
            Fs = ntuple(_ -> zeros(n, n), N)
            fock!(Fs, st.builder, map((P, d) -> P .+ s .* d, r.density, D), r.mo_coefficients, r.occupations)
            return reduce(vcat, Fs)
        end
        δ = length(grid.weights) * eps() * maximum(abs, F(ntuple(_ -> zeros(n, n), N), 0.0))
        for k in 1:2
            D = ntuple(N) do σ
                Co, Cv = ov[σ][1], ov[σ][2]
                Y = Cv * (rand(rng, size(Cv, 2), size(Co, 2)) .- 0.5) * Co'
                g * (Y + Y')
            end
            h = 1.0e-3
            R, bound = fd_reference(map(s -> (F(D, s) - F(D, -s)) / 2s, (h, 2h, 4h))..., δ, h)
            G = reduce(vcat, Gr(D))
            @test all(abs.(G - R) .<= bound)
        end
        A, offs = dense_operator(r, Gr)
        rhs = ntuple(σ -> rand(rng, size(ov[σ][2], 2), size(ov[σ][1], 2), 2) .- 0.5, N)
        U = map(zero, rhs)
        tol = 1.0e-10
        its, res = solve_response!(U, rws, rhs; tol)
        @test res <= tol
        # A relative residual ρ bounds the relative error by cond(A + B) ρ. Measured at most 0.002 of
        # the bound on water and its cation.
        for x in 1:2
            Ud = A \ reduce(vcat, map(b -> vec(b[:, :, x]), rhs))
            Us = reduce(vcat, map(u -> vec(u[:, :, x]), U))
            @test norm(Us - Ud) <= cond(A) * tol * norm(Ud)
        end
        close(rws)
        return r, st, xc
    end
end

# Kohn–Sham LDA on the smallest closed shell with a virtual orbital, H2: the checks of `ks_check` and the errors of a Kohn–Sham workspace.
@testitem "response: rks lda" setup = [Fixtures, FDHessian, RespRef, RespKS] begin
    using QuantumEngine.SCF: ResponseWorkspace, RestrictedReference
    using Random: Xoshiro
    rng = Xoshiro(29)
    r, st, xc = RespKS.ks_check(FDHessian.fd_reference, :lda, RestrictedReference(), Fixtures.h2_rhf_sto3g_min(), rng)
    @test_throws "scf: a Kohn–Sham builder needs the exchange-correlation kernel workspace `xc` (an XCSecondWorkspace)" ResponseWorkspace(r, st.builder; nrhs = 1, memory_limit_bytes = 2^30)
    @test_throws "scf: a Kohn–Sham result needs the response of its exchange-correlation kernel" ResponseWorkspace(r, st.builder.hf; nrhs = 1, memory_limit_bytes = 2^30)
    rh, sth, _ = RespRef.shared_state(:h2, RestrictedReference(), Fixtures.h2_rhf_sto3g_min())
    @test_throws "scf: a Hartree–Fock builder takes no exchange-correlation kernel workspace" ResponseWorkspace(rh, sth.builder; nrhs = 1, memory_limit_bytes = 2^30, xc)
    close(xc)
end

# The checks of `ks_check` for LDA and PBE on restricted water and the unrestricted water cation, and for LDA on the
# H3 doublet, whose α and β densities differ. `:checks`: it takes about 40 s; "response: rks lda" runs the same checks per push on H2.
@testitem "response: rks lda and pbe" tags = [:checks] setup = [Fixtures, FDHessian, RespRef, RespKS] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    using Random: Xoshiro
    rng = Xoshiro(29)
    water = Fixtures.water()
    cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
    for method in (:lda, :pbe), (ref, mol) in ((RestrictedReference(), water), (UnrestrictedReference(), cation))
        _, _, xc = RespKS.ks_check(FDHessian.fd_reference, method, ref, mol, rng)
        close(xc)
    end
    _, _, xc = RespKS.ks_check(FDHessian.fd_reference, :lda, UnrestrictedReference(), Fixtures.h3_reactant(), rng)
    close(xc)
end

# The method type that holds every functional (`KohnShamWord`) with its second derivatives (`XCSecondSum`) applies the
# operator of the functional it selects: the same result as the functional's own type, within the rounding of a repeat.
@testitem "response: kohn-sham word" tags = [:checks] setup = [Fixtures, RespRef] begin
    using QuantumEngine.SCF: SCFState, resume_scf, KohnSham, KohnShamWord, KOHN_SHAM_WORDS, PackedJK, RestrictedReference, ResponseWorkspace,
        XCSecondSum, _on_slot, response_apply!
    using QuantumEngine.DFT: resolve_functional, XCSecondWorkspace, XCSpec
    mol = Fixtures.h2_rhf_sto3g_min()
    bs = build_basis(mol, "sto-3g")
    word = findfirst(==(Val(:lda)), KOHN_SHAM_WORDS)
    D = reshape([0.3, -0.2, -0.2, 0.7], 2, 2, 1)
    function applied(method, second)
        st = SCFState(RestrictedReference(), mol, bs, method; options = RespRef.TIGHT)
        r = resume_scf(st)
        xc = second(st.builder.xc)
        rws = ResponseWorkspace(r, st.builder; nrhs = 1, memory_limit_bytes = 2^30, xc)
        V = (zeros(2, 2, 1),)
        response_apply!(V, rws, (D,))
        close(rws)
        close(xc)
        return V[1], xc
    end
    V, _ = applied(KohnSham(resolve_functional(Val(:lda), Float64), PackedJK()), t -> XCSecondWorkspace(XCSpec(t.ws.name, t.ws.job.f, t.ws.family), t.ws.job.grid, bs, mol))
    Vw, sum = applied(KohnShamWord(word, PackedJK()), t -> XCSecondSum(t, bs, mol))
    @test all(isapprox.(Vw, V; rtol = 8eps())) && maximum(abs, V) > 0.01
    @test_throws "scf: no exchange-correlation slot 0" _on_slot(identity, XCSecondSum{Float64}(0, sum.slots))
end

# The right-hand side, the first-order density, the first-order energy-weighted density and the
# operator against their formulas in dense matrix algebra, with `G` from `jk!`: random symmetric `F^x`,
# `S^x` and a random orbital response, restricted (total densities) and unrestricted; the errors; and
# the solver against a dense solve.
@testitem "response: against the formulas" setup = [Fixtures, RespRef] begin
    using QuantumEngine.SCF: ResponseWorkspace, response_rhs!, perturbed_density!, energy_weighted_derivative!,
        RestrictedReference, UnrestrictedReference, response_apply!, solve_response!,
        RestrictedOpenReference, SCFState, resume_scf, HartreeFock, PackedJK
    using QuantumEngine.Errors: SCFNotConverged
    using LinearAlgebra: cond, norm
    using Random: Xoshiro
    rng = Xoshiro(23)
    water = Fixtures.water()
    cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
    for (ref, mol, N) in ((RestrictedReference(), water, 1), (UnrestrictedReference(), cation, 2))
        r, st, bs = RespRef.shared_state(:water, ref, mol)
        n, nx = bs.nao, 2
        g = N == 1 ? 2.0 : 1.0
        ov = RespRef.occ_virt(r)
        Sx = RespRef.random_symmetric(rng, n, nx)
        Fx = ntuple(_ -> RespRef.random_symmetric(rng, n, nx), N)
        U = ntuple(σ -> rand(rng, size(ov[σ][2], 2), size(ov[σ][1], 2), nx) .- 0.5, N)
        rws = ResponseWorkspace(r, st.builder; nrhs = nx, memory_limit_bytes = 2^30)
        Q = map(zero, U)
        Px, Wx = ntuple(_ -> zeros(n, n, nx), N), ntuple(_ -> zeros(n, n, nx), N)
        response_rhs!(Q, rws, Fx, Sx)
        perturbed_density!(Px, rws, U, Sx)
        energy_weighted_derivative!(Wx, rws, Px, Fx)
        close(rws)
        for x in 1:nx
            S = Sx[:, :, x]
            Dss = ntuple(σ -> (Co = ov[σ][1]; -g * Co * (Co' * S * Co) * Co'), N)
            Gss = RespRef.g_ref(st.builder, Dss)
            Pref = ntuple(N) do σ
                Co, Cv = ov[σ][1], ov[σ][2]
                Y = Cv * U[σ][:, :, x] * Co'
                g * (-Co * (Co' * S * Co) * Co' + Y + Y')
            end
            Gx = RespRef.g_ref(st.builder, Pref)
            for σ in 1:N
                Co, Cv, εo = ov[σ][1], ov[σ][2], ov[σ][3]
                Qref = Cv' * Fx[σ][:, :, x] * Co - (Cv' * S * Co) .* εo' + Cv' * Gss[σ] * Co
                P, F = Co * Co', r.fock[σ]
                Ps, Ft = Pref[σ] / g, Fx[σ][:, :, x] + Gx[σ]
                Wref = g * (Ps * F * P + P * Ft * P + P * F * Ps)
                # Measured margin: at most 1.22 eps (Q), 1.19 eps (P^x) and 2.92 eps (W^x) of the
                # largest entry over the six comparisons of each.
                @test maximum(abs, Q[σ][:, :, x] - Qref) <= 32 * eps() * maximum(abs, Qref)
                @test maximum(abs, Px[σ][:, :, x] - Pref[σ]) <= 32 * eps() * maximum(abs, Pref[σ])
                @test maximum(abs, Wx[σ][:, :, x] - Wref) <= 32 * eps() * maximum(abs, Wref)
            end
        end
        # `response_apply!` against `jk!` on two random symmetric densities. Measured margin: at most
        # 15.4 eps of the largest entry.
        Dr = ntuple(_ -> RespRef.random_symmetric(rng, n, 2), N)
        Va = ntuple(_ -> zeros(n, n, 2), N)
        rws = ResponseWorkspace(r, st.builder; nrhs = nx, memory_limit_bytes = 2^30)
        response_apply!(Va, rws, Dr)
        close(rws)
        for k in 1:2
            Gk = RespRef.g_ref(st.builder, ntuple(σ -> Dr[σ][:, :, k], N))
            @test all(σ -> maximum(abs, Va[σ][:, :, k] - Gk[σ]) <= 256 * eps() * maximum(abs, Gk[σ]), 1:N)
        end
    end
    # The errors of the workspace and of the calls.
    let
        water = Fixtures.water()
        r, st, bs = RespRef.shared_state(:water, RestrictedReference(), water)
        n = bs.nao
        @test_throws "nrhs ≥ 1" ResponseWorkspace(r, st.builder; nrhs = 0, memory_limit_bytes = 2^30)
        @test_throws "nworkers ≥ 1" ResponseWorkspace(r, st.builder; nrhs = 1, memory_limit_bytes = 2^30, nworkers = 0)
        @test_throws "above memory_limit_bytes = 100" ResponseWorkspace(r, st.builder; nrhs = 1, memory_limit_bytes = 100)
        cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
        sro = SCFState(RestrictedOpenReference(), cation, bs, HartreeFock(PackedJK()); options = RespRef.TIGHT)
        rro = resume_scf(sro)
        @test_throws "not a restricted open-shell one" ResponseWorkspace(rro, sro.builder; nrhs = 1, memory_limit_bytes = 2^30)
        close(sro)
        rws = ResponseWorkspace(r, st.builder; nrhs = 2, memory_limit_bytes = 2^30)
        Co, Cv = RespRef.occ_virt(r)[1]
        nv, no = size(Cv, 2), size(Co, 2)
        @test_throws "above nrhs = 2" solve_response!((zeros(nv, no, 3),), rws, (zeros(nv, no, 3),))
        @test_throws "rhs[1] is" solve_response!((zeros(nv, no, 1),), rws, (zeros(no, nv, 1),))
        @test_throws "tol > 0" solve_response!((zeros(nv, no, 1),), rws, (zeros(nv, no, 1),); tol = 0.0)
        @test_throws "Fx[1] is" response_rhs!((zeros(nv, no, 1),), rws, (zeros(n, n, 2),), zeros(n, n, 1))
        @test_throws "V[1] has axes" response_apply!((zeros(n, n, 2),), rws, (zeros(n, n, 1),))
        close(rws)
    end
    # The solver against a dense solve of the restricted operator built column by column, on H2 and
    # water; then not converged at maxiter, and a zero right-hand side converged at once.
    let
        rng = Xoshiro(11)
        for (name, mol) in ((:h2, Fixtures.h2_rhf_sto3g_min()), (:water, Fixtures.water()))
            r, st, bs = RespRef.shared_state(name, RestrictedReference(), mol)
            A, offs = RespRef.dense_operator(r, st.builder)
            Co, Cv = RespRef.occ_virt(r)[1]
            nv, no = size(Cv, 2), size(Co, 2)
            rhs = rand(rng, nv, no, 4) .- 0.5
            U = (zeros(nv, no, 4),)
            rws = ResponseWorkspace(r, st.builder; nrhs = 4, memory_limit_bytes = 2^30)
            tol = 1.0e-10
            its, res = solve_response!(U, rws, (rhs,); tol)
            @test res <= tol
            # A relative residual ρ bounds the relative error by cond(A + B) ρ.
            for x in 1:4
                Ud = A \ vec(rhs[:, :, x])
                @test norm(vec(U[1][:, :, x]) - Ud) <= cond(A) * tol * norm(Ud)
            end
            close(rws)
        end
        r, st, bs = RespRef.shared_state(:water, RestrictedReference(), Fixtures.water())
        Co, Cv = RespRef.occ_virt(r)[1]
        rhs = (ones(size(Cv, 2), size(Co, 2), 2),)
        U = map(zero, rhs)
        rws = ResponseWorkspace(r, st.builder; nrhs = 2, memory_limit_bytes = 2^30)
        @test_throws SCFNotConverged solve_response!(U, rws, rhs; tol = 1.0e-14, maxiter = 1)
        @test_throws "response: not converged after 1 iterations" solve_response!(U, rws, rhs; tol = 1.0e-14, maxiter = 1)
        its, res = solve_response!(U, rws, map(zero, rhs); maxiter = 0)
        @test its == 0 && iszero(res)
        @test all(iszero, U[1])
        close(rws)
    end
end

# In Float32 the rounding `16 nao eps` of the largest right-hand side lies above a tolerance of 2e-6; one between the two is solved, one below the tolerance
# is taken as zero.
@testitem "response: small right-hand sides" setup = [Fixtures] tags = [:checks] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: SCFOptions, SCFState, resume_scf, RestrictedReference, HartreeFock, PackedJK, ResponseWorkspace, solve_response!
    bs = build_basis(Fixtures.h2(), "6-31g", Float32)
    st = SCFState(RestrictedReference(), Fixtures.h2(), bs, HartreeFock(PackedJK()); options = SCFOptions{Float32}())
    r = resume_scf(st)
    rws = ResponseWorkspace(r, st.builder; nrhs = 3, memory_limit_bytes = 2^30)
    tol = 2.0f-6
    small = 5.0f-6
    @test tol < small < 16 * bs.nao * eps(Float32)
    q = Float32[1, -0.5, 0.25]
    b = stack((q, small .* q, 1.0f-7 .* q))
    rhs = (reshape(b, 3, 1, 3),)
    U = map(zero, rhs)
    solve_response!(U, rws, rhs; tol)
    close(rws)
    @test U[1][:, 1, 2] ≈ small .* U[1][:, 1, 1] rtol = 1.0e-4
    @test !iszero(U[1][:, 1, 1]) && iszero(U[1][:, 1, 3])
end
