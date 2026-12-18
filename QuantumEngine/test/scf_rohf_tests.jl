# The restricted open-shell effective Fock operator and the energy-weighted density of `SCF`: the
# off-diagonal blocks against central differences of the energy, the canonicalization, the closed
# shell, the gradient, the energy-weighted density at converged RHF and UHF, Float32, generic
# indexing, errors and the StrictMode proofs.

@testmodule ROHFRef begin
    using QuantumEngine
    using QuantumEngine.System: nalpha, nbeta
    using QuantumEngine.Integrals: overlap, core_hamiltonian
    using LinearAlgebra: exp
    using QuantumEngine.SCF: EigenWorkspace, lowdin_orthogonalizer!, roothaan!, fock_builder, fock!,
        HartreeFock, DirectJK, UnrestrictedReference, rohf_fock!

    export open_shell_case, energy_and_fock, rotated, effective_fock, abs_product

    """
        open_shell_case(mol, basis) -> NamedTuple

    A state of `mol` in `basis` away from convergence: the core-guess orbitals (the Roothaan solve of
    the core Hamiltonian) rotated by `exp(K)`, `K` a fixed antisymmetric matrix with entries
    `±0.05 sin(3i + 7j)`, so that no coupling between orbitals vanishes by the symmetry of the
    molecule; `S`, `H`, `SC = S C`, an unrestricted `DirectJK` builder, the
    orbital count `n`, the electron counts and the closed and open counts `nc = n_β`,
    `no = n_α − n_β`.
    """
    function open_shell_case(mol, basis::AbstractString)
        bs = build_basis(mol, basis)
        S, H = overlap(bs), core_hamiltonian(bs, mol)
        n = bs.nao
        ws = EigenWorkspace{Float64}(n)
        X, Sh, C0, ε = zeros(n, n), zeros(n, n), zeros(n, n), zeros(n)
        lowdin_orthogonalizer!(X, Sh, S, ws)
        roothaan!(C0, ε, H, X, ws)
        K = [i < j ? 0.05 * sin(3i + 7j) : (i > j ? -0.05 * sin(3j + 7i) : 0.0) for i in 1:n, j in 1:n]
        C = C0 * exp(K)
        b = fock_builder(HartreeFock(DirectJK()), UnrestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        na, nb = nalpha(mol), nbeta(mol)
        return (; bs, S, H, C, SC = S * C, n, na, nb, nc = nb, no = na - nb, b)
    end

    """
        energy_and_fock(c, C) -> (E, Fα, Fβ, occα, occβ)

    The electronic energy (without the nuclear repulsion) of the restricted open-shell densities
    `P_α = C_{c∪o} C_{c∪o}ᵀ`, `P_β = C_c C_cᵀ` of `C`, by the unrestricted expression
    `tr(H (P_α + P_β))` plus the two-electron terms of `fock!`, its two Fock matrices and the
    occupations.
    """
    function energy_and_fock(c, C)
        n = c.n
        oa, ob = [k <= c.na ? 1.0 : 0.0 for k in 1:n], [k <= c.nb ? 1.0 : 0.0 for k in 1:n]
        Pa, Pb = C[:, 1:c.na] * C[:, 1:c.na]', C[:, 1:c.nb] * C[:, 1:c.nb]'
        Fa, Fb = zeros(n, n), zeros(n, n)
        ec = fock!((Fa, Fb), c.b, (Pa, Pb), (C, C), (oa, ob))
        return sum(c.H .* (Pa .+ Pb)) + ec.coulomb + ec.exchange, Fa, Fb, oa, ob
    end

    """
    `C` with columns `k`, `l` rotated by `t`: `C_k cos t − C_l sin t`, `C_k sin t + C_l cos t`, to first
    order `C_k − t C_l` and `C_l + t C_k`, the convention of the rates in the `rohf_fock!` docstring.
    """
    function rotated(C, k, l, t)
        D = copy(C)
        D[:, k] = cos(t) .* C[:, k] .- sin(t) .* C[:, l]
        D[:, l] = sin(t) .* C[:, k] .+ cos(t) .* C[:, l]
        return D
    end

    """`(FR, R)` of `rohf_fock!` for the case `c` at its orbitals with canonicalization `can`."""
    function effective_fock(c, Fa, Fb, can)
        n = c.n
        FR, R = zeros(n, n), zeros(n, n)
        rohf_fock!(FR, R, Fa, Fb, c.C, c.SC, c.nc, c.no, can, EigenWorkspace{Float64}(n))
        return FR, R
    end

    """The entrywise bound matrix `|A₁| |A₂| ⋯` of a product."""
    abs_product(As...) = reduce(*, map(A -> abs.(A), As))
end

# Class (b), the central-difference bound of `derivatives_tests.jl`: per rotation,
# |D − D_h| ≤ (4/3)|D_h − D_{h/2}| + 4 eps max|E| / h, the first term the Richardson estimate of the
# h²/6 E''' truncation and the second the rounding of the difference quotient, h = 3e-5 (at h = 1e-4
# the truncation of the closed–virtual rotations, 1.6e-8, reaches 0.96 of the bound; at 3e-5 the
# largest share measured is 0.63, O2 closed–virtual). D is the
# analytic derivative along `rotated` (C_k − t C_l and C_l + t C_k to first order, k in the earlier
# space) from the block table: −2 R[k, l] for closed–open and open–virtual pairs and
# −4 R[k, l] for closed–virtual pairs (`rohf_fock!` docstring). In each block the pair (k, l)
# with the largest |F̃_α[k, l] − F̃_β[k, l]| is taken, so an assignment of the other spin's
# matrix, or of the average, to the block fails the check.
@testitem "rohf: blocks are the energy gradient" setup = [Fixtures, ROHFRef] begin
    h = 3.0e-5
    for (name, mol) in (("o2", Fixtures.o2_triplet()), ("oh", Fixtures.oh_radical()))
        c = open_shell_case(mol, "sto-3g")
        _, Fa, Fb = energy_and_fock(c, c.C)
        _, R = effective_fock(c, Fa, Fb, (0.5, 0.5, 0.5))
        Δ = abs.(c.C' * Fa * c.C .- c.C' * Fb * c.C)
        cl, op, vi = 1:c.nc, (c.nc + 1):(c.nc + c.no), (c.nc + c.no + 1):c.n
        for (block, rows, cols, factor) in (("c–o", cl, op, 2), ("o–v", op, vi, 2), ("c–v", cl, vi, 4))
            idx = argmax(Δ[rows, cols])
            k, l = rows[idx[1]], cols[idx[2]]
            E(t) = energy_and_fock(c, rotated(c.C, k, l, t))[1]
            Ep, Em, Ep2, Em2 = E(h), E(-h), E(h / 2), E(-h / 2)
            Dh, Dh2 = (Ep - Em) / (2h), (Ep2 - Em2) / h
            D = -factor * R[k, l]
            bound = (4 / 3) * abs(Dh - Dh2) + 4 * eps(Float64) * maximum(abs, (Ep, Em, Ep2, Em2)) / h
            println("rohf: $(name) $(block) ($(k), $(l)): D = $(D), |D − D_h| = $(abs(D - Dh)), bound $(bound), |F̃α − F̃β| = $(Δ[k, l])")
            @test abs(D - Dh) <= bound
            # The pair tells the assignments apart: a swapped block moves D by at least 2 |F̃α − F̃β|
            # (measured 3.7e-3 at the least), far above the bound.
            @test Δ[k, l] >= 1.0e-3
        end
    end
end

# The diagonal blocks are A F̃_α + (1 − A) F̃_β and the off-diagonal blocks do not depend on `can`
# (`==`): F̃_α and F̃_β are read off the kernel itself as the diagonal blocks at A = 1 and A = 0,
# where the formula is exact (1·a + 0·b = a), so the comparison is exact by construction.
@testitem "rohf: canonicalization" setup = [Fixtures, ROHFRef] begin
    c = open_shell_case(Fixtures.o2_triplet(), "sto-3g")
    _, Fa, Fb = energy_and_fock(c, c.C)
    _, R1 = effective_fock(c, Fa, Fb, (1.0, 1.0, 1.0))
    _, R0 = effective_fock(c, Fa, Fb, (0.0, 0.0, 0.0))
    space(k) = k <= c.nc ? 1 : (k <= c.nc + c.no ? 2 : 3)
    for can in ((0.5, 0.5, 0.5), (-0.5, 0.5, 1.5), (0.25, 0.0, 1.0))
        _, R = effective_fock(c, Fa, Fb, can)
        for l in 1:c.n, k in 1:c.n
            if space(k) == space(l)
                A = can[space(k)]
                @test R[k, l] == A * R1[k, l] + (1 - A) * R0[k, l]
            else
                @test R[k, l] == R1[k, l] == R0[k, l]
            end
        end
    end
end

# Each off-diagonal block equals the transpose of its mirror block (o–c of c–o, v–o of o–v, v–c of
# c–v) within the rounding of F̃_σ = Cᵀ F_σ C, which is exactly symmetric in exact arithmetic (F_σ
# is exactly symmetric): class (b), |R[k, l] − R[l, k]| ≤ 4 n eps M[k, l], M = |C|ᵀ (|F_α| + |F_β|) |C|
# (each F̃ entry within 2 n eps of the product of the magnitudes, two entries per comparison, block
# weights at most 1). A block that picks the other spin's matrix on one side differs from its mirror
# by |F̃_α − F̃_β|, at least 1e-3 at a pair of each block ("rohf: blocks are the energy gradient").
@testitem "rohf: off-diagonal blocks are symmetric" setup = [Fixtures, ROHFRef] begin
    for mol in (Fixtures.o2_triplet(), Fixtures.oh_radical())
        c = open_shell_case(mol, "sto-3g")
        _, Fa, Fb = energy_and_fock(c, c.C)
        _, R = effective_fock(c, Fa, Fb, (0.5, 0.5, 0.5))
        M = abs_product(c.C', abs.(Fa) .+ abs.(Fb), c.C)
        space(k) = k <= c.nc ? 1 : (k <= c.nc + c.no ? 2 : 3)
        share = 0.0
        for l in 1:c.n, k in 1:c.n
            space(k) == space(l) && continue
            bound = 4 * c.n * eps(Float64) * M[k, l]
            @test abs(R[k, l] - R[l, k]) <= bound
            share = max(share, abs(R[k, l] - R[l, k]) / bound)
        end
        println("rohf: off-diagonal symmetry, largest share of the bound $(share)")
    end
end

# With no open shell and F_α = F_β = F (a closed shell), every block is F̃ = Cᵀ F C: `==` to the
# A = 1 result, and within the class (b) bound 2 n eps (|C|ᵀ |F| |C|) of Cᵀ F C computed apart
# (two products of inner dimension n, each within n eps of the product of the magnitudes).
@testitem "rohf: closed shell" setup = [Fixtures, ROHFRef] begin
    c = open_shell_case(Fixtures.water(), "sto-3g")
    @test iszero(c.no)
    _, Fa, Fb = energy_and_fock(c, c.C)
    @test Fa == Fb
    _, R = effective_fock(c, Fa, Fb, (0.5, 0.5, 0.5))
    _, R1 = effective_fock(c, Fa, Fb, (1.0, 1.0, 1.0))
    @test R == R1
    Ft = c.C' * Fa * c.C
    bound = 2 * c.n * eps(Float64) .* abs_product(c.C', Fa, c.C)
    @test all(abs.(R .- Ft) .<= bound)
    println("rohf: closed shell, max |R − CᵀFC| = $(maximum(abs, R .- Ft)), smallest bound $(minimum(bound))")
end

@testitem "rohf: gradient" setup = [Fixtures, ROHFRef] begin
    using QuantumEngine.SCF: rohf_gradient!
    c = open_shell_case(Fixtures.o2_triplet(), "sto-3g")
    _, Fa, Fb = energy_and_fock(c, c.C)
    _, R = effective_fock(c, Fa, Fb, (0.5, 0.5, 0.5))
    E = fill(NaN, c.n, c.n)
    @test rohf_gradient!(E, R, c.nc, c.no) === E
    @test E == -E'
    space(k) = k <= c.nc ? 1 : (k <= c.nc + c.no ? 2 : 3)
    for l in 1:c.n, k in 1:c.n
        @test E[k, l] == (space(k) < space(l) ? R[k, l] : space(k) > space(l) ? -R[l, k] : 0.0)
    end
    @test any(!iszero, E)
end

# Class (b): at a converged result the orbitals are the eigenvectors of F_σ (the final Roothaan
# solve of `_result`), so Cᵀ F C = diag(ε) up to the eigensolver's backward error, at most about
# n eps max|ε| per entry, and the rounding of the products, within n eps (|C|ᵀ |F| |C|) each. The
# bound on W − Σ_σ Σ_i occ_i ε_i C_i C_iᵀ is 8 n eps |C| (|occ| ⊙ (|C|ᵀ |F| |C| + max|ε| J)) |C|ᵀ
# summed over σ (J all ones; c = 8 covers the two products of F̃, the two of W and the backward
# error with margin; N = n).
@testitem "energy weighted density: rhf uhf" setup = [Fixtures] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK,
        SCFOptions, EigenWorkspace, energy_weighted_density!
    o = SCFOptions(energy_tol = 1.0e-8)
    for (name, ref, mol) in (("water rhf", RestrictedReference(), Fixtures.water()), ("o2 uhf", UnrestrictedReference(), Fixtures.o2_triplet()))
        bs = build_basis(mol, "6-31g")
        r = run_scf(ref, mol, bs, HartreeFock(DirectJK()); options = o)
        n = bs.nao
        W = zeros(n, n)
        @test energy_weighted_density!(W, r.mo_coefficients, r.fock, r.occupations, EigenWorkspace{Float64}(n)) === W
        @test W == W'
        Wref, bound = zeros(n, n), zeros(n, n)
        for σ in eachindex(r.fock)
            C, F, ε, occ = r.mo_coefficients[σ], r.fock[σ], r.mo_energies[σ], r.occupations[σ]
            Wref .+= C * (occ .* ε .* C')
            G = abs.(C') * abs.(F) * abs.(C) .+ maximum(abs, ε)
            bound .+= 8 * n * eps(Float64) .* (abs.(C) * (abs.(occ) .* G) * abs.(C'))
        end
        ratio = maximum(abs.(W .- Wref) ./ bound)
        println("energy weighted density: $(name), max |W − W_ref| = $(maximum(abs, W .- Wref)), largest share of the bound $(ratio)")
        @test ratio <= 1
    end
end

# Float32 against Float64, class (b): inputs rounded to Float32 (half an eps each of C, F_α, F_β
# and SC) and each matrix product of inner dimension n within n eps32 of the product of the
# magnitudes. R: (2n + 3) eps32 M, M = |C|ᵀ (|F_α| + |F_β|) |C| (two products, three inputs; the
# block weights have |A| + |B| = 1). FR = SC R SCᵀ: (4n + 6) eps32 |SC| M |SC|ᵀ. W (N = 2): two
# more products per channel, (4n + 6) eps32 Σ_σ |C| (|occ_σ| ⊙ |C|ᵀ |F_σ| |C|) |C|ᵀ. The Float64
# rounding is below eps32 times these by a factor of 2^29.
@testitem "rohf: float32" setup = [Fixtures, ROHFRef] begin
    using QuantumEngine.SCF: EigenWorkspace, rohf_fock!, energy_weighted_density!
    c = open_shell_case(Fixtures.o2_triplet(), "sto-3g")
    _, Fa, Fb, oa, ob = energy_and_fock(c, c.C)
    can = (0.5, 0.5, 0.5)
    FR, R = effective_fock(c, Fa, Fb, can)
    n, u = c.n, eps(Float32)
    f(A) = Float32.(A)
    FR32, R32 = zeros(Float32, n, n), zeros(Float32, n, n)
    rohf_fock!(FR32, R32, f(Fa), f(Fb), f(c.C), f(c.SC), c.nc, c.no, Float32.(can), EigenWorkspace{Float32}(n))
    M = abs_product(c.C', abs.(Fa) .+ abs.(Fb), c.C)
    @test all(abs.(R32 .- R) .<= (2n + 3) * u .* M)
    @test all(abs.(FR32 .- FR) .<= (4n + 6) * u .* abs_product(c.SC, M, c.SC'))
    W, W32 = zeros(n, n), zeros(Float32, n, n)
    energy_weighted_density!(W, (c.C, c.C), (Fa, Fb), (oa, ob), EigenWorkspace{Float64}(n))
    energy_weighted_density!(W32, (f(c.C), f(c.C)), (f(Fa), f(Fb)), (f(oa), f(ob)), EigenWorkspace{Float32}(n))
    MW = sum(abs.(c.C) * (o .* abs_product(c.C', F, c.C)) * abs.(c.C') for (F, o) in ((Fa, oa), (Fb, ob)))
    @test all(abs.(W32 .- W) .<= (4n + 6) * u .* MW)
    println("rohf: float32, largest shares of the bounds R $(maximum(abs.(R32 .- R) ./ ((2n + 3) * u .* M))), W $(maximum(abs.(W32 .- W) ./ ((4n + 6) * u .* MW)))")
end

# View and OffsetArray inputs and outputs give results == those of Array arguments.
@testitem "rohf: generic indexing" setup = [Fixtures, ROHFRef] begin
    using QuantumEngine.SCF: EigenWorkspace, rohf_fock!, rohf_gradient!, energy_weighted_density!
    using OffsetArrays: OffsetArray
    c = open_shell_case(Fixtures.oh_radical(), "sto-3g")
    _, Fa, Fb, oa, ob = energy_and_fock(c, c.C)
    n, can = c.n, (-0.5, 0.5, 1.5)
    ws = EigenWorkspace{Float64}(n)
    FR, R, E, W = zeros(n, n), zeros(n, n), zeros(n, n), zeros(n, n)
    rohf_fock!(FR, R, Fa, Fb, c.C, c.SC, c.nc, c.no, can, ws)
    rohf_gradient!(E, R, c.nc, c.no)
    energy_weighted_density!(W, (c.C, c.C), (Fa, Fb), (oa, ob), ws)
    off(A) = OffsetArray(copy(A), ntuple(_ -> -3, ndims(A))...)
    vw(A) = view(copy(hcat(zeros(size(A, 1)), A)), :, 2:(size(A, 2) + 1))
    vv(x) = view(vcat(0.0, x), 2:(length(x) + 1))
    for (g, gv) in ((off, off), (vw, vv))
        FRg, Rg, Eg, Wg = g(zeros(n, n)), g(zeros(n, n)), g(zeros(n, n)), g(zeros(n, n))
        @test rohf_fock!(FRg, Rg, g(Fa), g(Fb), g(c.C), g(c.SC), c.nc, c.no, can, ws) === FRg
        @test collect(FRg) == FR && collect(Rg) == R
        @test rohf_gradient!(Eg, Rg, c.nc, c.no) === Eg
        @test collect(Eg) == E
        @test energy_weighted_density!(Wg, (g(c.C), g(c.C)), (g(Fa), g(Fb)), (gv(oa), gv(ob)), ws) === Wg
        @test collect(Wg) == W
    end
end

@testitem "rohf: errors" setup = [Fixtures, ROHFRef] begin
    using QuantumEngine: NumericalError
    using QuantumEngine.SCF: EigenWorkspace, rohf_fock!, rohf_gradient!, energy_weighted_density!,
        SCFState, RestrictedOpenReference, HartreeFock, DirectJK
    n = 4
    ws = EigenWorkspace{Float64}(n)
    Z() = zeros(n, n)
    I4 = [i == j ? 1.0 : 0.0 for i in 1:n, j in 1:n]
    can = (0.5, 0.5, 0.5)
    @test_throws "scf: rohf_fock! needs Fα of size (4, 4), got (3, 3)" rohf_fock!(Z(), Z(), zeros(3, 3), Z(), I4, I4, 1, 1, can, ws)
    @test_throws "scf: rohf_fock! needs nc ≥ 0, no ≥ 0 and nc + no ≤ 4, got nc = 3, no = 2" rohf_fock!(Z(), Z(), Z(), Z(), I4, I4, 3, 2, can, ws)
    @test_throws "scf: rohf_fock! needs nc ≥ 0, no ≥ 0 and nc + no ≤ 4, got nc = -1, no = 2" rohf_fock!(Z(), Z(), Z(), Z(), I4, I4, -1, 2, can, ws)
    @test_throws "scf: rohf_fock! needs R and FR that share no memory with ws.A, ws.B, ws.V" rohf_fock!(Z(), ws.B, Z(), Z(), I4, I4, 1, 1, can, ws)
    @test_throws "scf: rohf_fock! needs R and FR that share no memory with ws.A, ws.B, ws.V" rohf_fock!(ws.V, Z(), Z(), Z(), I4, I4, 1, 1, can, ws)
    Fb = Z()
    @test_throws "scf: rohf_fock! needs an R that shares no memory with Fβ, C, SC or FR" rohf_fock!(Z(), Fb, Z(), Fb, I4, I4, 1, 1, can, ws)
    R = fill(7.0, n, n)
    nan = Z()
    nan[2, 3] = NaN
    @test_throws "rohf_fock! needs a finite Fα, Fβ, C and SC" rohf_fock!(Z(), R, Z(), Z(), I4, nan, 1, 1, can, ws)
    @test_throws NumericalError rohf_fock!(Z(), R, Z(), Z(), I4, nan, 1, 1, can, ws)
    @test all(==(7.0), R)
    @test_throws "scf: rohf_gradient! needs E of size (4, 4), got (3, 3)" rohf_gradient!(zeros(3, 3), Z(), 1, 1)
    @test_throws "scf: rohf_gradient! needs nc ≥ 0, no ≥ 0 and nc + no ≤ 4, got nc = 1, no = 4" rohf_gradient!(Z(), Z(), 1, 4)
    R2 = Z()
    @test_throws "scf: rohf_gradient! needs E and R that share no memory" rohf_gradient!(R2, R2, 1, 1)
    o = zeros(n)
    @test_throws "scf: energy_weighted_density! takes one or two channels, got 3" energy_weighted_density!(Z(), (I4, I4, I4), (Z(), Z(), Z()), (o, o, o), ws)
    @test_throws "scf: energy_weighted_density! needs occ[2] of length 4, got 3" energy_weighted_density!(Z(), (I4, I4), (Z(), Z()), (o, zeros(3)), ws)
    @test_throws "scf: energy_weighted_density! needs F[1] of size (4, 4), got (3, 3)" energy_weighted_density!(Z(), (I4,), (zeros(3, 3),), (o,), ws)
    @test_throws "scf: energy_weighted_density! needs C[2] of size (4, 4), got (4, 3)" energy_weighted_density!(Z(), (I4, zeros(4, 3)), (Z(), Z()), (o, o), ws)
    @test_throws "scf: energy_weighted_density! needs a W that shares no memory with ws.A, ws.B, ws.V" energy_weighted_density!(ws.A, (I4,), (Z(),), (o,), ws)
    F = Z()
    @test_throws "scf: energy_weighted_density! needs a W that shares no memory with C, F or occ" energy_weighted_density!(F, (I4,), (F,), (o,), ws)
    W = fill(7.0, n, n)
    @test_throws "energy_weighted_density! needs a finite C, F and occ" energy_weighted_density!(W, (I4,), (Z(),), ([1.0, NaN, 0.0, 0.0],), ws)
    @test all(==(7.0), W)
    # Empty matrices.
    ws0 = EigenWorkspace{Float64}(0)
    E0 = zeros(0, 0)
    @test rohf_fock!(E0, zeros(0, 0), E0, E0, E0, E0, 0, 0, can, ws0) === E0
    @test energy_weighted_density!(E0, (zeros(0, 0),), (zeros(0, 0),), (zeros(0),), ws0) === E0
    # `SCFState` has no restricted open-shell iteration.
    mol = Fixtures.oh_radical()
    @test_throws MethodError SCFState(RestrictedOpenReference(), mol, build_basis(mol, "sto-3g"), HartreeFock(DirectJK()))
end

@testitem "rohf_fock!: allocation-free" tags = [:checks] setup = [Fixtures, ROHFRef] begin
    using QuantumEngine.SCF: EigenWorkspace, rohf_fock!, rohf_gradient!, RestrictedOpenReference, nspin
    using StrictModeTest: test_signatures, @test_noalloc
    c = open_shell_case(Fixtures.o2_triplet(), "sto-3g")
    _, Fa, Fb = energy_and_fock(c, c.C)
    n = c.n
    v(A) = view(A, axes(A, 1), axes(A, 2))
    for T in (Float64, Float32)
        ws = EigenWorkspace{T}(n)
        FR, R, E = zeros(T, n, n), zeros(T, n, n), zeros(T, n, n)
        fa, fb, C, SC, can = T.(Fa), T.(Fb), T.(c.C), T.(c.SC), (T(0.5), T(0.5), T(0.5))
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc rohf_fock!(FR, R, fa, fb, C, SC, c.nc, c.no, can, ws)) === FR
        @test (@test_noalloc rohf_gradient!(E, R, c.nc, c.no)) === E
        vFR, vR, vE = v(FR), v(R), v(E)
        @test (@test_noalloc rohf_fock!(vFR, vR, v(fa), v(fb), v(C), v(SC), c.nc, c.no, can, ws)) === vFR
        @test (@test_noalloc rohf_gradient!(vE, vR, c.nc, c.no)) === vE
        M, SM = Matrix{T}, typeof(vR)
        sigs = Any[
            (rohf_fock!, (M, M, M, M, M, M, Int, Int, NTuple{3, T}, EigenWorkspace{T})),
            (rohf_fock!, (SM, SM, SM, SM, SM, SM, Int, Int, NTuple{3, T}, EigenWorkspace{T})),
            (rohf_gradient!, (M, M, Int, Int)),
            (rohf_gradient!, (SM, SM, Int, Int)),
        ]
        @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc)))
    end
    @test all(f -> f.status === :pass, test_signatures(Any[(nspin, (RestrictedOpenReference,))]; guarantees = (:typestable, :noboxing)))
end

@testitem "energy_weighted_density!: allocation-free" tags = [:checks] setup = [Fixtures, ROHFRef] begin
    using QuantumEngine.SCF: EigenWorkspace, energy_weighted_density!
    using StrictModeTest: test_signatures, @test_noalloc
    c = open_shell_case(Fixtures.o2_triplet(), "sto-3g")
    _, Fa, Fb, oa, ob = energy_and_fock(c, c.C)
    n = c.n
    v(A) = view(A, axes(A)...)
    for T in (Float64, Float32)
        ws = EigenWorkspace{T}(n)
        W, C, fa, fb, a, b = zeros(T, n, n), T.(c.C), T.(Fa), T.(Fb), T.(oa), T.(ob)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc energy_weighted_density!(W, (C,), (fa,), (a,), ws)) === W
        @test (@test_noalloc energy_weighted_density!(W, (C, C), (fa, fb), (a, b), ws)) === W
        vW, vC, vf, vg, va, vb = v(W), v(C), v(fa), v(fb), v(a), v(b)
        @test (@test_noalloc energy_weighted_density!(vW, (vC, vC), (vf, vg), (va, vb), ws)) === vW
        M, V, SM, SV = Matrix{T}, Vector{T}, typeof(vW), typeof(va)
        sigs = Any[
            (energy_weighted_density!, (M, Tuple{M}, Tuple{M}, Tuple{V}, EigenWorkspace{T})),
            (energy_weighted_density!, (M, NTuple{2, M}, NTuple{2, M}, NTuple{2, V}, EigenWorkspace{T})),
            (energy_weighted_density!, (SM, NTuple{2, SM}, NTuple{2, SM}, NTuple{2, SV}, EigenWorkspace{T})),
        ]
        @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc)))
    end
end
