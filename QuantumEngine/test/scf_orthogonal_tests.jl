# The orthogonalizer, the Roothaan solve, the occupations, the density and the starting guesses of
# `SCF`: accuracy on water, the overlap checks, the oracle's GWH formula, generic indexing, errors
# and allocation.

@testmodule OrthoSetup begin
    using QuantumEngine
    using QuantumEngine.Integrals: overlap, core_hamiltonian
    using QuantumEngine.Basis: Shell, BasisSet
    using LinearAlgebra: Symmetric, eigvals

    export water_matrices, condition, duplicated_first_shell

    """The basis, overlap and core Hamiltonian of water in `basis` and element type `T`."""
    function water_matrices(mol, basis::AbstractString, ::Type{T} = Float64) where {T}
        bs = build_basis(mol, basis, T)
        return (; bs, S = overlap(bs), H = core_hamiltonian(bs, mol))
    end

    """The 2-norm condition number of the symmetric positive definite `S`, in Float64."""
    function condition(S::AbstractMatrix)
        λ = eigvals(Symmetric(Float64.(S)))
        return λ[end] / λ[1]
    end

    """
    `bs` with a copy of its first shell inserted after it, the copy's first exponent multiplied by
    `factor` (1 gives an exact duplicate).
    """
    function duplicated_first_shell(bs::BasisSet{T}, factor) where {T}
        s1 = bs.shells[1]
        e = copy(s1.exponents)
        e[1] *= factor
        shift = QuantumEngine.Basis.ncart(s1.l)
        copy1 = Shell{T}(s1.center, s1.atom, s1.l, e, copy(s1.coefficients), s1.ao_offset + shift)
        rest = [Shell{T}(s.center, s.atom, s.l, s.exponents, s.coefficients, s.ao_offset + shift) for s in bs.shells[2:end]]
        return BasisSet{T}([s1, copy1, rest...], bs.nao + shift, bs.name)
    end
end

# Class (b): X = W Wᵀ from the eigenpairs of S. The eigensolver's backward error is a few n eps ‖S‖
# (the eigen items measure below 1 n eps ‖S‖ on the residual), and S^{-1/2} amplifies a relative
# perturbation of S by at most κ(S), so ‖X S X − I‖ and ‖S^{1/2} S^{1/2} − S‖ / ‖S‖ stay within
# 8 n eps κ(S); ‖S‖₂ ≈ 2.7 here, inside the same factor for the second.
@testitem "orthogonal: X S X = I" setup = [Fixtures, OrthoSetup] begin
    using QuantumEngine.SCF: EigenWorkspace, lowdin_orthogonalizer!
    using LinearAlgebra: I
    w = water_matrices(Fixtures.water(), "6-31g")
    S = w.S
    n = size(S, 1)
    κ = condition(S)
    bound = 8 * n * eps() * κ
    println("orthogonal: water/6-31G n = $n, κ(S) = $κ, bound = $bound")
    ws = EigenWorkspace{Float64}(n)
    X, Shalf = zeros(n, n), zeros(n, n)
    @test lowdin_orthogonalizer!(X, Shalf, S, ws) === X
    @test ws.nfloored == 0
    @test maximum(abs, X * S * X - I) <= bound
    @test maximum(abs, Shalf * Shalf - S) <= bound
    @test X == X' && Shalf == Shalf'
    println("orthogonal: ‖XSX − I‖ = $(maximum(abs, X * S * X - I)), ‖S½S½ − S‖ = $(maximum(abs, Shalf * Shalf - S))")
end

# A nearly linearly dependent basis is an error naming the count and λ_min, never a
# silent floor. A duplicated shell gives an eigenvalue at rounding level; a copy with one exponent
# scaled by 1 + 1e-6 gives one far below t = 1e-10 too (printed). `lenient` floors it to t.
@testitem "orthogonal: redundant basis" setup = [Fixtures, OrthoSetup] begin
    using QuantumEngine.SCF: EigenWorkspace, lowdin_orthogonalizer!, overlap_tol
    using QuantumEngine.Integrals: overlap
    using QuantumEngine: NumericalError
    using LinearAlgebra: Symmetric, eigvals
    bs = build_basis(Fixtures.water(), "6-31g")
    for factor in (1.0, 1 + 1.0e-6)
        S = overlap(duplicated_first_shell(bs, factor))
        n = size(S, 1)
        λ = eigvals(Symmetric(S))
        t = overlap_tol(Float64, n, λ[end])
        println("orthogonal: first O shell copied, exponent × $factor: λ_1 = $(λ[1]), λ_2 = $(λ[2]), t = $t")
        @test -t <= λ[1] < t && λ[2] >= t
        ws = EigenWorkspace{Float64}(n)
        X, Shalf = zeros(n, n), zeros(n, n)
        @test_throws NumericalError lowdin_orthogonalizer!(X, Shalf, S, ws)
        @test_throws "has 1 eigenvalues below" lowdin_orthogonalizer!(X, Shalf, S, ws)
        @test_throws "λ_min =" lowdin_orthogonalizer!(X, Shalf, S, ws)
        @test_throws "the basis is nearly linearly dependent" lowdin_orthogonalizer!(X, Shalf, S, ws)
        @test lowdin_orthogonalizer!(X, Shalf, S, ws; lenient = true) === X
        @test ws.nfloored == 1
        @test all(isfinite, X) && all(isfinite, Shalf)
        # A later call without floored eigenvalues resets the count.
        lowdin_orthogonalizer!(zeros(2, 2), zeros(2, 2), [2.0 0.0; 0.0 1.0], EigenWorkspace{Float64}(2))
        ws2 = EigenWorkspace{Float64}(n)
        ws2.nfloored = 5
        lowdin_orthogonalizer!(X, Shalf, S, ws2; lenient = true)
        @test ws2.nfloored == 1
    end
end

@testitem "orthogonal: not positive definite" begin
    using QuantumEngine.SCF: EigenWorkspace, lowdin_orthogonalizer!
    using QuantumEngine: NumericalError
    using LinearAlgebra: Diagonal
    S = Matrix(Diagonal([1.0, -1.5e-10]))
    ws = EigenWorkspace{Float64}(2)
    X, Shalf = zeros(2, 2), zeros(2, 2)
    @test_throws NumericalError lowdin_orthogonalizer!(X, Shalf, S, ws)
    @test_throws "numerical: overlap matrix is not positive definite" lowdin_orthogonalizer!(X, Shalf, S, ws)
    @test_throws "(λ_min = -1.5e-10)" lowdin_orthogonalizer!(X, Shalf, S, ws)
    @test_throws "numerical: overlap matrix is not positive definite" lowdin_orthogonalizer!(X, Shalf, S, ws; lenient = true)
    # Just inside −t: floored under `lenient`, an error otherwise.
    S2 = Matrix(Diagonal([1.0, -0.5e-10]))
    @test_throws "overlap matrix has 1 eigenvalues below 1.0e-10 (λ_min = -5.0e-11)" lowdin_orthogonalizer!(X, Shalf, S2, ws)
    lowdin_orthogonalizer!(X, Shalf, S2, ws; lenient = true)
    @test ws.nfloored == 1
    @test X[1, 1] == 1 && X[2, 2] ≈ 1.0e5 && iszero(X[1, 2])
    # A larger `tol` moves the threshold.
    @test_throws "has 1 eigenvalues below 0.5" lowdin_orthogonalizer!(X, Shalf, [1.0 0.0; 0.0 0.25], ws; tol = 0.5)
end

@testitem "orthogonal: Float32 tol" setup = [Fixtures, OrthoSetup] begin
    using QuantumEngine.SCF: EigenWorkspace, lowdin_orthogonalizer!
    using LinearAlgebra: I
    w = water_matrices(Fixtures.water(), "6-31g", Float32)
    n = size(w.S, 1)
    ws = EigenWorkspace{Float32}(n)
    X, Shalf = zeros(Float32, n, n), zeros(Float32, n, n)
    @test lowdin_orthogonalizer!(X, Shalf, w.S, ws) === X
    @test ws.nfloored == 0
    # Class (b), as in "orthogonal: X S X = I", in Float32.
    @test maximum(abs, Float64.(X) * Float64.(w.S) * Float64.(X) - I) <= 8 * n * eps(Float32) * condition(w.S)
end

# Class (b): C = X C′ with C′ orthonormal to 8 n eps and the eigenpairs of F′ = Xᵀ F X backward
# stable to a few n eps ‖F′‖; ‖F′‖ ≤ ‖X‖² ‖F‖ = ‖F‖ / λ_min(S) and the S-metric maps it back with
# λ_max(S), so each residual entry is within 8 n eps κ(S) ‖F‖.
@testitem "roothaan: generalized eigenproblem" setup = [Fixtures, OrthoSetup] begin
    using QuantumEngine.SCF: EigenWorkspace, lowdin_orthogonalizer!, roothaan!
    using LinearAlgebra: Diagonal, I, opnorm
    w = water_matrices(Fixtures.water(), "6-31g")
    S, F = w.S, w.H
    n = size(S, 1)
    ws = EigenWorkspace{Float64}(n)
    X = lowdin_orthogonalizer!(zeros(n, n), zeros(n, n), S, ws)
    C, ε = zeros(n, n), zeros(n)
    @test roothaan!(C, ε, F, X, ws) === C
    @test issorted(ε)
    bound = 8 * n * eps() * condition(S) * opnorm(F)
    r1 = maximum(abs, F * C - S * C * Diagonal(ε))
    r2 = maximum(abs, C' * S * C - I)
    println("roothaan: ‖FC − SCε‖ = $r1, ‖CᵀSC − I‖ = $r2, bound = $bound")
    @test r1 <= bound
    @test r2 <= bound
    # F given as the workspace's own scratch matrix.
    C2, ε2 = zeros(n, n), zeros(n)
    ws.B .= F
    roothaan!(C2, ε2, ws.B, X, ws)
    @test C2 == C && ε2 == ε
end

# tr(P S) = 2 Σ_occ cᵀ S c: each term is within the orthonormality error of "roothaan", with 10
# terms of n products; class (b) 8 n eps · 10. P S P − 2P = 4 C_o E C_oᵀ with
# E = C_oᵀ S C_o − I, |E| ≤ 8 n eps κ(S) (the C′ orthogonality carried through X), so each entry is
# within 4 nocc max|C_o|² · 8 n eps κ(S).
@testitem "density: trace and idempotency" setup = [Fixtures, OrthoSetup] begin
    using QuantumEngine.SCF: EigenWorkspace, SCFOptions, lowdin_orthogonalizer!, core_guess!, occupations!, density!
    using LinearAlgebra: tr
    w = water_matrices(Fixtures.water(), "6-31g")
    S, H = w.S, w.H
    n = size(S, 1)
    ws = EigenWorkspace{Float64}(n)
    X = lowdin_orthogonalizer!(zeros(n, n), zeros(n, n), S, ws)
    C, ε, occ, P = zeros(n, n), zeros(n), zeros(n), zeros(n, n)
    core_guess!(C, ε, H, X, ws)
    @test occupations!(occ, ε, 10, 2, SCFOptions(), ws) === 0.0
    @test density!(P, C, occ, ws) === P
    @test abs(tr(P * S) - 10) <= 8 * n * eps() * 10
    nocc = 5
    bound = 4 * nocc * maximum(abs2, C[:, 1:nocc]) * 8 * n * eps() * condition(S)
    println("density: |tr(PS) − 10| = $(abs(tr(P * S) - 10)), ‖PSP − 2P‖ = $(maximum(abs, P * S * P - 2P)), bound = $bound")
    @test maximum(abs, P * S * P - 2P) <= bound
    @test P == P'
    # A rectangular C with only the occupied columns gives the same density.
    density!(P, C, occ, ws)
    @test density!(zeros(n, n), C[:, 1:nocc], occ[1:nocc], ws) == P
end

# Every size from 1 to 20 and 66 (the register tiles, their overlaps and the last n mod 4 columns),
# with integer, fractional and scattered occupations. Class (b) against the sum in ascending k: each
# of the q terms of an entry is rounded once or fused into the next, so the two differ by at most
# 2 q eps Σ_k |occ_k C_jk C_ik|. A `Matrix` C with leading occupied columns is read in place, other
# arrays and patterns through the copy: both give `==` results.
@testitem "density: formula and both reading paths" begin
    using QuantumEngine.SCF: EigenWorkspace, density!
    using Random: MersenneTwister
    rng = MersenneTwister(5)
    bad_formula = Tuple{Int,Symbol}[]
    bad_symmetric = Tuple{Int,Symbol}[]
    bad_view = Tuple{Int,Symbol}[]
    for n in (1:20..., 66), pattern in (:leading, :fractional, :scattered)
        C = 2 .* rand(rng, n, n) .- 1
        nocc = cld(n, 3)
        occ = if pattern === :leading
            [k <= nocc ? 2.0 : 0.0 for k in 1:n]
        elseif pattern === :fractional
            [k <= nocc ? rand(rng) : 0.0 for k in 1:n]
        else
            [isodd(k) ? 2 * rand(rng) : 0.0 for k in 1:n]
        end
        ws = EigenWorkspace{Float64}(n)
        P = fill(NaN, n, n)
        density!(P, C, occ, ws)
        q = count(!iszero, occ)
        Q = zeros(n, n)
        for j in 1:n, i in j:n
            s, a = 0.0, 0.0
            for k in 1:n
                c = occ[k] * C[j, k]
                s += c * C[i, k]
                a += abs(c * C[i, k])
            end
            Q[i, j] = 2 * q * eps() * a - abs(P[i, j] - s)
        end
        all(Q[i, j] >= 0 for j in 1:n for i in j:n) || push!(bad_formula, (n, pattern))
        P == P' || push!(bad_symmetric, (n, pattern))
        Pv = fill(NaN, n, n)
        density!(Pv, view(C, :, :), occ, ws)
        Pv == P || push!(bad_view, (n, pattern))
    end
    @test isempty(bad_formula)
    @test isempty(bad_symmetric)
    @test isempty(bad_view)
end

@testitem "occupations: integer" begin
    using QuantumEngine.SCF: EigenWorkspace, SCFOptions, occupations!
    using QuantumEngine: NumericalError
    ws = EigenWorkspace{Float64}(13)
    ε = collect(range(-20.0, 3.0; length = 13))
    occ = fill(-1.0, 13)
    @test occupations!(occ, ε, 10, 2, SCFOptions(), ws) === 0.0
    @test occ == [2, 2, 2, 2, 2, 0, 0, 0, 0, 0, 0, 0, 0]
    @test occupations!(occ, ε, 3, 1, SCFOptions(), ws) === 0.0
    @test occ == [1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    @test_throws "scf: 9 electrons cannot fill orbitals of occupation 2" occupations!(occ, ε, 9, 2, SCFOptions(), ws)
    @test_throws ArgumentError occupations!(occ, ε, 9, 2, SCFOptions(), ws)
    # The lowest energies by value, equal ones in the order of their index.
    ws4 = EigenWorkspace{Float64}(4)
    o4 = zeros(4)
    occupations!(o4, [1.0, 0.5, 0.5, -2.0], 4, 2, SCFOptions(), ws4)
    @test o4 == [0, 2, 0, 2]
    occupations!(o4, [0.0, -0.0, 0.0, 0.0], 3, 1, SCFOptions(), ws4)
    @test o4 == [1, 1, 1, 0]
    occupations!(o4, [1.0, 2.0, 3.0, 4.0], 0, 2, SCFOptions(), ws4)
    @test o4 == zeros(4)
    occupations!(o4, [1.0, 2.0, 3.0, 4.0], 8, 2, SCFOptions(), ws4)
    @test o4 == fill(2.0, 4)
    @test_throws "scf: 5 occupied orbitals exceed the 4 orbitals" occupations!(o4, [1.0, 2.0, 3.0, 4.0], 10, 2, SCFOptions(), ws4)
    @test_throws "scf: the electron count must be non-negative, got -2" occupations!(o4, [1.0, 2.0, 3.0, 4.0], -2, 2, SCFOptions(), ws4)
    @test_throws "scf: the occupation of an orbital must be at least 1, got 0" occupations!(o4, [1.0, 2.0, 3.0, 4.0], 2, 0, SCFOptions(), ws4)
    @test_throws "scf: occupations! needs ε of length 4, got 3" occupations!(o4, [1.0, 2.0, 3.0], 2, 2, SCFOptions(), ws4)
    @test_throws "scf: occupations! needs occ of length 4, got 5" occupations!(zeros(5), [1.0, 2.0, 3.0, 4.0], 2, 2, SCFOptions(), ws4)
    @test_throws NumericalError occupations!(o4, [1.0, NaN, 3.0, 4.0], 2, 2, SCFOptions(), ws4)
    @test_throws "numerical: occupations! needs finite orbital energies" occupations!(o4, [1.0, Inf, 3.0, 4.0], 2, 2, SCFOptions(), ws4)
    # Float32.
    o32 = zeros(Float32, 4)
    @test occupations!(o32, Float32[3, 1, 2, 4], 2, 1, SCFOptions{Float32}(), EigenWorkspace{Float32}(4)) === 0.0f0
    @test o32 == Float32[0, 1, 1, 0]
end

# Oracle: `scf::guess::gwh_guess` (guess.rs:23-43), H_ij = 1.75 S_ij (H_ii + H_jj) / 2 off the diagonal.
@testitem "gwh: oracle formula" setup = [Fixtures, OrthoSetup] begin
    using QuantumEngine.SCF: EigenWorkspace, lowdin_orthogonalizer!, roothaan!, gwh_guess!
    w = water_matrices(Fixtures.water(), "sto-3g")
    S, H = w.S, w.H
    n = size(S, 1)
    # The oracle's evaluation order (guess.rs): `1.75 * S[i, j] * 0.5 * (H[i, i] + H[j, j])`.
    expected = [i == j ? H[i, i] : 1.75 * S[i, j] * 0.5 * (H[i, i] + H[j, j]) for i in 1:n, j in 1:n]
    Hg = zeros(n, n)
    @test QuantumEngine.SCF._gwh_matrix!(Hg, H, S) === Hg
    @test Hg == expected
    # gwh_guess! is roothaan! on that matrix.
    ws = EigenWorkspace{Float64}(n)
    X = lowdin_orthogonalizer!(zeros(n, n), zeros(n, n), S, ws)
    C, ε, C2, ε2 = zeros(n, n), zeros(n), zeros(n, n), zeros(n)
    @test gwh_guess!(C, ε, H, S, X, ws) === C
    roothaan!(C2, ε2, expected, X, ws)
    @test C == C2 && ε == ε2
end

@testitem "core guess: beta_break" setup = [Fixtures, OrthoSetup] begin
    using QuantumEngine.SCF: EigenWorkspace, lowdin_orthogonalizer!, roothaan!, core_guess!
    w = water_matrices(Fixtures.water(), "6-31g")
    S, H = w.S, w.H
    n = size(S, 1)
    ws = EigenWorkspace{Float64}(n)
    X = lowdin_orthogonalizer!(zeros(n, n), zeros(n, n), S, ws)
    C, ε, Cb, εb, Cr, εr = zeros(n, n), zeros(n), zeros(n, n), zeros(n), zeros(n, n), zeros(n)
    @test core_guess!(C, ε, H, X, ws) === C
    roothaan!(Cr, εr, H, X, ws)
    @test C == Cr && ε == εr
    @test core_guess!(Cb, εb, H, X, ws; beta_break = 0.99) === Cb
    @test Cb[:, 1] == 0.99 .* C[:, 1]
    @test Cb[:, 2:end] == C[:, 2:end] && εb == ε
end

# View and OffsetArray inputs give results == those of Array inputs.
@testitem "orthogonal: generic indexing" setup = [Fixtures, OrthoSetup] begin
    using QuantumEngine.SCF: EigenWorkspace, SCFOptions, lowdin_orthogonalizer!, roothaan!, occupations!,
        density!, gwh_guess!, core_guess!
    using OffsetArrays: OffsetArray
    w = water_matrices(Fixtures.water(), "6-31g")
    S, H = w.S, w.H
    n = size(S, 1)
    ws = EigenWorkspace{Float64}(n)
    X, Sh = zeros(n, n), zeros(n, n)
    lowdin_orthogonalizer!(X, Sh, S, ws)
    C, ε = zeros(n, n), zeros(n)
    roothaan!(C, ε, H, X, ws)
    occ = zeros(n)
    occupations!(occ, ε, 10, 2, SCFOptions(), ws)
    P = density!(zeros(n, n), C, occ, ws)
    Cg = gwh_guess!(zeros(n, n), zeros(n), H, S, X, ws)
    Cc = core_guess!(zeros(n, n), zeros(n), H, X, ws; beta_break = 0.99)

    off(A) = OffsetArray(copy(A), ntuple(_ -> -3, ndims(A))...)
    function padded(A)
        B = fill(NaN, size(A) .+ 2)
        B[CartesianIndices(A) .+ CartesianIndex(ntuple(_ -> 1, ndims(A)))] .= A
        return view(B, ntuple(d -> 2:(size(A, d) + 1), ndims(A))...)
    end
    for wrap in (off, padded)
        oX, oSh = wrap(zeros(n, n)), wrap(zeros(n, n))
        @test lowdin_orthogonalizer!(oX, oSh, wrap(S), ws) === oX
        @test collect(oX) == X && collect(oSh) == Sh
        oC, oε = wrap(zeros(n, n)), wrap(zeros(n))
        @test roothaan!(oC, oε, wrap(H), wrap(X), ws) === oC
        @test collect(oC) == C && collect(oε) == ε
        oocc = wrap(zeros(n))
        occupations!(oocc, wrap(ε), 10, 2, SCFOptions(), ws)
        @test collect(oocc) == occ
        oP = wrap(zeros(n, n))
        @test density!(oP, wrap(C), wrap(occ), ws) === oP
        @test collect(oP) == P
        @test collect(gwh_guess!(wrap(zeros(n, n)), wrap(zeros(n)), wrap(H), wrap(S), wrap(X), ws)) == Cg
        @test collect(core_guess!(wrap(zeros(n, n)), wrap(zeros(n)), wrap(H), wrap(X), ws; beta_break = 0.99)) == Cc
    end
    oX = off(zeros(n, n))
    lowdin_orthogonalizer!(oX, off(zeros(n, n)), S, ws)
    @test axes(oX) == (-2:(n - 3), -2:(n - 3))
end

@testitem "orthogonal: errors" begin
    using QuantumEngine.SCF: EigenWorkspace, lowdin_orthogonalizer!, roothaan!, density!, gwh_guess!, core_guess!
    using QuantumEngine: NumericalError
    ws = EigenWorkspace{Float64}(3)
    Z, z = zeros(3, 3), zeros(3)
    I3 = [1.0 0 0; 0 1 0; 0 0 1]
    @test_throws "scf: lowdin_orthogonalizer! needs X of size (3, 3), got (2, 3)" lowdin_orthogonalizer!(zeros(2, 3), Z, I3, ws)
    @test_throws "scf: lowdin_orthogonalizer! needs Shalf of size (3, 3), got (3, 2)" lowdin_orthogonalizer!(Z, zeros(3, 2), I3, ws)
    @test_throws "scf: lowdin_orthogonalizer! needs S of size (3, 3), got (4, 4)" lowdin_orthogonalizer!(Z, copy(Z), zeros(4, 4), ws)
    @test_throws DimensionMismatch lowdin_orthogonalizer!(Z, copy(Z), zeros(4, 4), ws)
    @test_throws "symmetric eigensolver needs a finite matrix" lowdin_orthogonalizer!(Z, copy(Z), [1.0 0 0; NaN 1 0; 0 0 1], ws)
    @test_throws "scf: roothaan! needs C of size (3, 3), got (3, 4)" roothaan!(zeros(3, 4), z, I3, I3, ws)
    @test_throws "scf: roothaan! needs ε of length 3, got 2" roothaan!(Z, zeros(2), I3, I3, ws)
    @test_throws "scf: roothaan! needs F of size (3, 3), got (2, 2)" roothaan!(Z, z, zeros(2, 2), I3, ws)
    @test_throws "scf: roothaan! needs X of size (3, 3), got (2, 2)" roothaan!(Z, z, I3, zeros(2, 2), ws)
    @test_throws NumericalError roothaan!(Z, z, [1.0 0 0; 0 Inf 0; 0 0 1], I3, ws)
    @test_throws "numerical: roothaan! needs a finite F and X" roothaan!(Z, z, I3, [1.0 0 0; 0 1 NaN; 0 0 1], ws)
    @test_throws "scf: density! needs P of size (3, 3), got (3, 2)" density!(zeros(3, 2), Z, z, ws)
    @test_throws "scf: density! needs C with 3 rows, got 2" density!(Z, zeros(2, 3), z, ws)
    @test_throws "scf: density! needs occ of length 3 (the columns of C), got 2" density!(Z, Z, zeros(2), ws)
    msg = "numerical: density! needs finite occupations and occupied orbital coefficients"
    @test_throws msg density!(Z, [1.0 0 0; 0 NaN 0; 0 0 1], [2.0, 2.0, 0.0], ws)
    @test_throws msg density!(Z, view([1.0 0 0; 0 NaN 0; 0 0 1], :, :), [2.0, 2.0, 0.0], ws)
    @test_throws msg density!(Z, [1.0 0 0; 0 1 0; 0 0 NaN], [0.0, 2.0, 2.0], ws)
    # A column with zero occupation is not read.
    @test density!(Z, [1.0 0 NaN; 0 1 NaN; 0 0 NaN], [2.0, 2.0, 0.0], ws) == [2.0 0 0; 0 2 0; 0 0 0]
    @test_throws "scf: density! needs C with at most 3 columns, got 4" density!(Z, zeros(3, 4), zeros(4), ws)
    # P and C must not share memory, with each other or with the workspace.
    M = [1.0 0 0; 0 1 0; 0 0 1]
    @test_throws "scf: density! needs P and C that do not share memory" density!(M, M, [2.0, 0, 0], ws)
    @test_throws ArgumentError density!(view(M, :, :), M, [2.0, 0, 0], ws)
    msg_ws = "scf: density! needs P and C that do not share memory with ws.A or ws.B"
    @test_throws msg_ws density!(Z, ws.A, [2.0, 0, 0], ws)
    @test_throws msg_ws density!(ws.B, M, [2.0, 0, 0], ws)
    @test_throws NumericalError density!(Z, I3, [2.0, Inf, 0.0], ws)
    @test_throws "scf: gwh_guess! needs H of size (3, 3), got (2, 2)" gwh_guess!(Z, z, zeros(2, 2), I3, I3, ws)
    @test_throws "scf: gwh_guess! needs S of size (3, 3), got (2, 2)" gwh_guess!(Z, z, I3, zeros(2, 2), I3, ws)
    @test_throws "scf: roothaan! needs X of size (3, 3), got (2, 2)" core_guess!(Z, z, I3, zeros(2, 2), ws)
    # Empty matrices.
    ws0 = EigenWorkspace{Float64}(0)
    E = zeros(0, 0)
    @test lowdin_orthogonalizer!(E, copy(E), E, ws0) === E
    @test roothaan!(E, zeros(0), E, E, ws0) === E
    @test core_guess!(E, zeros(0), E, E, ws0; beta_break = 0.5) === E
    @test density!(E, E, zeros(0), ws0) === E
end

@testitem "guess: types" begin
    using QuantumEngine.SCF: DefaultGuess, GWHGuess, CoreGuess, DensityGuess
    using OffsetArrays: OffsetArray
    @test DefaultGuess() isa DefaultGuess && GWHGuess() isa GWHGuess && CoreGuess() isa CoreGuess
    P, C, o = [2.0 0.0; 0.0 0.0], [1.0 0.0; 0.0 1.0], [2.0, 0.0]
    g = DensityGuess((P,), (C,), (o,))
    @test g isa DensityGuess{1, Float64}
    @test g.P == (P,) && g.C == (C,) && g.occ == (o,)
    g2 = DensityGuess{2, Float32}((Float32.(P), Float32.(P)), (Float32.(C), Float32.(C)), (Float32.(o), Float32.(o)))
    @test g2.P[2] isa Matrix{Float32}
    @test (@inferred DensityGuess((P, P), (C, C), (o, o))) isa DensityGuess{2, Float64}
    @test DensityGuess((view(P, :, :),), (C,), (o,)).P[1] isa Matrix{Float64}
    @test_throws "scf: DensityGuess C must hold Float64 arrays, got Float32" DensityGuess((P,), (Float32.(C),), (o,))
    @test_throws "scf: DensityGuess P must have 1-based axes" DensityGuess((OffsetArray(P, 1, 1),), (C,), (o,))
    @test_throws "scf: DensityGuess needs every P and C of size (2, 2) and every occ of length 2" DensityGuess((P,), (C,), ([2.0],))
    @test_throws DimensionMismatch DensityGuess((P,), (zeros(2, 3),), (o,))
    @test_throws "scf: DensityGuess holds 1 or 2 spin channels, got 3" DensityGuess((P, P, P), (C, C, C), (o, o, o))
    @test_throws "scf: DensityGuess holds 1 or 2 spin channels, got 0" DensityGuess((), (), ())
end

@testitem "orthogonal: inference" setup = [Fixtures, OrthoSetup] begin
    using QuantumEngine.SCF: EigenWorkspace, SCFOptions, lowdin_orthogonalizer!, roothaan!, occupations!,
        density!, gwh_guess!, core_guess!
    for T in (Float64, Float32)
        w = water_matrices(Fixtures.water(), "sto-3g", T)
        n = size(w.S, 1)
        ws = EigenWorkspace{T}(n)
        X = @inferred lowdin_orthogonalizer!(zeros(T, n, n), zeros(T, n, n), w.S, ws)
        @test X isa Matrix{T}
        @test (@inferred roothaan!(zeros(T, n, n), zeros(T, n), w.H, X, ws)) isa Matrix{T}
        @test (@inferred gwh_guess!(zeros(T, n, n), zeros(T, n), w.H, w.S, X, ws)) isa Matrix{T}
        C = @inferred core_guess!(zeros(T, n, n), zeros(T, n), w.H, X, ws; beta_break = 0.99)
        occ = zeros(T, n)
        @test (@inferred occupations!(occ, zeros(T, n), 10, 2, SCFOptions{T}(), ws)) === zero(T)
        @test (@inferred density!(zeros(T, n, n), C, occ, ws)) isa Matrix{T}
    end
end

@testitem "orthogonal: allocation-free" tags = [:checks] setup = [Fixtures, OrthoSetup] begin
    using QuantumEngine.SCF: EigenWorkspace, SCFOptions, lowdin_orthogonalizer!, roothaan!, occupations!,
        density!, gwh_guess!, core_guess!
    using StrictModeTest
    w = water_matrices(Fixtures.water(), "6-31g")
    S, H = w.S, w.H
    n = size(S, 1)
    ws = EigenWorkspace{Float64}(n)
    X, Sh, C, ε, occ, P = zeros(n, n), zeros(n, n), zeros(n, n), zeros(n), zeros(n), zeros(n, n)
    opts = SCFOptions()
    # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
    @test (@test_noalloc lowdin_orthogonalizer!(X, Sh, S, ws)) === X
    @test (@test_noalloc lowdin_orthogonalizer!(X, Sh, S, ws; tol = 1.0e-9, lenient = true)) === X
    @test (@test_noalloc roothaan!(C, ε, H, X, ws)) === C
    @test (@test_noalloc occupations!(occ, ε, 10, 2, opts, ws)) === 0.0
    @test (@test_noalloc density!(P, C, occ, ws)) === P
    @test (@test_noalloc gwh_guess!(C, ε, H, S, X, ws)) === C
    @test (@test_noalloc core_guess!(C, ε, H, X, ws)) === C
    @test (@test_noalloc core_guess!(C, ε, H, X, ws; beta_break = 0.99)) === C
    v(A) = view(A, ntuple(d -> axes(A, d), ndims(A))...)
    vX, vSh, vS, vH, vC, vε, vocc, vP = v(X), v(Sh), v(S), v(H), v(C), v(ε), v(occ), v(P)
    @test (@test_noalloc lowdin_orthogonalizer!(vX, vSh, vS, ws)) === vX
    @test (@test_noalloc roothaan!(vC, vε, vH, vX, ws)) === vC
    @test (@test_noalloc occupations!(vocc, vε, 10, 2, opts, ws)) === 0.0
    @test (@test_noalloc density!(vP, vC, vocc, ws)) === vP
    @test (@test_noalloc gwh_guess!(vC, vε, vH, vS, vX, ws)) === vC
    @test (@test_noalloc core_guess!(vC, vε, vH, vX, ws; beta_break = 0.99)) === vC
end

# Outputs that share memory with the workspace buffers a function overwrites, or inputs it reads
# after overwriting them, are refused: each case below gave a wrong result without an error.
@testitem "orthogonal: workspace aliasing" begin
    using QuantumEngine.SCF: EigenWorkspace, lowdin_orthogonalizer!, roothaan!, gwh_guess!, core_guess!
    using LinearAlgebra: Symmetric, I
    using Random: MersenneTwister
    rng = MersenneTwister(3)
    n = 6
    M = rand(rng, n, n)
    S = Matrix(Symmetric(M' * M + n * I))
    F = Matrix(Symmetric(rand(rng, n, n)))
    ws = EigenWorkspace{Float64}(n)
    X, Sh = zeros(n, n), zeros(n, n)
    lowdin_orthogonalizer!(X, Sh, S, ws)
    C, ε = zeros(n, n), zeros(n)
    msg_x = "scf: lowdin_orthogonalizer! needs an X that shares memory with neither Shalf nor ws.A, ws.B, ws.V"
    @test_throws msg_x lowdin_orthogonalizer!(ws.A, zeros(n, n), S, ws)
    @test_throws msg_x lowdin_orthogonalizer!(ws.B, zeros(n, n), S, ws)
    @test_throws msg_x lowdin_orthogonalizer!(ws.V, zeros(n, n), S, ws)
    @test_throws msg_x lowdin_orthogonalizer!(Sh, Sh, S, ws)
    @test_throws ArgumentError lowdin_orthogonalizer!(view(ws.A, :, :), Sh, S, ws)
    # Shalf in a workspace buffer is written last and is allowed.
    Shw = copy(Sh)
    lowdin_orthogonalizer!(zeros(n, n), ws.A, S, ws)
    @test ws.A == Shw
    ws.B .= X
    @test_throws "scf: roothaan! needs an X that does not share memory with ws.B" roothaan!(C, ε, F, ws.B, ws)
    @test_throws "scf: roothaan! needs an X that does not share memory with ws.B" core_guess!(C, ε, F, ws.B, ws)
    msg_g = "scf: gwh_guess! needs H, S and X that do not share memory with ws.B"
    @test_throws msg_g gwh_guess!(C, ε, F, S, ws.B, ws)
    ws.B .= F
    @test_throws msg_g gwh_guess!(C, ε, ws.B, S, X, ws)
    ws.B .= S
    @test_throws msg_g gwh_guess!(C, ε, F, ws.B, X, ws)
end

# The messages show λ_min and t as `T` prints them.
@testitem "orthogonal: Float32 messages" begin
    using QuantumEngine.SCF: EigenWorkspace, lowdin_orthogonalizer!
    ws = EigenWorkspace{Float32}(2)
    X, Sh = zeros(Float32, 2, 2), zeros(Float32, 2, 2)
    @test_throws "overlap matrix is not positive definite (λ_min = -0.1)" lowdin_orthogonalizer!(X, Sh, Float32[1 0; 0 -0.1], ws)
    t = string(2 * eps(Float32))
    @test_throws "overlap matrix has 1 eigenvalues below $(t) (λ_min = 1.0e-7)" lowdin_orthogonalizer!(X, Sh, Float32[1 0; 0 1.0f-7], ws)
end

@testitem "guess: DensityGuess arguments" begin
    using QuantumEngine.SCF: DensityGuess
    P, C, o = [2.0 0.0; 0.0 0.0], [1.0 0.0; 0.0 1.0], [2.0, 0.0]
    @test_throws "scf: DensityGuess{2} needs 2 of each of P, C and occ, got 1, 1 and 1" DensityGuess{2, Float64}((P,), (C,), (o,))
    @test_throws "scf: DensityGuess{1} needs 1 of each of P, C and occ, got 1, 2 and 1" DensityGuess{1, Float64}((P,), (C, C), (o,))
    @test_throws "scf: DensityGuess needs a floating-point element type, got Int64" DensityGuess(([1 0; 0 1],), ([1 0; 0 1],), ([1, 0],))
    g = DensityGuess((P,), (C,), (o,))
    @test g.P[1] === P
end
