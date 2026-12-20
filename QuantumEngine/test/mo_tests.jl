# MO integral transforms in `Integrals`: the four-index `(ia|jb)` and `(ij|ab)` against the naive
# AO sum, the density-fitted three-index tensor against its definition, and generic indexing.

# Naive transforms and their class (b) bounds.
@testmodule MORef begin
    using QuantumEngine
    using QuantumEngine.Integrals: eri_shell_quartet!, three_center!, ERIWorkspace
    using QuantumEngine.Basis: ncart, ao_range
    using LinearAlgebra: qr

    export ao_eri, naive_mo, random_orthonormal, ao_three_center, naive_ri_mo

    """`G[μ, ν, λ, σ] = (μν|λσ)` from `eri_shell_quartet!` over every ordered shell quartet."""
    function ao_eri(eng)
        sh = eng.basis.shells
        n = eng.basis.nao
        G = zeros(n, n, n, n)
        for a in eachindex(sh), b in eachindex(sh), c in eachindex(sh), d in eachindex(sh)
            buf = zeros(ncart(sh[a].l), ncart(sh[b].l), ncart(sh[c].l), ncart(sh[d].l))
            eri_shell_quartet!(buf, eng.workspaces[1], eng, a, b, c, d)
            G[ao_range(sh[a]), ao_range(sh[b]), ao_range(sh[c]), ao_range(sh[d])] = buf
        end
        return G
    end

    """
        naive_mo(G, C1, C2, C3, C4) -> (M, Mabs)

    `M[p, q, r, s] = Σ_{μνλσ} C1_μp C2_νq C3_λr C4_σs G[μ, ν, λ, σ]`, one term at a time, and the
    same sum over the absolute value of each term.
    """
    function naive_mo(G, C1, C2, C3, C4)
        n = size(G, 1)
        dims = (size(C1, 2), size(C2, 2), size(C3, 2), size(C4, 2))
        M, Mabs = zeros(dims), zeros(dims)
        for s in 1:dims[4], r in 1:dims[3], q in 1:dims[2], p in 1:dims[1]
            x, xa = 0.0, 0.0
            for σ in 1:n, λ in 1:n, ν in 1:n, μ in 1:n
                t = C1[μ, p] * C2[ν, q] * C3[λ, r] * C4[σ, s] * G[μ, ν, λ, σ]
                x += t
                xa += abs(t)
            end
            M[p, q, r, s], Mabs[p, q, r, s] = x, xa
        end
        return M, Mabs
    end

    """An `n × n` orthogonal matrix, the `Q` of a random matrix's QR factorization."""
    random_orthonormal(rng, n) = Matrix(qr(2 .* rand(rng, n, n) .- 1).Q)

    """`G3[μ, ν, A] = (μν|A)` from `three_center!`, unpacked symmetrically."""
    function ao_three_center(ctx)
        eng, aux = ctx.eng, ctx.aux
        n = eng.basis.nao
        B = zeros(n * (n + 1) ÷ 2, aux.nao)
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
        naive_ri_mo(G3, W, C1, C2) -> (R, Rabs)

    `R[p, q, A] = Σ_C Σ_{μν} G3[μ, ν, C] C1_μp C2_νq W[C, A]`, one term at a time, and the same sum
    over the absolute value of each term.
    """
    function naive_ri_mo(G3, W, C1, C2)
        n, naux = size(G3, 1), size(G3, 3)
        n1, n2 = size(C1, 2), size(C2, 2)
        R, Rabs = zeros(n1, n2, naux), zeros(n1, n2, naux)
        for A in 1:naux, q in 1:n2, p in 1:n1
            x, xa = 0.0, 0.0
            for C in 1:naux, ν in 1:n, μ in 1:n
                t = G3[μ, ν, C] * C1[μ, p] * C2[ν, q] * W[C, A]
                x += t
                xa += abs(t)
            end
            R[p, q, A], Rabs[p, q, A] = x, xa
        end
        return R, Rabs
    end
end

# Class (b): each entry is a sum of nao⁴ products of five factors, so it is within
# `8 eps · nao⁴ · Σ|terms|` of the naive sum.
@testitem "mo: ovov and oovv against the AO sum" setup = [Fixtures, MORef] begin
    using QuantumEngine.Integrals: MDEngine, mo_eri_ovov, mo_eri_oovv
    using Random: MersenneTwister
    bs = build_basis(Fixtures.water(), "sto-3g")
    n = bs.nao
    @test n == 7
    C = random_orthonormal(MersenneTwister(31), n)
    Cocc, Cvir = C[:, 1:5], C[:, 6:7]
    eng = MDEngine(bs)
    G = ao_eri(eng)
    ovov = mo_eri_ovov(eng, Cocc, Cvir)
    @test ovov isa Array{Float64, 4}
    @test size(ovov) == (5, 2, 5, 2)
    M, Mabs = naive_mo(G, Cocc, Cvir, Cocc, Cvir)
    @test all(abs.(ovov .- M) .<= 8 * eps(Float64) * n^4 .* Mabs)
    @test maximum(abs, M) > 0.01
    oovv = mo_eri_oovv(eng, Cocc, Cvir)
    @test oovv isa Array{Float64, 4}
    @test size(oovv) == (5, 5, 2, 2)
    M, Mabs = naive_mo(G, Cocc, Cocc, Cvir, Cvir)
    @test all(abs.(oovv .- M) .<= 8 * eps(Float64) * n^4 .* Mabs)
    @test maximum(abs, M) > 0.01
    # Float32: the engine of a Float32 basis, against the Float64 naive sum, within the same bound
    # in eps(Float32).
    eng32 = MDEngine(build_basis(Fixtures.water(), "sto-3g", Float32))
    ovov32 = mo_eri_ovov(eng32, Float32.(Cocc), Float32.(Cvir))
    @test ovov32 isa Array{Float32, 4}
    M, Mabs = naive_mo(G, Cocc, Cvir, Cocc, Cvir)
    @test all(abs.(ovov32 .- M) .<= 8 * eps(Float32) * n^4 .* Mabs)
    # d shells: water/6-31G*, four virtual orbitals.
    bsd = build_basis(Fixtures.water(), "6-31g*")
    nd = bsd.nao
    @test nd == 19
    Cd = random_orthonormal(MersenneTwister(37), nd)
    Co, Cv = Cd[:, 1:5], Cd[:, 6:9]
    engd = MDEngine(bsd)
    Gd = ao_eri(engd)
    for (X, cs) in ((mo_eri_ovov(engd, Co, Cv), (Co, Cv, Co, Cv)), (mo_eri_oovv(engd, Co, Cv), (Co, Co, Cv, Cv)))
        local M, Mabs
        M, Mabs = naive_mo(Gd, cs...)
        @test all(abs.(X .- M) .<= 8 * eps(Float64) * nd^4 .* Mabs)
        @test maximum(abs, M) > 0.01
    end
end

# Class (b): each entry is a sum of nao² · naux products of four factors, so it is within
# `8 eps · nao² · naux · Σ|terms|` of the naive sum, for the in-core and the direct context.
@testitem "mo: ri tensor" setup = [Fixtures, MORef] begin
    using QuantumEngine.Integrals: RIContext, ri_mo_tensor
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    aux = build_basis(mol, "oracle-def2-svp-jkfit"; paths = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")])
    n, naux = bs.nao, aux.nao
    C = random_orthonormal(MersenneTwister(32), n)
    C1, C2 = C[:, 1:5], C[:, 3:n]
    ic = RIContext(bs, aux)
    dc = RIContext(bs, aux; memory_limit_bytes = 0)
    @test ic.in_core && !dc.in_core
    R0, Rabs = naive_ri_mo(ao_three_center(ic), ic.Vinvhalf, C1, C2)
    b = 8 * eps(Float64) * n^2 * naux .* Rabs
    for ctx in (ic, dc)
        R = ri_mo_tensor(ctx, C1, C2)
        @test R isa Array{Float64, 3}
        @test size(R) == (5, n - 2, naux)
        @test all(abs.(R .- R0) .<= b)
    end
    @test maximum(abs, R0) > 0.01
    close(ic)
    close(dc)
end

# def2-universal-jkfit's metric has condition number 4.6e11 on water/6-31G, so V^{-1/2} must be
# applied accurately: Σ out² over the tensor is compared with Σ_pq r_pqᵀ V⁻¹ r_pq, the metric step
# in 512-bit BigFloat (Cholesky) on the same Float64 three-center integrals. Measured relative
# differences are at most 4.2e-12 (three random orbital sets, in-core and direct); the bound
# 1e-10 fails on an error of the 8.7e-6 the oracle's `build_ri_mo_tensors` shows on this set.
@testitem "mo: ri tensor against a BigFloat metric" setup = [Fixtures, MORef] begin
    using QuantumEngine.Integrals: RIContext, ri_mo_tensor, two_center
    using LinearAlgebra: Symmetric, cholesky
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    aux = build_basis(mol, "def2-universal-jkfit")
    n, naux = bs.nao, aux.nao
    C = random_orthonormal(MersenneTwister(32), n)
    C1, C2 = C[:, 1:5], C[:, 6:n]
    # `relative_cutoff = 0`: the metric of the reference has no eigenvalue discarded.
    ic = RIContext(bs, aux; relative_cutoff = 0.0)
    dc = RIContext(bs, aux; memory_limit_bytes = 0, relative_cutoff = 0.0)
    G3 = ao_three_center(ic)
    Q = zeros(5 * (n - 5), naux)
    for A in 1:naux
        Q[:, A] = vec(transpose(C1) * G3[:, :, A] * C2)
    end
    ref = setprecision(BigFloat, 512) do
        L = cholesky(Symmetric(big.(two_center(aux)))).L
        Float64(sum(abs2, L \ transpose(big.(Q))))
    end
    for ctx in (ic, dc)
        R = ri_mo_tensor(ctx, C1, C2)
        @test abs(sum(abs2, R) - ref) <= 1.0e-10 * ref
    end
    close(ic)
    close(dc)
end

# `view` coefficient matrices (columns of a larger matrix) give `==` results, the inputs are copied
# before any arithmetic; `OffsetArray` coefficient matrices are rejected, the outputs being indexed by
# orbital number.
@testitem "mo: generic indexing" setup = [Fixtures, MORef] begin
    using QuantumEngine.Integrals: MDEngine, RIContext, mo_eri_ovov, mo_eri_oovv, ri_mo_tensor
    using OffsetArrays: OffsetArray
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    n = bs.nao
    C = random_orthonormal(MersenneTwister(33), n)
    Cocc, Cvir = C[:, 1:5], C[:, 6:7]
    big = hcat(zeros(n, 2), C, zeros(n, 1))
    vocc, vvir = view(big, :, 3:7), view(big, :, 8:9)
    @test vocc == Cocc && vvir == Cvir
    eng = MDEngine(bs)
    @test mo_eri_ovov(eng, vocc, vvir) == mo_eri_ovov(eng, Cocc, Cvir)
    @test mo_eri_oovv(eng, vocc, vvir) == mo_eri_oovv(eng, Cocc, Cvir)
    msg = "offset arrays are not supported"
    Oocc = OffsetArray(Cocc, 0:(n - 1), 1:5)
    Ovir = OffsetArray(Cvir, 1:n, 0:1)
    @test_throws msg mo_eri_ovov(eng, Oocc, Cvir)
    @test_throws msg mo_eri_ovov(eng, Cocc, Ovir)
    @test_throws msg mo_eri_oovv(eng, Oocc, Cvir)
    @test_throws msg mo_eri_oovv(eng, Cocc, Ovir)
    @test_throws ArgumentError mo_eri_ovov(eng, Oocc, Cvir)
    bs6 = build_basis(mol, "6-31g")
    aux = build_basis(mol, "oracle-def2-svp-jkfit"; paths = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")])
    n6 = bs6.nao
    C6 = random_orthonormal(MersenneTwister(34), n6)
    big6 = hcat(zeros(n6, 1), C6)
    ctx = RIContext(bs6, aux)
    @test ri_mo_tensor(ctx, view(big6, :, 2:6), view(big6, :, 4:(n6 + 1))) == ri_mo_tensor(ctx, C6[:, 1:5], C6[:, 3:n6])
    @test_throws msg ri_mo_tensor(ctx, OffsetArray(C6, 0:(n6 - 1), 1:n6), C6)
    @test_throws msg ri_mo_tensor(ctx, C6, OffsetArray(C6, 1:n6, -1:(n6 - 2)))
    # Coefficient matrices without nao rows.
    @test_throws "integrals: Cocc is 6×5, the basis has 7 functions" mo_eri_ovov(eng, Cocc[1:6, :], Cvir)
    @test_throws "integrals: Cvir is 8×2, the basis has 7 functions" mo_eri_oovv(eng, Cocc, zeros(8, 2))
    @test_throws "integrals: C1 is 12×5, the basis has 13 functions" ri_mo_tensor(ctx, C6[1:12, 1:5], C6)
    @test_throws "integrals: C2 is 14×1, the basis has 13 functions" ri_mo_tensor(ctx, C6, zeros(14, 1))
    close(ctx)
end
