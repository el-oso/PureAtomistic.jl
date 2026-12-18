# Second derivatives of the atomic orbitals on grid batches (`derivatives = 2`).

@testmodule AOHessianCheck begin
    using Random: Xoshiro
    using QuantumEngine.Basis: cartesian_component, primitive_norm

    # `n` random points of the box [-2.5, 2.5]³ (bohr), as a 3 × n matrix in type `T`.
    random_points(::Type{T}, n, seed) where {T} = T.(5 .* rand(Xoshiro(seed), 3, n) .- 2.5)

    # The value of component `i` of shell `s` of `bs` at the point `p`, in BigFloat at the current
    # precision, from the stored exponents and coefficients.
    function value(bs, s, i, p)
        sh = bs.shells[s]
        lx, ly, lz = cartesian_component(sh.l, i)
        x, y, z = BigFloat.(p) .- BigFloat.(sh.center)
        r2 = x^2 + y^2 + z^2
        return sum(c * primitive_norm(a, lx, ly, lz) * exp(-a * r2) for (a, c) in zip(BigFloat.(sh.exponents), BigFloat.(sh.coefficients))) *
            x^lx * y^ly * z^lz
    end

    # ∂^k(t^l)/∂t^k.
    dpow(t, l, k) = k > l ? zero(t) : prod(l - j for j in 0:(k - 1); init = 1) * t^(l - k)

    # The six second derivatives (xx, xy, xz, yy, yz, zz) of the component by BigFloat central
    # differences at 512 bits with h = 1e-40 (truncation ~1e-80, rounding ~1e-74, relative), and the
    # scale of each: Σ_k |c_k N_k| exp(-α_k r²) (1 + 2α_k r²)² times the sum of the absolute values of
    # the monomial and its first and second derivatives. Each term of the second derivative is a
    # monomial derivative times a radial factor bounded by that product, so the rounding of a form
    # that adds the terms is a few eps of the scale.
    function reference(bs, s, i, p)
        return setprecision(BigFloat, 512) do
            h = big"1e-40"
            pp = BigFloat.(p)
            f(d) = value(bs, s, i, pp .+ d)
            e = [[i == j ? h : zero(h) for i in 1:3] for j in 1:3]
            H = BigFloat[]
            for (a, b) in ((1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3))
                push!(H, (f(e[a] + e[b]) - f(e[a] - e[b]) - f(e[b] - e[a]) + f(-e[a] - e[b])) / (4h^2))
            end
            sh = bs.shells[s]
            lx, ly, lz = cartesian_component(sh.l, i)
            x, y, z = pp .- BigFloat.(sh.center)
            r2 = x^2 + y^2 + z^2
            mono = sum(abs(dpow(x, lx, kx) * dpow(y, ly, ky) * dpow(z, lz, kz)) for kx in 0:2, ky in 0:2, kz in 0:2 if kx + ky + kz <= 2)
            rad = sum(abs(c * primitive_norm(a, lx, ly, lz)) * exp(-a * r2) * (1 + 2a * r2)^2 for (a, c) in zip(BigFloat.(sh.exponents), BigFloat.(sh.coefficients)))
            return Float64.(H), Float64(rad * mono)
        end
    end
end

@testitem "aos: hessians" setup = [Fixtures, AOHessianCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, ao_hessian
    using QuantumEngine.Basis: ncart
    mol = Fixtures.water()
    # 6-31G* has s, sp and d shells, def2-SVP s, p and d: every l of both.
    for name in ("6-31g*", "def2-svp"), T in (Float64, Float32)
        bs = build_basis(mol, name, T)
        pts = AOHessianCheck.random_points(T, 4, 11)
        batch = AOBatch{T}(bs.nao, 4; derivatives = 2)
        shells = collect(eachindex(bs.shells))
        evaluate_aos!(batch, bs, pts, 1:4, shells)
        # Error against the BigFloat reference relative to its scale, in eps of the type. Measured
        # largest: 2.97 eps (def2-SVP, Float64); bound 16 eps.
        worst = 0.0
        row = 0
        for s in shells, i in 1:ncart(bs.shells[s].l)
            row += 1
            for j in 1:4
                ref, scale = AOHessianCheck.reference(bs, s, i, pts[:, j])
                for k in 1:6
                    worst = max(worst, abs(Float64(ao_hessian(batch, k)[row, j]) - ref[k]) / scale / eps(T))
                end
            end
        end
        @test worst <= 16
    end
end

@testitem "aos: hessians by central differences of the gradients" setup = [Fixtures, AOHessianCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, ao_gradient, ao_hessian
    mol = Fixtures.water()
    for name in ("6-31g*", "def2-svp")
        bs = build_basis(mol, name)
        pts = AOHessianCheck.random_points(Float64, 6, 12)
        shells = collect(eachindex(bs.shells))
        batch = AOBatch{Float64}(bs.nao, 6; derivatives = 2)
        evaluate_aos!(batch, bs, pts, 1:6, shells)
        # Central difference of the gradients with h = 1e-5 (error O(h²)). Measured largest absolute
        # difference: 8.5e-11 (def2-SVP); bound 1e-9.
        h = 1.0e-5
        worst = 0.0
        for c in 1:3
            dp = zeros(3, 6)
            dp[c, :] .= h
            bp = AOBatch{Float64}(bs.nao, 6)
            bm = AOBatch{Float64}(bs.nao, 6)
            evaluate_aos!(bp, bs, pts .+ dp, 1:6, shells)
            evaluate_aos!(bm, bs, pts .- dp, 1:6, shells)
            for d in 1:3
                fd = (ao_gradient(bp, d) .- ao_gradient(bm, d)) ./ 2h
                k = (1, 2, 3, 2, 4, 5, 3, 5, 6)[3(c - 1) + d]
                worst = max(worst, maximum(abs, fd .- ao_hessian(batch, k)))
            end
        end
        @test worst <= 1.0e-9
    end
end

@testitem "aos: hessians against automatic differentiation" setup = [Fixtures, AOHessianCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: AOBatch, evaluate_aos!
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "ao_hessian_forms.jl"))
    mol = Fixtures.water()
    for name in ("6-31g*", "def2-svp", "cc-pvqz"), T in (Float64, Float32)
        bs = build_basis(mol, name, T)
        pts = AOHessianCheck.random_points(T, 16, 13)
        shells = collect(eachindex(bs.shells))
        batch = AOBatch{T}(bs.nao, 16; derivatives = 2)
        evaluate_aos!(batch, bs, pts, 1:16, shells)
        sc = AOHessianForms.Scratch{T}(bs.nao, 16)
        AOHessianForms.evaluate_ad!(sc, bs, pts, 1:16, shells)
        # The closed form against the Taylor-number form, relative to the largest second derivative
        # in eps of the type. Measured largest: 2.35 (6-31G*, Float32); bound 16.
        top = maximum(abs, batch.∇∇φ[1:bs.nao, 1:16, :])
        r = maximum(abs, sc.H[1:bs.nao, 1:16, :] .- batch.∇∇φ[1:bs.nao, 1:16, :]) / top / eps(T)
        @test r <= 16
    end
end

@testitem "aos: derivatives = 2 keeps the values and gradients" setup = [Fixtures, AOHessianCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, ao_values, ao_gradient, ao_hessian
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    for T in (Float64, Float32)
        bs = build_basis(mol, "def2-svp", T)
        pts = AOHessianCheck.random_points(T, 12, 14)
        shells = [4, 1, 7, 2]
        b1 = AOBatch{T}(bs.nao, 16)
        b2 = AOBatch{T}(bs.nao, 16; derivatives = 2)
        evaluate_aos!(b1, bs, pts, 3:10, shells)
        evaluate_aos!(b2, bs, pts, 3:10, shells)
        @test b2.nφ == b1.nφ && b2.npts == 8 && b2.idx == b1.idx
        @test ao_values(b2) == ao_values(b1)
        @test all(c -> ao_gradient(b2, c) == ao_gradient(b1, c), 1:3)
        @test size(b2.∇∇φ) == (bs.nao, 16, 6) && size(b1.∇∇φ) == (0, 0, 0)
        @test size(ao_hessian(b2, 4)) == (b2.nφ, 8)
        # A view of a larger point matrix and offset columns give the same block.
        big = zeros(T, 3, 20)
        big[:, 5:16] = pts
        bv = AOBatch{T}(bs.nao, 16; derivatives = 2)
        evaluate_aos!(bv, bs, view(big, :, 5:16), 3:10, shells)
        @test bv.∇∇φ == b2.∇∇φ
        bo = AOBatch{T}(bs.nao, 16; derivatives = 2)
        evaluate_aos!(bo, bs, OffsetArray(pts, 1:3, 0:11), 2:9, shells)
        @test bo.∇∇φ == b2.∇∇φ
        # derivatives = 1 on a second-derivative batch leaves the second derivatives alone.
        b3 = AOBatch{T}(bs.nao, 16; derivatives = 2)
        evaluate_aos!(b3, bs, pts, 3:10, shells; derivatives = 1)
        @test ao_gradient(b3, 2) == ao_gradient(b1, 2)
        @test all(iszero, b3.∇∇φ)
    end
end

@testitem "aos: hessian errors" setup = [Fixtures, AOHessianCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: AOBatch, evaluate_aos!
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    pts = AOHessianCheck.random_points(Float64, 4, 15)
    @test_throws "dft: derivatives must be 0, 1 or 2, got 3" AOBatch{Float64}(bs.nao, 4; derivatives = 3)
    b1 = AOBatch{Float64}(bs.nao, 4)
    @test_throws "dft: derivatives = 2 needs a batch built with derivatives ≥ 2; this one has 1" evaluate_aos!(b1, bs, pts, 1:4, [1]; derivatives = 2)
    b2 = AOBatch{Float64}(bs.nao, 4; derivatives = 2)
    @test_throws "dft: derivatives must be 0, 1 or 2, got 3" evaluate_aos!(b2, bs, pts, 1:4, [1]; derivatives = 3)
    @test_throws "dft: derivatives must be 0, 1 or 2, got -1" evaluate_aos!(b2, bs, pts, 1:4, [1]; derivatives = -1)
end

@testitem "aos: second-derivative kernels hold the StrictMode policy" tags = [:checks] setup = [Fixtures, AOHessianCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Basis: BasisSet
    using QuantumEngine.DFT: DFT, AOBatch, evaluate_aos!
    using StrictModeTest: test_signatures, @test_noalloc
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "ao_hessian_forms.jl"))
    mol = Fixtures.water()
    sigs = Any[]
    for T in (Float64, Float32)
        bs = build_basis(mol, "6-31g*", T)
        pts = AOHessianCheck.random_points(T, 6, 16)
        batch = AOBatch{T}(bs.nao, 8; derivatives = 2)
        shells = collect(eachindex(bs.shells))
        @test (@test_noalloc evaluate_aos!(batch, bs, pts, 1:6, shells)) === batch
        @test (@test_noalloc evaluate_aos!(batch, bs, pts, 1:6, shells; derivatives = 1)) === batch
        V = Vector{T}
        Sh = eltype(bs.shells)
        S = AOHessianForms.Scratch{T}
        push!(
            sigs,
            (evaluate_aos!, (AOBatch{T}, BasisSet{T}, Matrix{T}, UnitRange{Int}, Vector{Int})),
            (Core.kwcall, (NamedTuple{(:derivatives,), Tuple{Int}}, typeof(evaluate_aos!), AOBatch{T}, BasisSet{T}, Matrix{T}, UnitRange{Int}, Vector{Int})),
            (DFT._ao_radial2!, (V, V, V, V, V, V, V, V, Int, Int)),
            (DFT._shell_setup!, (AOBatch{T}, Sh, Matrix{T}, UnitRange{Int})),
            (DFT._evaluate_shell_hessian!, (AOBatch{T}, Sh, Matrix{T}, UnitRange{Int}, Int)),
            (DFT._evaluate_shell!, (AOBatch{T}, Sh, Matrix{T}, UnitRange{Int}, Int, Int)),
            (AOBatch{T}, (Int, Int)),
            (Core.kwcall, (NamedTuple{(:derivatives,), Tuple{Int}}, Type{AOBatch{T}}, Int, Int)),
            (DFT.ao_hessian, (AOBatch{T}, Int)),
            (S, (Int, Int)),
            (AOHessianForms._prim_coef, (Type{T}, Sh, Int, Int)),
            (AOHessianForms.radial_ad!, (S, Sh, Int, Int, Int)),
            (AOHessianForms.shell_ad!, (S, Sh, Matrix{T}, UnitRange{Int}, Int)),
            (AOHessianForms.evaluate_ad!, (S, BasisSet{T}, Matrix{T}, UnitRange{Int}, Vector{Int})),
        )
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    @test all(f -> f.status === :pass, test_signatures(filter(s -> endswith(string(s[1]), "!"), sigs); guarantees = (:noalloc,)))
end
