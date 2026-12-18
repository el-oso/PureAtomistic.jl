# Atomic orbital values and gradients on grid batches.

@testmodule AOCheck begin
    using Random: Xoshiro
    using QuantumEngine.Basis: cartesian_component, primitive_norm, ncart

    # `n` random points of the box [-2.5, 2.5]³ (bohr), as a 3 × n matrix in type `T`.
    random_points(::Type{T}, n, seed) where {T} = T.(5 .* rand(Xoshiro(seed), 3, n) .- 2.5)

    # The value of component `i` of shell `s` of `bs` at the point `p` in BigFloat, from the stored
    # exponents and coefficients, and the sum of the absolute values of its terms, each times
    # `1 + 2 α r²`, the condition number of `exp(-α r²)` against a relative error of r.
    function reference(bs, s, i, p)
        sh = bs.shells[s]
        lx, ly, lz = cartesian_component(sh.l, i)
        x, y, z = BigFloat.(p) .- BigFloat.(sh.center)
        mono = x^lx * y^ly * z^lz
        total = big"0.0"
        scale = big"0.0"
        for (a, c) in zip(BigFloat.(sh.exponents), BigFloat.(sh.coefficients))
            term = c * primitive_norm(a, lx, ly, lz) * exp(-a * (x^2 + y^2 + z^2)) * mono
            total += term
            scale += abs(term) * (1 + 2 * a * (x^2 + y^2 + z^2))
        end
        return total, scale
    end

    # The same with the point moved by `h` along axis `c`, for a central difference.
    function reference_gradient(bs, s, i, p, c, h)
        pp = BigFloat.(p)
        pm = copy(pp)
        pp[c] += h
        pm[c] -= h
        return (reference(bs, s, i, pp)[1] - reference(bs, s, i, pm)[1]) / (2h)
    end
end

@testitem "aos: values" setup = [Fixtures, AOCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, ao_values
    using QuantumEngine.Basis: ncart
    mol = Fixtures.water()
    # 6-31G* has s, sp and d shells; def2-SVP s, p, d; cc-pVTZ up to f; cc-pVQZ up to g; cc-pV5Z up to h.
    for name in ("6-31g*", "def2-svp", "cc-pvtz", "cc-pvqz", "cc-pv5z"), T in (Float64, Float32)
        name == "cc-pv5z" && T == Float32 && continue
        bs = build_basis(mol, name, T)
        pts = AOCheck.random_points(T, 6, 1)
        batch = AOBatch{T}(bs.nao, 8)
        shells = collect(1:length(bs.shells))
        evaluate_aos!(batch, bs, pts, 1:6, shells)
        @test batch.nφ == bs.nao && batch.npts == 6
        @test batch.idx[1:bs.nao] == 1:bs.nao
        # Error relative to the sum of the absolute values of the contraction's terms, each times its
        # condition number `1 + 2 α r²`, in eps of the type. Measured largest over the five bases and
        # both types: 1.12 eps (cc-pVTZ, Float64); bound 8 eps.
        worst = 0.0
        row = 0
        for s in shells, i in 1:ncart(bs.shells[s].l)
            row += 1
            for j in 1:6
                ref, scale = AOCheck.reference(bs, s, i, pts[:, j])
                worst = max(worst, Float64(abs(batch.φ[row, j] - ref) / max(scale, floatmin(T)) / eps(T)))
            end
        end
        @test worst <= 8
    end
end

@testitem "aos: gradients" setup = [Fixtures, AOCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, ao_gradient
    using QuantumEngine.Basis: ncart
    mol = Fixtures.water()
    for name in ("def2-svp", "cc-pvtz")
        bs = build_basis(mol, name)
        pts = AOCheck.random_points(Float64, 5, 2)
        batch = AOBatch{Float64}(bs.nao, 8)
        shells = collect(1:length(bs.shells))
        evaluate_aos!(batch, bs, pts, 1:5, shells)
        # Against a BigFloat central difference with h = 1e-30 (error ~1e-60): every component and
        # point; bound 8 eps of the Σ|terms| scale of the value. Measured largest: 5.3 eps.
        worst = 0.0
        row = 0
        for s in shells, i in 1:ncart(bs.shells[s].l)
            row += 1
            for j in 1:5, c in 1:3
                ref = AOCheck.reference_gradient(bs, s, i, pts[:, j], c, big"1e-30")
                scale = AOCheck.reference(bs, s, i, pts[:, j])[2] + 1
                worst = max(worst, Float64(abs(batch.∇φ[row, j, c] - ref) / scale / eps()))
            end
        end
        @test worst <= 8
        # Against a Float64 central difference of the evaluated values (h = 1e-5, error O(h²)):
        # measured largest absolute difference 1.2e-10; bound 1e-9.
        h = 1.0e-5
        for c in 1:3
            dp = zeros(3, 5)
            dp[c, :] .= h
            bp = AOBatch{Float64}(bs.nao, 8)
            bm = AOBatch{Float64}(bs.nao, 8)
            evaluate_aos!(bp, bs, pts .+ dp, 1:5, shells)
            evaluate_aos!(bm, bs, pts .- dp, 1:5, shells)
            fd = (bp.φ[1:bs.nao, 1:5] .- bm.φ[1:bs.nao, 1:5]) ./ 2h
            @test maximum(abs, fd .- ao_gradient(batch, c)) <= 1.0e-9
        end
    end
end

@testitem "aos: overlap by quadrature" setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Integrals: overlap
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, ao_values, build_grid, grid_level_spec
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    S = overlap(bs)
    for (level, bound) in ((1, 1.0e-6), (3, 1.0e-6))
        g = build_grid(mol, bs, grid_level_spec(level))
        batch = AOBatch{Float64}(bs.nao, g.max_batch)
        Sq = zeros(bs.nao, bs.nao)
        for (b, list) in zip(g.batches, g.shell_lists)
            evaluate_aos!(batch, bs, g.points, b, list; derivatives = 0)
            φ = ao_values(batch)
            w = view(g.weights, b)
            Sq[batch.idx[1:batch.nφ], batch.idx[1:batch.nφ]] .+= φ * (w .* φ')
        end
        # The error of the angular rule, class (c). Measured largest |S_q - S| over the AO pairs:
        # level 1 4.5e-7, level 3 4.5e-7 (the L302 rule, shared by both levels); bound 1e-6.
        @test maximum(abs, Sq .- S) <= bound
    end
end

@testitem "aos: exp" begin
    using QuantumEngine.DFT: _vexp
    for (T, lo) in ((Float64, -700.0), (Float32, -87.0f0))
        xs = vcat(-rand(T, 20000) .* abs(lo), T.(range(lo, 0; length = 2001)), -rand(T, 5000) .* 2)
        # The relative error against BigFloat exp in eps of the type. Measured largest: 0.61 (Float64),
        # 0.65 (Float32); bound 1.
        @test maximum(Float64(abs(BigFloat(_vexp(x)) - exp(BigFloat(x))) / exp(BigFloat(x)) / eps(T)) for x in xs) <= 1
        # Below the cutoff, where exp is 1e-304 (1e-38 in Float32) and smaller, the result is 0.
        @test _vexp(T(2 * lo)) == 0
        @test _vexp(T(-Inf)) == 0
        @test _vexp(zero(T)) == 1
    end
    @test _vexp(Float16(-1)) == exp(Float16(-1))
    @test _vexp(big"-1.5") == exp(big"-1.5")
end

@testitem "aos: batch and views" setup = [Fixtures, AOCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Basis: ncart
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, ao_values, ao_gradient
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    pts = AOCheck.random_points(Float64, 12, 3)
    shells = [3, 1, 6]
    b0 = AOBatch{Float64}(bs.nao, 16)
    evaluate_aos!(b0, bs, pts, 3:10, shells)
    n = sum(ncart(bs.shells[s].l) for s in shells)
    @test b0.nφ == n && b0.npts == 8
    @test size(ao_values(b0)) == (n, 8)
    @test size(ao_gradient(b0, 2)) == (n, 8)
    # The rows follow the shell list; idx names the AOs.
    @test b0.idx[1:n] == reduce(vcat, [collect(bs.shells[s].ao_offset .+ (1:ncart(bs.shells[s].l))) for s in shells])
    # A view of a larger point matrix, and offset columns, give the same block.
    big = zeros(3, 20)
    big[:, 5:16] = pts
    b1 = AOBatch{Float64}(bs.nao, 16)
    evaluate_aos!(b1, bs, view(big, :, 5:16), 3:10, shells)
    @test ao_values(b1) == ao_values(b0)
    O = OffsetArray(pts, 1:3, 0:11)
    b2 = AOBatch{Float64}(bs.nao, 16)
    evaluate_aos!(b2, bs, O, 2:9, shells)
    @test ao_values(b2) == ao_values(b0)
    @test b2.∇φ[1:n, 1:8, :] == b0.∇φ[1:n, 1:8, :]
    # derivatives = 0 leaves the gradients alone; a values-only batch takes only values.
    b3 = AOBatch{Float64}(bs.nao, 16)
    evaluate_aos!(b3, bs, pts, 3:10, shells; derivatives = 0)
    @test ao_values(b3) == ao_values(b0)
    @test all(iszero, b3.∇φ)
    b4 = AOBatch{Float64}(bs.nao, 16; derivatives = 0)
    @test size(b4.∇φ) == (0, 0, 0)
    evaluate_aos!(b4, bs, pts, 3:10, shells)
    @test ao_values(b4) == ao_values(b0)
    # An empty point range and an empty shell list.
    evaluate_aos!(b4, bs, pts, 3:2, shells)
    @test b4.npts == 0
    evaluate_aos!(b4, bs, pts, 1:4, Int[])
    @test b4.nφ == 0
end

@testitem "aos: errors" setup = [Fixtures, AOCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Basis: Shell, BasisSet
    using QuantumEngine.DFT: AOBatch, evaluate_aos!
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    pts = AOCheck.random_points(Float64, 6, 4)
    b = AOBatch{Float64}(bs.nao, 4)
    @test_throws "dft: nao must be ≥ 0, got -1" AOBatch{Float64}(-1, 4)
    @test_throws "dft: max_batch must be at least 1, got 0" AOBatch{Float64}(5, 0)
    @test_throws "dft: max_primitives must be at least 1, got 0" AOBatch{Float64}(5, 4; max_primitives = 0)
    @test_throws "dft: derivatives must be 0, 1 or 2, got 3" AOBatch{Float64}(5, 4; derivatives = 3)
    @test_throws "dft: points must have 3 rows indexed from 1" evaluate_aos!(b, bs, zeros(2, 6), 1:4, [1])
    @test_throws "dft: the point range 1:7 is outside the points" evaluate_aos!(b, bs, pts, 1:7, [1])
    @test_throws "dft: the batch holds 4 points but the range has 5" evaluate_aos!(b, bs, pts, 1:5, [1])
    @test_throws "dft: shell 0 is outside the basis of $(length(bs.shells)) shells" evaluate_aos!(b, bs, pts, 1:4, [0])
    @test_throws "dft: the shells hold more than the $(bs.nao) AOs of the batch" evaluate_aos!(b, bs, pts, 1:4, repeat(collect(1:length(bs.shells)), 2))
    b0 = AOBatch{Float64}(bs.nao, 4; derivatives = 0)
    @test_throws "dft: derivatives = 1 needs a batch built with derivatives ≥ 1; this one has 0" evaluate_aos!(b0, bs, pts, 1:4, [1]; derivatives = 1)
    # A shell with 3 primitives into a batch of 2, and a shell of l = 6.
    s3 = Shell([0.0, 0.0, 0.0], 1, 0, [1.0, 2.0, 3.0], [1.0, 1.0, 1.0], 0)
    bs3 = BasisSet([s3], 1, "t")
    @test_throws "dft: shell 1 has 3 primitives but the batch allows 2" evaluate_aos!(AOBatch{Float64}(1, 4; max_primitives = 2), bs3, pts, 1:4, [1])
    s6 = Shell([0.0, 0.0, 0.0], 1, 6, [1.0], [1.0], 0)
    bs6 = BasisSet([s6], 28, "t")
    @test_throws "dft: shell 1 has l = 6; the AO evaluation supports l ≤ 5" evaluate_aos!(AOBatch{Float64}(28, 4), bs6, pts, 1:4, [1])
end

@testitem "aos: kernels hold the StrictMode policy" tags = [:checks] setup = [Fixtures, AOCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Basis: BasisSet
    using QuantumEngine.DFT: DFT, AOBatch, evaluate_aos!, ao_values
    using StrictModeTest: test_signatures, @test_noalloc
    mol = Fixtures.water()
    for T in (Float64, Float32)
        bs = build_basis(mol, "6-31g*", T)
        pts = AOCheck.random_points(T, 6, 5)
        batch = AOBatch{T}(bs.nao, 8)
        shells = collect(1:length(bs.shells))
        @test (@test_noalloc evaluate_aos!(batch, bs, pts, 1:6, shells)) === batch
        @test (@test_noalloc evaluate_aos!(batch, bs, pts, 1:6, shells; derivatives = 0)) === batch
        V = Vector{T}
        sigs = Any[
            (evaluate_aos!, (AOBatch{T}, BasisSet{T}, Matrix{T}, UnitRange{Int}, Vector{Int})),
            (Core.kwcall, (NamedTuple{(:derivatives,), Tuple{Int}}, typeof(evaluate_aos!), AOBatch{T}, BasisSet{T}, Matrix{T}, UnitRange{Int}, Vector{Int})),
            (DFT._ao_radial!, (V, V, V, V, V, V, Int, Int)),
            (DFT._vexp, (T,)),
            (DFT._component_norm, (Type{T}, Int, Int, Int)),
            (DFT.ao_values, (AOBatch{T},)),
            (DFT.ao_gradient, (AOBatch{T}, Int)),
        ]
        @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    end
end

@testitem "aos: the primitive-major form holds the policy" tags = [:checks] setup = [Fixtures, AOCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Basis: BasisSet
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, ao_values
    using StrictModeTest: test_signatures
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "ao_forms.jl"))
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    pts = AOCheck.random_points(Float64, 8, 6)
    shells = collect(1:length(bs.shells))
    a = AOBatch{Float64}(bs.nao, 8)
    b = AOBatch{Float64}(bs.nao, 8)
    evaluate_aos!(a, bs, pts, 1:8, shells)
    AOForms.evaluate!(b, AOForms.Scratch{Float64}(8), bs, pts, 1:8, shells, 1)
    @test maximum(abs, ao_values(a) .- ao_values(b)) <= 1.0e-14
    @test maximum(abs, a.∇φ[1:a.nφ, 1:8, :] .- b.∇φ[1:a.nφ, 1:8, :]) <= 1.0e-13
    sigs = Any[]
    for T in (Float64, Float32)
        Sh = eltype(build_basis(mol, "6-31g*", T).shells)
        push!(
            sigs,
            (AOForms.Scratch{T}, (Int,)),
            (AOForms.radial!, (AOForms.Scratch{T}, Sh, Int, Int, Int)),
            (AOForms.shell!, (AOBatch{T}, AOForms.Scratch{T}, Sh, Matrix{T}, UnitRange{Int}, Int, Int)),
            (AOForms.evaluate!, (AOBatch{T}, AOForms.Scratch{T}, BasisSet{T}, Matrix{T}, UnitRange{Int}, Vector{Int}, Int)),
        )
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    # The `!` functions allocate nothing.
    @test all(f -> f.status === :pass, test_signatures(filter(s -> endswith(string(s[1]), "!"), sigs); guarantees = (:noalloc,)))
end
