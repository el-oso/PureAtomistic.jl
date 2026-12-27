@testitem "array loop vectorizes" begin
    # The IR comes from a child process started with `--check-bounds=auto` and `--code-coverage=none`,
    # the settings of a normal session: `--check-bounds=yes` keeps every
    # bounds check, and under coverage a counter update in the loop body; either prevents the
    # vectorization this item checks.
    script = """
    using PureXC, InteractiveUtils
    Base.JLOptions().check_bounds == 0 || error("the child process does not run with --check-bounds=auto")
    Base.JLOptions().code_coverage == 0 || error("the child process runs with code coverage")
    ρ, σ = rand(64) .+ 0.1, rand(64)
    ρp, σp, τp = rand(2, 64) .+ 0.1, rand(3, 64), rand(2, 64) .+ 0.1
    # The point loops of xc_evaluate!: the dense loop of `Array`s, restricted and polarized, and the
    # loop with checked loads that other arrays (here a view) take, for pbe_x at order 1; the dense
    # restricted loop at order 2 of lda_c_pw, pbe_x and pbe_c; and the dense polarized loop at order 2
    # of pbe_x, b88_x, wb97x_d, wb97m_v and mpw91_x; and the polarized loop at order 1 of zlp_xc, which has
    # Laplacian inputs and does not depend on τ.
    for (loop, f, k, x) in (
            (PureXC._evaluate_points!, pbe_x(), Val(1), (ρ, σ)), (PureXC._evaluate_points!, pbe_x(), Val(1), (ρp, σp)),
            (PureXC._evaluate_points_checked!, pbe_x(), Val(1), (view(ρ, :), σ)),
            (PureXC._evaluate_points!, lda_c_pw(), Val(2), (ρ,)), (PureXC._evaluate_points!, pbe_x(), Val(2), (ρ, σ)),
            (PureXC._evaluate_points!, pbe_c(), Val(2), (ρ, σ)), (PureXC._evaluate_points!, pbe_x(), Val(2), (ρp, σp)),
            (PureXC._evaluate_points!, b88_x(), Val(2), (ρp, σp)),
            (PureXC._laplacian_points!, math_functional(Val(:zlp_xc)), Val(1), (ρp, σp, copy(τp), τp)),
            (PureXC._evaluate_points!, wb97x_d(), Val(2), (ρp, σp)), (PureXC._evaluate_points!, wb97m_v(), Val(2), (ρp, σp, τp)),
            (PureXC._evaluate_points!, mpw91_x(), Val(2), (ρp, σp)),
        )
        out = xc_outputs(f, k, x...)
        code_llvm(stdout, loop, typeof.((out, f, k, x...)); optimize = true, debuginfo = :none)
        println("END OF LOOP")
    end
    # The loop of xc_potential!, for each formula of a potential.
    for (name, m) in ((:tih_xc, 1), (:lb_x, 2), (:bj06_x, 4), (:prhg07_prp10_2d_x, 4)), x in ((ρ, σ, ρ, σ), (ρp, σp, τp, τp))
        code_llvm(stdout, PureXC._potential_points!, typeof.((ρp, math_functional(Val(name)), x[1:m]...)); optimize = true, debuginfo = :none)
        println("END OF LOOP")
    end
    """
    out = read(`$(Base.julia_cmd()) --color=no --check-bounds=auto --code-coverage=none --project=$(Base.active_project()) -e $script`, String)
    irs = split(out, "END OF LOOP")[1:12]
    # `vector.body` is the block the loop vectorizer emits; a vector of doubles (`<2 x double>` on
    # 128-bit SIMD, `<4 x double>` on AVX2) alone also appears when only the SLP vectorizer has
    # combined scalar operations. At order 2 the Taylor operations of
    # PureTaylor must be inlined (`_inlined`): a call to a Julia function in the loop keeps it
    # scalar. mpw91_x (the last loop) tests its points for another form inside the loop: the one call
    # in its function is to `_any_raised`, which runs after the loop, and only where the loop has
    # reported such a point.
    # The two components of vτ of zlp_xc are zero: stored one after the other they become a memset, which keeps the loop scalar.
    for (i, ir) in enumerate(irs)
        @test occursin("vector.body", ir)
        @test occursin(r"<\d+ x double>", ir)
        calls = [m.match for m in eachmatch(r"call [^@\n]*@j_[^(\s]*", ir)]
        @test i == length(irs) ? all(c -> occursin(r"@j__any_raised_\d+$", c), calls) : isempty(calls)
    end
    @test !occursin("llvm.memset", irs[9])
    for ir in split(out, "END OF LOOP")[13:20]
        @test occursin("vector.body", ir)
        @test occursin(r"<\d+ x double>", ir)
        @test !occursin(r"call [^@\n]*@j_", ir)
    end
end

@testitem "dense loop: interleave hint leaves results bit-identical" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    # A `view` input takes the checked loop, which carries no interleave hint.
    for T in (Float64, Float32), polarized in (false, true), f in (lda_x(T), pbe_x(T), pbe_c(T), b88_x(T), lyp_c(T), mpw91_x(T), pbe(T), mpw2plyp(T)), K in 0:2, n in (1, 7, 63, 65, 16385)
        ρ, σ = ArrayFixtures.inputs(T, max(n, 4); polarized)
        ρ = selectdim(ρ, ndims(ρ), 1:n) |> copy
        σ = selectdim(σ, ndims(σ), 1:n) |> copy
        args = ArrayFixtures.call(f, Val(K), ρ, σ)
        out = xc_evaluate!(xc_outputs(args...), args...)
        vargs = (args[1], args[2], map(a -> view(a, axes(a)...), args[3:end])...)
        outv = xc_evaluate!(xc_outputs(vargs...), vargs...)
        # The checked loop and the dense loop of polarized lyp_c at order 2 in Float32 differ in the
        # sign of a zero (-0.0 against 0.0) in `v2rhosigma` at a point whose gradient components are
        # at most 1e-30; adding +0.0 maps -0.0 to 0.0 there and changes no other value.
        signed = polarized && T === Float32 && K == 2 && f isa typeof(lyp_c(T))
        @test all(keys(out)) do nm
            z = signed && nm === :v2rhosigma ? zero(T) : -zero(T)
            isequal(outv[nm] .+ z, out[nm] .+ z)
        end
    end
end

@testitem "vector width and interleave count by instruction-set level" begin
    levels = Base.BinaryPlatforms.arch_march_isa_mapping["x86_64"]
    isa_of(name) = last(p for p in levels if p.first == name).second
    lowest = first(levels).second
    @test PureXC._vector_bits(:aarch64, nothing) == 128
    @test PureXC._vector_bits(:x86_64, lowest) == 128
    @test PureXC._vector_bits(:x86_64, isa_of("avx2")) == 256
    @test PureXC._vector_bits(:x86_64, isa_of("avx512")) == 512
    @test PureXC._vector_bits() in (128, 256, 512)

    ρ = ones(4)
    ρ2 = ones(2, 4)
    f = PureXC.lda_x(Float64)
    k0, k1, k2 = Val(0), Val(1), Val(2)
    # 128-bit vectors: 4 chains at orders 0 and 1, none above.
    @test PureXC._interleave_count(128, f, k0, ρ) === Val(4)
    @test PureXC._interleave_count(128, f, k1, ρ) === Val(4)
    @test PureXC._interleave_count(128, f, k2, ρ) === Val(1)
    # A functional with a count of its own for 128-bit vectors keeps the general one on wider vectors.
    z = PureXC.math_functional(Val(:zlp_lda_xc))
    @test map(k -> PureXC._interleave_count(128, z, k, ρ), (k0, k1, k2)) === (Val(8), Val(8), Val(2))
    @test map(k -> PureXC._interleave_count(512, z, k, ρ), (k0, k1, k2)) === (Val(4), Val(2), Val(1))
    # And those whose loop is faster as emitted on wider vectors, some for Float32 densities only.
    p, s = PureXC.math_functional(Val(:prhg07_2d_x)), PureXC.math_functional(Val(:scanl_x))
    @test map(k -> PureXC._interleave_count(512, p, k, ρ2), (k0, k1)) === (Val(1), Val(2))
    @test map(b -> PureXC._interleave_count(b, p, k0, ρ), (128, 512)) === (Val(4), Val(4))
    @test PureXC._interleave_count(s, k0, ρ2) === Val(4)
    @test PureXC._interleave_count(s, k0, Float32.(ρ2)) === (PureXC._VECTOR_BITS <= 128 ? Val(4) : Val(1))
    # Wider vectors: 4 ÷ (K + 1) for a point functional, at least 1.
    @test PureXC._interleave_count(256, f, k0, ρ) === Val(4)
    @test PureXC._interleave_count(256, f, k1, ρ) === Val(2)
    @test PureXC._interleave_count(512, f, k2, ρ) === Val(1)
    # A composite also divides by the number of density components.
    c = PureXC.pbe(Float64)
    @test PureXC._interleave_count(256, c, k0, ρ) === Val(4)
    @test PureXC._interleave_count(256, c, k0, ρ2) === Val(2)
    @test PureXC._interleave_count(f, k1, ρ) === PureXC._interleave_count(PureXC._VECTOR_BITS, f, k1, ρ)
    # pbe() and tpss() in Float64, polarized at order 1: two chains on 128-bit vectors.
    for x in (PureXC.pbe(Float64), PureXC.tpss(Float64))
        @test PureXC._interleave_count(x, k1, ρ2) === (PureXC._VECTOR_BITS <= 128 ? Val(2) : PureXC._wide_interleave(x, k1, Val(2)))
    end
end

@testitem "interleave macro marks the loop with each count" begin
    loopinfos(e) = e isa Expr ? vcat(e.head === :loopinfo ? [e] : Expr[], reduce(vcat, loopinfos.(e.args); init = Expr[])) : Expr[]
    counts(e) = sort!([last(li.args)[2] for li in loopinfos(e) if last(li.args) isa Tuple])
    ex = macroexpand(PureXC, Meta.parse("PureXC.@interleave count Base.@simd ivdep for i in 1:n; s += i; end"))
    @test counts(ex) == [2, 4, 8]
    @test length(loopinfos(ex)) == 4  # counts 8, 4, 2 and the plain loop
    @test all(li -> li.args[1] === Symbol("julia.simdloop"), loopinfos(ex))

    @eval function interleaved_sum(count, n)
        s = 0
        PureXC.@interleave count Base.@simd ivdep for i in 1:n
            s += i
        end
        return s
    end
    for count in (Val(1), Val(2), Val(4))
        @test interleaved_sum(count, 100) == 5050
    end
end

# `@marked` adds its name to the loop metadata of the `@simd` loop, the name `chunk` also the hint to

# vectorize, and nothing else, and refuses

# a loop without loop metadata.

@testitem "marked macro names the loop" begin
    loopinfos(e) = e isa Expr ? vcat(e.head === :loopinfo ? [e] : Expr[], reduce(vcat, loopinfos.(e.args); init = Expr[])) : Expr[]
    expanded(name) = macroexpand(PureXC, Meta.parse("PureXC.@marked $name Base.@simd ivdep for i in 1:n; s += i; end"))
    plain = macroexpand(PureXC, Meta.parse("Base.@simd ivdep for i in 1:n; s += i; end"))
    base = only(loopinfos(plain)).args
    @test only(loopinfos(expanded("gathered"))).args == [base..., (Symbol("purexc.gathered"),)]
    @test only(loopinfos(expanded("chunk"))).args == [base..., (Symbol("purexc.chunk"),), (Symbol("llvm.loop.vectorize.enable"), true)]
    @test_throws "@marked: no loop metadata in the expansion of the loop" macroexpand(PureXC, Meta.parse("PureXC.@marked chunk for i in 1:n; s += i; end"))
    @eval function marked_sum(n)
        s = 0
        PureXC.@marked chunk Base.@simd ivdep for i in 1:n
            s += i
        end
        return s
    end
    @test marked_sum(100) == 5050
end


# For every shipped functional and composite, every invalid input throws the error of

# `_check_inputs` at the first invalid point, at orders 0 to 2, Float64 and Float32, restricted and

# polarized, with the invalid point first, in the middle, and in the ragged last block of the loop

# (209 points: blocks of 64, the last of 17), and with `Array`, view and `OffsetArray` inputs.

@testitem "array layer allocates nothing on view, OffsetArray and reshape outputs (Float32)" tags = [:checks] setup = [ArrayFixtures, WrappedAlloc] begin
    # The loop does not depend on the number type; the dense calls of both types are proved by the bench cells. pbe_c and lyp_c are the
    # functionals whose seed test differs in Float32.
    WrappedAlloc.check(Float32; functionals = (pbe_c(Float32), lyp_c(Float32)), proof = false)
end
