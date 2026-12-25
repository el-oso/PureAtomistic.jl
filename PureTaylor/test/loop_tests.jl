# The loop forms of the kernels against their unrolled forms, on both sides of `_UNROLL_MAX`. Each
# kernel's unrolled form is reachable at any size as `_<kernel>_unrolled` (the same generated
# expression the kernel uses at or below the threshold) and its loop form as `_<kernel>_loop`.
#
# Every kernel accumulates with `_fma`, which rounds once for the IEEE floats and BigFloat and is
# the plain `x * y + z` for other coefficient types. A loop form and its unrolled form perform the
# same operations in the same order and agree exactly (`==`).
@testmodule LoopCases begin
    using PureTaylor
    using Test
    const P = PureTaylor

    # A series over the variables of `mask`, with coefficients of mixed sign and size.
    function series(::Val{N}, ::Val{K}, ::Type{T}, mask, shift) where {N, K, T}
        s = constant(Val(N), Val(K), T(shift))
        for i in 1:N
            isodd(mask >> (i - 1)) || continue
            s = s + variable(Val(N), Val(K), Val(i), T(3 + i) / 10, T(-1)^i * T(5 + i) / 9)
        end
        return exp(s) - inv(s + 2)
    end

    # (N, K, mask of a, mask of b): L = 7, 35, 56, 84 and 120 at or below the threshold (126); 165,
    # 165 and 252 above it.
    const CASES = (
        (1, 6, 1, 1), (3, 4, 3, 6), (5, 3, 31, 7), (3, 6, 7, 7), (3, 7, 5, 7),
        (3, 8, 7, 3), (3, 8, 6, 7), (5, 5, 31, 31),
    )

    # L = 286, for the :exhaustive item: its unrolled quotient alone compiles for about a minute.
    const LARGE = (3, 10, 6, 7)

    # The loop forms of the series of a case against their unrolled forms: the sum, the scaling, the
    # derivatives, the coefficients and the literal powers; the product; the quotient; compose.
    function test_kernels(::Type{T}, (N, K, m1, m2)) where {T}
        a = series(Val(N), Val(K), T, m1, 0.4); b = series(Val(N), Val(K), T, m2, -0.3)
        for sgn in (1, -1)
            x, y = P._addsub_loop(a, b, Val(sgn)), P._addsub_unrolled(a, b, Val(sgn))
            @test typeof(x) == typeof(y)
            @test x.c == y.c                                         # exact: the same operations
        end
        for D in (0, 1, K), r in (T(-2.5), T(Inf))
            # isequal: an infinite r gives NaN where a coefficient is zero, in both forms alike.
            @test isequal(P._scale_from_loop(a, r, D).c, P._scale_from_unrolled(a, r, Val(D)).c)
        end
        invscale = ntuple(i -> T(i + 1) / 3, Val(N))
        @test P._derivatives_loop(a, invscale) == P._derivatives_unrolled(a, invscale)  # exact
        for α in P.multi_indices(Val(N), Val(K))
            @test P._coefficient_loop(a, α) == P._coefficient_unrolled(a, α)              # exact: a copy
        end
        @test P._coefficient_loop(a, ntuple(_ -> K + 1, Val(N))) == zero(T)
        # The loop forms of `literal_pow` and of `compose` without products (K = 0) call the
        # same product kernel as their unrolled forms where they are used, above the threshold.
        if P._use_loop(length(a.c))
            for n in (2, 3, 5, -3)
                @test P._literal_pow_loop(a, Val(n)).c == P._literal_pow_unrolled(^, a, Val(n)).c  # exact
            end
        end
        return nothing
    end

    function test_product(::Type{T}, (N, K, m1, m2)) where {T}
        a = series(Val(N), Val(K), T, m1, 0.4); b = series(Val(N), Val(K), T, m2, -0.3)
        for (skip0, D) in ((false, K), (true, K), (true, max(K - 2, 0)))
            x = P._mul_loop(a, b, skip0, D)
            y = P._mul_unrolled(a, b, Val(skip0), Val(D))
            @test typeof(x) == typeof(y)
            @test x.c == y.c
        end
        return nothing
    end

    function test_division(::Type{T}, (N, K, m1, m2)) where {T}
        a = series(Val(N), Val(K), T, m1, 0.4); b = series(Val(N), Val(K), T, m2, -0.3)
        x, y = P._div_loop(a, b), P._div_unrolled(a, b)
        @test typeof(x) == typeof(y)
        @test x.c == y.c
        return nothing
    end

    function test_compose(::Type{T}, (N, K, m1, _)) where {T}
        a = series(Val(N), Val(K), T, m1, 0.4)
        d = ntuple(i -> T(-1)^i * T(7) / (i + 2), Val(K + 1))
        s = T(-0.8)
        x, y = P._compose_loop(a, d, s), P._compose_unrolled(a, d, s)
        @test typeof(x) == typeof(y)
        @test x.c == y.c
        return nothing
    end

end

@testitem "loop kernels equal the unrolled kernels" setup = [LoopCases] begin
    using PureTaylor
    using .LoopCases: P, CASES, test_kernels
    for T in (Float64, Float32), case in CASES
        test_kernels(T, case)
    end
    # The recurrence, below and above the threshold (K + 1 = 7 and 151).
    for T in (Float64, Float32), K in (6, 150)
        g = (b, k) -> b * (T(0.3) - T(k - 1)) / T(k)
        @test P._loop_recurrence(g, T(1.3), Val(K + 1)) == P._recurrence_unrolled(g, T(1.3), Val(K))
    end
    # compose at K = 0 has no product.
    a0 = constant(Val(3), Val(0), 2.0)
    @test P._compose_loop(a0, (5.0,), 0.5) == P._compose_unrolled(a0, (5.0,), 0.5)
end

# Oracle: the unrolled product, exact.
@testitem "loop product equals the unrolled product" setup = [LoopCases] begin
    using .LoopCases: CASES, test_product
    for T in (Float64, Float32), case in CASES
        test_product(T, case)
    end
end

# Oracle: the unrolled compose, exact.
@testitem "loop compose equals the unrolled compose" setup = [LoopCases] begin
    using .LoopCases: CASES, test_compose
    for T in (Float64, Float32), case in CASES
        test_compose(T, case)
    end
end

# Oracle: the unrolled substitute, exact.
@testitem "loop substitute equals the unrolled substitute" setup = [LoopCases] begin
    using PureTaylor
    using .LoopCases: P
    for T in (Float64, Float32), K in (2, 3, 4, 6)
        x = variable(Val(3), Val(K), Val(1), T(0.7)); y = variable(Val(3), Val(K), Val(2), T(0.2))
        z = variable(Val(3), Val(K), Val(3), T(1.3))
        E = exp(x * y) + log(z) * x - y * y * z
        v = ntuple(i -> variable(Val(5), Val(K), Val(i), T(i) / 4 + T(0.1)), Val(5))
        # u over the masks 0b00011, 0b00011 and 0b11100, as in polarized pbe_c; then with a plain
        # number and a u element whose variable E does not use.
        for u in ((v[1] + v[2], (v[1] - v[2]) / (v[1] + v[2]), v[3] + 2 * v[4] + v[5]), (v[1] * v[5], T(0.3), v[2] + v[3]))
            r1, r2 = P._substitute_loop(E, u), P._substitute_unrolled(E, u)
            @test typeof(r1) == typeof(r2)
            @test r1.c == r2.c
        end
    end
end

# Both forms with a coefficient type that is not isbits, above the threshold: the loop forms then
# build their tuples through a Vector. Exact in Rational{BigInt}.
@testitem "loop kernels with Rational{BigInt} coefficients (exact)" setup = [LoopCases] begin
    using PureTaylor
    using .LoopCases: P
    R = Rational{BigInt}
    x = variable(Val(3), Val(8), Val(1), R(1, 3)); y = variable(Val(3), Val(8), Val(2), R(2)); z = variable(Val(3), Val(8), Val(3), R(-1, 2))
    a = (x + y * z + 1)^2; b = x * z - y + R(5, 7)
    @test P._use_loop(length(a.c))
    # All exact: Rational{BigInt}.
    @test (a * b).c == P._mul_unrolled(a, b, Val(false), Val(8)).c
    @test (a + b).c == P._addsub_unrolled(a, b, Val(1)).c
    d = ntuple(k -> isodd(k) ? inv(value(b)) : -inv(value(b)), Val(9))
    @test inv(b).c == P._compose_unrolled(b, d, inv(value(b))).c
    @test (a^3).c == P._literal_pow_unrolled(^, a, Val(3)).c
    @test derivatives(a, (R(1), R(2), R(3))) == P._derivatives_unrolled(a, (R(1), R(2), R(3)))
    @test P.coefficient(a, (1, 1, 1)) == P._coefficient_unrolled(a, (1, 1, 1))
    @test P._scale_from(a, R(3), Val(2)).c == P._scale_from_unrolled(a, R(3), Val(2)).c
    g = (q, k) -> q * (R(1, 3) - (k - 1)) / k
    @test P._recurrence(g, R(1), Val(139)) == P._recurrence_unrolled(g, R(1), Val(139))
    u = (x * y + z, R(2), y - z)
    @test substitute(b * a, u).c == P._substitute_unrolled(b * a, u).c
end

# Below the threshold each kernel is its unrolled form: the same lowered code. Above it, the kernel
# is its loop form, and `substitute` is not inlined.
@testitem "kernels switch to the loop form above the threshold" setup = [LoopCases] begin
    using PureTaylor
    using .LoopCases: P, series
    lowered(f, types) = only(code_lowered(f, types))
    @test P._UNROLL_MAX == 126
    small = series(Val(5), Val(2), Float64, 31, 0.4)                 # L = 21, the largest PureXC
    big = series(Val(5), Val(4), Float64, 31, 0.4)                   # uses at order 2; and L = 126
    above = series(Val(3), Val(8), Float64, 7, 0.4)                  # L = 165
    same(f, g, types, gtypes = types) = lowered(f, types).code == lowered(g, gtypes).code
    for (a, K) in ((small, 2), (big, 4))
        A = typeof(a)
        @test same(P.mul_truncated, P._mul_unrolled, (A, A, Val{false}, Val{2}))
        @test same(P._addsub, P._addsub_unrolled, (A, A, Val{1}))
        @test same(P.compose, P._compose_unrolled, (A, NTuple{K + 1, Float64}, Float64))
        @test same(Base.literal_pow, P._literal_pow_unrolled, (typeof(^), A, Val{3}))
        @test same(P.coefficient, P._coefficient_unrolled, (A, NTuple{5, Int}))
        @test same(P._derivatives, P._derivatives_unrolled, (A, NTuple{5, Float64}))
        @test same(P._scale_from, P._scale_from_unrolled, (A, Float64, Val{2}))
        @test same(P._div, P._div_unrolled, (A, A))
        U = Tuple{A, A, A, A, A}
        @test same(substitute, P._substitute_unrolled, (A, U))
        @test lowered(substitute, (A, U)).inlining == 1                           # inline
    end
    @test same(P._recurrence, P._recurrence_unrolled, (typeof(+), Float64, Val{125}))
    # Above the threshold: the same call as the loop form, so exact.
    @test (above * above).c == P._mul_loop(above, above, false, 8).c
    @test (above + above).c == P._addsub_loop(above, above, Val(1)).c
    r = inv(value(above))
    d = ntuple(k -> isodd(k) ? r : -r, Val(9))
    @test P.compose(above, d, r).c == P._compose_loop(above, d, r).c
    @test inv(above).c == P._div_loop(one(above), above).c
    @test (above / (above + 1)).c == P._div_loop(above, above + 1).c
    @test (above^3).c == P._literal_pow_loop(above, Val(3)).c
    E = series(Val(2), Val(8), Float64, 3, 0.1)
    u = (above, above)
    @test substitute(E, u).c == P._substitute_loop(E, u).c
    @test lowered(substitute, (typeof(E), typeof(u))).inlining == 2                 # noinline
    g = (q, k) -> q / k
    @test P._recurrence(g, 1.0, Val(126)) == P._loop_recurrence(g, 1.0, Val(127))
end

# A coefficient type that is not `isbits` unrolls only up to `_UNROLL_MAX_BOXED` coefficients: its
# kernels are the loop forms, and agree exactly with the unrolled forms, from the first size above
# it; an `isbits` type is unchanged.
@testitem "kernels of a boxed coefficient type switch to the loop form at a lower size" setup = [LoopCases] begin
    using PureTaylor
    using .LoopCases: P, series
    lowered(f, types) = only(code_lowered(f, types))
    same(f, g, types) = lowered(f, types).code == lowered(g, types).code
    @test P._UNROLL_MAX_BOXED == 10
    @test !P._use_loop(10, BigFloat) && P._use_loop(11, BigFloat)
    @test !P._use_loop(126, Float64) && P._use_loop(127, Float64) && !P._use_loop(126, Float32)
    @test P._use_loop(35, BigFloat) && !P._use_loop(35, Float64) && P._use_loop(35, Rational{BigInt})
    setprecision(BigFloat, 128) do
        small = series(Val(2), Val(2), BigFloat, 3, 0.4)                       # L = 6
        mid = series(Val(3), Val(4), BigFloat, 7, 0.4)                         # L = 35
        A, B = typeof(small), typeof(mid)
        @test same(P.mul_truncated, P._mul_unrolled, (A, A, Val{false}, Val{2}))
        @test same(P._addsub, P._addsub_unrolled, (A, A, Val{1}))
        @test same(P._div, P._div_unrolled, (A, A))
        @test !same(P.mul_truncated, P._mul_unrolled, (B, B, Val{false}, Val{4}))
        @test !same(P._addsub, P._addsub_unrolled, (B, B, Val{1}))
        @test !same(P._div, P._div_unrolled, (B, B))
        @test (mid * mid).c == P._mul_loop(mid, mid, false, 4).c
        @test (mid * mid).c == P._mul_unrolled(mid, mid, Val(false), Val(4)).c      # exact: the same operations
        @test (mid + mid).c == P._addsub_unrolled(mid, mid, Val(1)).c
        @test inv(mid).c == P._div_unrolled(one(mid), mid).c
    end
end

# Oracle: the unrolled division, exact.
@testitem "loop division equals the unrolled division" setup = [LoopCases] begin
    using .LoopCases: CASES, test_division
    for T in (Float64, Float32), case in CASES
        test_division(T, case)
    end
end

# The items above at L = 286. The quotient runs in Float64 only: each element type compiles the
# unrolled quotient for about a minute, and the loop quotient of both is the same generated code.
@testitem "loop forms equal the unrolled forms at 286 coefficients" tags = [:exhaustive] setup = [LoopCases] begin
    using .LoopCases: LARGE, test_kernels, test_product, test_division, test_compose
    for T in (Float64, Float32), test in (test_kernels, test_product, test_compose)
        test(T, LARGE)
    end
    test_division(Float64, LARGE)
end

# Products whose factors have blocks of exact zeros take other paths in the loop form: the linear
# factor of `_mul_linear!`, and the segments that `_skip_mask` leaves out, with the chains formed
# again where a sum is -0 (`_chain_steps`). Oracle: the unrolled product, bit for bit (`===` on each
# coefficient, so that the sign of a zero and a NaN count): zeros of either sign, blocks of one sign
# and of mixed signs, an infinity, and `compose` of a linear series with non-finite coefficients.
@testitem "loop product with sparse factors equals the unrolled product" setup = [LoopCases] begin
    using PureTaylor, Random
    using .LoopCases: P, series
    same(x, y) = all(i -> x[i] === y[i], eachindex(x, y))
    N, K, M = 3, 8, 7
    # A series with the blocks of the degrees in `zeros` set to zeros; signs by `mode`: 1 mixed,
    # 2 zeros +0 and values positive (and some other coefficients +0), 3 zeros -0 and values
    # negative, 4 zeros +0 and values of mixed sign.
    function sparse(::Type{T}, zeros, mode, rng) where {T}
        idx = P.stored_indices(Val(N), Val(K), Val(M))
        z() = mode == 1 ? (rand(rng, Bool) ? zero(T) : -zero(T)) : mode == 3 ? -zero(T) : zero(T)
        v() = mode == 3 ? -T(rand(rng) + 0.1) : mode == 2 ? T(rand(rng) + 0.1) : T(randn(rng))
        c = ntuple(j -> sum(idx[j]) in zeros ? z() : mode == 2 && rand(rng) < 0.3 ? zero(T) : v(), Val(length(idx)))
        return Taylor{N, K, M, T, length(idx)}(c)
    end
    for T in (Float64, Float32)
        rng = Xoshiro(7)
        s = sum(ntuple(i -> variable(Val(N), Val(K), Val(i), T(1 + i / 10)), Val(N)))
        d = series(Val(N), Val(K), T, M, 0.4)
        dinf = typeof(d)(ntuple(i -> i == 2 ? T(Inf) : d.c[i], Val(length(d.c))))
        pairs = Any[(d, s), (s, d), (s, s), (s * s, d), (d, s - value(s)), (dinf, s), (s, dinf), (dinf, s * s)]
        for mode in 1:4, za in ((), (0,), (0, 2, 3), Tuple(2:K), (1,)), zb in ((0,), Tuple(3:K))
            push!(pairs, (sparse(T, za, mode, rng), sparse(T, zb, rand(rng, 1:4), rng)))
        end
        for (a, b) in pairs, (skip0, D) in ((false, K), (true, K), (true, K - 2))
            @test same(P._mul_loop(a, b, skip0, D).c, P._mul_unrolled(a, b, Val(skip0), Val(D)).c)
        end
        for dd in (ntuple(i -> T(-1)^i * T(7) / (i + 2), Val(K + 1)), ntuple(i -> i == 4 ? T(Inf) : T(i), Val(K + 1)), ntuple(i -> i == 3 ? T(NaN) : T(i), Val(K + 1)))
            @test same(P._compose_loop(s, dd, T(-0.8)).c, P._compose_unrolled(s, dd, T(-0.8)).c)
        end
        @test same(P._compose_loop(dinf - value(d), ntuple(i -> T(i), Val(K + 1)), T(0.5)).c, P._compose_unrolled(dinf - value(d), ntuple(i -> T(i), Val(K + 1)), T(0.5)).c)
    end
end

# A product with a zero value: x (a variable at 0) times a positive y, and that times y again. The
# zero coefficients have the sign of the unrolled chain (+0), at 56 coefficients (unrolled) and 165
# (loop form), and `inv` of the product has value +Inf.
@testitem "products with a zero value keep the sign of the unrolled chain" setup = [LoopCases] begin
    using PureTaylor
    using .LoopCases: P
    same(x, y) = all(i -> isequal(x[i], y[i]), eachindex(x, y))
    for K in (5, 8)
        x = variable(Val(3), Val(K), Val(1), 0.0)
        s = sum(ntuple(i -> variable(Val(3), Val(K), Val(i), 1.0 + i / 10), Val(3)))
        y = s * s + 1
        xy = x * y
        @test same(xy.c, P._mul_unrolled(x, y, Val(false), Val(K)).c)
        xyy = xy * y
        @test same(xyy.c, P._mul_unrolled(xy, y, Val(false), Val(K)).c)
        @test !signbit(value(xyy))
        @test value(inv(xyy)) === Inf
        @test same(inv(xyy).c, P._div_unrolled(one(xyy), xyy).c)
    end
end

# The loop kernels read their tables without bounds checks (outside `--check-bounds=yes`); every
# position a table holds must lie within the series it indexes.
@testitem "loop tables hold positions within their series" setup = [LoopCases] begin
    using PureTaylor
    using .LoopCases: P
    decode(p::P._TwoPairs) = (P._pair(p.w % UInt32), P._pair((p.w >> 32) % UInt32))
    decode(p::Unsigned) = (P._pair(p),)
    pairs(plan) = reduce(vcat, [collect(decode(p)) for p in plan.pairs])
    len(N, K, M) = length(P.stored_indices(Val(N), Val(K), Val(M)))
    for (N, K, M1, M2) in ((3, 8, 7, 3), (5, 5, 31, 31), (5, 6, 31, 7), (3, 10, 6, 7), (5, 4, 5, 26), (1, 130, 1, 1))
        L1, L2, L = len(N, K, M1), len(N, K, M2), len(N, K, M1 | M2)
        plan = P._chain_plan(Val(N), Val(K), Val(M1), Val(M2))
        ps = pairs(plan)
        @test all(((i, k),) -> 1 <= i <= L1 && 1 <= k <= L2, ps)
        @test all(j -> 1 <= j <= L, plan.out)
        # The steps of the groups, from `seg`, cover the pairs exactly.
        r, steps = 1, 0
        for e in plan.deg
            steps += plan.seg[r + e + 1]
            r += e + 2
        end
        @test length(ps) == P._lanes(plan) * steps
        if M1 == M2
            # With `rows`, the reads at k′ + V, V ≤ K - 1, lie within the versions.
            size = P._version_size(Val(N), Val(K), Val(M1))
            @test all(((i, k),) -> 1 <= i <= L1 && k >= 1 && k + K - 1 <= size, pairs(P._chain_plan(Val(N), Val(K), Val(M1), Val(M2), Val(true))))
        end
        shift = P._shift_plan(Val(N), Val(K), Val(M1), Val(M2))
        @test all(p -> ((j, i) = P._pair(p); 1 <= j <= L && 1 <= i <= L1), shift.pairs)
        if iszero(M1 & M2)
            @test all(p -> ((i, k) = P._pair(p); 1 <= i <= L1 && 1 <= k <= L2), P._outer_plan(Val(N), Val(K), Val(M1), Val(M2)))
        end
    end
end

# Above the threshold, `log` and `log1p` solve a·L' = a' instead of composing their series (see
# `_log_loop`). Oracle: the composed series in 512-bit BigFloat, which the BigFloat loop matches to
# its rounding; in Float64, every coefficient within 100 eps of the largest coefficient of the
# oracle.
@testitem "loop log and log1p agree with the composed series" setup = [LoopCases] begin
    using PureTaylor
    using .LoopCases: P, series
    composed(a::Taylor{N, K, M, T}, v, y) where {N, K, M, T} =
        P.compose(a, ntuple(i -> i == 1 ? v : (iseven(i) ? one(T) : -one(T)) / T(i - 1), Val(K + 1)), inv(y))
    tobig(a::Taylor{N, K, M, T, L}) where {N, K, M, T, L} = Taylor{N, K, M, BigFloat, L}(BigFloat.(a.c))
    setprecision(BigFloat, 512) do
        x = sum(ntuple(i -> variable(Val(5), Val(6), Val(i), 1.0 + i / 10), Val(5)))   # linear
        for a in (series(Val(3), Val(8), Float64, 7, 0.4), series(Val(5), Val(5), Float64, 31, 0.4), series(Val(3), Val(10), Float64, 7, 0.4) + 2, x)
            @test P._use_loop(length(a.c))
            b = tobig(a)
            for (f, ref) in ((log, composed(b, log(value(b)), value(b))), (log1p, composed(b, log1p(value(b)), 1 + value(b))))
                scale = maximum(abs, ref.c)
                @test maximum(abs, f(b).c .- ref.c) <= 1.0e-140 * scale
                @test maximum(abs, BigFloat.(f(a).c) .- ref.c) <= 100 * eps() * scale
            end
            # The same coefficients from the value of `fast_log`, which differs in the value only.
            @test fast_log(a).c[2:end] == log(a).c[2:end]
        end
    end
end

# The recurrence of `_log_loop` leaves out the products of a zero block of a with a finite block of
# u. Oracle: the same recurrence with every product, in the order of the chains, bit for bit
# (`isequal`), on series with blocks of zeros and an infinity or a NaN.
@testitem "loop log equals its recurrence with every product" setup = [LoopCases] begin
    using PureTaylor
    using .LoopCases: P
    function recurrence(a::Taylor{N, K, M, T, L}, y) where {N, K, M, T, L}
        idx = P.stored_indices(Val(N), Val(K), Val(M))
        pos = Dict(α => j for (j, α) in enumerate(idx))
        u, c = zeros(T, L), zeros(T, L)
        for (j, α) in enumerate(idx)
            k = sum(α)
            iszero(k) && continue
            acc = -zero(T)
            for (i, β) in enumerate(idx)
                i > 1 && all(β .<= α) && (acc = P._fma(a.c[i], u[pos[α .- β]], acc))
            end
            u[j] = (T(k) * a.c[j] - acc) / y
            c[j] = u[j] / T(k)
        end
        return c
    end
    s = sum(ntuple(i -> variable(Val(3), Val(8), Val(i), 1.0 + i / 10), Val(3)))
    with(a, j, x) = typeof(a)(ntuple(i -> i == j ? x : a.c[i], Val(length(a.c))))
    for a in (s, with(s, 2, Inf), with(s, 3, NaN), with(s * s, 5, -Inf), with(s, 1, 0.0))
        c = recurrence(a, value(a))
        @test all(j -> isequal(log(a).c[j], c[j]), 2:length(c))
    end
end
