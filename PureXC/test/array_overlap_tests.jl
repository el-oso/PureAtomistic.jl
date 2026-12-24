@testitem "pbe equals the sum of its terms" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    for T in (Float64, Float32), polarized in (false, true), K in 0:3
        f = pbe(T)
        S = PureXC._evaluation_type(f, T, Val(K))
        x, c = PureXC._functional_in(pbe_x(T), T, S), PureXC._functional_in(pbe_c(T), T, S)
        ρ, σ = ArrayFixtures.inputs(T, 20; polarized)
        out = xc_evaluate!(xc_outputs(f, Val(K), ρ, σ), f, Val(K), ρ, σ)
        ox = xc_evaluate!(xc_outputs(x, Val(K), ρ, σ), x, Val(K), ρ, σ)
        oc = xc_evaluate!(xc_outputs(c, Val(K), ρ, σ), c, Val(K), ρ, σ)
        for n in keys(out)
            @test out[n] == T.(ox[n] + oc[n])
        end
        i = 7
        pρ = polarized ? Tuple(ρ[:, i]) : ρ[i]
        pσ = polarized ? Tuple(σ[:, i]) : σ[i]
        @test energy_density(f, pρ, pσ) == energy_density(pbe_x(T), pρ, pσ) + energy_density(pbe_c(T), pρ, pσ)
    end
    # Weights scale the terms.
    f = XC(((2, pbe_x()), (0.5, pbe_c())))
    @test xc_derivatives(f, Val(1), 0.3, 0.02).vrho == 2 * xc_derivatives(pbe_x(), Val(1), 0.3, 0.02).vrho + 0.5 * xc_derivatives(pbe_c(), Val(1), 0.3, 0.02).vrho
    @test PureXC.family(f) == :gga && PureXC.kind(f) == :exchange_correlation
    # A sum of an LDA and a GGA is a GGA. Oracle: the two terms, the LDA at ρ alone. Bound (b):
    # 2·eps(Float64) relative to |w₁·r₁| + |w₂·r₂|, c = 1 and m = 2 terms (one rounding of the sum,
    # the weights 1 exact); a σ field is pbe_c's alone.
    m = XC(((1, lda_x()), (1, pbe_c())))
    @test PureXC.family(m) === :gga
    for (ρ, σ) in ((0.3, 0.02), ((0.3, 0.1), (0.02, 0.005, 0.01))), K in 0:3
        r = xc_derivatives(m, Val(K), ρ, σ)
        l, c = xc_derivatives(lda_x(), Val(K), ρ), xc_derivatives(pbe_c(), Val(K), ρ, σ)
        for n in keys(r)
            a = n in keys(l) ? l[n] : zero.(c[n])
            @test all(abs.(big.(r[n]) .- (big.(a) .+ big.(c[n]))) .<= 2 * eps(Float64) .* (abs.(big.(a)) .+ abs.(big.(c[n]))))
        end
    end
    @test_throws "at least one term" XC(())
    @test_throws "xc: ρ" xc_derivatives(pbe(), Val(1), -1.0, 0.1)
end

# The terms are summed in their evaluation type and each output is rounded once. pbe(Float32) at

# order 4 is evaluated in Float64 (above `_float32_max_order`); at (1f-10, 8.247848f-32) the terms

# of v4rho3sigma round to +Inf32 (pbe_x) and -Inf32 (pbe_c), while their sum is -5.96e36. Oracle:

# the default pbe in BigFloat (256 bits) with the Float32 thresholds, `PureXC._widened`, the function

# pbe(Float32) evaluates at order 4. Bound (c): eps(Float32) relative, measured 0.15 eps(Float32). Every other output is finite, or the infinity of the sign of its

# exact value where that exceeds floatmax(Float32).

@testitem "pbe(Float32) sums its terms before rounding" begin
    ρ, σ = 1.0f-10, 8.247848f-32
    r = xc_derivatives(pbe(Float32), Val(4), ρ, σ)
    @test xc_derivatives(pbe_x(Float32), Val(4), ρ, σ).v4rho3sigma == Inf32
    @test xc_derivatives(pbe_c(Float32), Val(4), ρ, σ).v4rho3sigma == -Inf32
    b = setprecision(BigFloat, 256) do
        PureXC._xc_derivatives_unchecked(PureXC._widened(pbe(Float32), BigFloat), Val(4), big(ρ), big(σ))
    end
    @test isfinite(r.v4rho3sigma)
    @test abs(big(r.v4rho3sigma) - b.v4rho3sigma) <= eps(Float32) * abs(b.v4rho3sigma)
    for n in keys(r)
        g, w = getfield(r, n), getfield(b, n)
        @test abs(w) <= floatmax(Float32) ? isfinite(g) : (isinf(g) && sign(g) == sign(w))
    end
end

# pbe(Float32) above its `_float32_max_order`, 0, evaluates pbe_x and pbe_c in Float64 and rounds

# each output once. Called alone at order 3, pbe_x(Float32) is evaluated in Float32 and

# pbe_c(Float32) in Float64 and rounded once (their `_float32_max_order`, 3 and 1); at the entries

# `order3_entries` counts the Float32 sum of the two is NaN, or an infinity where the exact value fits:

# on the Libxc oracle grid (`test/libxc/grid.jl`) in Float32, 823 entries (restricted) and 8986

# (polarized). Oracle: the default pbe in BigFloat (256 bits) with the Float32 thresholds,

# `PureXC._widened(pbe(Float32), BigFloat)`, the function pbe(Float32) evaluates above order 0. Bound: every such

# entry of pbe(Float32) is consistent, and within eps(Float32) relative after floatmin(Float32)

# absolute (one rounding is eps(Float32)/2); measured 0.47 (restricted) and 0.41 (polarized).

@testmodule Order3Fixtures begin
    using PureXC
    include(joinpath(pkgdir(PureXC), "test", "libxc", "grid.jl"))

    components(x) = x isa Tuple ? x : (x,)
    to_float32(p) = map(x -> x isa Tuple ? map(Float32, x) : Float32(x), p)
    to_big(p) = map(x -> x isa Tuple ? map(big, x) : big(x), p)

    # An output g is consistent with its exact value w when it is finite and w fits in Float32, or
    # is the infinity of the sign of w where |w| exceeds floatmax(Float32).
    consistent(g, w) = isfinite(g) ? abs(w) <= floatmax(Float32) : (isinf(g) && abs(w) > floatmax(Float32) && sign(g) == sign(w))

    # Over the Float32 grid points `pts` accepted at order 3, the entries at which the Float32 sum
    # of the outputs of pbe_x(Float32) and pbe_c(Float32), each called alone, is not consistent with the
    # exact value of pbe(Float32). Returns their number, the number of those entries at which
    # pbe(Float32) is not consistent, and the largest error of pbe(Float32) there,
    # max(|g − w| − floatmin(Float32), 0)/(eps(Float32)·|w|), over its finite entries.
    function order3_entries(pts)
        f, fx, fc = pbe(Float32), pbe_x(Float32), pbe_c(Float32)
        fb = PureXC._widened(f, BigFloat)
        n, bad, worst = 0, 0, 0.0
        for q in pts
            PureXC._inputs_ok(f, Val(3), q...) || continue
            r, rx, rc = xc_derivatives(f, Val(3), q...), xc_derivatives(fx, Val(3), q...), xc_derivatives(fc, Val(3), q...)
            b = setprecision(BigFloat, 256) do
                PureXC._xc_derivatives_unchecked(fb, Val(3), to_big(q)...)
            end
            for name in keys(r)
                g, gx, gc, w = map(components ∘ Base.Fix2(getfield, name), (r, rx, rc, b))
                for i in eachindex(w, g, gx, gc)
                    consistent(gx[i] + gc[i], w[i]) && continue
                    n += 1
                    consistent(g[i], w[i]) || (bad += 1)
                    isfinite(g[i]) || continue
                    d = max(abs(big(g[i]) - w[i]) - big(floatmin(Float32)), 0)
                    worst = max(worst, Float64(d / (big(eps(Float32)) * abs(w[i]))))
                end
            end
        end
        return (; n, bad, worst)
    end
end

# Every fourth grid point: 209 entries (restricted) and 2252 (polarized).

@testitem "pbe(Float32) at order 3 sums its terms in Float64" setup = [Order3Fixtures] begin
    using .Order3Fixtures
    for (spin, count) in ((:restricted, 209), (:polarized, 2252))
        pts = map(Order3Fixtures.to_float32, Order3Fixtures.grid_points(:gga, spin))[begin:4:end]
        r = Order3Fixtures.order3_entries(pts)
        @test r.n == count
        @test r.bad == 0
        @test r.worst <= 1
    end
end

@testitem "pbe(Float32) at order 3 on the whole grid" tags = [:exhaustive] setup = [Order3Fixtures] begin
    using .Order3Fixtures
    for (spin, count) in ((:restricted, 823), (:polarized, 8986))
        r = Order3Fixtures.order3_entries(map(Order3Fixtures.to_float32, Order3Fixtures.grid_points(:gga, spin)))
        @test r.n == count
        @test r.bad == 0
        @test r.worst <= 1
    end
end

# Polarized pbe_c flags the points where rule 4 replaces the factor of the smaller channel and H

# takes its split form (y ≤ 1, X > 1) at the default seeds from order 3, and the array layer

# evaluates them again in that form (`_pbe_c_rule4_split`): among ordinary points, full

# polarization in either channel at n = 1e70 and t² ≈ 1e10 (Float64) and at n = 1 and t² ≈ 1

# (Float32), at orders 1 to 4, equal to the point calls exactly. `pbe`, which sums pbe_x and pbe_c,

# likewise.

@testitem "array layer rejects outputs that share memory" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    msg = "xc: an output shares memory with an input or another output"
    n = 64
    # Two Arrays over one buffer at different offsets: ρ is its first n numbers and vrho the n numbers
    # from n ÷ 2 on. Every number is 42.0, a valid density and the sentinel of the outputs.
    for f in (lda_x(), pbe_x())
        buf = fill(42.0, 2n)
        σ = fill(0.5, n)
        e = fill(42.0, 1, n)
        GC.@preserve buf begin
            ρ = unsafe_wrap(Array, pointer(buf), n)
            vrho = unsafe_wrap(Array, pointer(buf, n ÷ 2 + 1), (1, n))
            args = ArrayFixtures.call(f, Val(1), ρ, σ)
            out = merge(xc_outputs(args...), (; e, vrho))
            map(a -> fill!(a, 42.0), out)
            @test_throws msg xc_evaluate!(out, args...)
            @test all(a -> all(==(42.0), a), out)
            @test all(==(42.0), buf)
            # Two outputs over the buffer at different offsets, the input apart.
            ρs = fill(0.3, n)
            args = ArrayFixtures.call(f, Val(1), ρs, σ)
            e2 = unsafe_wrap(Array, pointer(buf, 3), (1, n))
            out = merge(xc_outputs(args...), (; e = e2, vrho))
            map(a -> fill!(a, 42.0), out)
            @test_throws msg xc_evaluate!(out, args...)
            @test all(a -> all(==(42.0), a), out)
        end
    end
    for f in (lda_x(), pbe_c(), pbe()), polarized in (false, true)
        ρ, σ = ArrayFixtures.inputs(Float64, 12; polarized)
        args = ArrayFixtures.call(f, Val(1), ρ, σ)
        out = map(a -> fill!(a, 42.0), xc_outputs(args...))
        # An output that is an input (polarized) or shares its memory through `reshape` (restricted).
        same = merge(out, (; vrho = polarized ? ρ : reshape(ρ, 1, :)))
        ρ0 = copy(ρ)
        @test_throws msg xc_evaluate!(same, args...)
        @test ρ == ρ0
        @test all(a -> all(==(42.0), a), out)
        # Two outputs that are one array, and two overlapping views of one matrix.
        twice = merge(out, (; e = polarized ? view(out.vrho, 1:1, :) : out.vrho))
        @test_throws msg xc_evaluate!(twice, args...)
        if polarized
            M = fill(42.0, 3, 12)
            views = merge(out, (; e = view(M, 2:2, :), vrho = view(M, 1:2, :)))
            @test_throws msg xc_evaluate!(views, args...)
            @test all(==(42.0), M)
        end
        @test all(a -> all(==(42.0), a), out)
    end
end

@testitem "array layer rejects outputs that share memory through wrappers" begin
    using OffsetArrays
    msg = "xc: an output shares memory with an input or another output"
    n = 64
    # Every number is 42.0, a valid input and the sentinel of the outputs: a rejected call leaves
    # every input and output all 42.0.
    function rejects(out, f, x...)
        map(a -> fill!(a, 42.0), out)
        @test_throws msg xc_evaluate!(out, f, Val(1), x...)
        @test all(a -> all(==(42.0), a), out)
        @test all(a -> all(==(42.0), a), x)
        return nothing
    end
    f = lda_x()
    buf = fill(42.0, 2n)
    GC.@preserve buf begin
        vrho = unsafe_wrap(Array, pointer(buf, n ÷ 2 + 1), (1, n))
        # A reshape of a view of the buffer as ρ.
        ρ = reshape(view(reshape(buf, n, 2), :, 1:1), n)
        rejects(merge(xc_outputs(f, Val(1), ρ), (; vrho)), f, ρ)
        # OffsetArrays of Arrays over the buffer as ρ and vrho.
        ρo = OffsetArray(unsafe_wrap(Array, pointer(buf), n), 0)
        rejects(merge(xc_outputs(f, Val(1), ρo), (; vrho = OffsetArray(vrho, 0, 0))), f, ρo)
        # A Memory over the buffer as ρ, and a reshape of one as vrho.
        mem = unsafe_wrap(Memory{Float64}, pointer(buf), n)
        rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho)), f, mem)
        vm = reshape(unsafe_wrap(Memory{Float64}, pointer(buf, n ÷ 2 + 1), n), 1, n)
        rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho = vm)), f, unsafe_wrap(Array, pointer(buf), n))
        @test all(==(42.0), buf)
    end
    # A reinterpretation of complex numbers as ρ.
    cbuf = fill(complex(42.0, 42.0), n)
    GC.@preserve cbuf begin
        ρc = reinterpret(Float64, view(cbuf, 1:(n ÷ 2)))
        vc = unsafe_wrap(Array, Ptr{Float64}(pointer(cbuf)) + 8 * (n ÷ 2), (1, n))
        rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho = vc)), f, ρc)
        @test all(==(complex(42.0, 42.0)), cbuf)
    end
    # Rows of a PermutedDimsArray over a view with repeated indices: row 2 is A[1:n] (or A[2:n+1]),
    # as row 1 is, so index sets of P prove nothing.
    for shift in (0, 1)
        A = fill(42.0, n + 1)
        P = PermutedDimsArray(reshape(view(A, vcat(1:n, (1 + shift):(n + shift))), n, 2), (2, 1))
        rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho = view(P, 2:2, :))), f, view(P, 1, :))
        rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; e = view(P, 1:1, :), vrho = view(P, 2:2, :))), f, fill(42.0, n))
        @test all(==(42.0), A)
    end
    # Rows of a reshape of a view with repeated indices.
    x = fill(42.0, 2)
    Pa = reshape(view(x, [1, 1, 2, 2]), 2, 2)
    rejects((; e = view(Pa, 1:1, :), vrho = view(Pa, 2:2, :)), f, fill(42.0, 2))
    @test all(==(42.0), x)
    # Polarized: an OffsetArray vsigma over σ at an offset, and a transposed vrho over ρ at an offset.
    fc = pbe_c()
    sbuf = fill(42.0, 6n)
    ρbuf = fill(42.0, 4n)
    GC.@preserve sbuf ρbuf begin
        σw = unsafe_wrap(Array, pointer(sbuf), (3, n))
        ρw = unsafe_wrap(Array, pointer(ρbuf), (2, n))
        vs = OffsetArray(unsafe_wrap(Array, pointer(sbuf, 3 * (n ÷ 2) + 1), (3, n)), 0, 0)
        rejects(merge(xc_outputs(fc, Val(1), ρw, σw), (; vsigma = vs)), fc, ρw, σw)
        vr = transpose(unsafe_wrap(Array, pointer(ρbuf, 3), (n, 2)))
        rejects(merge(xc_outputs(fc, Val(1), ρw, σw), (; vrho = vr)), fc, ρw, σw)
        @test all(==(42.0), sbuf) && all(==(42.0), ρbuf)
    end
    # Wrappers over disjoint parts of one buffer pass when their roots do not intersect.
    buf = fill(42.0, 2n)
    GC.@preserve buf begin
        ρo = OffsetArray(unsafe_wrap(Array, pointer(buf), n), 0)
        out = merge(xc_outputs(f, Val(1), ρo), (; vrho = transpose(unsafe_wrap(Array, pointer(buf, n + 1), n))))
        xc_evaluate!(out, f, Val(1), ρo)
        ref = xc_evaluate!(xc_outputs(f, Val(1), fill(42.0, n)), f, Val(1), fill(42.0, n))
        @test collect(out.vrho) == ref.vrho && collect(out.e) == ref.e
        @test all(==(42.0), view(buf, 1:n))
    end
end

@testitem "array layer accepts disjoint views of one array as outputs" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    using OffsetArrays
    n = 20
    for f in (lda_x(), pbe_x(), pbe_c(), pbe()), polarized in (false, true)
        ρ, σ = ArrayFixtures.inputs(Float64, n; polarized)
        args = ArrayFixtures.call(f, Val(1), ρ, σ)
        ref = xc_evaluate!(xc_outputs(args...), args...)
        rows = map(a -> size(a, 1), values(ref))
        starts = cumsum((1, rows...))
        # Each field a different block of rows of one matrix.
        R = fill(NaN, sum(rows), n)
        outr = NamedTuple{keys(ref)}(ntuple(i -> view(R, starts[i]:(starts[i + 1] - 1), :), length(rows)))
        xc_evaluate!(outr, args...)
        @test all(m -> outr[m] == ref[m], keys(ref))
        # Each field a different block of columns of one matrix.
        C = fill(NaN, maximum(rows), length(rows) * n)
        outc = NamedTuple{keys(ref)}(ntuple(i -> view(C, 1:rows[i], ((i - 1) * n + 1):(i * n)), length(rows)))
        xc_evaluate!(outc, args...)
        @test all(m -> outc[m] == ref[m], keys(ref))
    end
    # A restricted input that is row 1 of a matrix and an output that is row 2.
    f = lda_x()
    ρ, _ = ArrayFixtures.inputs(Float64, n; polarized = false)
    B = vcat(ρ', fill(NaN, 1, n))
    ref = xc_evaluate!(xc_outputs(f, Val(0), ρ), f, Val(0), ρ)
    out = (; e = view(B, 2:2, :))
    xc_evaluate!(out, f, Val(0), view(B, 1, :))
    @test out.e == ref.e
    # An OffsetArray input with its OffsetArray outputs, and a view input of a buffer.
    ro = OffsetArray(ρ, 6)
    outo = xc_evaluate!(xc_outputs(f, Val(1), ro), f, Val(1), ro)
    @test parent(outo.vrho) == xc_evaluate!(xc_outputs(f, Val(1), ρ), f, Val(1), ρ).vrho
    big = vcat(ρ, ρ)
    rv = view(big, 1:2:(2n))
    @test xc_evaluate!(xc_outputs(f, Val(1), rv), f, Val(1), rv).vrho == xc_evaluate!(xc_outputs(f, Val(1), collect(rv)), f, Val(1), collect(rv)).vrho
end

@testitem "overlap test of views and Arrays" begin
    using PureXC: _overlaps
    using OffsetArrays
    n = 16
    buf = zeros(2n)
    A = rand(4, n)
    # Views of one parent: exact for integers and ranges, in every dimension.
    @test !_overlaps(view(A, 1:2, :), view(A, 3:4, :))
    @test _overlaps(view(A, 1:2, :), view(A, 2:3, :))
    @test !_overlaps(view(A, 1:2:4, :), view(A, 2:2:4, :))
    @test !_overlaps(view(A, 1, :), view(A, 2:4, :))
    @test !_overlaps(view(A, :, 1:4), view(A, :, n:-1:5))
    @test _overlaps(view(A, :, 1:4), view(A, :, n:-1:4))
    # Another index type counts as intersecting in its dimension; different numbers of indices count
    # as overlapping.
    @test _overlaps(view(A, [1, 2], :), view(A, [3, 4], :))
    @test !_overlaps(view(A, [1, 2], 1:2), view(A, [3, 4], 3:4))
    @test _overlaps(view(A, 1:2:8), view(A, 2:2:4, 1:2))
    # An empty array shares memory with nothing.
    @test !_overlaps(A, view(A, 1:0, :))
    GC.@preserve buf begin
        P = unsafe_wrap(Array, pointer(buf), n)
        Q = unsafe_wrap(Array, pointer(buf, n ÷ 2 + 1), n)
        @test _overlaps(P, Q) && _overlaps(Q, P)
        @test !_overlaps(P, unsafe_wrap(Array, pointer(buf, n + 1), n))
        # Views of different parents: disjoint address spans, else the parents.
        @test !_overlaps(view(P, 1:4), view(Q, (n - 3):n))
        @test !_overlaps(view(P, 1:2:7), Q)
        @test _overlaps(view(P, n:-1:1), Q)
        @test _overlaps(view(P, n:-1:(n - 1)), view(Q, (n ÷ 2 - 1):(n ÷ 2)))
        @test _overlaps(view(P, (n ÷ 2 + 1):2:n), view(Q, 2:2:n))
    end
    @test !_overlaps(view(A, 1:2, :), rand(2, n))
    @test _overlaps(view(A, 1:2, :), A)
    # Index sets of a parent that is not an Array prove nothing: rows 1 and 2 of Pa are both x.
    x = rand(2)
    Pa = reshape(view(x, [1, 1, 2, 2]), 2, 2)
    @test _overlaps(view(Pa, 1:1, :), view(Pa, 2:2, :))
    # Wrappers of disjoint parts of one Array count as overlapping.
    @test _overlaps(view(A, 1:1, :), reshape(view(A, 2, :), 1, n))
    @test _overlaps(OffsetArray(view(A, 1:1, :), 0, 0), view(A, 2:2, :))
    # Roots without a known address range are tested by their Base.dataids.
    @test !_overlaps(1:n, A)
    # Index sets out of bounds of the parent prove nothing: row 3 of a 2-row matrix is row 1 shifted
    # by one column.
    B = rand(2, 2n)
    @test _overlaps(view(B, 1, 1:n), Base.unsafe_view(B, 3:3, 1:n))
    @test !_overlaps(view(B, 1, 1:n), view(B, 2:2, 1:n))
    # A range of step zero selects its first value.
    z = StepRangeLen(1, 0, n)
    @test !_overlaps(view(B, 1:1, z), view(B, 2:2, 1:n))
    @test _overlaps(view(B, 1:1, z), view(B, 1:1, 1:1))
    @test !_overlaps(view(B, 1:1, z), view(B, 1:1, 2:n))
end

@testitem "array layer rejects overlap through array types without an Array root" begin
    using SparseArrays
    using PureXC: _overlaps
    msg = "xc: an output shares memory with an input or another output"
    n = 16
    f = lda_x()
    ref = xc_evaluate!(xc_outputs(f, Val(1), fill(42.0, n)), f, Val(1), fill(42.0, n))
    # Every number is 42.0, a valid input and the sentinel of the outputs.
    function rejects(out, x...)
        map(a -> fill!(a, 42.0), out)
        @test_throws msg xc_evaluate!(out, f, Val(1), x...)
        @test all(a -> all(==(42.0), a), out)
        @test all(a -> all(==(42.0), a), x)
        return nothing
    end
    # isbits arrays over raw pointers: one with `pointer` and `strides` (no `Base.elsize`), a matrix
    # type with all three, one with `Base.dataids` alone, and one with none of them.
    struct PtrVec <: AbstractVector{Float64}
        p::Ptr{Float64}
        n::Int
    end
    Base.size(a::PtrVec) = (a.n,)
    Base.getindex(a::PtrVec, i::Int) = unsafe_load(a.p, i)
    Base.setindex!(a::PtrVec, v, i::Int) = unsafe_store!(a.p, v, i)
    Base.pointer(a::PtrVec) = a.p
    Base.strides(::PtrVec) = (1,)
    struct PtrMat <: DenseMatrix{Float64}
        p::Ptr{Float64}
        sz::NTuple{2, Int}
    end
    Base.size(a::PtrMat) = a.sz
    Base.getindex(a::PtrMat, i::Int, j::Int) = unsafe_load(a.p, i + (j - 1) * a.sz[1])
    Base.setindex!(a::PtrMat, v, i::Int, j::Int) = unsafe_store!(a.p, v, i + (j - 1) * a.sz[1])
    Base.unsafe_convert(::Type{Ptr{Float64}}, a::PtrMat) = a.p
    Base.elsize(::Type{PtrMat}) = sizeof(Float64)
    struct IdVec <: AbstractVector{Float64}
        p::Ptr{Float64}
        n::Int
    end
    Base.size(a::IdVec) = (a.n,)
    Base.getindex(a::IdVec, i::Int) = unsafe_load(a.p, i)
    Base.setindex!(a::IdVec, v, i::Int) = unsafe_store!(a.p, v, i)
    Base.dataids(a::IdVec) = (UInt(a.p),)
    struct BareVec <: AbstractVector{Float64}
        p::Ptr{Float64}
        n::Int
    end
    Base.size(a::BareVec) = (a.n,)
    Base.getindex(a::BareVec, i::Int) = unsafe_load(a.p, i)
    Base.setindex!(a::BareVec, v, i::Int) = unsafe_store!(a.p, v, i)
    buf = fill(42.0, 3n)
    GC.@preserve buf begin
        vrho = unsafe_wrap(Array, pointer(buf, n ÷ 2 + 1), (1, n))
        out1 = merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho))
        # Address ranges from `pointer` and `strides`, at an offset.
        rejects(out1, PtrVec(pointer(buf), n))
        rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho = PtrMat(pointer(buf, 3), (1, n)))), unsafe_wrap(Array, pointer(buf), n))
        rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; e = PtrMat(pointer(buf), (1, n)), vrho = PtrMat(pointer(buf, 2), (1, n)))), fill(42.0, n))
        # Base.dataids of an isbits root, compared directly: IdVec at the start of the buffer names
        # the buffer's memory, as the Array does.
        rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho = view(reshape(buf, 1, :), :, 1:n))), IdVec(pointer(buf), n))
        # Pointer types apart from the outputs are accepted.
        far = fill(42.0, n)
        GC.@preserve far begin
            out = xc_outputs(f, Val(1), far)
            xc_evaluate!(out, f, Val(1), PtrVec(pointer(far), n))
            @test out == ref
            out = merge(xc_outputs(f, Val(1), far), (; vrho = PtrMat(pointer(buf, 2n + 1), (1, n))))
            xc_evaluate!(out, f, Val(1), far)
            @test collect(out.vrho) == ref.vrho
        end
        # Limits: dataids name an identity, not an address range, and a type that exposes neither
        # its memory nor dataids is its own identity.
        @test !_overlaps(IdVec(pointer(buf), n), vrho)
        @test !_overlaps(BareVec(pointer(buf), n), vrho)
        @test all(==(42.0), view(buf, 1:2n))
    end
    # Wrappers that define Base.dataids and no parent.
    struct Wrap <: AbstractVector{Float64}
        data::Vector{Float64}
    end
    Base.size(a::Wrap) = size(a.data)
    Base.getindex(a::Wrap, i::Int) = a.data[i]
    Base.setindex!(a::Wrap, v, i::Int) = (a.data[i] = v)
    Base.dataids(a::Wrap) = Base.dataids(a.data)
    struct WrapM <: AbstractMatrix{Float64}
        data::Matrix{Float64}
    end
    Base.size(a::WrapM) = size(a.data)
    Base.getindex(a::WrapM, i::Int, j::Int) = a.data[i, j]
    Base.setindex!(a::WrapM, v, i::Int, j::Int) = (a.data[i, j] = v)
    Base.dataids(a::WrapM) = Base.dataids(a.data)
    x = fill(42.0, n)
    rejects(merge(xc_outputs(f, Val(1), x), (; vrho = reshape(x, 1, n))), Wrap(x))
    rejects(merge(xc_outputs(f, Val(1), x), (; e = WrapM(reshape(x, 1, n)))), x)
    o = fill(42.0, 1, n)
    rejects((; e = WrapM(o), vrho = o), fill(42.0, n))
    # The method with the Laplacian makes the same checks, for the Laplacian too.
    g = math_functional(Val(:gea2_k))
    ρ, σ, l, τ = (fill(42.0, n) for _ in 1:4)
    for shared in ((; vrho = WrapM(reshape(ρ, 1, n))), (; vlapl = reshape(l, 1, n)))
        @test_throws msg xc_evaluate!(merge(xc_outputs(g, Val(1), ρ, σ, l, τ), shared), g, Val(1), ρ, σ, Wrap(l), τ)
    end
    @test all(==(42.0), ρ) && all(==(42.0), l)
    # SparseArrays defines Base.dataids of a SparseVector: its index and value arrays.
    s = sparsevec(collect(1:n), fill(42.0, n))
    rejects(merge(xc_outputs(f, Val(1), x), (; e = reshape(nonzeros(s), 1, n))), s)
    # A matrix whose `parent` is not an array: the check stops at the matrix, which answers by its
    # own Base.dataids. Without a dataids method that is its objectid, and the overlap with the
    # memory it holds goes undetected, as the docstring states; with one, it is rejected.
    struct Box
        v::Vector{Float64}
    end
    Base.parent(b::Box) = b
    struct BoxMat{D} <: AbstractMatrix{Float64}
        b::Box
    end
    Base.size(w::BoxMat) = (1, length(w.b.v))
    Base.getindex(w::BoxMat, i::Int, j::Int) = w.b.v[j]
    Base.setindex!(w::BoxMat, v, i::Int, j::Int) = (w.b.v[j] = v)
    Base.parent(w::BoxMat) = w.b
    Base.dataids(w::BoxMat{true}) = Base.dataids(w.b.v)
    docs = Base.Docs.meta(PureXC)[Base.Docs.Binding(PureXC, :xc_evaluate!)].docs
    # The method for arrays states how memory is compared; the method with the Laplacian refers to it.
    texts = [replace(join(d.text), r"\s+" => " ") for d in values(docs)]
    @test length(texts) == 2
    doc = only(filter(t -> !occursin("lapl", t), texts))
    @test occursin("Outputs, axes and errors are those of the other functionals", only(filter(t -> occursin("lapl", t), texts)))
    @test occursin("the last `AbstractArray` of the chain when a `parent` returns something that is not an `AbstractArray`", doc)
    @test occursin("(a `parent` that returns something other than an `AbstractArray` counts as none)", doc)
    y = fill(42.0, n)
    # A lazy input is a root with no address range; it is compared by Base.dataids.
    r = StepRangeLen(42.0, 0.0, n)
    @test isnothing(PureXC._extent(PureXC._root(r)))
    @test xc_evaluate!(xc_outputs(f, Val(1), r), f, Val(1), r) == ref
    @test PureXC._root(BoxMat{false}(Box(y))) isa BoxMat{false}
    @test !_overlaps(BoxMat{false}(Box(y)), y)
    rejects((; e = BoxMat{true}(Box(y)), vrho = fill(42.0, 1, n)), y)
    # A `parent` that returns an object with no `parent` method ends the chain at the matrix for
    # all three walkers: none calls `parent` on the object (which would throw a MethodError).
    struct Box2
        v::Vector{Float64}
    end
    struct Box2Mat <: AbstractMatrix{Float64}
        b::Box2
    end
    Base.size(w::Box2Mat) = (1, length(w.b.v))
    Base.getindex(w::Box2Mat, i::Int, j::Int) = w.b.v[j]
    Base.setindex!(w::Box2Mat, v, i::Int, j::Int) = (w.b.v[j] = v)
    Base.parent(w::Box2Mat) = w.b
    @test !hasmethod(parent, Tuple{Box2})
    w = Box2Mat(Box2(fill(42.0, n)))
    @test PureXC._root(w) === w
    @test PureXC._views_in_bounds(w)
    @test PureXC._injective(w)
    out = merge(xc_outputs(f, Val(1), y), (; e = w))
    xc_evaluate!(out, f, Val(1), y)
    @test w == ref.e
    @test out.vrho == ref.vrho
end

@testitem "array layer rejects views that leave their parent or overlap themselves" begin
    msg = "xc: an output shares memory with an input or another output"
    n = 16
    f = lda_x()
    ref = xc_evaluate!(xc_outputs(f, Val(1), fill(42.0, n)), f, Val(1), fill(42.0, n))
    function rejects(out, x...)
        map(a -> fill!(a, 42.0), out)
        @test_throws msg xc_evaluate!(out, f, Val(1), x...)
        @test all(a -> all(==(42.0), a), out)
        @test all(a -> all(==(42.0), a), x)
        return nothing
    end
    # An unchecked view out of bounds: row 3 of a 2-row matrix lies on row 1, one column on.
    A = fill(42.0, 2, 2n)
    # With bounds checks forced, any access to it outside the call throws a BoundsError.
    @test_throws "xc: an array view lies outside its parent" xc_evaluate!((; e = Base.unsafe_view(A, 3:3, 1:n), vrho = fill(42.0, 1, n)), f, Val(1), view(A, 1, 1:n))
    @test all(==(42.0), A)
    # Outputs whose points share an address: a column index of step zero (on the input's row and
    # on another), a repeated column index, and a view of such a view.
    z = StepRangeLen(1, 0, n)
    rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho = view(A, 1:1, z))), view(A, 1, 1:n))
    rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho = view(A, 2:2, z))), view(A, 1, 1:n))
    rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; e = view(A, 2:2, [1:(n - 1); 1]))), fill(42.0, n))
    rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; e = view(view(A, 2:2, [1:(n - 1); 1]), :, 1:n))), fill(42.0, n))
    @test all(==(42.0), A)
    # A view that stores an index which is neither an integer nor an array (the SubArray
    # constructor keeps a Float64, which `setindex!` on the view refuses) counts as overlapping
    # itself.
    P = fill(42.0, 3, 1, n)
    vf = SubArray(P, (2.0, 1:1, 1:n))
    @test parentindices(vf)[1] === 2.0
    @test_throws msg xc_evaluate!(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; e = vf)), f, Val(1), fill(42.0, n))
    @test all(==(42.0), P)
    # An input with a column index of step zero reads one point n times; an output on another row
    # is apart from it.
    x = fill(42.0, n)
    B = vcat(x', fill(NaN, 1, n))
    out = merge(xc_outputs(f, Val(1), x), (; vrho = view(B, 2:2, 1:n)))
    xc_evaluate!(out, f, Val(1), view(B, 1, z))
    @test out == ref
    # Distinct vector indices are accepted.
    C = fill(NaN, 2, n)
    out = merge(xc_outputs(f, Val(1), x), (; vrho = view(C, 2:2, reverse(1:n) |> collect)))
    xc_evaluate!(out, f, Val(1), x)
    @test out == ref
end

@testitem "array layer rejects views out of bounds of their parent" begin
    using OffsetArrays
    msg = "xc: an array view lies outside its parent"
    n = 16
    f = lda_x()
    # One Memory holds two Arrays: A on its first n elements and B on the next n. Indices n+1:2n of
    # A, unchecked, are the elements of B. All numbers are 42.0, a valid input and the sentinel.
    M = fill!(Memory{Float64}(undef, 2n), 42.0)
    A = Base.wrap(Array, memoryref(M, 1), (n,))
    B = Base.wrap(Array, memoryref(M, n + 1), (1, n))
    function rejects(out, x...)
        @test_throws msg xc_evaluate!(out, f, Val(1), x...)
        @test all(==(42.0), M)
        return nothing
    end
    # Not read by the test outside the call: with bounds checks forced, such a read throws.
    unsafe_in = Base.unsafe_view(A, (n + 1):(2n))
    out = merge(xc_outputs(f, Val(1), A), (; vrho = B))
    # An input view out of bounds, directly, under a wrapper, and under an in-bounds view.
    rejects(out, unsafe_in)
    rejects(out, OffsetArray(unsafe_in, 0))
    rejects(out, view(unsafe_in, 1:n))
    rejects(merge(xc_outputs(f, Val(1), A), (; vrho = reshape(view(B, 1, :), 1, n))), reshape(unsafe_in, n))
    # An output view out of bounds, directly and under a wrapper; the input is in bounds.
    unsafe_out = Base.unsafe_view(reshape(A, 1, n), 1:1, (n + 1):(2n))
    rejects(merge(xc_outputs(f, Val(1), A), (; vrho = unsafe_out)), view(B, 1, :))
    rejects(merge(xc_outputs(f, Val(1), A), (; e = OffsetArray(unsafe_out, 0, 0))), fill(42.0, n))
    # In-bounds views of the same arrays are accepted.
    out = xc_outputs(f, Val(1), A)
    ref = xc_evaluate!(xc_outputs(f, Val(1), A), f, Val(1), fill(42.0, n))
    xc_evaluate!(merge(out, (; vrho = B)), f, Val(1), view(A, 1:n))
    @test B == ref.vrho
end

@testitem "array layer rejects outputs whose root repeats an address by a zero stride" begin
    using PureXC: _self_overlaps
    msg = "xc: an output shares memory with an input or another output"
    n = 16
    f = lda_x()
    ref = xc_evaluate!(xc_outputs(f, Val(1), fill(42.0, n)), f, Val(1), fill(42.0, n))
    # A matrix over a raw pointer with the strides it is given.
    struct StridedPtr <: AbstractMatrix{Float64}
        p::Ptr{Float64}
        sz::NTuple{2, Int}
        st::NTuple{2, Int}
    end
    Base.size(a::StridedPtr) = a.sz
    Base.strides(a::StridedPtr) = a.st
    Base.pointer(a::StridedPtr) = a.p
    Base.elsize(::Type{StridedPtr}) = sizeof(Float64)
    Base.getindex(a::StridedPtr, i::Int, j::Int) = unsafe_load(a.p, 1 + (i - 1) * a.st[1] + (j - 1) * a.st[2])
    Base.setindex!(a::StridedPtr, v, i::Int, j::Int) = unsafe_store!(a.p, v, 1 + (i - 1) * a.st[1] + (j - 1) * a.st[2])
    buf = fill(42.0, n)
    x = fill(42.0, n)
    GC.@preserve buf begin
        # Every point of e at one address.
        out = merge(xc_outputs(f, Val(1), x), (; e = StridedPtr(pointer(buf), (1, n), (1, 0))))
        @test_throws msg xc_evaluate!(out, f, Val(1), x)
        @test all(==(42.0), buf) && all(==(42.0), x)
        # A zero stride in a dimension of length 1 repeats no address.
        @test !_self_overlaps(StridedPtr(pointer(buf), (1, n), (0, 1)))
        @test _self_overlaps(StridedPtr(pointer(buf), (2, n), (0, 1)))
        out = merge(xc_outputs(f, Val(1), x), (; vrho = StridedPtr(pointer(buf), (1, n), (0, 1))))
        xc_evaluate!(out, f, Val(1), x)
        @test buf == vec(ref.vrho)
    end
end

# The points of the Libxc oracle grid (`test/libxc/grid.jl`) in the type T, polarized with the

# points near full polarization and, for a functional with an lyp_c term, the sweep of `lyp_sweep`,

# that `f` accepts at order K, split by whether a functional the point loop tests raises a seed

# there (`_any_seeds_raised`). The arrays hold N points: blocks of 512 points (`_block_shift`), each

# several chunks of `_RAISED_CHUNK` points. A `view` input takes the checked loop, whose raised pass

# tests and evaluates the points one by one.

@testmodule RaisedFixtures begin
    using PureXC
    include(joinpath(pkgdir(PureXC), "test", "libxc", "grid.jl"))

    const N = 20000
    point(p) = p isa Tuple ? p : (p,)
    in_type(T, p) = map(v -> v isa Tuple ? T.(v) : T(v), point(p))

    function split_points(f, K, T, polarized)
        fs = PureXC._raise_tested(f, Val(K), T)
        family = PureXC.family(f)
        pts = polarized ? [grid_points(family, :polarized); near_polarized_points(family)] : grid_points(family, :restricted)
        polarized && has_lyp(f) && append!(pts, lyp_sweep(T, K))
        xs = [in_type(T, p) for p in pts]
        filter!(x -> all(v -> all(isfinite, v), x) && PureXC._inputs_ok(f, Val(K), x...), xs)
        raised = [PureXC._any_seeds_raised(fs, Val(K), x...) for x in xs]
        return xs[raised], xs[.!raised]
    end

    has_lyp(f::PureXC.XC) = any(t -> has_lyp(t[2]), f.terms)
    has_lyp(f) = f isa PureXC.LYPCorrelation

    # Polarized points over total densities from 1e-12 to 1e114 and reduced gradients up to the
    # limit of lyp_c at order K, among them nearly polarized points at large densities, where
    # lyp_c raises the seed of the smaller channel and takes its split path (where
    # `_raised_split` holds), in Float64 at orders 1 to 3 and in Float32 at order 1.
    function lyp_sweep(T, K)
        f = lyp_c(T)
        thr = Float64(f.thresholds.density)
        nmax = Float64(PureXC._gga_density_max(f, T, Val(K)))
        lim = exponent(PureXC._lyp_c_s2_max(T, Val(K)))
        pts = Any[]
        for n in [exp10.(-12:20); exp10.(24:6:114)], q in [-4:8:lim; lim]
            thr < n <= nmax || continue
            g = 2.0^q * PureXC._pbe_x_c3(Float64) * n^(8 / 3)
            push!(
                pts, ((n / 2, n / 2), (g / 4, g / 4, g / 4)), ((0.75n, 0.25n), (g / 2, 0.0, g / 8)),
                ((n * (1 - 1.0e-6), n * 1.0e-6), (g, 0.0, 0.0)), ((n, 2thr), (g, 0.0, 0.0)), ((n, 0.0), (g, 0.0, g)),
            )
        end
        return pts
    end

    column(v::Tuple) = collect(v)
    column(v::Real) = v
    function arrays(pts, T)
        polarized = pts[1][1] isa Tuple
        return ntuple(length(pts[1])) do i
            polarized ? reduce(hcat, (column(p[i]) for p in pts)) : T[p[i] for p in pts]
        end
    end

    # The dense and checked loops of polarized lyp_c in Float32 at order 2 differ in the sign of a
    # zero of `v2rhosigma` at points of `lyp_sweep` (as in the item "dense loop: interleave hint
    # leaves results bit-identical"); adding +0.0 maps -0.0 to 0.0 there and changes no other value.
    function dense_equals_checked(f, K, x)
        out = xc_evaluate!(xc_outputs(f, Val(K), x...), f, Val(K), x...)
        v = map(a -> view(a, axes(a)...), x)
        outv = xc_evaluate!(xc_outputs(f, Val(K), v...), f, Val(K), v...)
        T = eltype(x[1])
        signed = x[1] isa AbstractMatrix && T === Float32 && K == 2 && has_lyp(f)
        return all(keys(out)) do nm
            z = signed && nm === :v2rhosigma ? zero(T) : -zero(T)
            isequal(out[nm] .+ z, outv[nm] .+ z)
        end
    end

    # Orders 0 to 2 of every functional, and order 3 of polarized lyp_c and its hybrids.
    cases() = [
        (f, K, T, polarized) for T in (Float64, Float32) for polarized in (false, true)
            for f in (lda_x(T), lda_c_pw(T), lda_c_vwn(T), lda_c_pz(T), pbe_x(T), pbe_c(T), b88_x(T), lyp_c(T), p86_c(T), mpw91_x(T), pbe(T), b3lyp(T), b2plyp(T), dsd_pbep86(T), mpw2plyp(T))
            for K in (polarized && has_lyp(f) ? (0:3) : (0:2)) if !isempty(PureXC._raise_tested(f, Val(K), T))
    ]
end

@testitem "raised pass: all points raised" setup = [RaisedFixtures] begin
    using .RaisedFixtures
    tested = Ref(0)
    for (f, K, T, polarized) in RaisedFixtures.cases()
        raised, _ = RaisedFixtures.split_points(f, K, T, polarized)
        isempty(raised) && continue
        tested[] += 1
        x = RaisedFixtures.arrays(raised[mod1.(1:RaisedFixtures.N, length(raised))], T)
        @test RaisedFixtures.dense_equals_checked(f, K, x)
    end
    @test tested[] >= 20
end

@testitem "raised pass: one raised point per block" setup = [RaisedFixtures] begin
    using .RaisedFixtures
    N = RaisedFixtures.N
    len = 1 << PureXC._block_shift(N)
    tested = Ref(0)
    for (f, K, T, polarized) in RaisedFixtures.cases()
        raised, plain = RaisedFixtures.split_points(f, K, T, polarized)
        (isempty(raised) || isempty(plain)) && continue
        tested[] += 1
        pts = plain[mod1.(1:N, length(plain))]
        for (b, a) in enumerate(1:len:N)
            pts[min(a + (131 * b) % len, N)] = raised[mod1(b, length(raised))]
        end
        @test RaisedFixtures.dense_equals_checked(f, K, RaisedFixtures.arrays(pts, T))
    end
    @test tested[] >= 10
end

# Arrays of 4096 and 8192 points, blocks of 64 and 128 points (`_block_shift`), each one chunk of

# the raised pass, in which every third point raises a seed: chunks where more than one point and

# fewer than all raise one.

@testitem "raised pass: mixed chunks of small blocks" setup = [RaisedFixtures] begin
    using .RaisedFixtures
    tested = Ref(0)
    for (f, K, T, polarized) in RaisedFixtures.cases()
        raised, plain = RaisedFixtures.split_points(f, K, T, polarized)
        (isempty(raised) || isempty(plain)) && continue
        tested[] += 1
        for n in (4096, 8192)
            @test 1 << PureXC._block_shift(n) == n ÷ 64
            pts = [j % 3 == 0 ? raised[mod1(j ÷ 3, length(raised))] : plain[mod1(j, length(plain))] for j in 1:n]
            @test RaisedFixtures.dense_equals_checked(f, K, RaisedFixtures.arrays(pts, T))
        end
    end
    @test tested[] >= 10
end

# Arrays of 16384 copies of one polarized lyp_c point where `_raised_split` holds: blocks and

# chunks of the raised pass of 256 points, every point of each a split point, so that the pass

# evaluates whole chunks by `_xc_derivatives_unchecked`. Equal to the loop with checked loads and

# to the point call.

@testitem "raised pass: every point of a chunk splits" setup = [RaisedFixtures] begin
    using .RaisedFixtures
    for T in (Float64, Float32)
        f = lyp_c(T)
        K = 1
        fs = PureXC._raise_tested(f, Val(K), T)
        raised, _ = RaisedFixtures.split_points(f, K, T, true)
        splits = filter(x -> PureXC._any_raised_split(fs, Val(K), x...), raised)
        @test !isempty(splits)
        p = first(splits)
        N = 64 * PureXC._RAISED_CHUNK
        @test 1 << PureXC._block_shift(N) == PureXC._RAISED_CHUNK
        x = RaisedFixtures.arrays(fill(p, N), T)
        @test RaisedFixtures.dense_equals_checked(f, K, x)
        out = xc_evaluate!(xc_outputs(f, Val(K), x...), f, Val(K), x...)
        r = xc_derivatives(f, Val(K), p...)
        @test all(nm -> all(j -> vec(out[nm][:, j]) == [r[nm]...], 1:N), keys(out))
    end
end
