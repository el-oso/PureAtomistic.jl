# The double-exponential radial grid of `DFT`: nodes and weights, the accuracy rule that fixes its node
# spacing and index range, and its use in atomic grids.

@testmodule DE2Check begin
    using QuantumEngine

    # The search script: its test set and the worst-error function of the accuracy rule.
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "de2_radial.jl"))
end

@testitem "de2: table rule" setup = [DE2Check] begin
    using QuantumEngine.DFT: DFT
    set = DE2Check.DE2Scan.test_set()
    @test length(set) == 56
    # The table has exactly the (N, a) pairs the search covers.
    @test sort(collect(keys(DFT.DE2_NODES))) == sort(collect(DE2Check.DE2Scan.NA))
    bad_stored = Tuple{Int,Float64}[]
    bad_bound = Tuple{Int,Float64}[]
    bad_h = Tuple{Int,Float64}[]
    bad_i0 = Tuple{Int,Float64}[]
    bad_start = Tuple{Int,Float64}[]
    bad_end = Tuple{Int,Float64}[]
    for ((n, a), (h, i0, err)) in DFT.DE2_NODES
        e = DE2Check.DE2Scan.worst_error(set, n, a, h, i0)
        # The stored error is the worst relative error of the test set (the sum's rounding is far below it).
        isapprox(e, err; rtol = 1.0e-3) || push!(bad_stored, (n, a))
        # Measured worst errors: 3.6e-9 at N = 75 and 2.4e-11 at N = 99.
        e <= (n == 75 ? 4.0e-9 : 2.5e-11) || push!(bad_bound, (n, a))
        # (h, i0) is a local minimum: h one percent either way and i0 one index either way are worse.
        all(h2 -> DE2Check.DE2Scan.worst_error(set, n, a, h2, i0) > e, (0.99h, 1.01h)) || push!(bad_h, (n, a))
        all(d -> DE2Check.DE2Scan.worst_error(set, n, a, h, i0 + d) > e, (-1, 1)) || push!(bad_i0, (n, a))
        # The grid starts below 1 bohr and ends beyond 30 bohr, as the search requires.
        exp(a * i0 * h - exp(-i0 * h)) < 1 || push!(bad_start, (n, a))
        exp(a * (i0 + n - 1) * h - exp(-(i0 + n - 1) * h)) > 30 || push!(bad_end, (n, a))
    end
    @test isempty(bad_stored)
    @test isempty(bad_bound)
    @test isempty(bad_h)
    @test isempty(bad_i0)
    @test isempty(bad_start)
    @test isempty(bad_end)
end

@testitem "de2: matches the formula" begin
    using QuantumEngine.DFT: DFT, DE2Radial, double_exponential_radial
    # The formulas in BigFloat at the working type's `a` and `h`: r = exp(a x - e^{-x}),
    # w = h (a + e^{-x}) exp(3 a x - 3 e^{-x}), x = i h. Measured worst relative errors over every table
    # row (units of eps of the type): Float64 r 13.4, w 40.0; Float32 r 10.6, w 31.3; bounds 16 and 48.
    bad_shape = Tuple{Int,Float64,DataType}[]
    bad_r = Tuple{Int,Float64,DataType}[]
    bad_w = Tuple{Int,Float64,DataType}[]
    bad_sorted = Tuple{Int,Float64,DataType}[]
    bad_positive = Tuple{Int,Float64,DataType}[]
    for ((n, a), (h, i0, _)) in DFT.DE2_NODES, T in (Float64, Float32)
        r, w = double_exponential_radial(DE2Radial(n, a), T)
        (eltype(r) == T && eltype(w) == T && length(r) == length(w) == n) || push!(bad_shape, (n, a, T))
        setprecision(BigFloat, 200) do
            hb, ab = BigFloat(T(h)), BigFloat(T(a))
            xs = [i * hb for i in i0:(i0 + n - 1)]
            rb = [exp(ab * x - exp(-x)) for x in xs]
            wb = [hb * (ab + exp(-x)) * exp(3ab * x - 3exp(-x)) for x in xs]
            maximum(abs.(BigFloat.(r) .- rb) ./ rb) <= 16 * eps(T) || push!(bad_r, (n, a, T))
            maximum(abs.(BigFloat.(w) .- wb) ./ wb) <= 48 * eps(T) || push!(bad_w, (n, a, T))
        end
        issorted(r) || push!(bad_sorted, (n, a, T))
        all(>(0), w) || push!(bad_positive, (n, a, T))
    end
    @test isempty(bad_shape)
    @test isempty(bad_r)
    @test isempty(bad_w)
    @test isempty(bad_sorted)
    @test isempty(bad_positive)
end

@testitem "de2: gaussian and exponentials" begin
    using QuantumEngine.DFT: DFT, DE2Radial, double_exponential_radial
    # The radial integrals of exponentials and Gaussians against their closed forms, in both types.
    # Measured worst relative errors over the rows, at exponents 0.3 to 300 (Gaussian) and 0.5 to 30
    # (exponential): Float64 8.1e-11 and 8.7e-10 at N = 75, 5.0e-13 and 5.1e-12 at N = 99; Float32
    # 2.4e-7 and 1.5e-7 (2 eps). Bounds: those of the Float64 rows rounded up, and 3 eps of Float32.
    bad_exponential = Tuple{Int,Float64,DataType}[]
    bad_gaussian = Tuple{Int,Float64,DataType}[]
    for ((n, a), _) in DFT.DE2_NODES, T in (Float64, Float32)
        r, w = double_exponential_radial(DE2Radial(n, a), T)
        ee = maximum(
            abs(sum(w .* r .^ p .* exp.(-T(z) .* r)) - factorial(p + 2) / z^(p + 3)) / (factorial(p + 2) / z^(p + 3))
                for z in (0.5, 1.0, 5.0, 30.0) for p in (0, 2)
        )
        eg = maximum(abs(sum(w .* exp.(-T(al) .* r .^ 2)) - sqrt(pi) / (4 * al^1.5)) / (sqrt(pi) / (4 * al^1.5)) for al in (0.3, 1.0, 10.0, 300.0))
        if T == Float64
            ee <= (n == 75 ? 1.0e-10 : 6.0e-13) || push!(bad_exponential, (n, a, T))
            eg <= (n == 75 ? 1.0e-9 : 6.0e-12) || push!(bad_gaussian, (n, a, T))
        else
            ee <= 3 * eps(T) || push!(bad_exponential, (n, a, T))
            eg <= 3 * eps(T) || push!(bad_gaussian, (n, a, T))
        end
    end
    @test isempty(bad_exponential)
    @test isempty(bad_gaussian)
end

@testitem "de2: spec" begin
    using QuantumEngine: build_basis, Atom, Molecule
    using QuantumEngine.DFT: build_grid, AtomicGridSpec, DE2Radial, double_exponential_radial, lebedev_rule
    mol = Molecule([Atom("O", [0.0, 0.0, 0.0])])
    bs = build_basis(mol, "6-31g")
    spec = AtomicGridSpec(75, 110; radial = DE2Radial(75, 2.2))
    @test spec.radial == DE2Radial(75, 2.2)
    @test AtomicGridSpec(75, 110) != spec
    @test AtomicGridSpec(75, 110; radial = DE2Radial(75, 2.2)) == spec
    @test hash(AtomicGridSpec(75, 110; radial = DE2Radial(75, 2.2))) == hash(spec)
    # A single atom has Becke weight 1 everywhere, so its grid is the radial rule times the angular
    # rule as sets (the points whose total weight is below the grid's cut-off of 1e-20 are dropped).
    g = build_grid(mol, bs, spec)
    r, wr = double_exponential_radial(DE2Radial(75, 2.2), Float64)
    ang, wa = lebedev_rule(110, Float64)
    expected = [(r[i] * ang[1, j], r[i] * ang[2, j], r[i] * ang[3, j], 4 * π * wr[i] * wa[j]) for i in eachindex(r) for j in eachindex(wa)]
    filter!(t -> abs(t[4]) > 1.0e-20, expected)
    got = [(g.points[1, p], g.points[2, p], g.points[3, p], g.weights[p]) for p in axes(g.points, 2)]
    @test sort(got) == sort(expected)
    # The rule and the shell count must agree, and an (n, a) needs a table.
    @test_throws "dft: the double-exponential rule has 75 nodes but the grid has 80 radial shells" AtomicGridSpec(80, 302; radial = DE2Radial(75, 2.2))
    @test_throws "dft: the double-exponential grid has no node table for 75 nodes and a = 9.9" DE2Radial(75, 9.9)
end

@testitem "de2: default unchanged" begin
    using QuantumEngine: build_basis, Atom, Molecule
    using QuantumEngine.DFT: build_grid, AtomicGridSpec, grid_level_spec, mura_knowles_radial, BRAGG_SLATER, lebedev_rule
    # No radial rule is the Mura-Knowles grid: the specs are `==` to the specs of before, and the grid is
    # the Mura-Knowles nodes times the angular rule.
    @test isnothing(AtomicGridSpec(75, 302).radial)
    @test grid_level_spec(1) == AtomicGridSpec(75, 302; radial = nothing)
    mol = Molecule([Atom("O", [0.0, 0.0, 0.0])])
    bs = build_basis(mol, "6-31g")
    g = build_grid(mol, bs, AtomicGridSpec(30, 110))
    @test g == build_grid(mol, bs, AtomicGridSpec(30, 110; radial = nothing))
    r, wr = mura_knowles_radial(30, 5 * BRAGG_SLATER[8])
    ang, wa = lebedev_rule(110, Float64)
    expected = [(r[i] * ang[1, j], r[i] * ang[2, j], r[i] * ang[3, j], 4 * π * wr[i] * wa[j]) for i in eachindex(r) for j in eachindex(wa)]
    got = [(g.points[1, p], g.points[2, p], g.points[3, p], g.weights[p]) for p in axes(g.points, 2)]
    @test sort(got) == sort(expected)
end

@testitem "de2: generic indexing" begin
    using QuantumEngine.DFT: DE2Radial, double_exponential_radial!, double_exponential_radial
    using OffsetArrays: OffsetVector
    rule = DE2Radial(75, 2.2)
    r0, w0 = double_exponential_radial(rule, Float64)
    rb, wb = zeros(100), zeros(100)
    double_exponential_radial!(view(rb, 11:85), view(wb, 11:85), rule)
    @test rb[11:85] == r0 && wb[11:85] == w0
    ro, wo = OffsetVector(zeros(75), -5:69), OffsetVector(zeros(75), -5:69)
    double_exponential_radial!(ro, wo, rule)
    @test collect(ro) == r0 && collect(wo) == w0
    @test axes(ro) == (-5:69,)
    @test_throws DimensionMismatch double_exponential_radial!(zeros(75), zeros(74), rule)
    @test_throws "dft: the radial grid has 75 nodes but the vectors have 74 elements" double_exponential_radial!(zeros(74), zeros(74), rule)
end

@testitem "de2: allocation-free and strict signatures" tags = [:checks] begin
    using QuantumEngine.DFT: DFT, DE2Radial, double_exponential_radial!, double_exponential_radial, AtomicGridSpec
    using StrictModeTest: StrictModeTest, @test_noalloc, test_signatures
    rule = DE2Radial(75, 2.2)
    for T in (Float64, Float32)
        r, w = zeros(T, 75), zeros(T, 75)
        @test (@test_noalloc double_exponential_radial!(r, w, rule)) == (r, w)
    end
    sigs = Any[
        (double_exponential_radial!, (Vector{Float64}, Vector{Float64}, DE2Radial)),
        (double_exponential_radial!, (Vector{Float32}, Vector{Float32}, DE2Radial)),
        (double_exponential_radial, (DE2Radial, Type{Float64})), (double_exponential_radial, (DE2Radial, Type{Float32})),
        (DE2Radial, (Int, Float64)), (DFT._radial_nodes, (AtomicGridSpec, Int, Type{Float64})),
        (DFT._radial_nodes, (AtomicGridSpec, Int, Type{Float32})),
    ]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end
