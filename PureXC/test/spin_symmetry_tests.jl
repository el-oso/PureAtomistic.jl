# Spin symmetry of the polarized outputs, bit for bit: at ρα = ρβ, σαα = σββ and τα = τβ (σαβ is its
# own mirror and free) every output entry equals its α↔β mirror. Off such a tie the outputs are those
# the series evaluation gives, unchanged.
@testmodule SpinSymmetry begin
    using PureXC, Random, Test

    # The multisets of size e over 1:m in lexicographic order.
    multisets(m, e) = iszero(e) ? [Int[]] : [vcat(i, t) for i in 1:m for t in multisets(m, e - 1) if isempty(t) || t[1] >= i]

    # The variable groups of an output field name: `v2rhosigma` is (:rho => 1, :sigma => 1).
    function groups(name::Symbol)
        s = replace(String(name), r"^v\d*" => "")
        return [Symbol(m[1]) => (isempty(m[2]) ? 1 : parse(Int, m[2])) for m in eachmatch(r"(rho|sigma|tau)(\d*)", s)]
    end

    # The mirror of a multiset label of one group under α↔β: the density and τ indices 1 and 2 swap,
    # the σ indices αα and ββ (1 and 3) swap, αβ stays.
    mirror(g::Symbol, t::Vector{Int}) = sort!([g === :sigma ? 4 - i : 3 - i for i in t])

    # The entries of a field are the product of its groups' multisets, the first group outermost, each
    # in lexicographic order. `mirror_positions(name, n)[i]` is the entry that mirrors entry i.
    function mirror_positions(name::Symbol, n::Int)
        gs = groups(name)
        sets = [multisets(g === :sigma ? 3 : 2, e) for (g, e) in gs]
        labels(s) = isempty(s) ? [()] : [(a, r...) for a in s[1] for r in labels(s[2:end])]
        ls = labels(sets)
        length(ls) == n || error("field $name has $n entries, not $(length(ls))")
        index = Dict(l => k for (k, l) in enumerate(ls))
        return [index[ntuple(j -> mirror(gs[j].first, l[j]), length(gs))] for l in ls]
    end

    inputs(f, ρ, σ, τ) = inputs(Val(family(f)), ρ, σ, τ)
    inputs(::Val{:lda}, ρ, σ, τ) = (ρ,)
    inputs(::Val{:gga}, ρ, σ, τ) = (ρ, σ)
    inputs(::Val{:mgga}, ρ, σ, τ) = (ρ, σ, τ)

    # A symmetric point: log-uniform density and reduced gradient, τ above the von Weizsäcker bound.
    # With `free`, σαβ differs from σαα = σββ (it stays within |σαβ| ≤ σαα).
    function point(rng, free = false)
        ρ = exp10(4 * rand(rng) - 3)
        s = ρ^(8 / 3) * exp10(3 * rand(rng) - 2)
        t = s / (8 * ρ) * (1 + exp10(2 * rand(rng) - 1))
        return (ρ, ρ), (s, free ? s * (2 * rand(rng) - 1) : s, s), (t, t)
    end

    # The output fields of `f` at order K with an entry that differs from its mirror at one of N
    # symmetric points.
    function failing(f, K, N, seed, free = false)
        rng = MersenneTwister(seed)
        bad = Set{Symbol}()
        for _ in 1:N
            ρ, σ, τ = point(rng, free)
            out = xc_derivatives(f, Val(K), inputs(f, ρ, σ, τ)...)
            for (k, v) in pairs(out)
                v isa Tuple || continue
                p = mirror_positions(k, length(v))
                all(i -> v[i] === v[p[i]], eachindex(p)) || push!(bad, k)
            end
        end
        return bad
    end

    # Points per order: many where evaluation is cheap, so that a field that fails at few points is
    # still caught.
    npoints(K) = K <= 2 ? 1000 : 300

    function check(label::String, f, orders = 0:4)
        for K in orders, free in (false, true)
            @testset "$label order $K$(free ? ", free σαβ" : "")" begin
                @test isempty(failing(f, K, free ? npoints(K) ÷ 5 : npoints(K), 1, free))
            end
        end
    end

    # N points with equal channels in the type T, over the whole domain of order K: densities log-uniform from a tenth of the threshold of
    # `f` to the largest one, and 1 in 16 at or next to the threshold, half of it, or zero; σαα = σββ zero, tiny, or at a reduced
    # gradient from 1e-8 to 1e4, σαβ zero, at either bound, or between; τ zero, at or below its lower bound, or up to 1e6 times it. A point
    # outside the domain of `f` is replaced.
    function ties(f, ::Val{K}, ::Type{T}, N::Int, rng) where {K, T}
        thr = T(f isa PureXC.XC ? 1.0e-15 : f.thresholds.density)
        lo, hi = log10(Float64(thr)) - 1, log10(Float64(family(f) === :lda ? PureXC._lda_density_max(T, Val(K)) : PureXC._gga_density_max(T, Val(K)))) - 0.5
        edge = (zero(T), thr / 2, nextfloat(thr / 2), thr, prevfloat(thr), nextfloat(thr), 2 * thr, floatmin(T))
        ρ, σ, τ = zeros(T, 2, N), zeros(T, 3, N), zeros(T, 2, N)
        for j in axes(ρ, 2)
            # Half of the densities between 1e-6 and 1e3, where a calculation has most of its points.
            n = rand(rng, 1:16) == 1 ? rand(rng, edge) : T(exp10(rand(rng, Bool) ? lo + (hi - lo) * rand(rng) : 9 * rand(rng) - 6))
            g = rand(rng, 1:6)
            s = g == 1 ? zero(T) : g == 2 ? floatmin(T) : T(min(exp10(12 * rand(rng) - 8) * Float64(n)^(8 / 3), Float64(floatmax(T)) / 16))
            c = rand(rng, (zero(T), one(T), -one(T), T(2 * rand(rng) - 1)))
            w = iszero(n) ? zero(T) : T(min(Float64(s) / (8 * Float64(n)), Float64(floatmax(T)) / 16))
            t = min(rand(rng, (zero(T), w, w / 2, w * (1 + T(exp10(8 * rand(rng) - 2))))), floatmax(T) / 16)
            x = inputs(f, (n, n), (s, c * s, s), (t, t))
            PureXC._inputs_ok(f, Val(K), x...) || ((n, s, t) = (one(T), one(T) / 4, one(T)))
            ρ[:, j] .= n
            σ[1, j], σ[2, j], σ[3, j] = s, c * s, s
            τ[:, j] .= t
        end
        return inputs(f, ρ, σ, τ)
    end

    # The number of points, of `blocks` times 50000 with equal channels, at which an output of `xc_evaluate!` differs in a bit from its mirror, by field.
    function unequal(f, k::Val, ::Type{T}, blocks::Int) where {T}
        rng = Xoshiro(blocks)
        found = Dict{Symbol, Int}()
        for _ in 1:blocks
            x = ties(f, k, T, 50000, rng)
            out = xc_evaluate!(xc_outputs(f, k, x...), f, k, x...)
            for (name, a) in pairs(out)
                p = mirror_positions(name, size(a, 1))
                d = count(j -> any(i -> a[i, j] !== a[p[i], j], eachindex(p)), axes(a, 2))
                iszero(d) || (found[name] = get(found, name, 0) + d)
            end
        end
        return found
    end
end

@testitem "spin symmetry: LDA" setup = [SpinSymmetry] begin
    for (label, f) in ("lda_x" => lda_x(), "lda_c_pw" => lda_c_pw(), "lda_c_pw_mod" => lda_c_pw_mod(), "lda_c_vwn" => lda_c_vwn(), "lda_c_vwn_rpa" => lda_c_vwn_rpa(), "lda_c_pz" => lda_c_pz())
        SpinSymmetry.check(label, f)
    end
end

@testitem "spin symmetry: GGA" setup = [SpinSymmetry] begin
    for (label, f) in ("pbe_x" => pbe_x(), "pbe_c" => pbe_c(), "b88_x" => b88_x(), "lyp_c" => lyp_c(), "p86_c" => p86_c(), "mpw91_x" => mpw91_x(), "wb97x_d" => wb97x_d())
        SpinSymmetry.check(label, f, 0:2)
    end
end

# Compiling orders 3 and 4 takes most of the time of this check.
@testitem "spin symmetry: GGA, orders 3 and 4" tags = [:exhaustive] setup = [SpinSymmetry] begin
    for (label, f) in ("pbe_x" => pbe_x(), "pbe_c" => pbe_c(), "b88_x" => b88_x(), "lyp_c" => lyp_c(), "p86_c" => p86_c(), "mpw91_x" => mpw91_x(), "wb97x_d" => wb97x_d())
        SpinSymmetry.check(label, f, 3:4)
    end
end

@testitem "spin symmetry: meta-GGA" setup = [SpinSymmetry] begin
    for (label, f) in (
            "tpss_x" => tpss_x(), "tpss_c" => tpss_c(), "scan_x" => scan_x(), "scan_c" => scan_c(), "m06l_x" => m06l_x(), "m06l_c" => m06l_c(),
            "m062x_x" => m062x_x(), "m062x_c" => m062x_c(), "wb97m_v" => wb97m_v(),
        )
        SpinSymmetry.check(label, f)
    end
end

@testitem "spin symmetry: composites" setup = [SpinSymmetry] begin
    for (label, f) in ("b3lyp" => b3lyp(), "tpss" => tpss(), "m062x" => m062x())
        SpinSymmetry.check(label, f, 0:2)
    end
end

# The evaluators leave out the rule for equal channels where the two mirrored entries come out equal without it (`_ruled_fields`). This
# compares the outputs of the point loop, which LLVM vectorizes for the CPU it runs on, at many more points than the items above.
# PUREXC_TIE_BLOCKS sets the number of blocks of 50000 points of each functional, order and type.
@testitem "spin symmetry: the point loop at equal channels" tags = [:exhaustive] setup = [SpinSymmetry] begin
    blocks = parse(Int, get(ENV, "PUREXC_TIE_BLOCKS", "4"))
    for name in (
                :lda_x, :lda_c_pw, :lda_c_pw_mod, :lda_c_vwn, :lda_c_vwn_rpa, :lda_c_pz, :pbe_x, :pbe_c, :b88_x, :lyp_c, :p86_c, :mpw91_x, :wb97x_d,
                :tpss_x, :tpss_c, :scan_x, :scan_c, :m06l_x, :m06l_c, :m062x_x, :m062x_c, :wb97m_v, :pbe, :b3lyp, :b2plyp, :dsd_pbep86, :mpw2plyp,
                :tpss, :scan, :m06l, :m062x, :pbe_vdw, :b88_vdw,
            ), T in (Float64, Float32), K in 1:2
        @testset "$name $T order $K" begin
            @test SpinSymmetry.unequal(getproperty(PureXC, name)(T), Val(K), T, blocks) == Dict{Symbol, Int}()
        end
    end
end

# scan_c takes σ and τ only as totals over the channels, so at equal densities the two density derivatives are equal also where the
# channels differ in σ and τ, with equal bits on aarch64 (`_SCAN_UNRULED`). The reference is the BigFloat series at order 2, which evaluates each of the two by itself.
@testitem "spin symmetry: scan_c at equal densities with unequal gradients" tags = [:exhaustive] begin
    using PureXC, Random
    rng = Xoshiro(27)
    g = PureXC.scan_c(BigFloat)
    for T in (Float64, Float32)
        f = PureXC.scan_c(T)
        for _ in 1:500
            n = T(exp10(7 * rand(rng) - 4))
            ga, gb = T(exp10(4 * rand(rng) - 2)) * n^(T(8) / 3), T(exp10(4 * rand(rng) - 2)) * n^(T(8) / 3)
            σ = (ga, T(1.8 * rand(rng) - 0.9) * sqrt(ga) * sqrt(gb), gb)
            τ = (ga / (8 * n) * T(1 + 5 * rand(rng)), gb / (8 * n) * T(1 + 5 * rand(rng)))
            r = xc_derivatives(f, Val(1), (n, n), σ, τ)
            b = xc_derivatives(g, Val(2), big.((n, n)), big.(σ), big.(τ))
            @test σ[1] != σ[3] && τ[1] != τ[2] && (!PureXC._SCAN_UNRULED || r.vrho[1] === r.vrho[2])
            @test isapprox(b.vrho[1], b.vrho[2]; rtol = 1.0e-60)
            @test all(isapprox.(r.vrho, b.vrho; rtol = 1.0e-6))
        end
    end
end

# Off a tie the outputs are the series evaluation's: at fixed polarized points that are not ties
# (ρα ≠ ρβ, or ρα = ρβ with σαα ≠ σββ), the sum of each listed field's entries is pinned.
@testitem "spin symmetry: off-tie outputs are unchanged" begin
    using PureXC
    points = (
        ((0.31, 0.27), (0.05, 0.031, 0.04), (0.2, 0.17)),
        ((2.7, 0.0045), (1.3, 0.02, 0.0008), (4.1, 0.003)),
        ((0.4, 0.4), (0.06, 0.02, 0.05), (0.3, 0.25)),
    )
    functionals = (
        "lda_c_pw" => lda_c_pw(), "lda_c_pw_mod" => lda_c_pw_mod(), "lda_c_vwn" => lda_c_vwn(), "lda_c_vwn_rpa" => lda_c_vwn_rpa(), "lda_c_pz" => lda_c_pz(),
        "pbe_c" => pbe_c(), "p86_c" => p86_c(), "lyp_c" => lyp_c(), "wb97x_d" => wb97x_d(), "tpss_c" => tpss_c(), "scan_c" => scan_c(),
        "m06l_c" => m06l_c(), "m062x_c" => m062x_c(), "b3lyp" => b3lyp(), "tpss" => tpss(),
    )
    expected = (
        ("lda_c_pw", 1, (:e => -0x1.3cb155a00468ap-5, :v3rho3 => -0x1.8be3edacf853bp-2)),
        ("lda_c_pw", 2, (:e => -0x1.d32ab9dad00f9p-4, :v3rho3 => -0x1.438fd5a5ff9c5p+8)),
        ("lda_c_pw_mod", 1, (:e => -0x1.3cb10fe873503p-5, :v3rho3 => -0x1.8be3d1154a53p-2)),
        ("lda_c_pw_mod", 2, (:e => -0x1.d32bd0119b9b6p-4, :v3rho3 => -0x1.438e33f4450a6p+8)),
        ("lda_c_vwn", 1, (:e => -0x1.3e50b360b9e57p-5, :v3rho3 => -0x1.82776414e2ed2p-2)),
        ("lda_c_vwn", 2, (:e => -0x1.d28436b73c1ffp-4, :v3rho3 => -0x1.4878c2c0ebbfap+8)),
        ("lda_c_vwn_rpa", 1, (:e => -0x1.9ca895c67e7eap-5, :v3rho3 => -0x1.d061c9878b003p-2)),
        ("lda_c_vwn_rpa", 2, (:e => -0x1.619a7e7ec2f53p-3, :v3rho3 => -0x1.3a912565495ecp+8)),
        ("lda_c_pz", 1, (:e => -0x1.3a4774086a566p-5, :v3rho3 => -0x1.e3995c37a01bdp-2)),
        ("lda_c_pz", 2, (:e => -0x1.d3ddc15189071p-4, :v3rho3 => -0x1.3925fa595d782p+8)),
        ("pbe_c", 1, (:e => -0x1.322e1c70af561p-5, :v3rho3 => -0x1.2038fafe9b7c2p-1, :v3rho2sigma => 0x1.37bfb5c52ea1p-1, :v3rhosigma2 => 0x1.e62862fe58dcp-2, :v3sigma3 => 0x1.52eb8857aa3bcp-4)),
        ("pbe_c", 2, (:e => -0x1.ce46c05797812p-4, :v3rho3 => -0x1.0ba3d534d6345p+8, :v3rho2sigma => -0x1.26953d6eb9042p-1, :v3rhosigma2 => 0x1.ae9ae47d3491p-11, :v3sigma3 => 0x1.30e3784fe697ep-16)),
        ("p86_c", 1, (:e => -0x1.30dbe2855485dp-5, :v3rho3 => -0x1.28e44cb9b6216p-1, :v3rho2sigma => 0x1.b490dfad4b87ap-2, :v3rhosigma2 => 0x1.bceb07bb5f279p-2, :v3sigma3 => 0x1.06f1db9ed0724p-1)),
        ("p86_c", 2, (:e => -0x1.cf429f248c521p-4, :v3rho3 => -0x1.39182bafe120dp+8, :v3rho2sigma => -0x1.fe1008e2d956fp-12, :v3rhosigma2 => 0x1.0bfc6f64eb153p-11, :v3sigma3 => 0x1.605da6477d67cp-12)),
        ("lyp_c", 1, (:e => -0x1.a26a797f8e7b8p-6, :v3rho3 => -0x1.413b8a8dff46ap-1, :v3rho2sigma => 0x1.dea1ebf54d63fp-3, :v3rhosigma2 => -0x0p+0, :v3sigma3 => 0x0p+0)),
        ("lyp_c", 2, (:e => -0x1.6cf2ed6309717p-10, :v3rho3 => -0x1.5114a0a058ae8p+0, :v3rho2sigma => 0x1.7e86f6a8f8027p-7, :v3rhosigma2 => -0x0p+0, :v3sigma3 => 0x0p+0)),
        ("wb97x_d", 1, (:e => -0x1.0b7a18869dc6p-2, :v3rho3 => 0x1.999d2ed5c9134p+0, :v3rho2sigma => 0x1.0565114b60826p+3, :v3rhosigma2 => -0x1.af5b3357e1382p+5, :v3sigma3 => 0x1.ef233964e76f6p+7)),
        ("wb97x_d", 2, (:e => -0x1.4bbd34216074p+1, :v3rho3 => 0x1.33bfe7f32f9e2p+17, :v3rho2sigma => -0x1.948f205789178p+17, :v3rhosigma2 => -0x1.0689f390451dp+15, :v3sigma3 => 0x1.02e47debaa20fp+22)),
        ("tpss_c", 1, (:e => -0x1.31b55c943cad9p-5, :v3rho3 => -0x1.181c616f9ce5p-1, :v3rho2sigma => 0x1.1dcd2c985c8afp-1, :v3rho2tau => 0x1.854a3d5cdc1e4p-8, :v3rhosigma2 => 0x1.e43cff9b0b71bp-2, :v3rhosigmatau => 0x1.8cbfa2ce3756ep-5, :v3rhotau2 => -0x1.0afb9ea6d691fp-6, :v3sigma3 => 0x1.51acdc6b98cf6p-7, :v3sigma2tau => -0x1.3162dad40f2bap-1, :v3sigmatau2 => 0x1.b90d165f2ffb3p-2, :v3tau3 => -0x1.f4ad41657385p-4)),
        ("tpss_c", 2, (:e => -0x1.ce4668675297ep-4, :v3rho3 => -0x1.0af146eb5a4a1p+8, :v3rho2sigma => -0x1.79f8bf518aa59p+5, :v3rho2tau => -0x1.15a50cf746c18p-7, :v3rhosigma2 => 0x1.4e72a63b2d9bcp+10, :v3rhosigmatau => 0x1.14b53d76fdbaap-4, :v3rhotau2 => -0x1.52fae3245fd2p-12, :v3sigma3 => -0x1.40d9a20e94ef5p+15, :v3sigma2tau => -0x1.4e8f5070dba29p+0, :v3sigmatau2 => 0x1.16936513cc26ep-13, :v3tau3 => -0x1.0f180109312c2p-15)),
        ("scan_c", 1, (:e => -0x1.3effec8874b0fp-6, :v3rho3 => -0x1.9e8e84cec518p-2, :v3rho2sigma => 0x1.ae1a4b1f4414cp+0, :v3rho2tau => -0x1.af6360d698474p-1, :v3rhosigma2 => 0x1.cbbd5d1706ed2p-1, :v3rhosigmatau => -0x1.29a792dfadd5ap+0, :v3rhotau2 => 0x1.8cebb0cb31548p-1, :v3sigma3 => 0x1.36b39b8b2751ep-3, :v3sigma2tau => -0x1.b61ed64dec29fp-3, :v3sigmatau2 => 0x1.9b8a2bea4559p-3, :v3tau3 => -0x1.4d249c6c85a64p-3)),
        ("scan_c", 2, (:e => -0x1.e36950cb27009p-7, :v3rho3 => -0x1.f3ce4edc5a85p+3, :v3rho2sigma => -0x1.419ea4e5571a4p-4, :v3rho2tau => 0x1.2b69c7f7969fp-3, :v3rhosigma2 => 0x1.cbff4001f1de4p-14, :v3rhosigmatau => -0x1.4f2176c76c49p-14, :v3rhotau2 => 0x1.b6e4a3933ce2cp-13, :v3sigma3 => 0x1.c0e6d834128f4p-18, :v3sigma2tau => -0x1.6ca671e7c507ep-16, :v3sigmatau2 => 0x1.0cb1c050d0671p-15, :v3tau3 => -0x1.4137f0eb2738ep-14)),
        ("m06l_c", 1, (:e => -0x1.008382798c8dfp-6, :v3rho3 => -0x1.49125f3083e49p+2, :v3rho2sigma => 0x1.324c4b90248eep+3, :v3rho2tau => 0x1.9f31b3ff81d05p-3, :v3rhosigma2 => -0x1.5303beead1e9cp+2, :v3rhosigmatau => -0x1.dd55e871835e2p-1, :v3rhotau2 => -0x1.045ec5c88171bp-2, :v3sigma3 => -0x1.32904eacf16f9p+5, :v3sigma2tau => -0x1.d22080dca700ep-3, :v3sigmatau2 => -0x1.6ffb49827451cp+0, :v3tau3 => 0x1.2a4325707e6e8p+0)),
        ("m06l_c", 2, (:e => 0x1.93c5ee591c0bp-5, :v3rho3 => -0x1.0527e0da76c9p+19, :v3rho2sigma => 0x1.62ac97c54babbp+22, :v3rho2tau => 0x1.e7dc76e30e674p+14, :v3rhosigma2 => -0x1.e1fa49743213dp+24, :v3rhosigmatau => -0x1.607424c16f497p+19, :v3rhotau2 => 0x1.474fb51593f12p+16, :v3sigma3 => 0x1.208f0e46fd439p+31, :v3sigma2tau => -0x1.578c19b982974p+26, :v3sigmatau2 => 0x1.159dbc1a44091p+20, :v3tau3 => -0x1.256755bfd801ap+13)),
        ("m062x_c", 1, (:e => -0x1.c43de62ce647p-6, :v3rho3 => -0x1.16304494bbd1ep+1, :v3rho2sigma => -0x1.afa82a9c40a71p-1, :v3rho2tau => 0x1.ef7cc96c49cfp-3, :v3rhosigma2 => 0x1.38026f501637ap+2, :v3rhosigmatau => 0x1.067cc4e001a8p-6, :v3rhotau2 => -0x1.7bb635e939fb2p-4, :v3sigma3 => 0x1.440849e294887p+4, :v3sigma2tau => -0x1.5fbd11b84ab6bp-3, :v3sigmatau2 => -0x1.bd5e153cff1a3p+1, :v3tau3 => 0x1.388f06180b78cp+1)),
        ("m062x_c", 2, (:e => 0x1.6654606a4913p-4, :v3rho3 => -0x1.02b752e42f75bp+18, :v3rho2sigma => -0x1.c8d1122f04698p+16, :v3rho2tau => 0x1.6f2987dc2ca6fp+17, :v3rhosigma2 => 0x1.c6dc3bba74bc8p+26, :v3rhosigmatau => -0x1.b36121238d7a7p+21, :v3rhotau2 => 0x1.8ea6f7064188ep+9, :v3sigma3 => -0x1.a99f15c205d31p+31, :v3sigma2tau => 0x1.3c86675886c6bp+26, :v3sigmatau2 => -0x1.62a007fe8f692p+19, :v3tau3 => 0x1.bf5eb3056daa4p+13)),
        ("b3lyp", 1, (:e => -0x1.4559c8e1dd407p-2, :v3rho3 => 0x1.b2ab572d55bf2p+1, :v3rho2sigma => -0x1.74a51ed15afc8p-1, :v3rhosigma2 => -0x1.4e6a02be365ecp-2, :v3sigma3 => -0x1.9b4349de48b6p-3)),
        ("b3lyp", 2, (:e => -0x1.6adf9a188ecd1p+1, :v3rho3 => -0x1.189e67537ff9dp+11, :v3rho2sigma => 0x1.41830ecf43626p+12, :v3rhosigma2 => 0x1.943cbc8fb8405p+13, :v3sigma3 => -0x1.1af0843db4bc1p+19)),
        ("tpss", 1, (:e => -0x1.9948d016de32dp-2, :v3rho3 => 0x1.29ad262563df6p+2, :v3rho2sigma => -0x1.64396104aa747p-1, :v3rho2tau => -0x1.fedf0dc18313cp-4, :v3rhosigma2 => 0x1.9f1550de46dc2p+1, :v3rhosigmatau => -0x1.59edb775f58bap-1, :v3rhotau2 => 0x1.8f4caa3057c9p-2, :v3sigma3 => -0x1.c76e616cd54dp+1, :v3sigma2tau => 0x1.7ad2779026146p+2, :v3sigmatau2 => -0x1.4b5e8c3e922c2p+2, :v3tau3 => 0x1.65338d17d6e58p+1)),
        ("tpss", 2, (:e => -0x1.d353784b0b0b2p+1, :v3rho3 => -0x1.e799928411728p+14, :v3rho2sigma => 0x1.9abee47d7b0dp+18, :v3rho2tau => 0x1.0dca79982ab63p+12, :v3rhosigma2 => -0x1.9ba43e62ab2ap+21, :v3rhosigmatau => -0x1.5252c85ec134p+16, :v3rhotau2 => -0x1.76b868d3bf657p+7, :v3sigma3 => -0x1.0d1b100a3c2c1p+27, :v3sigma2tau => 0x1.47bbd3b3fc7c6p+20, :v3sigmatau2 => 0x1.417540d2457d3p+16, :v3tau3 => -0x1.71b83b0c5d60bp+12)),
        # Point 3 ties ρ but not σ: not a tie, so unchanged.
        ("pbe_c", 3, (:e => -0x1.bfb6cd8c53cedp-5, :v3rho3 => -0x1.0a6281d5cf927p-2, :v3rho2sigma => 0x1.10af83d86198ep-2, :v3rhosigma2 => 0x1.e5e8697cc175ap-4, :v3sigma3 => 0x1.ba68e6c8d4c78p-7)),
        ("p86_c", 3, (:e => -0x1.bcb3d3136b40cp-5, :v3rho3 => -0x1.265557bb0ec67p-2, :v3rho2sigma => 0x1.8ade1ff49903ap-3, :v3rhosigma2 => 0x1.3f8a920c2d2ebp-3, :v3sigma3 => 0x1.e49940fa85c7cp-3)),
        ("lyp_c", 3, (:e => -0x1.2d21ace3325eap-5, :v3rho3 => -0x1.170e10f7b38c9p-2, :v3rho2sigma => 0x1.25fef41186bf2p-4, :v3rhosigma2 => -0x0p+0, :v3sigma3 => 0x0p+0)),
        ("wb97x_d", 3, (:e => -0x1.9ec204d3551c3p-2, :v3rho3 => 0x1.5826fbfcbcbcep+2, :v3rho2sigma => -0x1.fedcb766c6553p+2, :v3rhosigma2 => 0x1.9a07983214b7dp+2, :v3sigma3 => 0x1.2ccfcacba108fp+6)),
        ("tpss_c", 3, (:e => -0x1.bf8cc34e7da34p-5, :v3rho3 => -0x1.08f0c993784a3p-2, :v3rho2sigma => 0x1.0d49edc9b1f8cp-2, :v3rho2tau => 0x1.4db2f2f966eacp-13, :v3rhosigma2 => 0x1.8f53055d3ac5ap-4, :v3rhosigmatau => 0x1.99a5dfc95b2d8p-7, :v3rhotau2 => -0x1.1e96b9a79dff2p-9, :v3sigma3 => 0x1.164efdd9f331p-9, :v3sigma2tau => -0x1.289c7bfef5bdbp-3, :v3sigmatau2 => 0x1.105a21a8cd56dp-4, :v3tau3 => -0x1.91e228dfe25dp-7)),
        ("scan_c", 3, (:e => -0x1.b9f622ed237dp-6, :v3rho3 => -0x1.439eb2d4dfedep-4, :v3rho2sigma => 0x1.319c0e5f591f2p-1, :v3rho2tau => -0x1.ac9e03e4a32e5p-2, :v3rhosigma2 => 0x1.841233f845dfcp-3, :v3rhosigmatau => -0x1.4bf9eb623753bp-2, :v3rhotau2 => 0x1.21076d94648bcp-2, :v3sigma3 => 0x1.4b940b9cb7e9fp-6, :v3sigma2tau => -0x1.313b42bf79cd3p-5, :v3sigmatau2 => 0x1.6dc1602aa1cebp-5, :v3tau3 => -0x1.8ac8bfb7abfbcp-5)),
        ("m06l_c", 3, (:e => -0x1.398903264351ep-6, :v3rho3 => -0x1.1def78311075fp+0, :v3rho2sigma => 0x1.62dad00c5e056p+1, :v3rho2tau => -0x1.6d5451a342552p-4, :v3rhosigma2 => -0x1.f75a44b69ee5ep+1, :v3rhosigmatau => -0x1.33a0f6eb605bap-3, :v3rhotau2 => -0x1.6fe6d33b37768p-4, :v3sigma3 => -0x1.7a6d8b8a4f79ep+2, :v3sigma2tau => -0x1.2de42bfad6a32p-2, :v3sigmatau2 => -0x1.06b37e1f09872p-1, :v3tau3 => 0x1.62fa20705c0eap-2)),
        ("m062x_c", 3, (:e => -0x1.48006a86189f6p-5, :v3rho3 => -0x1.41ac5c8dcaf42p+0, :v3rho2sigma => 0x1.dd2e14c2fe988p-6, :v3rho2tau => 0x1.8e9b7a894b69ep-4, :v3rhosigma2 => 0x1.34c2081840432p+1, :v3rhosigmatau => -0x1.4106c97110f5fp-5, :v3rhotau2 => -0x1.d1ae322528c3bp-6, :v3sigma3 => 0x1.98a0e60422e3p+1, :v3sigma2tau => 0x1.aafcd3b11b094p-4, :v3sigmatau2 => -0x1.19892da6404a3p+0, :v3tau3 => 0x1.455f2ba03a6ep-1)),
        ("b3lyp", 3, (:e => -0x1.eeef195342651p-2, :v3rho3 => 0x1.ec2045da404c4p+0, :v3rho2sigma => -0x1.20c601a10b59cp-2, :v3rhosigma2 => -0x1.3f63817ccd5dap-4, :v3sigma3 => -0x1.1d124a1f75c54p-5)),
        ("tpss", 3, (:e => -0x1.37fad70744ff9p-1, :v3rho3 => 0x1.448cf90653d88p+1, :v3rho2sigma => -0x1.72d4de434d3ep-7, :v3rho2tau => -0x1.4ef2e84db264ep-4, :v3rhosigma2 => 0x1.335898f328fbep-1, :v3rhosigmatau => -0x1.bf40b23542416p-5, :v3rhotau2 => 0x1.60bb082daf14p-4, :v3sigma3 => -0x1.94e4b0e6d3dbap-1, :v3sigma2tau => 0x1.4251feae0eac3p+0, :v3sigmatau2 => -0x1.3eb4412e244c5p+0, :v3tau3 => 0x1.2c7ca6213d821p-1)),
    )
    for (label, j, fields) in expected
        f = only(last(p) for p in functionals if first(p) == label)
        ρ, σ, τ = points[j]
        args = family(f) === :lda ? (ρ,) : family(f) === :gga ? (ρ, σ) : (ρ, σ, τ)
        out = xc_derivatives(f, Val(3), args...)
        for (k, want) in fields
            v = out[k]
            @test Float64(v isa Tuple ? sum(v) : v) === want
        end
    end
end

# The copy is a function of the output field names: each entry that mirrors an earlier one takes
# its value at a tie and keeps its own elsewhere.
@testitem "spin symmetry: mirror copy" tags = [:checks] begin
    using PureXC, StrictModeTest
    r = (e = 1.0, vrho = (1.0, 2.0), v2rhosigma = (1.0, 2.0, 3.0, 4.0, 5.0, 6.0), v2tau2 = (1.0, 2.0, 3.0))
    t = PureXC._mirror_entries(r, true)
    @test t.e === 1.0
    @test t.vrho === (1.0, 1.0)
    @test t.v2rhosigma === (1.0, 2.0, 3.0, 3.0, 2.0, 1.0)
    @test t.v2tau2 === (1.0, 2.0, 1.0)
    @test PureXC._mirror_entries(r, false) === r
    @test PureXC._mirror_ties(r, 0.3) === r
    @test PureXC._mirror_ties(r, (0.3, 0.4)) === r
    @test PureXC._mirror_ties(r, (0.3, 0.3)).vrho === (1.0, 1.0)
    R = typeof(r)
    sigs = Any[
        (PureXC._mirror_entries, (R, Bool)), (PureXC._mirror_ties, (R, Float64)), (PureXC._mirror_ties, (R, NTuple{2, Float64})),
        (PureXC._mirror_ties, (R, NTuple{2, Float64}, NTuple{3, Float64})),
        (PureXC._mirror_ties, (R, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64})),
    ]
    # An evaluator applies the rule to the fields that need it (`_ruled_fields`).
    @test PureXC._mirror_fields(r, Val((:vrho,)), (0.3, 0.3)) === merge(r, (vrho = (1.0, 1.0),))
    @test PureXC._mirror_fields(r, Val(()), (0.3, 0.3)) === r && PureXC._mirror_fields(r, nothing, (0.3, 0.3)) === t
    P = NTuple{2, Float64}
    for V in (Nothing, Val{()}, Val{(:vrho,)})
        push!(sigs, (PureXC._mirror_fields, (R, V, P)), (PureXC._mirror_fields, (R, V, Float64)))
    end
    push!(sigs, (PureXC._ruled_fields, (typeof(scan_c()), Val{1})))
    # A sum applies the rule to a term that leaves it out, except to the terms of scan.
    @test PureXC._mirror_term(r, lda_c_pw(), Val(()), (0.3, 0.3)) === t && PureXC._mirror_term(r, scan_c(), Val(()), (0.3, 0.3)) === r
    push!(sigs, (PureXC._mirror_term, (R, typeof(lda_c_pw()), Val{()}, P)), (PureXC._mirror_term, (R, typeof(scan_c()), Val{()}, P)))
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test length(fs) == 2 * length(sigs) && iszero(StrictModeTest.StrictMode.nfailures(fs))
end
