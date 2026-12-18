# Spin symmetry of the polarized outputs, bit for bit: at ρα = ρβ, σαα = σββ = σαβ and τα = τβ every
# output entry equals its α↔β mirror. `BROKEN` lists, per functional and order, the output fields
# that do not yet hold it; each is `@test_broken`, so an entry that starts to hold fails the test
# until it is removed from the list.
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
    function point(rng)
        ρ = exp10(4 * rand(rng) - 3)
        s = ρ^(8 / 3) * exp10(3 * rand(rng) - 2)
        t = s / (8 * ρ) * (1 + exp10(2 * rand(rng) - 1))
        return (ρ, ρ), (s, s, s), (t, t)
    end

    # The output fields of `f` at order K with an entry that differs from its mirror at one of N
    # symmetric points.
    function failing(f, K, N, seed)
        rng = MersenneTwister(seed)
        bad = Set{Symbol}()
        for _ in 1:N
            ρ, σ, τ = point(rng)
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

    # Fields that do not hold, by functional and order.
    const _LDA_C = Dict(3 => [:v3rho3], 4 => [:v3rho3, :v4rho4])
    const _M06_C = Dict(3 => [:v3rho3], 4 => [:v3rho3, :v4rho2sigma2, :v4rho2tau2, :v4rho3sigma, :v4rho3tau, :v4rho4, :v4sigma4, :v4tau4])
    const BROKEN = Dict{String, Dict{Int, Vector{Symbol}}}(
        "lda_c_pw" => _LDA_C, "lda_c_pw_mod" => _LDA_C, "lda_c_vwn" => _LDA_C, "lda_c_vwn_rpa" => _LDA_C, "lda_c_pz" => _LDA_C,
        "pbe_c" => Dict(4 => [:v4rho4, :v4sigma4]),
        "lyp_c" => Dict(
            2 => [:v2rho2], 3 => [:v2rho2, :v3rho2sigma, :v3rho3],
            4 => [:v2rho2, :v3rho2sigma, :v3rho3, :v4rho3sigma, :v4rho4],
        ),
        "p86_c" => Dict(3 => [:v3rho3], 4 => [:v3rho3, :v4rho3sigma, :v4rho4]),
        "wb97x_d" => Dict(
            1 => [:vrho], 2 => [:v2rho2, :v2rhosigma, :vrho],
            3 => [:v2rho2, :v2rhosigma, :v3rho2sigma, :v3rho3, :v3rhosigma2, :vrho],
            4 => [:v2rho2, :v2rhosigma, :v3rho2sigma, :v3rho3, :v3rhosigma2, :v4rho2sigma2, :v4rho3sigma, :v4rho4, :v4rhosigma3, :v4sigma4, :vrho],
        ),
        "tpss_c" => Dict(
            2 => [:v2rho2, :v2sigma2],
            3 => [:v2sigma2, :v3rho2sigma, :v3rho2tau, :v3rho3, :v3rhosigma2, :v3sigma2tau, :v3sigma3],
            4 => [
                :v2sigma2, :v3rho2sigma, :v3rho2tau, :v3rho3, :v3rhosigma2, :v3sigma2tau, :v3sigma3, :v4rho2sigma2, :v4rho2sigmatau, :v4rho2tau2,
                :v4rho3sigma, :v4rho3tau, :v4rho4, :v4rhosigma2tau, :v4rhosigma3, :v4sigma2tau2, :v4sigma3tau, :v4sigma4, :v4tau4,
            ],
        ),
        "scan_c" => Dict(
            1 => [:vrho], 2 => [:v2rho2, :v2rhosigma, :v2rhotau, :vrho],
            3 => [:v2rho2, :v2rhosigma, :v2rhotau, :v3rho2sigma, :v3rho2tau, :v3rho3, :v3rhosigma2, :v3rhosigmatau, :v3rhotau2, :vrho],
            4 => [
                :v2rho2, :v2rhosigma, :v2rhotau, :v3rho2sigma, :v3rho2tau, :v3rho3, :v3rhosigma2, :v3rhosigmatau, :v3rhotau2, :v4rho2sigma2,
                :v4rho2sigmatau, :v4rho2tau2, :v4rho3sigma, :v4rho3tau, :v4rho4, :v4rhosigma2tau, :v4rhosigma3, :v4rhosigmatau2, :v4rhotau3, :vrho,
            ],
        ),
        "m06l_c" => _M06_C, "m062x_c" => _M06_C,
        "wb97m_v" => Dict(
            1 => [:vrho, :vtau], 2 => [:v2rho2, :v2rhosigma, :v2rhotau, :v2sigmatau, :v2tau2, :vrho, :vtau],
            3 => [
                :v2rho2, :v2rhosigma, :v2rhotau, :v2sigmatau, :v2tau2, :v3rho2sigma, :v3rho2tau, :v3rho3, :v3rhosigma2, :v3rhosigmatau,
                :v3rhotau2, :v3sigma2tau, :v3sigmatau2, :v3tau3, :vrho, :vtau,
            ],
            4 => [
                :v2rho2, :v2rhosigma, :v2rhotau, :v2sigmatau, :v2tau2, :v3rho2sigma, :v3rho2tau, :v3rho3, :v3rhosigma2, :v3rhosigmatau, :v3rhotau2,
                :v3sigma2tau, :v3sigmatau2, :v3tau3, :v4rho2sigma2, :v4rho2sigmatau, :v4rho2tau2, :v4rho3sigma, :v4rho3tau, :v4rho4, :v4rhosigma2tau,
                :v4rhosigma3, :v4rhosigmatau2, :v4rhotau3, :v4sigma2tau2, :v4sigma3tau, :v4sigma4, :v4sigmatau3, :v4tau4, :vrho, :vtau,
            ],
        ),
        "b3lyp" => Dict(2 => [:v2rho2]),
        "tpss" => Dict(2 => [:v2sigma2]),
    )

    function check(label::String, f, orders = 0:4)
        broken = get(BROKEN, label, Dict{Int, Vector{Symbol}}())
        for K in orders
            bad = failing(f, K, npoints(K), 1)
            expected = Set(get(broken, K, Symbol[]))
            @testset "$label order $K" begin
                @test isempty(setdiff(bad, expected))
                for k in sort!(collect(expected))
                    @test_broken !(k in bad)
                end
            end
        end
    end
end

@testitem "spin symmetry: LDA" setup = [SpinSymmetry] begin
    for (label, f) in ("lda_x" => lda_x(), "lda_c_pw" => lda_c_pw(), "lda_c_pw_mod" => lda_c_pw_mod(), "lda_c_vwn" => lda_c_vwn(), "lda_c_vwn_rpa" => lda_c_vwn_rpa(), "lda_c_pz" => lda_c_pz())
        SpinSymmetry.check(label, f)
    end
end

@testitem "spin symmetry: GGA" setup = [SpinSymmetry] begin
    for (label, f) in ("pbe_x" => pbe_x(), "pbe_c" => pbe_c(), "b88_x" => b88_x(), "lyp_c" => lyp_c(), "p86_c" => p86_c(), "mpw91_x" => mpw91_x(), "wb97x_d" => wb97x_d())
        SpinSymmetry.check(label, f)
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
