# The converter of the math files, `gen/convert.jl`, on small files written here, one per feature. The generated
# text is evaluated in PureXC under names no math file has, and its energies and derivatives are compared with a
# hand-written functional or with the formula written out in the test.

@testmodule ConvertSupport begin
    using PureXC
    include(joinpath(@__DIR__, "..", "gen", "convert.jl"))
    using .ConvertMath

    const SOURCE = "[source]\ndoi = []\nchecked = \"libxc\"\n"
    header(name, libxc, frame, more = "") = "format = 1\nname = \"$name\"\nlibxc = \"$libxc\"\nid = 1\nframe = \"$frame\"\n$more$SOURCE"

    # The files (family, name, text) and hints (name, text) converted together.
    function converted(files, hints = (), names = String[])
        mktempdir() do dir
            root, hint_dir = joinpath(dir, "math"), joinpath(dir, "hints")
            mkpath(hint_dir)
            for (family, name, text) in files
                mkpath(joinpath(root, family))
                write(joinpath(root, family, name * ".toml"), text)
            end
            for (name, text) in hints
                write(joinpath(hint_dir, name * ".toml"), text)
            end
            return convert_all(root, hint_dir, names)
        end
    end
    # The same, with the generated methods defined in PureXC.
    function loaded(files, hints = ())
        out, failures = converted(files, hints)
        isempty(failures) || error(join(failures, "\n"))
        # The functions of PureTaylor the files call are imported by the index.
        imports = match(r"^using PureTaylor: .*$"m, out["generated.jl"])
        isnothing(imports) || Base.include_string(PureXC, String(imports.match))
        for p in sort!(collect(keys(out)))
            p == "generated.jl" || Base.include_string(PureXC, out[p], p)
        end
        return out
    end
    get_functional(name, T = Float64; kw...) = Base.invokelatest(math_functional, Val(name), T; kw...)
    # With the parameters and constants held in P.
    typed_functional(name, T, P; kw...) = Base.invokelatest(math_functional, Val(name), T, P; kw...)
    derivatives_of(f, k, x...) = Base.invokelatest(xc_derivatives, f, Val(k), x...)
    energy_of(f, x...) = Base.invokelatest(energy_density, f, x...)

    # Whether every entry of two outputs agrees within `tol` relative to the largest entry of its field.
    flat(x::Real) = [big(x)]
    flat(x::Tuple) = collect(big.(x))
    function agree(a::NamedTuple, b::NamedTuple, tol)
        keys(a) == keys(b) || return false
        return all(k -> maximum(abs, flat(a[k]) .- flat(b[k])) <= tol * maximum(abs, flat(b[k])), keys(a))
    end
end

@testitem "converter: exchange frames against the hand kernels" tags = [:generated] setup = [ConvertSupport] begin
    using .ConvertSupport: header, loaded, get_functional, typed_functional, derivatives_of, agree
    out = loaded(
        [
            ("lda", "t_slater_x", header("t_slater_x", "lda_x_t", "lda_x") * "[constants]\nax = \"-(3//4) * cbrt(3 / pi)\"\n[define]\neps = \"ax * cbrt(n)\"\n[result]\nenergy_per_particle = \"eps\"\n"),
            ("gga", "t_pbe_x", header("t_pbe_x", "gga_x_t", "gga_x") * "[params]\nkappa = \"0.804\"\nmu = \"0.2195149727645171\"\n[define]\nx = \"mu * s^2 / kappa\"\nF = \"1 + kappa - kappa / (1 + x)\"\n[result]\nenhancement = \"F\"\n[variant.t_pbe_sol_x]\nlibxc = \"gga_x_t2\"\nid = 2\nmu = \"10//81\"\n"),
        ],
        [("t_pbe_x", "[define]\nF = \"ifelse(x <= 1, 1 + mu * s^2 / (1 + x), 1 + kappa - kappa / (1 + x))\"\n")],
    )
    s, p = get_functional(:t_slater_x), get_functional(:t_pbe_x)
    @test family(s) === :lda && kind(s) === :exchange && family(p) === :gga
    for k in 0:2
        @test agree(derivatives_of(s, k, 0.3), xc_derivatives(lda_x(), Val(k), 0.3), 1.0e-14)
        @test agree(derivatives_of(s, k, (0.3, 0.01)), xc_derivatives(lda_x(), Val(k), (0.3, 0.01)), 1.0e-14)
        for (n, g) in ((0.3, 0.2), (1.0e-3, 40.0))
            @test agree(derivatives_of(p, k, n, g), xc_derivatives(pbe_x(), Val(k), n, g), 1.0e-11)
            @test agree(derivatives_of(p, k, (n, n / 5), (g, g / 9, g / 4)), xc_derivatives(pbe_x(), Val(k), (n, n / 5), (g, g / 9, g / 4)), 1.0e-11)
        end
    end
    # A variant shares the type of its file.
    @test typeof(get_functional(:t_pbe_sol_x)) === typeof(p)
    # Float32 holds the parameters in Float64.
    @test derivatives_of(get_functional(:t_pbe_x, Float32), 1, 0.3f0, 0.2f0) === map(Float32, derivatives_of(p, 1, Float64(0.3f0), Float64(0.2f0)))
    # Asked for, Float32 holds and evaluates everything in Float32, from tables rounded once.
    q = typed_functional(:t_pbe_x, Float32, Float32)
    @test q.params.kappa === 0.804f0 && q.params.mu === Float32(big"0.2195149727645171") && get_functional(:t_pbe_x, Float32).params.kappa === 0.804
    for k in 0:2
        @test agree(derivatives_of(q, k, 0.3f0, 0.2f0), derivatives_of(p, k, Float64(0.3f0), Float64(0.2f0)), 1.0e-4)
    end
    @test_throws ArgumentError typed_functional(:t_pbe_x, Float64, Float32)
    @test PureXC._with_number_type(get_functional(:t_pbe_x, Float32), Float32) isa PureXC.MathGGA{:t_pbe_x, Float32, Float64}
    @test PureXC._math_constants(Val(:t_slater_x), Float32) == map(x -> Float32(x), PureXC._math_constants(Val(:t_slater_x), BigFloat))
end

@testitem "converter: correlation frames, components, arrays and the opposite-spin part" tags = [:generated] setup = [ConvertSupport] begin
    using .ConvertSupport: header, loaded, get_functional, derivatives_of, energy_of, agree
    series = "poly(gss * x_s^2 / (1 + gss * x_s^2), css)"
    loaded(
        [
            ("lda", "t_c", header("t_c", "lda_c_t", "lda_c") * "[params]\na = \"0.03\"\n[result]\nenergy_per_particle = \"-a * log1p(1 / rs) * (1 - zeta^4) - a^2 * ((1 + zeta)^(4//3) + (1 - zeta)^(4//3))\"\n"),
            ("gga", "t_gc", header("t_gc", "gga_c_t", "gga_c", "use = [\"lda_c_pw_mod\"]\n") * "[params]\ng = \"0.031\"\n[result]\nenergy_per_particle = \"lda_c_pw_mod + g * phi_^3 * log1p(t^2)\"\n[define]\nphi_ = \"((1 + zeta)^(2//3) + (1 - zeta)^(2//3)) / 2\"\n"),
            ("gga", "t_b97_c", header("t_b97_c", "gga_c_t3", "general", "use = [\"lda_c_pw\"]\n") * "[params]\ngss = \"0.2\"\ngos = \"0.006\"\n[params.arrays]\ncss = [\"1.0\", \"-2.3\", \"0.4\"]\ncop = [\"0.9\", \"0.7\", \"-0.1\"]\n[spin]\ness_s = \"lda_c_pw_s * $series\"\n[define]\nxav2 = \"(x_a^2 + x_b^2) / 2\"\neos = \"n * lda_c_pw - lda_c_pw_a - lda_c_pw_b\"\n[result]\nenergy_per_volume = \"ess_a + ess_b + eos * poly(gos * xav2 / (1 + gos * xav2), cop)\"\n"),
        ],
    )
    b = BigFloat
    rs(n) = cbrt(3 / (4 * b(π) * n))
    eps(n, z) = (a = big"0.03"; -a * log1p(1 / rs(n)) * (1 - z^4) - a^2 * (cbrt(1 + z)^4 + cbrt(1 - z)^4))
    c = get_functional(:t_c)
    for r in ((0.3, 0.1), (0.2, 1.0e-6), (0.25, 0.25))
        n = b(r[1]) + b(r[2])
        @test energy_of(c, r) ≈ n * eps(n, (b(r[1]) - b(r[2])) / n) rtol = 1.0e-13
    end
    @test energy_of(c, 0.5) ≈ energy_of(c, (0.25, 0.25)) rtol = 1.0e-14

    g = get_functional(:t_gc)
    r, s = (0.3, 0.1), (0.05, 0.02, 0.04)
    n, z, st = b(r[1]) + b(r[2]), (b(r[1]) - b(r[2])) / (b(r[1]) + b(r[2])), b(s[1]) + 2 * b(s[2]) + b(s[3])
    φ = (cbrt(1 + z)^2 + cbrt(1 - z)^2) / 2
    t2 = b(π) * st / (16 * cbrt(3 * b(π)^2) * φ^2 * cbrt(n)^7)
    @test energy_of(g, r, s) ≈ energy_density(lda_c_pw_mod(), r) + n * big"0.031" * φ^3 * log1p(t2) rtol = 1.0e-13
    # σ enters by |∇n|² alone.
    v = derivatives_of(g, 1, r, s).vsigma
    @test v[2] ≈ 2 * v[1] && v[3] ≈ v[1]

    h = get_functional(:t_b97_c)
    pw = lda_c_pw(BigFloat)
    ess(n, g) = n * PureXC._ueg_g1(pw, n) * (u = big"0.2" * g / cbrt(n)^8; u = u / (1 + u); 1 - big"2.3" * u + big"0.4" * u^2)
    na, nb = b(r[1]), b(r[2])
    ea, eb = na * PureXC._ueg_g1(pw, na), nb * PureXC._ueg_g1(pw, nb)
    x = (b(s[1]) / cbrt(na)^8 + b(s[3]) / cbrt(nb)^8) / 2
    u = big"0.006" * x / (1 + big"0.006" * x)
    e = ess(na, b(s[1])) + ess(nb, b(s[3])) + (energy_density(pw, (na, nb)) - ea - eb) * (big"0.9" + big"0.7" * u - big"0.1" * u^2)
    @test energy_of(h, r, s) ≈ e rtol = 1.0e-12
    @test energy_of(h, 0.5, 0.2) ≈ energy_of(h, (0.25, 0.25), (0.05, 0.05, 0.05)) rtol = 1.0e-13
end

# The gas of one channel for a component that takes no τ, in a functional that does: the energy of the component with
# the other channel empty.
@testitem "converter: the channel energy of a GGA component in a meta-GGA" tags = [:generated] setup = [ConvertSupport] begin
    using .ConvertSupport: header, loaded, get_functional, derivatives_of, energy_of
    loaded(
        [
            ("gga", "t_in_c", header("t_in_c", "gga_c_t", "gga_c") * "[result]\nenergy_per_particle = \"-(1 + zeta^2) * log1p(t^2) / (1 + rs)\"\n"),
            ("mgga", "t_out_c", header("t_out_c", "mgga_c_t", "general", "use = [\"t_in_c\"]\n") * "[result]\nenergy_per_volume = \"(n * t_in_c - t_in_c_a - t_in_c_b) * tau_w / tau\"\n"),
        ],
    )
    c, f = get_functional(:t_in_c), get_functional(:t_out_c)
    r, s, τ = (0.3, 0.1), (0.05, 0.02, 0.04), (0.2, 0.15)
    w = (s[1] + 2 * s[2] + s[3]) / (8 * sum(r)) / sum(τ)
    # One channel: ζ = 1 with 1 − ζ at its threshold ε_ζ, φ = (2^(2/3) + ε_ζ^(2/3))/2.
    φ = (cbrt(4.0) + cbrt(eps())^2) / 2
    one_channel(n, g) = -2n * log1p(π * g / (16 * cbrt(3π^2) * φ^2 * cbrt(n)^7)) / (1 + cbrt(3 / (4π * n)))
    e = energy_of(c, r, s) - one_channel(r[1], s[1]) - one_channel(r[2], s[3])
    @test energy_of(f, r, s, τ) ≈ e * w rtol = 1.0e-12
    @test all(isfinite, derivatives_of(f, 2, r, s, τ).v2rho2)
end

# The channel energy of a component is that of ζ = 1 also at a density near the threshold, where the other channel, held
# at n_thr by a hand-written functional, would leave 1 − |ζ| = 2n_thr/n.
@testitem "converter: one channel of a hand-written functional at low density" tags = [:generated] setup = [ConvertSupport] begin
    using .ConvertSupport: header, loaded, get_functional, energy_of
    # Under a name of its own: the methods are defined in PureXC, whose pbe_c the functionals built on it go on using.
    pbe = replace(read(joinpath(pkgdir(PureXC), "math", "gga", "pbe_c.toml"), String), "name = \"pbe_c\"" => "name = \"t_pbe_c\"", r"^\[variant.*"ms => "")
    loaded([("gga", "t_pbe_c", pbe), ("mgga", "t_one_c", header("t_one_c", "mgga_c_t", "general", "use = [\"t_pbe_c\"]\n") * "[result]\nenergy_per_volume = \"t_pbe_c_a * z_a^2\"\n")])
    n, s, t = 6.0e-7, 2.0e-13, 6.0e-7
    # PBE correlation at ζ = 1, with 1 − ζ at its threshold ε_ζ in φ. The energy with 1 − |ζ| = 2n_thr/n differs from it by 1.5e-5.
    # The terms ε and H of the formula cancel, here by 1.3e4. The cancellation grows with σ, to 1.3e6 at σ = 2e-12, where the energy
    # has a relative error of about 1.3e-10, also with an exactly rounded cube root.
    b, φ = big(n), (cbrt(big(4.0)) + cbrt(big(eps()))^2) / 2
    φ3 = φ^3
    ε = PureXC._ueg_g1(lda_c_pw_mod(BigFloat), b)
    γ, β = (1 - log(big(2.0))) / big(π)^2, big"0.06672455060314922"
    t2 = big(π) * big(s) / (16 * cbrt(3 * big(π)^2) * φ^2 * cbrt(b)^7)
    A = β / (γ * expm1(-ε / (γ * φ3)))
    H = γ * φ3 * log1p(β / γ * t2 * (1 + A * t2) / (1 + A * t2 + A^2 * t2^2))
    e = b * (ε + H) * (big(s) / (8 * b * big(t)))^2
    @test energy_of(get_functional(:t_one_c), (n, n), (s, 0.0, s), (t, t)) ≈ e rtol = 1.0e-10
end

# The hand-written scan_c has no energy at a polarized point. As a component with a replaced τ, and beside a nonlocal
# term that rules out a sum, it comes from its math file.
@testitem "converter: SCAN correlation as a component" tags = [:generated] setup = [ConvertSupport] begin
    using .ConvertSupport: header, loaded, get_functional, derivatives_of, agree
    folder = pkgdir(PureXC)
    file(parts...) = read(joinpath(folder, parts...), String)
    loaded(
        [
            ("mgga", "scan_c", file("math", "mgga", "scan_c.toml")),
            ("gga", "scan_e0_c", file("math", "gga", "scan_e0_c.toml")),
            ("mgga", "t_tau_c", header("t_tau_c", "mgga_c_t", "general") * "[component.c]\nof = \"scan_c\"\ntau_a = \"tau_a\"\ntau_b = \"tau_b\"\n[result]\nenergy_per_particle = \"c\"\n"),
            ("mgga", "t_rvv_c", header("t_rvv_c", "mgga_c_t2", "mix", "use = [\"scan_c\"]\n") * "[result.weights]\nscan_c = \"1\"\n[nonlocal]\nkind = \"rvv10\"\nb = \"15.7\"\nC = \"0.0093\"\n"),
        ],
        [(n, file("gen", "hints", "$n.toml")) for n in ("scan_c", "scan_e0_c")],
    )
    for name in (:t_tau_c, :t_rvv_c), x in ((0.3, 0.1, 0.3), ((0.3, 0.1), (0.05, 0.02, 0.04), (0.2, 0.15)))
        @test agree(derivatives_of(get_functional(name), 2, x...), xc_derivatives(scan_c(), Val(2), x...), 1.0e-9)
    end
end

@testitem "converter: ifelse, sums over exponents, roots, integrals and limits" tags = [:generated] setup = [ConvertSupport] begin
    using .ConvertSupport: header, loaded, get_functional, derivatives_of, energy_of, agree
    F(text, more = "") = header("t_f_x", "gga_x_t", "gga_x") * more * "[define]\nF = \"$text\"\n[result]\nenhancement = \"F\"\n"
    named(name, text) = replace(text, "t_f_x" => name)
    loaded(
        [
            ("gga", "t_if_x", named("t_if_x", F("ifelse(s < 1, 1 + s^2, 2 + s^4 / 3)"))),
            ("gga", "t_sum_x", named("t_sum_x", F("sum(C * (s^2)^K, C, K)", "[params.arrays]\nC = [\"1.0\", \"0.2\", \"-0.03\"]\nK = [\"0\", \"1\", \"3\"]\n"))),
            ("gga", "t_poly_x", named("t_poly_x", F("1 + s^2 / 5 - 3 * s^6 / 100"))),
            ("gga", "t_root_x", named("t_root_x", F("1 + root(v, 0, inf, v * exp(v) - s^2)"))),
            ("gga", "t_w_x", named("t_w_x", F("1 + lambertw(s^2)"))),
            ("gga", "t_start_x", named("t_start_x", F("1 + root(v, 0, inf, v - s^2 * exp(-v), log1p(s^2), 6, 5)"))),
            ("gga", "t_int_x", named("t_int_x", F("1 + integral(v, 0, 1, s^2 / (1 + s^2 * v)) + integral(v, 0, inf, exp(-v * (1 + s^2)))"))),
            ("gga", "t_log_x", named("t_log_x", F("1 + log1p(s^2) + 1 / (1 + s^2)"))),
            ("gga", "t_lim_x", named("t_lim_x", F("-expm1(-s^2) / s^2"))),
            ("gga", "t_from_x", named("t_from_x", F("1 + s^2 + s^4"))),
            ("gga", "t_one_x", named("t_one_x", F("1 + s^2 + s^4"))),
            ("gga", "t_two_x", named("t_two_x", F("1 + 2 * s^2 + s^4"))),
        ],
        [
            ("t_lim_x", "[limit.F]\nvariable = \"s\"\nswitch = \"1//10\"\nseries = \"1 - s^2 / 2 + s^4 / 6 - s^6 / 24 + s^8 / 120\"\n"),
            ("t_from_x", "[limit.F]\nvariable = \"s\"\nswitch = \"1//10\"\nfrom = \"2\"\nseries = \"1 + 2 * s^2 + s^4\"\n"),
        ],
    )
    points = ((0.3, 0.01), (0.3, 2.0), (0.02, 0.01))
    for (n, g) in points, (a, b, tol) in ((:t_sum_x, :t_poly_x, 1.0e-13), (:t_root_x, :t_w_x, 1.0e-10), (:t_start_x, :t_w_x, 1.0e-10), (:t_int_x, :t_log_x, 1.0e-9))
        for k in 0:3
            @test agree(derivatives_of(get_functional(a), k, n, g), derivatives_of(get_functional(b), k, n, g), tol)
        end
    end
    enhancement(f, n, g) = energy_of(f, n, g) / energy_density(lda_x(), n)
    s2(n, g) = g / (4 * cbrt(3 * big(π)^2)^2 * cbrt(big(n))^8)
    for (n, g) in points
        x = s2(n, g)
        @test enhancement(get_functional(:t_if_x), n, g) ≈ (x < 1 ? 1 + x : 2 + x^2 / 3) rtol = 1.0e-13
        @test enhancement(get_functional(:t_lim_x), n, g) ≈ -expm1(-x) / x rtol = 1.0e-10
    end
    # A limit from order 2 on, with a series of another value so that the outputs show which side was taken: s = 0.08 at the first
    # point lies below the switch and s = 1.1 at the second above it.
    for (p, below) in ((points[1], :t_two_x), (points[2], :t_one_x)), k in 0:2
        @test agree(derivatives_of(get_functional(:t_from_x), k, p...), derivatives_of(get_functional(k < 2 ? :t_one_x : below), k, p...), 1.0e-13)
    end
    # At zero gradient the closed form of `t_lim_x` is 0/0.
    @test enhancement(get_functional(:t_lim_x), 0.3, 0.0) ≈ 1
end

@testitem "converter: meta-GGAs, the Laplacian and replaced inputs" tags = [:generated] setup = [ConvertSupport] begin
    using .ConvertSupport: header, loaded, get_functional, derivatives_of, energy_of, agree
    out = loaded(
        [
            ("mgga", "t_m_x", header("t_m_x", "mgga_x_t", "mgga_x") * "[result]\nenhancement = \"1 + s^2 / (1 + alpha^2)\"\n"),
            ("mgga", "t_l_k", header("t_l_k", "mgga_k_t", "general") * "[result]\nspin_enhancement_k = \"1 + 5 * s_s^2 / 3 + 20 * q_s / 9\"\n"),
            ("mgga", "t_lt_k", header("t_lt_k", "mgga_k_t2", "general") * "[result]\nspin_energy = \"tau_s + tau_w_s + lapl_s\"\n"),
            ("mgga", "t_r_x", header("t_r_x", "mgga_x_t2", "general", "use = [\"t_l_k\"]\n") * "[component.m]\nof = \"t_m_x\"\ntau_a = \"t_l_k_a\"\ntau_b = \"t_l_k_b\"\n[result]\nenergy_per_particle = \"m\"\n"),
        ],
    )
    n, g, l, t = 0.3, 0.05, 0.1, 0.4
    ctf = 3 * cbrt(3 * big(π)^2)^2 / 10
    x = g / (4 * cbrt(3 * big(π)^2)^2 * cbrt(big(n))^8)
    α = (t - big(g) / (8 * n)) / (ctf * cbrt(big(n))^5)
    m = get_functional(:t_m_x)
    @test energy_of(m, n, g, t) ≈ energy_density(lda_x(BigFloat), big(n)) * (1 + x / (1 + α^2)) rtol = 1.0e-13
    k = get_functional(:t_l_k)
    @test k isa PureXC.AbstractLaplacianMGGA && kind(k) === :kinetic
    d = derivatives_of(k, 2, n, g, l, t)
    @test d.e ≈ ctf * cbrt(big(n))^5 + big(g) / (8 * n) + big(l) / 6 rtol = 1.0e-13
    @test d.vlapl ≈ 1 / 6 && iszero(d.vtau) && abs(d.v2lapl2) < 1.0e-14
    @test d.vsigma ≈ 1 / (8 * n)
    p = derivatives_of(k, 2, (n / 2, n / 2), (g / 4, g / 4, g / 4), (l / 2, l / 2), (t / 2, t / 2))
    @test p.e ≈ d.e && p.vlapl[1] == p.vlapl[2] && length(p.v2sigmalapl) == 6
    # The component sees the kinetic energy density of the other functional.
    r = get_functional(:t_r_x)
    @test energy_of(r, n, g, l, t) ≈ energy_of(m, n, g, Float64(d.e)) rtol = 1.0e-13
    # The array layer equals the point layer.
    ρ, σ, lapl, tau = [n, n / 2], [g, g], [l, -l], [t, t]
    o = Base.invokelatest(xc_outputs, k, Val(1), ρ, σ, lapl, tau)
    Base.invokelatest(xc_evaluate!, o, k, Val(1), ρ, σ, lapl, tau)
    @test all(j -> o.vrho[1, j] == derivatives_of(k, 1, ρ[j], σ[j], lapl[j], tau[j]).vrho, 1:2)
    @test_throws ArgumentError derivatives_of(k, 1, n, g, t)
    @test_throws ArgumentError derivatives_of(k, 1, n, g, NaN, t)
    # The formulas of `t_l_k` and `t_r_x` have no τ: any τ gives the same result, at a σ above 8nτ too, and in the
    # array layer. `t_lt_k` takes τ, and the cap with it.
    big_g = 5.0
    for f in (k, r), τ in (0.0, 1.0e-3, -1.0, NaN, Inf)
        @test derivatives_of(f, 2, n, big_g, l, τ) === derivatives_of(f, 2, n, big_g, l, t)
        @test derivatives_of(f, 1, (n, n / 2), (big_g, 0.0, g), (l, l), (τ, t)) === derivatives_of(f, 1, (n, n / 2), (big_g, 0.0, g), (l, l), (t, t))
    end
    @test derivatives_of(k, 1, n, big_g, l, 0.0).e ≈ ctf * cbrt(big(n))^5 + big_g / (8 * n) + big(l) / 6 rtol = 1.0e-13
    Base.invokelatest(xc_evaluate!, o, k, Val(1), ρ, σ, lapl, [NaN, -1.0])
    @test all(j -> o.vrho[1, j] == derivatives_of(k, 1, ρ[j], σ[j], lapl[j], t).vrho, 1:2)
    c = get_functional(:t_lt_k)
    @test derivatives_of(c, 0, n, big_g, l, 0.1).e ≈ 0.1 + 0.1 + l rtol = 1.0e-13
    @test_throws ArgumentError derivatives_of(c, 1, n, g, l, NaN)
    @test occursin("inputs = :laplacian,", out["generated.jl"]) && occursin("inputs = :laplacian_tau,", out["generated.jl"])
end

@testitem "converter: mixes, exact exchange, parameters and potentials" tags = [:generated] setup = [ConvertSupport] begin
    using .ConvertSupport: header, loaded, get_functional, energy_of, derivatives_of
    loaded(
        [
            ("hyb", "t_h_xc", header("t_h_xc", "hyb_gga_xc_t", "mix", "use = [\"pbe_x\", \"pbe_c\"]\nexternal = [\"a0\"]\n") * "[params]\na0 = \"0.25\"\n[result.weights]\npbe_x = \"1 - a0\"\npbe_c = \"1\"\n[exact_exchange]\nalpha = \"a0\"\n"),
            ("hyb", "t_s_xc", header("t_s_xc", "hyb_gga_xc_t2", "mix", "use = [\"pbe_c\"]\nexternal = [\"omega\"]\n") * "[params]\nomega = \"0.4\"\n[component.sr]\nof = \"t_a_x\"\nomega = \"omega\"\n[result.weights]\nsr = \"1\"\npbe_c = \"1\"\n[exact_exchange]\nalpha = \"1\"\nbeta = \"-1\"\nomega = \"omega\"\nkind = \"erf\"\n"),
            ("gga", "t_a_x", header("t_a_x", "gga_x_t4", "general", "external = [\"omega\"]\n") * "[params]\nomega = \"0.2\"\n[result]\nspin_enhancement_x = \"exp(-omega * x_s^2)\"\n"),
            ("gga", "t_v_x", header("t_v_x", "gga_x_t5", "general") * "[result]\nspin_potential = \"-cbrt(n_s) * (1 + x_s)\"\n"),
        ],
    )
    h = get_functional(:t_h_xc)
    @test h isa PureXC.MathMix && h.semilocal isa XC && exx_fraction(h) ≈ 0.25
    @test energy_of(h, 0.3, 0.1) ≈ 0.75 * energy_density(pbe_x(), 0.3, 0.1) + energy_density(pbe_c(), 0.3, 0.1)
    @test exx_fraction(get_functional(:t_h_xc; a0 = 0.5)) ≈ 0.5
    @test_throws ArgumentError get_functional(:t_h_xc; b = 1.0)
    @test_throws ArgumentError get_functional(:t_h_xc; a0 = NaN)
    @test_throws ArgumentError get_functional(:t_nothing)
    s = get_functional(:t_s_xc; omega = 0.3)
    @test s isa PureXC.MathMix
    x = exact_exchange(s)
    @test (x.omega, x.short_range, x.long_range) == (0.3, 0.0, 1.0)
    @test energy_of(s, 0.3, 0.1) ≈ energy_of(get_functional(:t_a_x; omega = 0.3), 0.3, 0.1) + energy_density(pbe_c(), 0.3, 0.1)
    v = get_functional(:t_v_x)
    n, g = 0.4, 0.1
    @test Base.invokelatest(xc_potential, v, (n, 0.0), (g, 0.0, 0.0))[1] ≈ -cbrt(n) * (1 + sqrt(g) / cbrt(n)^4)
    @test iszero(Base.invokelatest(xc_potential, v, (n, 0.0), (g, 0.0, 0.0))[2])
    @test_throws ArgumentError Base.invokelatest(xc_potential, v, n)
end

@testitem "converter: functions of one variable, selections and roots of the gradient" tags = [:generated] setup = [ConvertSupport] begin
    using .ConvertSupport: header, loaded, get_functional, derivatives_of, energy_of, agree
    F(name, text, more = "") = ("gga", name, header(name, "gga_x_t", "gga_x") * more * "[result]\nenhancement = \"$text\"\n")
    out = loaded(
        [
            F("t_b88_x", "1 + beta * x_s^2 / (cx * (1 + gamma * beta * x_s * asinh(x_s)))", "[constants]\ncx = \"(3//4) * cbrt(6 / pi)\"\n[params]\nbeta = \"0.0042\"\ngamma = \"6\"\n"),
            F("t_sel_x", "ifelse(s < 1, 2 * exp(s), 3 * exp(s^2))"),
            F("t_br_x", "1 + ifelse(s < 1, besseli0(s) * exp(-s^2), besseli0(s) / exp(s^2)) * exp(-s^2)"),
            ("lda", "t_z_c", header("t_z_c", "lda_c_t", "lda_c") * "[params]\na = \"0.03\"\n[result]\nenergy_per_particle = \"-a * log1p(1 / rs) * (1 - zeta^4) - a^2 * ((1 + zeta)^(4//3) + (1 - zeta)^(4//3))\"\n"),
            ("gga", "t_pw_c", header("t_pw_c", "gga_c_t", "general", "use = [\"lda_c_pw\"]\n") * "[result]\nspin_energy = \"lda_c_pw_s * exp(-x_s^2)\"\nenergy_per_volume = \"(n * lda_c_pw - lda_c_pw_a - lda_c_pw_b) / (1 + x_a^2 + x_b^2) + lda_c_pw_a * lda_c_pw_b\"\n"),
        ],
    )
    # The enhancement is one function of x², without a root.
    b88 = out["gga/t_b88_x.jl"]
    @test count("_math_through(", b88) == 1 && occursin("_b88_h(", b88) && !occursin("sqrt", b88)
    for k in 0:4, (n, g) in ((0.3, 0.2), (0.3, 1.0e-12), (1.0e-3, 1.0e-7))
        @test agree(derivatives_of(get_functional(:t_b88_x), k, n, g), xc_derivatives(b88_x(), Val(k), n, g), 1.0e-10)
        x = ((n, n / 3), (g, g / 9, g / 4))
        @test agree(derivatives_of(get_functional(:t_b88_x), k, x...), xc_derivatives(b88_x(), Val(k), x...), 1.0e-10)
    end
    # Two exponentials of one selection are one; a selection with a special function that holds a loop evaluates one side.
    @test count("_math_exp(", out["gga/t_sel_x.jl"]) == 1
    @test occursin("_math_branch(", out["gga/t_br_x.jl"]) && !occursin("_math_select(", out["gga/t_br_x.jl"])
    s2(n, g) = g / (4 * cbrt(3 * big(π)^2)^2 * cbrt(big(n))^8)
    enhancement(name, n, g) = energy_of(get_functional(name), n, g) / energy_density(lda_x(), n)
    for (n, g) in ((0.3, 0.1), (0.3, 40.0))
        s = sqrt(s2(n, g))
        @test enhancement(:t_sel_x, n, g) ≈ (s < 1 ? 2 * exp(s) : 3 * exp(s^2)) rtol = 1.0e-13
        @test enhancement(:t_br_x, n, g) ≈ 1 + PureXC.PureTaylor.besseli0(s) * exp(-2 * s^2) rtol = 1.0e-13
        d = derivatives_of(get_functional(:t_br_x), 1, n, g)
        @test derivatives_of(get_functional(:t_br_x), 1, (n / 2, n / 2), (g / 4, g / 4, g / 4)).vrho[1] ≈ d.vrho rtol = 1.0e-12
    end
    # One function of the density and, polarized, one evaluation for the two functions of ζ.
    zc = out["lda/t_z_c.jl"]
    @test count("_math_through(", zc) == 3 && count(r"\), _z\n", zc) == 1
    # Orders above 0 through ζ: the derivatives at n_α = n_β and close to it, and those of the swapped spins.
    f = get_functional(:t_z_c)
    for k in 1:3
        p, q = derivatives_of(f, k, (0.3, 0.1)), derivatives_of(f, k, (0.1, 0.3))
        @test all(j -> isapprox(collect(p[j]), reverse(collect(q[j])); rtol = 1.0e-11), 2:(k + 1))
    end
    @test derivatives_of(f, 1, (0.2, 0.2)).vrho[1] ≈ derivatives_of(f, 1, 0.4).vrho rtol = 1.0e-13
    # G₁ of PW92 is formed once per channel, and the total has no other evaluation of it.
    pw = out["gga/t_pw_c.jl"]
    @test count("_component_same(", pw) == 1 && !occursin("_component_channel(", pw) && count("_component_opposite(", pw) == 2
    h, hand = get_functional(:t_pw_c), lda_c_pw(BigFloat)
    for r in ((0.3, 0.1), (0.4, 1.0e-20))
        g = (0.05, 0.0, 1.0e-3)
        n = max.(big.(r), big(1.0e-15))
        e1 = map((m, a) -> a > 1.0e-15 ? m * PureXC._ueg_g1(hand, m) : zero(m), n, r)
        y = big.((g[1], g[3])) ./ cbrt.(n) .^ 8
        e = sum(e1 .* exp.(.-y)) + (energy_density(hand, n) - sum(e1)) / (1 + sum(y)) + prod(e1)
        @test energy_of(h, r, g) ≈ e rtol = 1.0e-11
    end
end

# `math/FORMAT.md`: a component gives its semilocal part only.
@testitem "converter: exact exchange and nonlocal terms of components are not inherited" tags = [:generated] setup = [ConvertSupport] begin
    using .ConvertSupport: header, loaded, get_functional, energy_of
    exact = "[exact_exchange]\nalpha = \"1//10\"\n"
    vv10_ = "[nonlocal]\nkind = \"vv10\"\nb = \"6\"\nC = \"1//100\"\n"
    mix(name, use, more) = ("hyb", name, header(name, "hyb_gga_xc_t", "mix", "use = [\"$use\"]\n") * "[result.weights]\n$use = \"1\"\n" * more)
    loaded(
        [
            mix("t_in_xc", "pbe_x", replace(exact, "1//10" => "1//4") * vv10_),
            mix("t_none_xc", "t_in_xc", ""), mix("t_own_xc", "t_in_xc", exact),
            mix("t_b3_xc", "b3lyp", exact), mix("t_wb_xc", "wb97m_v", ""), mix("t_m_xc", "m062x_x", vv10_),
        ],
    )
    inner = get_functional(:t_in_xc)
    @test exx_fraction(inner) ≈ 0.25 && nonlocal_term(inner) isa PureXC.VV10Correlation && nlc_parameters(inner) == (6.0, 0.01)
    for (name, fraction, has_term) in ((:t_none_xc, 0.0, false), (:t_own_xc, 0.1, false), (:t_b3_xc, 0.1, false), (:t_wb_xc, 0.0, false), (:t_m_xc, 0.0, true))
        f = get_functional(name)
        @test exx_fraction(f) ≈ fraction
        @test length(exact_exchange_terms(f)) == !iszero(fraction)
        @test isnothing(nonlocal_term(f)) == !has_term && (nlc_parameters(f) == (0.0, 0.0)) == !has_term
    end
    # The semilocal part of the component is there in full.
    @test energy_of(get_functional(:t_b3_xc), 0.3, 0.1) ≈ energy_density(b3lyp(), 0.3, 0.1)
end

@testitem "converter: calls from a channel and from a called file, and names at zero polarization" tags = [:generated] setup = [ConvertSupport] begin
    using .ConvertSupport: header, loaded, get_functional, energy_of
    out = loaded(
        [
            ("gga", "t_e_c", header("t_e_c", "gga_c_t6", "gga_c") * "[params]\ng = \"0.031\"\n[result]\nenergy_per_particle = \"g * t^2 / (1 + t^2) - g * log1p(t^2 / (1 + t^2))\"\n"),
            ("gga", "t_call_c", header("t_call_c", "gga_c_t7", "gga_c", "use = [\"t_e_c\"]\n") * "[result]\nenergy_per_particle = \"t_e_c(rs, zeta, t)\"\n"),
            ("lda", "t_ks_c", header("t_ks_c", "lda_c_t8", "general", "use = [\"lda_c_pw\"]\n") * "[spin]\nr_s = \"cbrt(3 / (4 * pi * n_s))\"\n[result]\nspin_energy = \"n_s * lda_c_pw(r_s, 1)\"\n"),
            ("lda", "t_low_c", header("t_low_c", "lda_c_t9", "lda_c") * "[params]\na = \"0.3\"\nb = \"2\"\n[define]\nc_ = \"a * b * (1 + zeta)^(4//3)\"\n[result]\nenergy_per_particle = \"-(c_ + a * b) * log1p(1 / rs)\"\n"),
        ],
    )
    r, s = (0.3, 0.1), (0.05, 0.02, 0.04)
    @test energy_of(get_functional(:t_call_c), r, s) ≈ energy_of(get_functional(:t_e_c), r, s) rtol = 1.0e-13
    @test energy_of(get_functional(:t_call_c), 0.4, 0.1) ≈ energy_of(get_functional(:t_e_c), 0.4, 0.1) rtol = 1.0e-13
    # ζ = 1 as an argument in a channel: the fully polarized gas.
    pw = lda_c_pw()
    @test energy_of(get_functional(:t_ks_c), r) ≈ sum(n -> n * PureXC._ueg_g1(pw, n), r) rtol = 1.0e-12
    # `c_` is a·b at ζ = 0 and depends on ζ elsewhere, where the formula also has a·b alone.
    n = r[1] + r[2]
    rs = cbrt(3 / (4π * n))
    @test energy_of(get_functional(:t_low_c), r) ≈ -n * 0.6 * (1.5^(4 / 3) + 1) * log1p(1 / rs) rtol = 1.0e-13
    # In BigFloat every parameter is one, an integer too.
    @test occursin("b = big\"2.0\"", out["lda/t_low_c.jl"])
end

@testitem "converter: output, refusals and repeatability" tags = [:generated] setup = [ConvertSupport] begin
    using .ConvertSupport: ConvertMath, header, converted
    lda(text) = [("lda", "t_e_x", header("t_e_x", "lda_x_t", "lda_x") * "[result]\nenergy_per_particle = \"$text\"\n")]
    out, failures = converted(lda("-(3//4) * cbrt(3 * n / pi)"))
    @test isempty(failures) && converted(lda("-(3//4) * cbrt(3 * n / pi)"))[1] == out
    text = out["lda/t_e_x.jl"]
    # One power of the density and one constant, rounded once: −(3/4)(3/π)^(1/3)·2^(1/3).
    @test occursin("_math_rpow(_n_s, Val(4), Val(3))", text) && count("_math_rpow", text) == 1
    @test occursin(repr(Float64(-3 * cbrt(6 / big(π)) / 4)), text)
    @test occursin("(name = :t_e_x, libxc = \"lda_x_t\", id = 1, file = :t_e_x, inputs = :lda, status = :formula_checked)", out["generated.jl"])
    refused(files, part) = (f = converted(files)[2]; length(f) == 1 && startswith(f[1], "lda/t_e_x: ") && occursin(part, f[1]))
    @test refused(lda("airyai(n)"), "has no implementation")
    @test refused(lda("n / (1 - 1)"), "divides by zero")
    @test refused(lda("n + x_big"), "undefined name")
    # An integer beyond Int64.
    @test isempty(converted(lda("-n^(1//3) * poly(n, 1, -1//51090942171709440000)"))[2])
    # Chosen files come with those they refer to and nothing else.
    three = vcat(lda("n"), [("lda", "t_u_c", header("t_u_c", "lda_c_t", "lda_c", "use = [\"t_e_x\"]\n") * "[result]\nenergy_per_particle = \"t_e_x(rs) * zeta^2\"\n"), ("lda", "t_o_x", header("t_o_x", "lda_x_t", "lda_x") * "[result]\nenergy_per_particle = \"n\"\n")])
    chosen, failures = converted(three, (), ["t_u_c"])
    @test isempty(failures) && sort!(collect(keys(chosen))) == ["generated.jl", "lda/t_e_x.jl", "lda/t_u_c.jl"]
    @test converted(three, (), ["t_none"])[2] == ["t_none: no math file or variant has this name"]
    # A special function of a number is a constant.
    @test isempty(converted(lda("-n^(1//3) * erf(1//2)"))[2])
    @test refused([("lda", "t_e_x", replace(lda("n")[1][3], "[result]" => "[thresholds]\nn_min = \"1e-10\"\n[result]"))], "[thresholds]")
end

# The committed files are those the converter writes from the committed math files and hints.
@testitem "generated files are up to date" tags = [:generated] setup = [ConvertSupport] begin
    using .ConvertSupport: ConvertMath
    @test iszero(ConvertMath.main(["--check"]))
end

# The points of `result_value` for a math file, by its frame: with the switches of the hints, which lie at arguments of
# order 0.01 to 10, inside the range.
@testmodule HintSupport begin
    # A polarized point from the densities and, per channel, x, u = ∇²n/n^(5/3) and y − x²/8.
    function raw(na, nb, xa, xb, ua, ub, ya, yb)
        p = Dict{Symbol, BigFloat}()
        for (tail, n, x, u, y) in ((:_a, na, xa, ua, ya), (:_b, nb, xb, ub, yb), (:_s, na, xa, ua, ya))
            c = cbrt(big(n))
            p[Symbol(:n, tail)] = c^3
            p[Symbol(:sigma, tail)] = big(x)^2 * c^8
            p[Symbol(:lapl, tail)] = big(u) * c^5
            p[Symbol(:tau, tail)] = (big(y) + big(x)^2 / 8) * c^5
        end
        p[:sigma_ab] = 3 * sqrt(p[:sigma_a] * p[:sigma_b]) / 10
        p[:n] = p[:n_a] + p[:n_b]
        p[:zeta] = (p[:n_a] - p[:n_b]) / p[:n]
        p[:sigma] = p[:sigma_a] + 2 * p[:sigma_ab] + p[:sigma_b]
        p[:lapl], p[:tau] = p[:lapl_a] + p[:lapl_b], p[:tau_a] + p[:tau_b]
        return p
    end
    const DENSITIES = ((0.3, 0.1), (1.0e-4, 3.0e-6), (5.0, 4.0), (60.0, 40.0), (3.0e3, 2.0e3))
    const SHAPES = ((0.02, 0.05, 0.3, -0.2, 4.0, 5.0), (0.9, 2.0, -3.0, 1.0, 2.0, 0.6), (8.0, 25.0, 2.0, 9.0, 0.7, 11.0))
    dict(keys_, values_...) = [Dict{Symbol, BigFloat}(k => big(v) for (k, v) in zip(keys_, x)) for x in Iterators.product(values_...)][:]
    const GRADIENTS = (0.001, 0.0099, 0.0101, 0.3, 1.7, 4.0, 50.0)
    function points(frame::Symbol)
        frame === :general && return [raw(d..., s...) for d in DENSITIES for s in SHAPES]
        frame === :lda_x && return dict((:n,), (1.0e-6, 1.0e-3, 0.3, 50.0, 1.0e4))
        frame === :lda_c && return dict((:rs, :zeta), (0.01, 0.1, 3.0, 80.0, 900.0), (0.2, 0.9))
        frame === :gga_c && return dict((:rs, :zeta, :t), (0.01, 3.0, 80.0), (0.2, 0.9), (0.01, 0.8, 12.0))
        frame === :mgga_x && return dict((:s, :alpha), GRADIENTS, (0.01, 0.3, 1.2, 4.0))
        return dict((:s,), GRADIENTS)
    end
    # Those of a file: the csk kinetic energies also beyond their cutoff, d_s < -dmax.
    points(frame::Symbol, name::String) = startswith(name, "csk") ? [points(frame); raw(0.3, 0.1, 0.02, 0.05, -1.0e18, -1.0e18, 4.0, 5.0)] : points(frame)
    # The files whose hints write a component with another formula, or its difference from its own channels: with the numbers
    # that stand for the components in `result_value` that is another value, and the energies are compared instead.
    const OF_COMPONENTS = ("rel_x", "rae_x", "pbe_erf_gws_x", "scanl_x", "r2scanl_x", "scanl_c", "r2scanl_c")
    # Of the TPSS-like correlations: β of PBE from r_s and t², the coefficients of C(ζ, 0), and d.
    const TPSS_LIKE = Dict(
        "tpss_c" => ((rs, t2) -> big"0.06672455060314922", parse.(BigFloat, ("0.53", "0.87", "0.50", "2.26")), big"2.8"),
        "tm_c" => ((rs, t2) -> big"0.06672455060314922", parse.(BigFloat, ("0", "0.1", "0.32", "0")), big"2.8"),
        "revtpss_c" => ((rs, t2) -> big"0.066724550603149220" * (1 + big"0.1" * rs) / (1 + big"0.1778" * rs), parse.(BigFloat, ("0.59", "0.9269", "0.6225", "2.1540")), big"2.8"),
        "revtm_c" => ((rs, t2) -> big"0.066724550603149220" * (1 + big"0.1" * rs) / (1 + big"0.1778" * rs), parse.(BigFloat, ("0", "0.1", "0.32", "0")), big"2.8"),
        "tpssloc_c" => ((rs, t2) -> big"0.0375" - big"0.08" * t2 * expm1(-rs^2), parse.(BigFloat, ("0.35", "0.87", "0.50", "2.26")), big"4.5"),
    )
    # PBE correlation per particle with that β on PW92, each as published, with 1 - ζ = 0 exactly where nb = 0.
    function pbe(β, na, nb, σ)
        n = na + nb
        rs, ζ, γ = cbrt(3 / (4 * big(π) * n)), (na - nb) / n, (1 - log(big(2))) / big(π)^2
        G(A, α₁, β₁, β₂, β₃, β₄) = -2A * (1 + α₁ * rs) * log1p(1 / (2A * (β₁ * sqrt(rs) + β₂ * rs + β₃ * rs * sqrt(rs) + β₄ * rs^2)))
        ε₀ = G(parse.(BigFloat, ("0.0310907", "0.2137", "7.5957", "3.5876", "1.6382", "0.49294"))...)
        ε₁ = G(parse.(BigFloat, ("0.01554535", "0.20548", "14.1189", "6.1977", "3.3662", "0.62517"))...)
        α = -G(parse.(BigFloat, ("0.0168869", "0.11125", "10.357", "3.6231", "0.88026", "0.49671"))...)
        p, m = 2na / n, 2nb / n
        f = (cbrt(p)^4 + cbrt(m)^4 - 2) / (2 * cbrt(big(2)) - 2)
        ε = ε₀ + α * f * 9 * (cbrt(big(2)) - 1) / 4 * (1 - ζ^4) + (ε₁ - ε₀) * f * ζ^4
        φ = (cbrt(p)^2 + cbrt(m)^2) / 2
        t2 = cbrt(big(π) / 3) * σ / (16 * φ^2 * cbrt(n)^7)
        b = β(rs, t2) / γ
        At2 = b * t2 / expm1(-ε / (γ * φ^3))
        return ε + γ * φ^3 * log1p(b * t2 * (1 + At2) / (1 + At2 + At2^2))
    end
    # The energy per volume of a TPSS-like correlation as published (the references are in its math file).
    function tpss_like(name, x)
        β, c, d = TPSS_LIKE[name]
        na, nb, n, σa, σb, ζ = x[:n_a], x[:n_b], x[:n], x[:sigma_a], x[:sigma_b], x[:zeta]
        z = min(x[:sigma] / (8 * n * x[:tau]), 1)
        ξ2 = ((1 - ζ)^2 * σa + (1 + ζ)^2 * σb - 2 * (1 - ζ^2) * x[:sigma_ab]) / (4 * cbrt(3 * big(π)^2)^2 * cbrt(n)^8)
        C = evalpoly(ζ^2, c) / (1 + ξ2 * (1 / cbrt(1 + ζ)^4 + 1 / cbrt(1 - ζ)^4) / 2)^4
        P = pbe(β, na, nb, x[:sigma])
        ea, eb = max(pbe(β, na, zero(na), σa), P), max(pbe(β, nb, zero(nb), σb), P)
        ε = P * (1 + C * z^2) - (1 + C) * z^2 * (na * ea + nb * eb) / n
        return n * ε * (1 + d * ε * z^3)
    end
end

# A hinted formula has the value of the formula in the math file, both evaluated from the expressions in 512 bits, for
# every hint file. The bound is that of the first terms the series of the hints leave out.
@testitem "hints keep the value of the formula" tags = [:generated] setup = [ConvertSupport, HintSupport] begin
    using .ConvertSupport: ConvertMath
    C = ConvertMath
    gen, math = joinpath(pkgdir(PureXC), "gen"), joinpath(pkgdir(PureXC), "math")
    setprecision(BigFloat, 512) do
        hinted, failures = C.read_library(math, joinpath(gen, "hints"))
        plain, _ = C.read_library(math, joinpath(gen, "no hints"))
        foreach(println, failures)
        @test isempty(failures)
        # NaN where the expression has no value, so that the item goes on and names every such file.
        value(library, name, key, x) = try
            C.result_value(library, name, key, x)
        catch err
            err isa C.NotGenerated || rethrow()
            BigFloat(NaN)
        end
        for file in readdir(joinpath(gen, "hints"))
            name = String(chop(file; tail = 5))
            (name in HintSupport.OF_COMPONENTS || haskey(HintSupport.TPSS_LIKE, name)) && continue
            @test haskey(plain.files, name) && haskey(hinted.files, name) || (println(name, " has hints and no math file"); false)
            haskey(plain.files, name) && haskey(hinted.files, name) || continue
            f, g = plain.files[name], hinted.files[name]
            entries = C.sorted_keys(C.texts(f.doc, "result"))
            # A hint may give n·ε in place of ε.
            volume = haskey(C.texts(g.doc, "result"), "energy_per_volume") && entries == ["energy_per_particle"]
            @test volume || entries == C.sorted_keys(C.texts(g.doc, "result"))
            for x in HintSupport.points(f.frame, name), key in entries
                a = volume ? value(hinted, name, "energy_per_volume", x) / x[:n] : value(hinted, name, key, x)
                b = value(plain, name, key, x)
                close = abs(a - b) <= 1.0e-14 * abs(b)
                close || println(name, ".", key, ": ", Float64(a), " against ", Float64(b), " at ", Dict(k => Float64(v) for (k, v) in x))
                @test close
            end
        end
    end
end

# The same for the files of `HintSupport.OF_COMPONENTS`, by their energies in 256 bits: those of a copy of the math file, which
# has no hints, and those of the functional. The TPSS-like correlations take PBE at ζ = 1 from a component, which holds (1 - ζ)^(2/3)
# at ε_ζ^(2/3) = 3.7e-11 there: they are compared with the published formula instead, which has the exact zero.
@testitem "hints that write a component anew keep the energy" tags = [:generated] setup = [ConvertSupport, HintSupport] begin
    using .ConvertSupport: ConvertMath, get_functional, energy_of
    gen, math = joinpath(pkgdir(PureXC), "gen"), joinpath(pkgdir(PureXC), "math")
    names = HintSupport.OF_COMPONENTS
    out, failures = mktempdir() do dir
        root = joinpath(dir, "math")
        cp(math, root)
        for name in names
            family = only(d for d in ("lda", "gga", "mgga") if isfile(joinpath(math, d, name * ".toml")))
            text = first(split(read(joinpath(math, family, name * ".toml"), String), "\n[variant."))
            write(joinpath(root, family, "t_$name.toml"), replace(text, "name = \"$name\"" => "name = \"t_$name\"", r"libxc = \"(\w+)\"" => s"libxc = \"\1_t\"") * "\n")
        end
        ConvertMath.convert_all(root, joinpath(gen, "hints"), ["t_$name" for name in names])
    end
    foreach(println, failures)
    @test isempty(failures)
    for p in keys(out)
        startswith(basename(p), "t_") && Base.include_string(PureXC, out[p], p)
    end
    for name in (names..., keys(HintSupport.TPSS_LIKE)...)
        r = only(r for r in MATH_FUNCTIONALS if string(r.name) == name)
        published = haskey(HintSupport.TPSS_LIKE, name)
        hinted, plain = get_functional(Symbol(name), BigFloat), published ? nothing : get_functional(Symbol("t_", name), BigFloat)
        # Beside the points of the other hints, two near full polarization, on either side of the switch.
        for x in [HintSupport.points(:general); HintSupport.raw(1.0, 0.007, 0.9, 2.0, -3.0, 1.0, 2.0, 0.6); HintSupport.raw(1.0, 1.0e-9, 0.9, 2.0, -3.0, 1.0, 2.0, 0.6)]
            all_ = ((x[:n_a], x[:n_b]), (x[:sigma_a], x[:sigma_ab], x[:sigma_b]), (x[:lapl_a], x[:lapl_b]), (x[:tau_a], x[:tau_b]))
            args = r.inputs === :lda ? all_[1:1] : r.inputs === :gga ? all_[1:2] : r.inputs === :mgga ? all_[[1, 2, 4]] : all_
            a, b = energy_of(hinted, args...), published ? HintSupport.tpss_like(name, x) : energy_of(plain, args...)
            close = abs(a - b) <= 1.0e-14 * abs(b)
            close || println(name, ": ", Float64(a), " against ", Float64(b), " at ", map(v -> Float64.(v), args))
            @test close
        end
    end
end

# The evaluation used above, on formulas whose value is written out here.
@testitem "converter: values of expressions in numbers" tags = [:generated] setup = [ConvertSupport] begin
    using .ConvertSupport: ConvertMath, header
    C = ConvertMath
    mktempdir() do dir
        mkpath(joinpath(dir, "math", "gga"))
        write(
            joinpath(dir, "math", "gga", "t_n_xc.toml"),
            header("t_n_xc", "gga_xc_t", "general", "use = [\"lda_c_pw\"]\n") *
                "[params]\ng = \"0.5\"\n[params.arrays]\nc = [\"1\", \"0.25\", \"-2\"]\nk = [\"0\", \"1\", \"2\"]\n" *
                "[spin]\nw_s = \"poly(g * x_s^2, c)\"\nr_s = \"root(v, 0, inf, v * exp(v) - x_s^2)\"\n" *
                "[result]\nspin_energy = \"w_s * lda_c_pw_s\"\nenergy_per_volume = \"w_a + 2 * w_b + r_a + sum(c * x_b^(2 * k), c, k) + erf(n)\"\n"
        )
        setprecision(BigFloat, 512) do
            library, failures = C.read_library(joinpath(dir, "math"), dir)
            @test isempty(failures)
            x = Dict{Symbol, BigFloat}(:n_a => 1, :n_b => 1, :n_s => 1, :sigma_a => 0.5, :sigma_s => 0.5, :sigma_b => 3, :n => 2)
            w(y) = 1 + y / 8 - y^2 / 2
            @test C.result_value(library, "t_n_xc", "spin_energy", x) ≈ -w(big"0.5") / 21 rtol = big"1e-150"
            PT = PureXC.PureTaylor
            e = w(big"0.5") + 2 * w(big"3") + PT.lambertw(big"0.5") + (1 + big"3" / 4 - 18) + PT.erf(big"2.0")
            @test C.result_value(library, "t_n_xc", "energy_per_volume", x) ≈ e rtol = big"1e-145"
        end
    end
end

@testitem "attenuation functions: series and closed forms" begin
    using PureTaylor: erf, variable
    setprecision(BigFloat, 256) do
        R(a) = sqrt(big(π)) * erf(1 / (2a))
        B(a) = exp(-1 / (4a^2))
        j1(a) = 1 - 8 * a / 3 * (R(a) + (2a - 4a^3) * B(a) - 3a + 4a^3)
        j2(a) = 1 + 24 * a^2 * ((20 * a^2 - 64 * a^4) * B(a) - 3 - 36 * a^2 + 64 * a^4 + 10 * a * R(a))
        j3(a) = 1 + 8 * a / 7 * ((-8a + 256 * a^3 - 576 * a^5 + 3840 * a^7 - 122880 * a^9) * B(a) + 24 * a^3 * (-35 + 224 * a^2 - 1440 * a^4 + 5120 * a^6) + 2 * (60 * a^2 - 2) * R(a))
        y(a) = 1 - 8 * a / 3 * (atan(1 / a) + a / 4 * (1 - (a^2 + 3) * log1p(1 / a^2)))
        for (f, g) in ((PureXC.attenuation_erf, j1), (PureXC.attenuation_j2, j2), (PureXC.attenuation_j3, j3), (PureXC.attenuation_yukawa, y))
            for a in (0.01, 0.2, 0.299, 0.301, 1.0, 1.92, 1.93, 5.0, 100.0)
                @test f(a) ≈ g(big(a)) rtol = 1.0e-10
                # The series on both sides of a switch have the derivatives of the closed form.
                u, v = f(variable(Val(1), Val(4), Val(1), a)), g(variable(Val(1), Val(4), Val(1), big(a)))
                @test all(i -> isapprox(u.c[i], v.c[i]; rtol = 1.0e-7), 1:5)
            end
            @test isone(f(0.0))
        end
        # The factors over k²/ω² = 1/(4a²), and their limits at small k.
        for (f, g) in ((PureXC.attenuation_erf_scaled, j1), (PureXC.attenuation_yukawa_scaled, y))
            for a in (0.01, 0.2, 0.299, 0.301, 1.0, 1.92, 1.93, 5.0, 100.0)
                @test f(a) ≈ 4 * big(a)^2 * g(big(a)) rtol = 1.0e-10
                u, z = f(variable(Val(1), Val(4), Val(1), a)), variable(Val(1), Val(4), Val(1), big(a))
                v = 4 * z^2 * g(z)
                @test all(i -> isapprox(u.c[i], v.c[i]; rtol = 1.0e-7), 1:5)
            end
        end
        @test PureXC.attenuation_erf_scaled(1.0e30) ≈ 1 / 9 rtol = 4 * eps()
        @test PureXC.attenuation_yukawa_scaled(1.0e30) ≈ 4 / 9 rtol = 4 * eps()
        # In BigFloat each function has the precision in force on both sides of its switch: 256 bits against the
        # closed form in 1024.
        for (f, g) in ((PureXC.attenuation_erf, j1), (PureXC.attenuation_j2, j2), (PureXC.attenuation_j3, j3), (PureXC.attenuation_yukawa, y))
            for a in (big"0.01", big"0.299", big"0.301", big"1.0", big"1.92", big"1.93", big"5.0")
                u = f(variable(Val(1), Val(4), Val(1), a))
                v = setprecision(() -> g(variable(Val(1), Val(4), Val(1), BigFloat(a))), BigFloat, 1024)
                @test f(a) ≈ v.c[1] rtol = big"1e-68"
                @test all(i -> isapprox(u.c[i], v.c[i]; rtol = big"1e-62"), 1:5)
            end
        end
        for x in (big"1.67", big"2.5", big"6.0")
            e = setprecision(() -> 1 - erf(BigFloat(x)), BigFloat, 1024)
            @test PureXC._erfc_large(x) ≈ e rtol = big"1e-70"
        end
    end
end

@testitem "attenuation functions: type-stable and free of boxing" tags = [:generated] begin
    using PureTaylor: variable
    using StrictModeTest
    V(K) = typeof(variable(Val(1), Val(K), Val(1), 1.0))
    over = (PureXC._attenuation_over_square, PureXC._attenuation_forms, PureXC._attenuation_yukawa_over_square, PureXC._yukawa_forms, PureXC.attenuation_erf_scaled, PureXC.attenuation_yukawa_scaled)
    fs = test_signatures(Any[(f, (V(K),)) for f in over for K in 1:2]; guarantees = (:typestable, :noboxing))
    @test length(fs) == 24 && iszero(StrictModeTest.StrictMode.nfailures(fs))
end
