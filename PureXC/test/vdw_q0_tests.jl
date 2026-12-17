# q0 of the vdW-DF1 term (`src/nlc/vdw_q0.jl`) against the 256-bit rows of `scans/vdw_q0_reference.jl`.

@testmodule VdWQ0 begin
    include(joinpath(@__DIR__, "scans", "vdw_q0_reference.jl"))
end

@testitem "vdW-DF q0 matches the BigFloat reference at the committed points" setup = [VdWQ0] begin
    rows = map(readlines(joinpath(@__DIR__, "scans", "data", "vdw_q0_rows.txt"))) do l
        f = split(l)
        (parse(Float64, f[1]), parse(Float64, f[2]), parse.(BigFloat, f[3:5]))
    end
    @test length(rows) == 10
    for T in (Float64, Float32), (n, g, row64) in rows
        term = PureXC.vdw_df1(T)
        a = PureXC._nlc_point(term, Val(1), T(n), T(g))
        @test PureXC._nlc_point(term, Val(0), T(n), T(g)).p == a.p
        want = setprecision(BigFloat, 256) do
            VdWQ0.VdWQ0Reference.row(BigFloat(T(n)), BigFloat(T(g)))
        end
        if T === Float64
            @test want[1] ≈ row64[1] rtol = 1.0e-70
        end
        for (got, ref) in zip((a.p[1], a.dn[1], a.dg[1]), want)
            @test abs(big(got) - ref) <= 16 * eps(T) * abs(ref)
        end
        @test a.p[1] > 0
    end
end

@testitem "vdW-DF q0 limits and Float32 range" begin
    term = PureXC.vdw_df1()
    # γ = 0: q0 is k_F − (4π/3) ε_c and has no gradient dependence at order 0.
    for n in (1.0e-9, 0.01, 1.0, 50.0)
        kF = cbrt(3 * pi^2 * n)
        q = PureXC._nlc_point(term, Val(0), n, 0.0).p[1]
        eps_c = PureXC._pw92_eps(term.pw, PureXC._seitz_radius(n))
        @test q ≈ kF - 4 * pi / 3 * eps_c rtol = 4 * eps()
    end
    # The gradient raises q0 (Z_ab < 0) linearly in γ.
    q0 = PureXC._nlc_point(term, Val(1), 0.1, 0.0)
    q1 = PureXC._nlc_point(term, Val(0), 0.1, 0.05).p[1]
    @test q1 ≈ q0.p[1] + q0.dg[1] * 0.05 rtol = 8 * eps()
    @test q0.dg[1] > 0
    # Float32 near the density floor, with γ/n² of 4 and 1e6.
    t32 = PureXC.vdw_df1(Float32)
    for x in (4.0f0, 1.0f6)
        n = 1.0f-13
        a = PureXC._nlc_point(t32, Val(1), n, x * n * n)
        @test isfinite(a.p[1]) && a.p[1] > 0
        @test isfinite(a.dn[1]) && isfinite(a.dg[1])
    end
end
