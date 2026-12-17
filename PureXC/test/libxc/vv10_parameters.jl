# The VV10 parameters and density thresholds of Libxc 7.0.0 for gga_xc_vv10 (255), hyb_mgga_xc_wb97m_v (531)
# and hyb_gga_xc_lc_vv10 (469) against those of PureXC's VV10 term, and the strict threshold rule of
# `specs/nlc/vv10.md` N1-N2 at the Libxc threshold. Libxc does not evaluate the VV10 term, so there is no
# output to compare. Run locally; the Libxc binary is not available to CI.
#
#   julia --project=PureXC/test/libxc PureXC/test/libxc/vv10_parameters.jl

module VV10Parity

    using PureXC
    using StrictMode: @strict_policy

    const NAMES = (255 => :gga_xc_vv10, 531 => :hyb_mgga_xc_wb97m_v, 469 => :hyb_gga_xc_lc_vv10)

    # The term PureXC builds for each identifier.
    function pure_term(id::Int)
        id == 255 && return vv10()
        id == 531 && return nonlocal_term(wb97m_v())
        return vv10(b = 6.3, C = 0.0089, density_threshold = 1.0e-15)
    end

    @strict_policy (:typestable, :noboxing)

end

using Libxc, PureXC, Test

# (b, C, density threshold) as Libxc reports them; the Libxc call is dynamic and outside the strict module.
function libxc_row(name::Symbol, n_spin::Int)
    f = Libxc.Functional(name; n_spin)
    return (f.nlc_b, f.nlc_C, f.density_threshold)
end

@testset "VV10 parameters and thresholds against Libxc" begin
    for (id, name) in VV10Parity.NAMES, n_spin in (1, 2)
        b, C, thr = libxc_row(name, n_spin)
        term = VV10Parity.pure_term(id)
        p = nlc_parameters(term)
        println(rpad(id, 4), " n_spin ", n_spin, ": Libxc b = ", b, ", C = ", C, ", threshold = ", thr, "; PureXC b = ", p[1], ", C = ", p[2], ", threshold = ", term.density)
        @test p[1] == b
        @test p[2] == C
        @test term.density == thr
    end
end

# A point with n < threshold contributes nothing, a point at the threshold does (N2).
@testset "VV10 threshold at the Libxc value" begin
    for (id, name) in VV10Parity.NAMES
        thr = libxc_row(name, 1)[3]
        term = VV10Parity.pure_term(id)
        n = [thr, nextfloat(thr), prevfloat(thr), 1.0e-2]
        N = length(n)
        r = [0.0 1.0 2.0 3.0; 0.0 0.5 0.0 1.0; 0.0 0.0 1.0 0.5]
        ws = nlc_workspace(term, N)
        kept = nlc_prepare!(ws, term, Val(1), r, ones(N), n, fill(1.0e-4, N))
        @test kept == 3
    end
end
