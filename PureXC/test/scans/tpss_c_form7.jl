# The measured figures of form 7 in section 4 of `specs/mgga/mgga_c_tpss.md`. Not run by the test
# suite.
#
#     julia --project=PureXC/test PureXC/test/scans/tpss_c_form7.jl
#
# 1. The larger channel's bracket ε_c^PBE − ε_α in Float64, plain and by form 7, against 512-bit
#    BigFloat at n_α = 0.1, σ_αα = 1e-3, σ_ββ = σ_αα(n_β/n_α)^(8/3), σ_αβ = ½√(σ_αα σ_ββ) for
#    n_β ∈ {1e-13, 1e-7, 1e-4}: relative errors of the plain difference (spec: 2.4e-7, 2.1e-10,
#    1.2e-13) and of form 7 in eps (spec: within 8).
# 2. Every entry at order 5 of the polarized series at ((0.1, 1e-7), σ = (1e-3, 5e-12, 1e-19),
#    τ = (2.5e-3, 2.5e-13)) rounded to Float32, with the plain brackets and with form 7, against
#    512-bit BigFloat: the worst entry and its relative error (spec: v5rho3sigma2, 1.17e-7 plain
#    and 9.4e-13 form 7).
# 3. v4sigma4 (σ_αα⁴) at ((3.9810697e-5, 1.9905359e-11), σ = 0, τ = (1.05777076e-7, 3.3317718e-18))
#    in Float64 with t² − t_m² of form 7 formed as t_m²·expm1(log1p((σ_tot − σ_mm)/σ_mm) + (7/3)l −
#    2·log1p((φ − φ_m)/φ_m)), against 512-bit BigFloat (spec: 1.66e51 against the exact 7.0e34).
#    The log form replaces the linear one in `_tpss_c_h_difference` after the reference values are
#    computed.

module TPSSCForm7Scan

    using PureXC
    using StrictMode: @strict_policy

    # The larger channel's bracket at (n_α, n_β, σ_αα, σ_αβ, σ_ββ): plain and by form 7.
    function bracket(f, na, nb, saa, sab, sbb)
        P = PureXC._energy_density(f.pbe, (na, nb), (saa, sab, sbb)) / (na + nb)
        plain = P - PureXC._tpss_c_channel(f.pbe, na, saa)
        diff = PureXC._tpss_c_major_difference(f.pbe, na, nb, na + nb, saa, 2 * sab + sbb, convert(typeof(na), f.thresholds.zeta))
        return plain, diff
    end

    # The worst entry (relative error, field, index) of the order-K series `got` against `exact`.
    function worst(got::NamedTuple, exact::NamedTuple)
        w = (0.0, :none, 0)
        for name in keys(exact), (i, (a, b)) in enumerate(zip(got[name], exact[name]))
            e = iszero(b) ? 0.0 : Float64(abs(a - b) / abs(b))
            e > w[1] && (w = (e, name, i))
        end
        return w
    end

    # `_tpss_c_h_difference` from the source with its assignment to dt2 replaced by the log form.
    function log_form_definition()
        ex = Meta.parseall(read(joinpath(pkgdir(PureXC), "src", "mgga", "tpss_c.jl"), String))
        isdef(e) = Meta.isexpr(e, :macrocall) && any(a -> Meta.isexpr(a, :function) && Meta.isexpr(a.args[1], :call) && a.args[1].args[1] == :_tpss_c_h_difference, e.args)
        logform = :(dt2 = tm2 * fast_expm1(fast_log1p(dS / gm) + (convert(R, 7) / 3) * l - 2 * fast_log1p(dφ * inv(φm))))
        count = Ref(0)
        sub(e) = e isa Expr ? (Meta.isexpr(e, :(=)) && e.args[1] == :dt2 ? (count[] += 1; logform) : Expr(e.head, map(sub, e.args)...)) : e
        new = sub(only(filter(isdef, ex.args)))
        count[] == 1 || error("expected one assignment to dt2, found $(count[])")
        return new
    end

    # A research script: the policy is recorded, not checked.
    @strict_policy (:typestable, :noboxing) check = false

end

using PureXC, Printf
using .TPSSCForm7Scan: bracket, worst, log_form_definition

const F, FB = tpss_c(), tpss_c(BigFloat)

for nb in (1.0e-13, 1.0e-7, 1.0e-4)
    p = (0.1, nb, 1.0e-3, sqrt(1.0e-3 * 1.0e-3 * (nb / 0.1)^(8 / 3)) / 2, 1.0e-3 * (nb / 0.1)^(8 / 3))
    exact = setprecision(() -> first(bracket(FB, map(big, p)...)), BigFloat, 512)
    plain, diff = bracket(F, p...)
    @printf("bracket n_β = %g: plain %.2g relative, form 7 %.2f eps\n", nb, Float64(abs(plain - exact) / abs(exact)), Float64(abs(diff - exact) / abs(exact)) / eps())
end

# The point as the Float32 per-entry sweep gives it (its inputs rounded to Float32, evaluated in
# Float64 from order 1).
let x = map(t -> Float64.(Float32.(t)), ((0.1, 1.0e-7), (1.0e-3, 5.0e-12, 1.0e-19), (2.5e-3, 2.5e-13)))
    xf5 = (x[1]..., x[2]..., x[3]...)
    s5 = PureXC._seed_scales(F, Val(5), x...)
    exact5 = setprecision(() -> PureXC._tpss_c_polarized(FB, Val(5), map(big, xf5), map(big, s5), Val(true)), BigFloat, 512)
    for (label, form7) in (("plain", Val(false)), ("form 7", Val(true)))
        e, name, i = worst(PureXC._tpss_c_polarized(F, Val(5), xf5, s5, form7), exact5)
        @printf("order 5, %s: worst %s[%d], %.3g relative\n", label, name, i, e)
    end
end

x4 = ((3.9810697e-5, 1.9905359e-11), (0.0, 0.0, 0.0), (1.05777076e-7, 3.3317718e-18))
xf4 = (x4[1]..., x4[2]..., x4[3]...)
s4 = PureXC._seed_scales(F, Val(4), x4...)
exact4 = setprecision(() -> PureXC._tpss_c_polarized(FB, Val(4), map(big, xf4), map(big, s4), Val(true)).v4sigma4[1], BigFloat, 512)
linear4 = PureXC._tpss_c_polarized(F, Val(4), xf4, s4, Val(true)).v4sigma4[1]
Core.eval(PureXC, log_form_definition())
log4 = Base.invokelatest(() -> PureXC._tpss_c_polarized(F, Val(4), xf4, s4, Val(true)).v4sigma4[1])
@printf("v4sigma4[1] at the σ floor: exact %.3g, linear form %.3g, log form %.3g\n", Float64(exact4), linear4, log4)
