# The entries of ε_σ = `_tpss_c_channel` at orders 9 and 10 where Float64 and 512-bit BigFloat
# disagree, at the single-channel points of the held-PBE item near n_thr and at the σ floor.
#
#     julia --project=PureXC/test PureXC/test/scans/tpss_c_channel_high_order.jl

module TPSSCChannelHighOrder

    using PureXC
    using PureTaylor: derivatives
    using StrictMode: @strict_policy

    # The derivatives of ε_σ at the seeds of the restricted tpss_c, Float64 and BigFloat.
    function both(K, n, σ)
        f, fb = tpss_c(), tpss_c(BigFloat)
        s = PureXC._seed_scales(f, Val(K), n, σ, PureXC._tau_size(n))[1:2]
        d = derivatives(PureXC._tpss_c_channel(f.pbe, PureXC._seed(Val(K), (n, σ), s)...), map(inv, s))
        db = setprecision(BigFloat, 512) do
            sb = map(big, s)
            derivatives(PureXC._tpss_c_channel(fb.pbe, PureXC._seed(Val(K), (big(n), big(σ)), sb)...), map(inv, sb))
        end
        return d, db
    end

    function report(K, n, σ)
        d, db = both(K, n, σ)
        println("K = ", K, " at ", (n, σ), ": ", length(d), " entries")
        for (i, (a, b)) in enumerate(zip(d, db))
            ok = iszero(b) ? iszero(a) : abs(a - b) <= 1.0e-6 * abs(b)
            ok || println("  entry ", i, ": Float64 ", a, ", exact ", Float64(b), " (", abs(b) > floatmax(Float64) ? "beyond floatmax" : abs(b) < floatmin(Float64) ? "below floatmin" : "in range", ")")
        end
        return
    end

    # A research script: the policy is recorded, not checked.
    @strict_policy (:typestable, :noboxing) check = false

end

using .TPSSCChannelHighOrder: report

for (K, n, σ) in (
        (9, 1.0e-15, 1.0e-40), (9, 3.0e-15, 1.0e-40), (10, 1.0e-15, 1.0e-40),
        (10, 1.0e-15, 1.575592034948315e-34), (10, 3.0e-15, 1.0e-40), (10, 3.0e-15, 2.0451572418455837e-33),
    )
    report(K, n, σ)
end
