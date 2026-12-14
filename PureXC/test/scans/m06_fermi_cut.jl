# The small-τ factor F_σ = −expm1(−q), q = (2t̃/c_D)², of the M06 correlations
# (`docs/superpowers/specs/2026-12-05-purexc-m06.md` (C7) and correlation rule 7) at its cut X_F:
# above q = X_F the factor is taken as 1 with every derivative 0. This script measures what that
# drops, in 512-bit BigFloat. Not run by the test suite. Run from a session in the test
# environment:
#
#     include("PureXC/test/scans/m06_fermi_cut.jl"); fermi_cut()
#
# For k ≥ 1, ∂^k F/∂q^k = (−1)^(k+1) e^(−q), so the term dropped at derivative order k is
# |q^k ∂^k F/∂q^k|/F = q^k e^(−q)/(1 − e^(−q)) in q, and |t̃^k ∂^k F/∂t̃^k|/F in the input
# variable t̃ (PureTaylor series of F in t̃, seeded with scale t̃). Largest over k = 1…K:
#
#               in q, k ≤ 4  in q, k ≤ 10   in t̃, k ≤ 4  in t̃, k ≤ 10
#   q = 200        2.2e-78      1.4e-64       3.5e-77      1.3e-61
#   q = 85         6.3e-30      2.4e-18       9.8e-29      1.9e-15
#
# Rule: the cut holds if every dropped term in q is below 1e-20 relative at q = 200 (Float64)
# and below eps(Float32)·1e-10 = 1.2e-17 at q = 85 (Float32). Both hold, over k ≤ 10 in q
# (1.4e-64 < 1e-20; 2.4e-18 < 1.2e-17). In t̃, at the tested orders k ≤ 4, the q = 85 terms are
# at most 9.8e-29, far below eps(Float32).

module M06FermiCut

    using PureTaylor
    using StrictMode: @strict_policy

    const FERMI_BITS = 512

    # max over k = 1…K of q^k e^(−q)/(1 − e^(−q)).
    dropped_q(q, K) = maximum(q^k * exp(-q) / -expm1(-q) for k in 1:K)

    # max over k = 1…K of |t̃^k ∂^k F/∂t̃^k|/F at the t̃ where (2t̃/c_D)² = q.
    function dropped_t(q, K)
        cD = big"1e-10"
        t = sqrt(q) * cD / 2
        x = variable(Val(1), Val(K), Val(1), t, t)
        F = -expm1(-(2x / cD)^2)
        return maximum(abs(F.c[k + 1]) * factorial(big(k)) / F.c[1] for k in 1:K)
    end

    @strict_policy (:typestable, :noboxing)

end

using Printf
using .M06FermiCut: FERMI_BITS, dropped_q, dropped_t

function fermi_cut()
    setprecision(BigFloat, FERMI_BITS) do
        for q in (big(200), big(85))
            @printf(
                "q = %3d: in q k≤4 %.1e, k≤10 %.1e; in t k≤4 %.1e, k≤10 %.1e\n", q,
                dropped_q(q, 4), dropped_q(q, 10), dropped_t(q, 4), dropped_t(q, 10)
            )
        end
        @printf(
            "rule: q = 200 below 1e-20: %s; q = 85 below eps(Float32)·1e-10 = %.2e: %s\n",
            dropped_q(big(200), 10) < big"1e-20", eps(Float32) * 1.0e-10, dropped_q(big(85), 10) < eps(Float32) * big"1e-10"
        )
    end
    return nothing
end
