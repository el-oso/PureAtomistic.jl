# Accuracy of `fast_log` and `fast_log1p` above `_UNROLL_MAX` coefficients: the recurrence of
# `_log_loop` against Horner's rule, the form used at or below the threshold (`compose` with the
# series coefficients (-1)^(k-1)/k rounded to the coefficient type), on the series of the fma
# reference pins N3_K8_7_3 of test/fma_tests.jl, in Float32, Float64 and BigFloat (256 bits).
#
# Reference: the same input converted exactly to BigFloat at 2048 bits, composed at 2048 bits with
# the exact series coefficients and the value log(y) (log1p: log(1 + value)). Per pin, over the 165
# coefficients: the largest absolute error, the largest error relative to the scale (the largest
# absolute value of the reference), the number of coefficients where the recurrence's error exceeds
# Horner's, and the largest per-coefficient ratio of the recurrence's error to Horner's (Inf where
# Horner's error is zero and the recurrence's is not). The value (coefficient 1) is the same in both
# forms; the largest absolute error over coefficients 2 to 165 is printed too.
#
#   julia --project=PureTaylor/bench PureTaylor/bench/log_accuracy.jl
using PureTaylor, Printf
const P = PureTaylor

# The pin input of test/fma_tests.jl: a series over the variables of `mask`, value > 0.
function series(::Val{N}, ::Val{K}, ::Type{T}, mask, shift) where {N, K, T}
    s = constant(Val(N), Val(K), T(shift))
    for i in 1:N
        isodd(mask >> (i - 1)) || continue
        s = s + variable(Val(N), Val(K), Val(i), T(3 + i) / 10, T(-1)^i * T(5 + i) / 9)
    end
    return exp(s) + inv(s + 2)
end

# Horner's rule as `_log_series` applies it at or below the threshold.
horner(a::Taylor{N, K, M, T}, v, y) where {N, K, M, T} =
    P.compose(a, ntuple(i -> i == 1 ? v : (iseven(i) ? one(T) : -one(T)) / T(i - 1), Val(K + 1)), inv(y))

function reference(a::Taylor{N, K, M, T, L}, log1p_form::Bool) where {N, K, M, T, L}
    return setprecision(BigFloat, 2048) do
        b = Taylor{N, K, M, BigFloat, L}(BigFloat.(a.c))
        y = log1p_form ? 1 + value(b) : value(b)
        horner(b, log(y), y).c
    end
end

function row(::Type{T}, name, f, log1p_form) where {T}
    a = setprecision(() -> series(Val(3), Val(8), T, 7, 0.4), BigFloat, 256)
    new, old = setprecision(BigFloat, 256) do
        y = log1p_form ? one(T) + value(a) : value(a)
        f(a).c, horner(a, f(value(a)), y).c
    end
    ref = reference(a, log1p_form)
    return setprecision(BigFloat, 2048) do
        en = [abs(BigFloat(new[i]) - ref[i]) for i in eachindex(ref)]
        eo = [abs(BigFloat(old[i]) - ref[i]) for i in eachindex(ref)]
        scale = maximum(abs, ref)
        ratio = [iszero(eo[i]) ? (iszero(en[i]) ? 0.0 : Inf) : Float64(en[i] / eo[i]) for i in eachindex(ref)]
        worst = argmax(ratio)
        @printf(
            "%-8s %-10s | abs %.3e %.3e %.3f (at coefficient %d) | series %.3e %.3e %.3f | rel %.3e %.3e %.3f | worse %3d/%d, worst ratio %.3g at a coefficient whose error is %.3g of Horner's largest\n",
            T, name, Float64(maximum(eo)), Float64(maximum(en)), Float64(maximum(en) / maximum(eo)), argmax(en),
            Float64(maximum(eo[2:end])), Float64(maximum(en[2:end])), Float64(maximum(en[2:end]) / maximum(eo[2:end])),
            Float64(maximum(eo) / scale), Float64(maximum(en) / scale), Float64(maximum(en) / maximum(eo)),
            count(i -> en[i] > eo[i], eachindex(en)), length(en), ratio[worst], Float64(en[worst] / maximum(eo)),
        )
    end
end

println("type     function   | largest absolute error: Horner, recurrence, ratio | the same over coefficients 2:165 | relative to the scale: Horner, recurrence, ratio | per coefficient")
for T in (Float32, Float64, BigFloat)
    row(T, "fast_log", fast_log, false)
    row(T, "fast_log1p", fast_log1p, true)
end
