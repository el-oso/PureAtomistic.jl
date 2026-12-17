# Throughput kernels of one core's floating-point units, for the limit of `nlc_limit.jl` on a machine
# whose throughputs are not documented. Each kernel runs NCHAINS independent chains of one vector
# operation (N double lanes, built with `llvmcall` so that the operation is exactly one LLVM vector
# instruction) in registers, so that its time per operation is the throughput of the unit, not its
# latency; `run_op` returns the chain states so that the work cannot be dropped.
module NLCMicro

using StrictMode: @strict_policy

const V{N} = NTuple{N, VecElement{Float64}}

for N in (2, 4, 8)
    ty = "<$N x double>"
    for (name, instr) in ((:vadd, "fadd"), (:vmul, "fmul"), (:vdiv, "fdiv"))
        @eval @inline $name(a::V{$N}, b::V{$N}) = Base.llvmcall(
            $("%r = $instr $ty %0, %1\nret $ty %r"), V{$N}, Tuple{V{$N}, V{$N}}, a, b,
        )
    end
    module_ir = """
        declare $ty @llvm.fma.v$(N)f64($ty, $ty, $ty)
        define $ty @fma_entry($ty %0, $ty %1, $ty %2) alwaysinline {
          %r = call $ty @llvm.fma.v$(N)f64($ty %0, $ty %1, $ty %2)
          ret $ty %r
        }
        """
    @eval @inline vfma(a::V{$N}, b::V{$N}, c::V{$N}) = Base.llvmcall(
        ($module_ir, "fma_entry"), V{$N}, Tuple{V{$N}, V{$N}, V{$N}}, a, b, c,
    )
end

# The number of independent chains: enough to cover the latency of the slowest unit at full throughput.
const NCHAINS = 24

struct FMA end
struct Mul end
struct Add end
struct Div end

@inline step(::FMA, x, c1, c2) = vfma(x, c1, c2)
@inline step(::Mul, x, c1, c2) = vmul(x, c1)
@inline step(::Add, x, c1, c2) = vadd(x, c1)
@inline step(::Div, x, c1, c2) = vdiv(c1, x)

# Constants from the runtime scalar `k` = 1 (unknown to the compiler, so no operation folds away) that
# keep every chain bounded: x -> 0.5 k x + 0.5 k settles at 1, k x and x + (k - 1) are fixed, and
# k/x alternates.
lane(v, ::Val{N}) where {N} = ntuple(_ -> VecElement(v), Val(N))
constant(::FMA, k, n::Val) = (lane(0.5 * k, n), lane(0.5 * k, n))
constant(::Union{Mul, Div}, k, n::Val) = (lane(k, n), lane(k, n))
constant(::Add, k, n::Val) = (lane(k - 1.0, n), lane(k - 1.0, n))

"""
    run_op(op, Val(N), iters, k) -> NTuple{NCHAINS, V{N}}

`iters` rounds of one `op` (`FMA()`, `Mul()`, `Add()` or `Div()`) on each of NCHAINS independent chains of
N lanes; `k` must equal 1.0.
"""
function run_op(op, ::Val{N}, iters::Int, k::Float64) where {N}
    c1, c2 = constant(op, k, Val(N))
    s = ntuple(i -> ntuple(_ -> VecElement(1.0 + 1.0e-3 * i), Val(N)), Val(NCHAINS))
    for _ in 1:iters
        s = map(x -> step(op, x, c1, c2), s)
    end
    return s
end

@strict_policy (:typestable, :noboxing)

end
