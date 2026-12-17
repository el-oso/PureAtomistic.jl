# Throughput kernels of one core's floating-point units, for the limit of `nlc_limit.jl` on a machine
# whose throughputs are not documented. Each kernel runs NCHAINS independent chains of one vector
# operation (N lanes of Float64 or Float32, built with `llvmcall` so that the operation is exactly one
# LLVM vector instruction) in registers, so that its time per operation is the throughput of the unit,
# not its latency; `run_op` returns the chain states so that the work cannot be dropped.
module NLCMicro

using StrictMode: @strict_policy

const V{N, T} = NTuple{N, VecElement{T}}

for N in (1, 2, 4, 8, 16), (T, scalar, suffix) in ((Float64, "double", "f64"), (Float32, "float", "f32"))
    ty = "<$N x $scalar>"
    for (name, instr) in ((:vadd, "fadd"), (:vmul, "fmul"), (:vdiv, "fdiv"))
        @eval @inline $name(a::V{$N, $T}, b::V{$N, $T}) = Base.llvmcall(
            $("%r = $instr $ty %0, %1\nret $ty %r"), V{$N, $T}, Tuple{V{$N, $T}, V{$N, $T}}, a, b,
        )
    end
    module_ir = """
        declare $ty @llvm.fma.v$(N)$suffix($ty, $ty, $ty)
        define $ty @fma_entry($ty %0, $ty %1, $ty %2) alwaysinline {
          %r = call $ty @llvm.fma.v$(N)$suffix($ty %0, $ty %1, $ty %2)
          ret $ty %r
        }
        """
    @eval @inline vfma(a::V{$N, $T}, b::V{$N, $T}, c::V{$N, $T}) = Base.llvmcall(
        ($module_ir, "fma_entry"), V{$N, $T}, Tuple{V{$N, $T}, V{$N, $T}, V{$N, $T}}, a, b, c,
    )
    sqrt_ir = """
        declare $ty @llvm.sqrt.v$(N)$suffix($ty)
        define $ty @sqrt_entry($ty %0) alwaysinline {
          %r = call $ty @llvm.sqrt.v$(N)$suffix($ty %0)
          ret $ty %r
        }
        """
    @eval @inline vsqrt(a::V{$N, $T}) = Base.llvmcall(($sqrt_ir, "sqrt_entry"), V{$N, $T}, Tuple{V{$N, $T}}, a)
end

# The number of independent chains: enough to cover the latency of the slowest unit at full throughput.
const NCHAINS = 24

struct FMA end
struct Mul end
struct Add end
struct Div end
struct Sqrt end

@inline step(::FMA, x, c1, c2) = vfma(c1, c2, x)
@inline step(::Mul, x, c1, c2) = vmul(x, c1)
@inline step(::Add, x, c1, c2) = vadd(x, c1)
@inline step(::Div, x, c1, c2) = vdiv(c1, x)
@inline step(::Sqrt, x, c1, c2) = vsqrt(x)

# Constants from the runtime scalar `k` = 1 (unknown to the compiler, so no operation folds away) that
# keep every chain bounded: x -> x + 0.25 k² grows by a fixed step per round (the accumulator form of
# a fused multiply-add, which needs no register copy), k x and x + (k - 1) are fixed, k/x
# alternates and sqrt settles at 1.
lane(v, ::Val{N}) where {N} = ntuple(_ -> VecElement(v), Val(N))
constant(::Type{T}, ::FMA, k, n::Val) where {T} = (lane(T(0.5 * k), n), lane(T(0.5 * k), n))
constant(::Type{T}, ::Union{Mul, Div, Sqrt}, k, n::Val) where {T} = (lane(T(k), n), lane(T(k), n))
constant(::Type{T}, ::Add, k, n::Val) where {T} = (lane(T(k - 1.0), n), lane(T(k - 1.0), n))

"""
    run_op(T, op, Val(N), iters, k) -> NTuple{NCHAINS, V{N, T}}

`iters` rounds of one `op` (`FMA()`, `Mul()`, `Add()`, `Div()` or `Sqrt()`) on each of NCHAINS independent
chains of N lanes of `T` (`Float64` or `Float32`); `k` must equal 1.0. Without `T` the lanes are `Float64`.
"""
function run_op(::Type{T}, op, ::Val{N}, iters::Int, k::Float64) where {T, N}
    c1, c2 = constant(T, op, k, Val(N))
    s = ntuple(i -> ntuple(_ -> VecElement(T(1.0 + 1.0e-3 * i)), Val(N)), Val(NCHAINS))
    for _ in 1:iters
        s = map(x -> step(op, x, c1, c2), s)
    end
    return s
end

run_op(op, v::Val, iters::Int, k::Float64) = run_op(Float64, op, v, iters, k)

@strict_policy (:typestable, :noboxing)

end
