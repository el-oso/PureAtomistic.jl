# The optimized code (`code`, as a hash) or the time per point (`time`, in ns) of the CPU point loop at order 1, restricted, in
# Float64, of the generated functionals named by a list separated by commas, to compare two checkouts:
#
#   julia --project=<checkout>/PureXC/bench/gpu/cpu PureXC/bench/gpu/cpu_ab.jl <names> code|time
using Chairmarks, InteractiveUtils, PureXC, Statistics

const NAMES = split(ARGS[1], ',')
const MODE = ARGS[2]
for name in NAMES
    f = PureXC.math_functional(Val(Symbol(name)), Float64)
    f isa PureXC.MathMix && (f = f.semilocal)
    f isa PureXC.AbstractLaplacianMGGA && continue
    m = PureXC.family(f) === :lda ? 1 : PureXC.family(f) === :gga ? 2 : 3
    n, k = 4096, Val(1)
    r = [0.01 + 0.0003i for i in 1:n]
    x = (r, 0.1 .* r .^ 2, 0.5 .* r .^ 1.5 .+ 0.1)[1:m]
    out = xc_outputs(f, k, x...)
    if MODE == "code"
        io = IOBuffer()
        code_llvm(io, PureXC._evaluate_points!, typeof((out, f, k, x...)); debuginfo = :none, raw = false)
        # Counters in names and addresses differ from process to process.
        s = replace(String(take!(io)), r"_\d+" => "_N", r"#\d+" => "#N", r"@\"[^\"]*\"" => "@G", r"\d{6,}(?= to ptr)" => "P")
        println(name, '\t', hash(s), '\t', length(s))
    else
        xc_evaluate!(out, f, k, x...)
        b = @be xc_evaluate!($out, $f, $k, $x...) seconds = 0.3
        println(name, '\t', round(1.0e9 * median(b).time / n; digits = 3))
    end
end
