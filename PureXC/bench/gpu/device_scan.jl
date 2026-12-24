# Which functionals compile for a device: the point function of each is compiled to the device code of
# KernelAbstractions' CPU backend, which goes through GPUCompiler and its validation as every GPU package does, and is not run.
#
#   julia --project=PureXC/test/gpu/cpu PureXC/bench/gpu/device_scan.jl <out.tsv> [first] [step] [seconds]
#
# It takes the hand-written functionals at the orders 0 to 2 (`first` = 0), or every `step`-th generated one from the `first`, and stops after `seconds`. Variants of one type share their code and
# are compiled once. In Float32 the parameters are Float32 too and the target has no Float64, as Apple's. Each line holds: name, inputs,
# spin, order, precision, seconds, whether the code can throw, and the kinds of the errors with what they name.
module DeviceScan

    using GPUCompiler: GPUCompiler, CompilerConfig, CompilerJob, InvalidIRError
    using KernelAbstractions: POCL
    using PureXC: PureXC, MATH_FUNCTIONALS, _loop_functional, _math_semilocal, _outputs_in, _xc_derivatives_unchecked, math_functional
    using StrictMode: @strict_policy

    const EXT = Base.get_extension(PureXC, :PureXCGPUExt)
    # The functional that the points are evaluated with: the semilocal part of a mix.
    semilocal(f) = f isa PureXC.MathMix ? _math_semilocal(f) : f
    point(::Val{R}, fe, k::Val, x::Vararg{Any, N}) where {R, N} = _outputs_in(R, _xc_derivatives_unchecked(fe, k, x...))

    ninputs(inputs::Symbol) = inputs === :lda ? 1 : inputs === :gga ? 2 : inputs === :mgga ? 3 : 4
    arrays(T, n, polarized) = polarized ? ntuple(i -> ones(T, i == 2 ? 3 : 2, 1), n) : ntuple(_ -> ones(T, 1), n)
    points(T, n, polarized) = polarized ? ntuple(i -> NTuple{i == 2 ? 3 : 2, T}, n) : ntuple(_ -> T, n)

    one_line(x) = first(replace(string(x), r"\s+" => " "), 160)

    # (whether the code can throw, the errors) of the device code of `point` for the functional `fe`.
    function compile(fe, k, T, n, polarized)
        dev = POCL.device()
        config = CompilerConfig(T === Float32 ? POCL.compiler_config(dev; supports_fp64 = false) : POCL.compiler_config(dev); kernel = false)
        tt = Tuple{Val{T}, typeof(fe), typeof(k), points(T, n, polarized)...}
        try
            job = CompilerJob(GPUCompiler.methodinstance(typeof(point), tt), config)
            ir = GPUCompiler.compile((out, meta) -> string(out), :llvm, job)
            return occursin("report_exception", ir) || occursin("signal_exception", ir), "ok"
        catch err
            err isa InvalidIRError || return false, one_line(string(typeof(err), ": ", sprint(showerror, err)))
            return false, join(unique(string(e[1], isnothing(e[3]) ? "" : ": " * one_line(e[3])) for e in err.errors), " | ")
        end
    end

    @strict_policy (:typestable, :noboxing)

end

const HAND_WRITTEN = [(; name, inputs = :hand_written) for name in (:lda_x, :lda_c_pw, :lda_c_pw_mod, :lda_c_vwn, :lda_c_vwn_rpa, :lda_c_pz, :pbe_x, :pbe_c, :pbe, :b88_x, :lyp_c, :b3lyp, :b2plyp, :p86_c, :mpw91_x, :dsd_pbep86, :mpw2plyp, :tpss_x, :tpss_c, :tpss, :scan_x, :scan_c, :scan, :m06l_x, :m06l_c, :m06l, :m062x_x, :m062x_c, :m062x, :wb97x_d, :wb97m_v, :pbe_vdw, :b88_vdw)]
const OUT, FIRST, STEP, SECONDS = ARGS[1], parse(Int, get(ARGS, 2, "1")), parse(Int, get(ARGS, 3, "1")), parse(Float64, get(ARGS, 4, "240"))
const T0, SEEN = time(), Dict{Any, String}()
open(OUT, "w") do io
    for row in (iszero(FIRST) ? HAND_WRITTEN : DeviceScan.MATH_FUNCTIONALS[FIRST:STEP:end]), T in (Float64, Float32)
        time() - T0 > SECONDS && (println(io, "stopped after ", SECONDS, " s"); break)
        f = iszero(FIRST) ? getfield(DeviceScan.PureXC, row.name)(T) : DeviceScan.semilocal(DeviceScan.math_functional(Val(row.name), T, T))
        if f isa DeviceScan.PureXC.MathPotential
            println(io, join((row.name, row.inputs, "-", "-", T, 0, false, "potential without an energy"), '\t'))
            continue
        end
        n = DeviceScan.ninputs(DeviceScan.PureXC.family(f) === :lda ? :lda : f isa DeviceScan.PureXC.AbstractLaplacianMGGA ? :laplacian : DeviceScan.PureXC.family(f))
        for (polarized, k) in (iszero(FIRST) ? [(p, Val(K)) for p in (false, true) for K in 0:2] : [(false, Val(1)), (true, Val(1)), (true, Val(2))])
            T === Float32 && DeviceScan.EXT._needs_float64(T, f, k) && continue
            fe = last(DeviceScan._loop_functional(f, k, DeviceScan.arrays(T, n, polarized)...))
            line = get!(SEEN, (typeof(fe), polarized, k)) do
                t = @elapsed (throws, errors) = DeviceScan.compile(fe, k, T, n, polarized)
                join((round(t; digits = 2), throws, errors), '\t')
            end
            println(io, join((row.name, row.inputs, polarized ? "polarized" : "restricted", k, T, line), '\t'))
        end
    end
end
