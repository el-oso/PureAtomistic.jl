# The code shape of QuantumEngine's point-loop kernels, read from the optimized LLVM IR and the
# native code of each registered kernel: its point loop computes in vectors that fill the host's
# registers, calls no function other than an LLVM intrinsic, and keeps its counts of `fdiv`,
# `sqrt`, branches and stack loads and stores within the host's budget. A kernel enters
# `CodeShape.KERNELS` with its own item below; a prototype kernel under `test/scans/` is checked
# the same way before it is timed.
# The items carry `:uncounted`, so they run in the nightly job that counts no lines: the child processes of
# `shape` run without coverage and the parent has nothing of the package to cover here.
@testmodule CodeShape begin
    using TOML

    const BUDGET = joinpath(@__DIR__, "codeshape_budget.toml")

    # A kernel: its name; the file under `test/` that defines it (empty for a function of the
    # package); the function, as the expression that names it; the expression that builds its
    # argument tuple, evaluated with `T` bound to the element type; the element types; and whether
    # defining it loads QuantumEngine (a function of the package, or a prototype that imports from it).
    struct Kernel
        name::String
        file::String
        fn::String
        args::String
        precisions::Tuple{Vararg{DataType}}
        package::Bool
    end

    const POINTS = 1024
    const KERNELS = (
        Kernel(
            "control axpy_points!", "scans/codeshape_control.jl", "CodeShapeControl.axpy_points!",
            "(zeros(T, $POINTS), T(0.5), collect(T, 1:$POINTS))", (Float64, Float32), false,
        ),
        Kernel(
            "control opaque_points!", "scans/codeshape_control.jl", "CodeShapeControl.opaque_points!",
            "(zeros(T, $POINTS), collect(T, 1:$POINTS))", (Float64, Float32), false,
        ),
        Kernel(
            "dft _ao_radial!", "", "QuantumEngine.DFT._ao_radial!",
            "(zeros(T, 256), zeros(T, 256), rand(T, 256), rand(T, 5) .+ T(0.1), rand(T, 5), rand(T, 5), 5, 256)", (Float64, Float32), true,
        ),
        Kernel(
            "dft _ao_radial2!", "", "QuantumEngine.DFT._ao_radial2!",
            "(zeros(T, 256), zeros(T, 256), zeros(T, 256), rand(T, 256), rand(T, 5) .+ T(0.1), rand(T, 5), rand(T, 5), rand(T, 5), 5, 256)", (Float64, Float32), true,
        ),
        Kernel(
            "scan AOForms.radial!", "scans/ao_forms.jl", "AOForms.radial!",
            "(AOForms.Scratch{T}(256), (exponents = rand(T, 5) .+ T(0.1), coefficients = rand(T, 5)), 5, 256, 2)", (Float64, Float32), true,
        ),
        Kernel(
            "scan AOHessianForms.radial_ad!", "scans/ao_hessian_forms.jl", "AOHessianForms.radial_ad!",
            "(AOHessianForms.Scratch{T}(4, 256), (exponents = rand(T, 5) .+ T(0.1), coefficients = rand(T, 5)), 5, 256, 2)", (Float64, Float32), true,
        ),
        Kernel(
            "scan ConstrainedStepKernels.kkt_rhs!", "scans/constrained_step_kernels.jl", "ConstrainedStepKernels.kkt_rhs!",
            "(zeros(T, 48), rand(T, 36), rand(T, 12))", (Float64, Float32), false,
        ),
        Kernel(
            "scan ADSCFProbeB.contract_batch!", "scans/ad_scf_probe_b.jl", "ADSCFProbeB.contract_batch!",
            "(zeros(T, $POINTS, 4, 4), rand(T, $POINTS, 4, 4), T(0.3), 1, 2, 3, 4)", (Float64,), true,
        ),
    )

    cell_key(k::Kernel, T) = string(k.name, " ", T)
    cells() = [(k, T) for k in KERNELS for T in k.precisions]
    kernel(name) = only(k for k in KERNELS if k.name == name)

    # The host's instruction set as the architecture and the width in bits of its floating-point
    # vector registers (128 for aarch64 and for x86-64 without AVX2, 256 with AVX2, 512 with
    # AVX-512), and the host as that instruction set and LLVM's name of its CPU.
    function isa_key()
        C = Base.BinaryPlatforms.CPUID
        Sys.ARCH === :aarch64 && return "aarch64-128"
        Sys.ARCH === :x86_64 || error("codeshape: no vector width is defined for ", Sys.ARCH)
        C.test_cpu_feature(C.JL_X86_avx512f) && return "x86_64-512"
        C.test_cpu_feature(C.JL_X86_avx2) && return "x86_64-256"
        return "x86_64-128"
    end
    vector_bits(isa) = parse(Int, last(split(isa, '-')))
    host_key() = string(isa_key(), "-", Sys.CPU_NAME)

    # The hosts whose loops have been examined; BUDGET has a section for each. On another host the
    # width and budget checks are reported broken, and the checks that hold on any CPU (the loop
    # computes in vectors and calls nothing) still run.
    const M1 = "aarch64-128-apple-m1"
    const VETTED = (M1,)

    # The output of the child processes (`shape`), keyed by `Kernel.package`: one child per value and
    # test process, so a check of a kernel that does not need QuantumEngine does not load it.
    const SHAPE = Dict{Bool, Any}()

    # In a child process started with `--check-bounds=auto` and `--code-coverage=none`, the settings
    # of a normal session (`--check-bounds=yes` keeps bounds checks that stop
    # vectorization, and coverage adds a counter update to every loop body): the optimized LLVM IR
    # and the native code in AT&T syntax of each kernel of `KERNELS` whose `package` is `package`, for
    # its argument types, written to `dir`. The child loads QuantumEngine only when `package` is true.
    function child_script(dir, package::Bool)
        kernels = [k for k in KERNELS if k.package == package]
        files = unique(k.file for k in kernels if !isempty(k.file))
        calls = join(
            [
                """
                let T = $T
                    args = $(k.args)
                    write(joinpath($(repr(dir)), $(repr(cell_key(k, T) * ".ll"))), ir($(k.fn), Base.typesof(args...)))
                    write(joinpath($(repr(dir)), $(repr(cell_key(k, T) * ".s"))), native($(k.fn), Base.typesof(args...)))
                end
                """ for k in kernels for T in k.precisions
            ], "\n"
        )
        return """
        $(package ? "using QuantumEngine, InteractiveUtils" : "using InteractiveUtils")
        iszero(Base.JLOptions().check_bounds) || error("the child process does not run with --check-bounds=auto")
        iszero(Base.JLOptions().code_coverage) || error("the child process runs with code coverage")
        $(join(["include($(repr(joinpath(@__DIR__, f))))" for f in files], "\n"))
        function ir(g, types)
            io = IOBuffer()
            code_llvm(io, g, types; optimize = true, debuginfo = :none)
            return String(take!(io))
        end
        function native(g, types)
            io = IOBuffer()
            code_native(io, g, types; syntax = :att, debuginfo = :none)
            return String(take!(io))
        end
        $calls
        """
    end

    # (; ir = key => optimized IR, native = key => native code) of the kernels whose `package` is
    # `package`.
    function shape(package::Bool)
        haskey(SHAPE, package) && return SHAPE[package]
        dir = mktempdir()
        cmd = `$(Base.julia_cmd()) --color=no --check-bounds=auto --code-coverage=none --project=$(Base.active_project()) -e $(child_script(dir, package))`
        run(cmd)
        files = readdir(dir)
        ir = Dict(chopsuffix(file, ".ll") => read(joinpath(dir, file), String) for file in files if endswith(file, ".ll"))
        native = Dict(chopsuffix(file, ".s") => read(joinpath(dir, file), String) for file in files if endswith(file, ".s"))
        rm(dir; recursive = true)
        return SHAPE[package] = (; ir, native)
    end

    # The vectorized loop bodies of an optimized IR: each runs from a block labeled `vector.body`
    # (with a number where there are several) to the next `middle.block`, the block LLVM's loop
    # vectorizer emits after the vector loop.
    function vector_regions(ir::AbstractString)
        regions = Vector{Vector{SubString{String}}}()
        current = nothing
        for line in split(ir, '\n')
            m = match(r"^([A-Za-z0-9_.$-]+):", line)
            if !isnothing(m)
                if occursin(r"^vector\.body\d*$", m[1])
                    current = SubString{String}[]
                    push!(regions, current)
                elseif occursin(r"^middle\.block\d*$", m[1])
                    current = nothing
                end
            end
            isnothing(current) || push!(current, line)
        end
        return regions
    end

    # The lane counts of the floating-point arithmetic (an IEEE operation, or an fma, fmuladd or
    # sqrt intrinsic) on vectors of the type `T` in the vectorized loop bodies `regions`.
    function arithmetic_lanes(regions, T::Type)
        name = T === Float64 ? "double" : T === Float32 ? "float" : error("codeshape: no IR name for ", T)
        arith = Regex("= (?:fadd|fsub|fmul|fdiv|fneg)(?: [a-z]+)* <(\\d+) x $name>|= (?:tail )?call(?: [a-z]+)* <(\\d+) x $name> @llvm\\.(?:fma|fmuladd|sqrt)\\.")
        return Set(parse(Int, something(m[1], m[2])) for r in regions for l in r for m in eachmatch(arith, l))
    end

    # Whether the arithmetic of `regions` fills a register of `bits` bits.
    vectorized_at(regions, T::Type, bits::Int) = bits ÷ (8 * sizeof(T)) in arithmetic_lanes(regions, T)

    # Counts in one iteration of the vectorized loop (all its vector bodies), or in the whole
    # function where nothing is vectorized: `fdiv` instructions, `llvm.sqrt` calls, calls of anything
    # but an LLVM intrinsic, and branch terminators (`br`, `switch`).
    const OPERATIONS = ("fdiv", "sqrt", "calls", "branches")
    function operation_counts(ir::AbstractString)
        regions = vector_regions(ir)
        lines = isempty(regions) ? split(ir, '\n') : reduce(vcat, regions)
        return Dict(
            "fdiv" => count(l -> occursin(r"= fdiv ", l), lines),
            "sqrt" => count(l -> occursin(r"\bcall [^@]*@llvm\.sqrt\.", l), lines),
            "calls" => count(l -> occursin(r"\bcall ", l) && !occursin(r"\bcall [^@]*@llvm\.", l), lines),
            "branches" => count(l -> occursin(r"^\s+(?:br|switch) ", l), lines),
        )
    end

    # The vectorized loop bodies of the native code `asm`, the regions of `vector_regions` in native
    # code: each runs from the block whose label comment names the IR block `vector.body` (with a
    # number where there are several) to the one naming the next `middle.block`. A `vector.body`
    # before the `middle.block` of the previous one, or one with no `middle.block` after it, throws,
    # since the region would otherwise run on into the code after the loop.
    function native_vector_regions(asm::AbstractString)
        regions = Vector{Vector{SubString{String}}}()
        current = nothing
        for line in split(asm, '\n')
            m = match(r"^(?:\.?L\w+:|(?:;|#|//) %bb\.\d+:)\s+(?:;|#|//) %([A-Za-z0-9_.$-]+)", line)
            if !isnothing(m)
                if occursin(r"^vector\.body\d*$", m[1])
                    isnothing(current) || error("codeshape: a native `", m[1], "` starts inside another vector body")
                    current = SubString{String}[]
                    push!(regions, current)
                elseif occursin(r"^middle\.block\d*$", m[1])
                    current = nothing
                end
            end
            isnothing(current) || push!(current, line)
        end
        isnothing(current) || error("codeshape: a native vector body is not followed by a `middle.block`")
        return regions
    end

    # Stack loads and stores in the native vector bodies `regions` of the native code `asm` (AT&T
    # syntax on x86-64), or in the whole function where there is none: instructions that address the
    # stack or frame pointer (`[sp`, `[x29` on aarch64; `(%rsp`, `(%rbp` on x86-64; `lea` computes an
    # address and accesses nothing), and instructions LLVM marks as a spill or reload whatever their
    # address register. A spill is a store and a reload a load; otherwise a store is an aarch64
    # instruction whose mnemonic starts with `st`, or an x86-64 one other than a compare or test whose
    # last operand, before an AVX-512 mask `{%k…}`, is the stack slot.
    function stack_counts(asm::AbstractString, regions)
        lines = isempty(regions) ? split(asm, '\n') : reduce(vcat, regions)
        aarch64 = Sys.ARCH === :aarch64
        comment = aarch64 ? r"\s*(?:;|//).*$" : r"\s*#.*$"
        slot = aarch64 ? r"\[(?:sp|x29)\b" : r"\(%r[sb]p[,)]"
        loads = stores = 0
        for line in lines
            m = match(r"^\s+([a-z][\w.]*)", line)
            isnothing(m) && continue
            code = replace(line, comment => "")
            marked = match(r"\d+-byte (?:Folded )?(Spill|Reload)", line)
            if !isnothing(marked)
                marked[1] == "Spill" ? (stores += 1) : (loads += 1)
            elseif occursin(slot, code) && !startswith(m[1], "lea")
                store = aarch64 ? startswith(m[1], "st") :
                    !occursin(r"^v?u?(?:cmp|comi|test)", m[1]) && occursin(r"\(%r[sb]p[^)]*\)(?:\s*\{%k\d\})?\s*$", code)
                store ? (stores += 1) : (loads += 1)
            end
        end
        return Dict("stack_loads" => loads, "stack_stores" => stores)
    end

    # The counts of a kernel cell on this host: those of the optimized IR (`operation_counts`) and
    # of the native code (`stack_counts`). The native code must have as many vector bodies as the
    # IR, or the two would count different code; otherwise this throws.
    const BUDGETED = (OPERATIONS..., "stack_loads", "stack_stores")
    function counts(k::Kernel, T)
        key = cell_key(k, T)
        s = shape(k.package)
        ir, asm = s.ir[key], s.native[key]
        regions = native_vector_regions(asm)
        n = length(vector_regions(ir))
        length(regions) == n || error("codeshape: ", key, " has ", length(regions), " native vector bodies and ", n, " in the IR")
        return merge(operation_counts(ir), stack_counts(asm, regions))
    end
    budget_section() = Dict(cell_key(k, T) => counts(k, T) for (k, T) in cells())

    # The findings of one cell: "scalar" when its loop has no vector arithmetic, "calls" when the
    # vectorized loop (or, without one, the function) calls anything but an LLVM intrinsic, and, on a
    # vetted host, "width" when the vector arithmetic does not fill the host's registers and
    # "<operation> <count> > <limit>" for each count above the host's budget.
    function findings(k::Kernel, T)
        key = cell_key(k, T)
        ir = shape(k.package).ir[key]
        regions = vector_regions(ir)
        c = counts(k, T)
        out = String[]
        any(>=(2), arithmetic_lanes(regions, T)) || push!(out, "scalar")
        c["calls"] > 0 && push!(out, "calls")
        host = host_key()
        if host in VETTED
            vectorized_at(regions, T, vector_bits(isa_key())) || push!(out, "width")
            section = get(TOML.parsefile(BUDGET), host, Dict{String, Any}())
            if haskey(section, key)
                for op in BUDGETED
                    c[op] > section[key][op] && push!(out, string(op, " ", c[op], " > ", section[key][op]))
                end
            else
                push!(out, "no budget")
            end
        end
        return out
    end

    # Writes this host's section of BUDGET from the current counts of every kernel, keeping the other
    # sections. A commit that changes the table states why.
    function write_budget()
        table = isfile(BUDGET) ? TOML.parsefile(BUDGET) : Dict{String, Any}()
        table[host_key()] = budget_section()
        header = """
        # Operation budget of the point loop of every kernel of codeshape_tests.jl, per host
        # (architecture, vector register width in bits and LLVM's CPU name). Each count is per
        # iteration of the vectorized loop: `fdiv` instructions, `llvm.sqrt` calls, calls other than
        # LLVM intrinsics, and branches in the optimized IR, and stack loads and stores (`stack_loads`,
        # `stack_stores`: spills and reloads) in the native code. A count above its entry fails.
        # `CodeShape.write_budget()` writes the host's section; a commit that changes an entry states
        # why.
        """
        open(BUDGET, "w") do io
            print(io, header)
            TOML.print(io, table; sorted = true)
        end
        return BUDGET
    end
end

# The budget file has one section per vetted host, and a section names exactly the kernel cells.
@testitem "codeshape: budget covers the kernels" tags = [:uncounted] setup = [CodeShape] begin
    using .CodeShape
    using TOML
    budget = TOML.parsefile(CodeShape.BUDGET)
    @test sort(collect(keys(budget))) == sort(collect(CodeShape.VETTED))
    keys_now = sort([CodeShape.cell_key(k, T) for (k, T) in CodeShape.cells()])
    for host in CodeShape.VETTED
        @test sort(collect(keys(budget[host]))) == keys_now
    end
    if !(CodeShape.host_key() in CodeShape.VETTED)
        @warn "codeshape: the host $(CodeShape.host_key()) is not vetted; the width and budget checks are not made"
        @test_skip CodeShape.host_key() in CodeShape.VETTED
    end
end

# The controls: `axpy_points!` passes every check, and `opaque_points!`, whose loop calls a function
# kept out of line, is reported scalar and calling, so the check can fail. Both pass the package's
# StrictMode policy, as every prototype kernel must before it is timed.
@testitem "codeshape: control kernels" tags = [:checks, :uncounted] setup = [CodeShape] begin
    using .CodeShape
    using StrictModeTest: test_signatures
    for T in (Float64, Float32)
        @test isempty(CodeShape.findings(CodeShape.kernel("control axpy_points!"), T))
        f = CodeShape.findings(CodeShape.kernel("control opaque_points!"), T)
        @test "scalar" in f
        @test "calls" in f
    end
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "codeshape_control.jl"))
    C = CodeShapeControl
    sigs = Any[]
    for T in (Float64, Float32)
        push!(sigs, (C.axpy_points!, (Vector{T}, T, Vector{T})), (C.opaque_points!, (Vector{T}, Vector{T})))
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc)))
    @test C.axpy_points!(zeros(3), 2.0, [1.0, 2.0, 3.0]) == [2.0, 4.0, 6.0]
    @test C.opaque_points!(zeros(2), [1.0, 2.0]) == [2.0, 5.0]
    @test_throws "codeshape control: y and x differ in length" C.axpy_points!(zeros(2), 1.0, zeros(3))
end

# The radial sums of the AO evaluation: the loop over the points of one primitive is arithmetic
# only (`_vexp` is multiplications, `muladd`, `round` and bit operations), so it vectorizes and
# calls nothing.
@testitem "codeshape: AO radial sums" tags = [:uncounted] setup = [CodeShape] begin
    using .CodeShape
    for T in (Float64, Float32)
        @test isempty(CodeShape.findings(CodeShape.kernel("dft _ao_radial!"), T))
    end
end

# The radial sums of the AO second derivatives: the same loop with a third sum.
@testitem "codeshape: AO second-derivative radial sums" tags = [:uncounted] setup = [CodeShape] begin
    using .CodeShape
    for T in (Float64, Float32)
        @test isempty(CodeShape.findings(CodeShape.kernel("dft _ao_radial2!"), T))
    end
end

# The prototype radial sums of `test/scans/ao_forms.jl` are checked before they are timed.
@testitem "codeshape: AO primitive-major radial sums" tags = [:uncounted] setup = [CodeShape] begin
    using .CodeShape
    for T in (Float64, Float32)
        @test isempty(CodeShape.findings(CodeShape.kernel("scan AOForms.radial!"), T))
    end
end

# The radial sums of the Taylor-number form of `test/scans/ao_hessian_forms.jl`, the reference of the
# AO second derivatives, timed once against the closed form on x86-64, where they vectorize and call
# nothing. On aarch64 the loop is scalar with 5 calls (the budget rows record that), so there the
# check is marked broken; the form is not timed again.
@testitem "codeshape: AO second-derivative Taylor radial sums" tags = [:uncounted] setup = [CodeShape] begin
    using .CodeShape
    for T in (Float64, Float32)
        f = CodeShape.findings(CodeShape.kernel("scan AOHessianForms.radial_ad!"), T)
        if Sys.ARCH === :aarch64
            @test_broken isempty(f)
        else
            @test isempty(f)
        end
    end
end

# The right-hand side of the constrained-step KKT system (`test/scans/constrained_step_kernels.jl`),
# the one arithmetic loop of the direct-KKT arms of the PureQP gate; the rest of those kernels move
# and factor matrices and have no point loop.
@testitem "codeshape: KKT right-hand side" tags = [:uncounted] setup = [CodeShape] begin
    using .CodeShape
    for T in (Float64, Float32)
        @test isempty(CodeShape.findings(CodeShape.kernel("scan ConstrainedStepKernels.kkt_rhs!"), T))
    end
end

# The batch loop of the multi-density J/K of the route-B probe (`test/scans/ad_scf_probe_b.jl`):
# one integral's eight permutations added for every density of the batch.
@testitem "codeshape: probe J/K batch" tags = [:uncounted] setup = [CodeShape] begin
    using .CodeShape
    @test isempty(CodeShape.findings(CodeShape.kernel("scan ADSCFProbeB.contract_batch!"), Float64))
end
