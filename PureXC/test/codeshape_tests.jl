@testmodule CodeShape begin
    using PureXC
    using TOML
    using Test
    using StrictMode
    using StrictModeTest: @test_noalloc

    # The bench's functionals (FUNCTIONALS), seed (`cell_seed`), populations (`grid_populations`)
    # and draw of a cell's points (`draw`), from the file the bench includes.
    const POINTS_FILE = joinpath(dirname(@__DIR__), "bench", "points.jl")
    include(POINTS_FILE)

    # The cells of the speed bench: every functional of FUNCTIONALS, in its order, each spin case,
    # order and precision.
    const SPINS = (:restricted, :polarized)
    const ORDERS = (0, 1, 2)
    const PRECISIONS = (Float64, Float32)
    const GRID = joinpath(@__DIR__, "libxc", "grid.jl")
    const BUDGET = joinpath(@__DIR__, "codeshape_budget.toml")

    # The points of a cell are POINTS draws from its population, as the bench draws them. The
    # comparison of the dense and checked loops also runs on the first n points of that draw for each
    # n in SMALL, counts that are not a multiple of the vector width times the interleave count.
    const POINTS = 4096
    const SMALL = (1, 7, 65)

    cell_key(name, spin, k, T) = string(name, " ", spin, " ", k, " ", T)
    # The cells of the functionals `FUNCTIONALS[part:parts:end]` (share `part` of `parts`); the default is
    # every cell.
    in_share(fi, part, parts) = mod1(fi, parts) == part
    cells(part = 1, parts = 1) = [(name, spin, k, T) for (fi, name) in enumerate(FUNCTIONALS) if in_share(fi, part, parts) for spin in SPINS for k in ORDERS for T in PRECISIONS]
    # Whether the cell key `key` belongs to share `part` of `parts`.
    key_in_share(key, part, parts) = (fi = findfirst(==(first(split(key, ' '))), FUNCTIONALS); !isnothing(fi) && in_share(fi, part, parts))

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

    # The hosts whose loops have been examined: KNOWN_SCALAR names them and BUDGET has a section for
    # each. On another host the width, KNOWN_SCALAR and budget checks are reported broken, and the
    # checks that hold on any CPU (every dense loop computes in vectors; the dense and checked loops
    # agree) still run.
    const M1 = "aarch64-128-apple-m1"
    const ZNVER5 = "x86_64-512-znver5"
    const VETTED = (M1, ZNVER5)

    # The loops that are allowed not to vectorize, as "<kernel> <cell>" => (reason, hosts on which
    # the loop was measured scalar). The kernel is `dense` (the dense point loop of
    # `_evaluate_points!`), `raised` or `gathered`, the two evaluation loops of `_raised_points_dense!`,
    # or `fused`, the loop of `_raised_points_fused!`. The raised pass runs only on the blocks where a
    # point raised a seed; it is `_raised_points_fused!` where a tested functional has
    # `_raised_scalar`, and `_raised_points_dense!` otherwise. `gathered` is the loop over the raising
    # points of a chunk, which `@marked gathered` marks in the IR, and `raised` the loop over a whole
    # chunk, marked `chunk`. A reason is the loop-vectorize remarks LLVM emits when it compiles the
    # kernel (`JULIA_LLVM_ARGS="-pass-remarks-missed=loop-vectorize -pass-remarks-analysis=loop-vectorize"`),
    # with the call the optimizer leaves out of line in the loop where there is one, as measured on
    # M1. A loop that vectorizes with fewer lanes than a register holds counts as not vectorizing. The
    # table may only shrink: on a vetted host, a loop that does not vectorize and whose entry
    # does not name the host fails, and a loop that vectorizes and whose entry names the host fails
    # until the host is removed from the entry (and the entry, when no host is left); the table may
    # hold no more than KNOWN_SCALAR_MAX entries.
    const COST = "LLVM: the cost-model indicates that vectorization is not beneficial"
    const HALF = "vectorizes with half of the Float32 lanes of a register"
    const SELECT = "LLVM: Control flow cannot be substituted for a select; call instruction cannot be vectorized; instruction cannot be vectorized"
    const CONTROL = "LLVM: Control flow cannot be substituted for a select"
    const CALL_P86_RESTRICTED = "calls `_p86_scaled_restricted`, not inlined; " * CONTROL
    const CALL_P86_POLARIZED = "calls `_p86_scaled_polarized`, not inlined; " * CONTROL
    const INSTRUCTION = "LLVM: instruction cannot be vectorized"
    const NEVER_RAISED = "restricted lyp_c in Float32 raises no seed (`_seeds_raised` is false), and LLVM leaves the unused raised pass without a vector loop"
    const AARCH64 = (M1,)
    const BOTH = (M1, ZNVER5)
    const KNOWN_SCALAR = Dict{String, Tuple{String, Tuple{Vararg{String}}}}(
        "raised pbe_c restricted 1 Float32" => (SELECT, BOTH),
        "raised pbe_c polarized 1 Float32" => (SELECT, BOTH),
        "raised lyp_c restricted 1 Float32" => (NEVER_RAISED, BOTH),
        "raised b3lyp restricted 1 Float32" => (NEVER_RAISED, BOTH),
        "raised b2plyp restricted 1 Float32" => (NEVER_RAISED, BOTH),
        "gathered pbe_c restricted 1 Float32" => (INSTRUCTION, BOTH),
        "gathered pbe_c polarized 1 Float32" => (INSTRUCTION, BOTH),
        "gathered b88_x polarized 1 Float64" => (COST, AARCH64),
        "gathered lyp_c restricted 1 Float32" => (NEVER_RAISED, BOTH),
        "gathered b3lyp restricted 1 Float32" => (NEVER_RAISED, BOTH),
        "gathered b2plyp restricted 1 Float32" => (NEVER_RAISED, BOTH),
        "fused p86_c restricted 0 Float32" => (CALL_P86_RESTRICTED, BOTH),
        "fused p86_c restricted 0 Float64" => (CALL_P86_RESTRICTED, BOTH),
        "fused p86_c restricted 1 Float32" => (CALL_P86_RESTRICTED, BOTH),
        "fused p86_c restricted 1 Float64" => (CALL_P86_RESTRICTED, BOTH),
        "fused p86_c restricted 2 Float32" => (CALL_P86_RESTRICTED, BOTH),
        "fused p86_c restricted 2 Float64" => (CALL_P86_RESTRICTED, BOTH),
        "fused p86_c polarized 0 Float32" => (CALL_P86_POLARIZED, BOTH),
        "fused p86_c polarized 0 Float64" => (CALL_P86_POLARIZED, BOTH),
        "fused p86_c polarized 1 Float32" => (CALL_P86_POLARIZED, BOTH),
        "fused p86_c polarized 1 Float64" => (CALL_P86_POLARIZED, BOTH),
        "fused p86_c polarized 2 Float32" => (CALL_P86_POLARIZED, BOTH),
        "fused p86_c polarized 2 Float64" => (CALL_P86_POLARIZED, BOTH),
        "fused dsd_pbep86 restricted 0 Float32" => (CALL_P86_RESTRICTED, BOTH),
        "fused dsd_pbep86 restricted 0 Float64" => (CALL_P86_RESTRICTED, BOTH),
        "fused dsd_pbep86 restricted 1 Float32" => (CALL_P86_RESTRICTED, BOTH),
        "fused dsd_pbep86 restricted 1 Float64" => (CALL_P86_RESTRICTED, BOTH),
        "fused dsd_pbep86 restricted 2 Float32" => (CALL_P86_RESTRICTED, BOTH),
        "fused dsd_pbep86 restricted 2 Float64" => (CALL_P86_RESTRICTED, BOTH),
        "fused dsd_pbep86 polarized 0 Float32" => (CALL_P86_POLARIZED, BOTH),
        "fused dsd_pbep86 polarized 0 Float64" => (CALL_P86_POLARIZED, BOTH),
        "fused dsd_pbep86 polarized 1 Float32" => (CALL_P86_POLARIZED, BOTH),
        "fused dsd_pbep86 polarized 1 Float64" => (CALL_P86_POLARIZED, BOTH),
        "fused dsd_pbep86 polarized 2 Float32" => (CALL_P86_POLARIZED, BOTH),
        "fused dsd_pbep86 polarized 2 Float64" => (CALL_P86_POLARIZED, BOTH),
        "gathered mpw91_x restricted 0 Float64" => (COST, AARCH64),
        "raised mpw91_x restricted 0 Float32" => (HALF, BOTH),
        "gathered mpw91_x restricted 0 Float32" => (COST, BOTH),
        "gathered mpw91_x polarized 0 Float64" => (COST, AARCH64),
        "gathered mpw91_x polarized 0 Float32" => (COST, AARCH64),
        "fused mpw91_x restricted 1 Float32" => (COST, AARCH64),
        "fused mpw91_x restricted 1 Float64" => (COST, AARCH64),
        "fused mpw91_x restricted 2 Float32" => (INSTRUCTION, AARCH64),
        "fused mpw91_x restricted 2 Float64" => (INSTRUCTION, AARCH64),
        "fused mpw91_x polarized 1 Float32" => (COST, AARCH64),
        "fused mpw91_x polarized 1 Float64" => (COST, AARCH64),
        "fused mpw91_x polarized 2 Float32" => (INSTRUCTION, AARCH64),
        "fused mpw91_x polarized 2 Float64" => (INSTRUCTION, AARCH64),
        "fused mpw2plyp restricted 1 Float32" => (COST, AARCH64),
        "fused mpw2plyp restricted 1 Float64" => (COST, AARCH64),
        "fused mpw2plyp restricted 2 Float32" => (INSTRUCTION, AARCH64),
        "fused mpw2plyp restricted 2 Float64" => (INSTRUCTION, AARCH64),
        "fused mpw2plyp polarized 1 Float32" => (INSTRUCTION, BOTH),
        "fused mpw2plyp polarized 1 Float64" => (INSTRUCTION, BOTH),
        "fused mpw2plyp polarized 2 Float32" => (INSTRUCTION, BOTH),
        "fused mpw2plyp polarized 2 Float64" => (INSTRUCTION, BOTH),
    )
    const KNOWN_SCALAR_MAX = 56

    # The output of the child process of each share, run once per process (`shape`).
    const SHAPE = Dict{Tuple{Int, Int}, Any}()

    # In a child process started with `--check-bounds=auto`, `--code-coverage=none` and the CPU target
    # `native`, the settings of a normal session, for every cell on the bench's points (of the
    # functionals `FUNCTIONALS[part:parts:end]`): whether the outputs of `xc_evaluate!` with `Array` inputs (the dense loop)
    # and with views of them (the checked loop) are `isequal`, at POINTS and at each n of SMALL; the
    # evaluation type of the cell; and the optimized LLVM IR of `_evaluate_points!` and, where the
    # cell tests functionals for a raised seed, of its raised pass (`_raised_points_fused!` or
    # `_raised_points_dense!`, as `_evaluate_points!` chooses) with its metadata (`raw`,
    # `dump_module`), and the native code of `_evaluate_points!` in AT&T syntax, written to `dir`.
    # `--check-bounds=yes` keeps bounds checks that stop vectorization, coverage adds a counter update to
    # every loop body, and the checks compare the code with the width and the budget of the host's CPU,
    # while `julia_cmd` hands on the `-C` of the test process, which CI sets to haswell.
    # On a host that is not in VETTED only the checks that hold on any CPU run (check_vectorize), which need the dense IR of every cell and
    # the raised-point IR of the cells that KNOWN_SCALAR names; the assembly and the other IR serve the width and budget checks.
    function child_script(dir, part, parts)
        vetted = host_key() in VETTED
        known = [last(split(k, ' '; limit = 2)) for k in keys(KNOWN_SCALAR)]
        return """
        using PureXC, InteractiveUtils
        iszero(Base.JLOptions().check_bounds) || error("the child process does not run with --check-bounds=auto")
        iszero(Base.JLOptions().code_coverage) || error("the child process runs with code coverage")
        unsafe_string(Base.JLOptions().cpu_target) == "native" || error("the child process does not compile for the CPU of the host")
        include($(repr(GRID)))
        include($(repr(POINTS_FILE)))
        first_points(a::AbstractVector, n) = a[1:n]
        first_points(a::AbstractMatrix, n) = a[:, 1:n]
        function evaluated(f, k, x)
            out = xc_outputs(f, k, x...)
            xc_evaluate!(out, f, k, x...)
            return out
        end
        function ir(g, types; raw = false)
            io = IOBuffer()
            code_llvm(io, g, types; optimize = true, debuginfo = :none, raw, dump_module = raw)
            return String(take!(io))
        end
        function native(g, types)
            io = IOBuffer()
            code_native(io, g, types; syntax = :att, debuginfo = :none)
            return String(take!(io))
        end
        for (fi, name) in enumerate($(FUNCTIONALS)), (si, spin) in enumerate($(SPINS))
            mod1(fi, $parts) == $part || continue
            pops = grid_populations(PureXC, name, spin)
            for T in $(PRECISIONS)
                pop = T === Float64 ? pops.f64 : pops.f32
                x = draw(pop, $POINTS, T, spin, cell_seed(fi, si, string(T)))
                f = getfield(PureXC, Symbol(name))(T)
                for k in $(ORDERS)
                    key = string(name, " ", spin, " ", k, " ", T)
                    for n in ($POINTS, $(SMALL)...)
                        xn = map(a -> first_points(a, n), x)
                        same = isequal(evaluated(f, Val(k), xn), evaluated(f, Val(k), map(a -> view(a, axes(a)...), xn)))
                        println("EQUAL\\t", key, "\\t", n, "\\t", same)
                    end
                    R, fe = PureXC._loop_functional(f, Val(k), x...)
                    fs = PureXC._tested_functionals(fe, Val(k), x...)
                    out = xc_outputs(f, Val(k), x...)
                    println("EVALTYPE\\t", key, "\\t", PureXC._evaluation_type(f, R, Val(k)))
                    write(joinpath($(repr(dir)), "dense " * key * ".ll"), ir(PureXC._evaluate_points!, Base.typesof(out, f, Val(k), x...)))
                    $vetted && write(joinpath($(repr(dir)), "dense " * key * ".s"), native(PureXC._evaluate_points!, Base.typesof(out, f, Val(k), x...)))
                    if !(fs isa Tuple{}) && ($vetted || key in $(repr(known)))
                        fused = PureXC._any_raised_scalar(fs, Val(k), typeof(first(PureXC._zero_inputs(x))))
                        g = fused ? PureXC._raised_points_fused! : PureXC._raised_points_dense!
                        write(joinpath($(repr(dir)), (fused ? "fused " : "raised ") * key * ".ll"), ir(g, Base.typesof(out, R, fe, Val(k), fs, UInt64(0), x...); raw = true))
                    end
                end
            end
        end
        """
    end

    # (; equal = key => [(n, isequal)], evaltype = key => type, ir = "<kernel> <key>" => optimized IR,
    # native = "dense <key>" => native code) of share `part` of `parts`.
    function shape(part = 1, parts = 1)
        haskey(SHAPE, (part, parts)) && return SHAPE[(part, parts)]
        dir = mktempdir()
        cmd = `$(Base.julia_cmd(; cpu_target = "native")) --color=no --check-bounds=auto --code-coverage=none --project=$(Base.active_project()) -e $(child_script(dir, part, parts))`
        equal = Dict{String, Vector{Tuple{Int, Bool}}}()
        evaltype = Dict{String, String}()
        for line in eachline(cmd)
            f = split(line, '\t')
            if f[1] == "EQUAL"
                push!(get!(equal, f[2], Tuple{Int, Bool}[]), (parse(Int, f[3]), parse(Bool, f[4])))
            elseif f[1] == "EVALTYPE"
                evaltype[f[2]] = f[3]
            end
        end
        files = readdir(dir)
        ir = Dict(chopsuffix(file, ".ll") => read(joinpath(dir, file), String) for file in files if endswith(file, ".ll"))
        native = Dict(chopsuffix(file, ".s") => read(joinpath(dir, file), String) for file in files if endswith(file, ".s"))
        rm(dir; recursive = true)
        return SHAPE[(part, parts)] = (; equal, evaltype, ir, native)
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
    # sqrt intrinsic) on vectors of the type `T` in the vectorized loop bodies `regions` (of `ir`).
    function arithmetic_lanes(regions, T::Type)
        name = T === Float64 ? "double" : T === Float32 ? "float" : error("codeshape: no IR name for ", T)
        arith = Regex("= (?:fadd|fsub|fmul|fdiv|fneg)(?: [a-z]+)* <(\\d+) x $name>|= (?:tail )?call(?: [a-z]+)* <(\\d+) x $name> @llvm\\.(?:fma|fmuladd|sqrt)\\.")
        return Set(parse(Int, something(m[1], m[2])) for r in regions for l in r for m in eachmatch(arith, l))
    end
    arithmetic_lanes(ir::AbstractString, T::Type) = arithmetic_lanes(vector_regions(ir), T)

    # The loop-ID nodes of an IR with its metadata whose loop metadata holds `!{!"purexc.<name>"}`
    # (`@marked`); the vectorized loop keeps the entry of the loop it vectorizes.
    function marked_loops(ir::AbstractString, name)
        m = match(Regex("^(!\\d+) = !\\{!\"purexc\\.$name\"\\}\$", "m"), ir)
        isnothing(m) && return Set{String}()
        return Set(x[1] for x in eachmatch(Regex("^(!\\d+) = distinct !\\{[^\\n]*\\Q$(m[1])\\E(?=[,}])", "m"), ir))
    end

    # The vectorized loop bodies of the loop `kernel`: every one in the IR of a `dense` or `fused`
    # loop; of the IR of `_raised_points_dense!`, the ones whose back edge carries a loop marked
    # `gathered` (`gathered`) or `chunk` (`raised`).
    function kernel_regions(ir::AbstractString, kernel)
        kernel in ("dense", "fused") && return vector_regions(ir)
        ids = marked_loops(ir, kernel == "gathered" ? "gathered" : "chunk")
        return filter(r -> any(l -> (m = match(r"!llvm\.loop (!\d+)", l); !isnothing(m) && m[1] in ids), r), vector_regions(ir))
    end

    # The IR file of the loop `kernel` of a cell: the two loops of `_raised_points_dense!` share one.
    ir_file(kernel, key) = (kernel in ("dense", "fused") ? kernel * " " : "raised ") * key

    # Whether the arithmetic of `regions` fills whole registers of `bits` bits. A loop whose memory
    # type is narrower than its arithmetic type (Float32 data evaluated in Float64) can take its
    # vector width from the memory type, filling two or more registers per operation.
    function vectorized_at(regions, T::Type, bits::Int)
        lanes = bits ÷ (8 * sizeof(T))
        return any(l -> l >= lanes && iszero(l % lanes), arithmetic_lanes(regions, T))
    end

    # Counts in one iteration of the vectorized point loop (all its vector bodies), or in the whole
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

    # The operation counts of every cell's dense point loop on this host: those of the optimized IR
    # (`operation_counts`) and of the native code (`stack_counts`). The native code must have as many
    # vector bodies as the IR, or the two would count different code; otherwise this throws.
    const BUDGETED = (OPERATIONS..., "stack_loads", "stack_stores")
    function budget_section(part = 1, parts = 1)
        s = shape(part, parts)
        section = Dict{String, Dict{String, Int}}()
        for key in (cell_key(c...) for c in cells(part, parts))
            ir, asm = s.ir["dense " * key], s.native["dense " * key]
            regions = native_vector_regions(asm)
            n = length(vector_regions(ir))
            length(regions) == n || error("codeshape: ", key, " has ", length(regions), " native vector bodies and ", n, " in the IR")
            section[key] = merge(operation_counts(ir), stack_counts(asm, regions))
        end
        return section
    end

    # Rewrites the counts of this host's section of BUDGET in place when the file already holds
    # exactly the section's cells and counts, so that the file's order is kept and the diff shows
    # only the changed counts. Returns false, leaving the file alone, when the keys differ.
    function update_in_place(section)
        isfile(BUDGET) || return false
        prefix = "[" * host_key() * ".\""
        lines = readlines(BUDGET)
        seen = Set{String}()
        cell = nothing
        for (i, line) in pairs(lines)
            if startswith(line, "[")
                cell = startswith(line, prefix) && endswith(line, "\"]") ? line[(ncodeunits(prefix) + 1):(end - 2)] : nothing
            else
                m = isnothing(cell) ? nothing : match(r"^(\w+) = \d+$", line)
                isnothing(m) && continue
                counts = get(section, cell, nothing)
                (isnothing(counts) || !haskey(counts, m[1])) && return false
                lines[i] = string(m[1], " = ", counts[m[1]])
                push!(seen, string(cell, '\0', m[1]))
            end
        end
        expected = Set(string(c, '\0', op) for (c, counts) in section for op in keys(counts))
        seen == expected || return false
        write(BUDGET, join(lines, '\n'), '\n')
        return true
    end

    # Writes this host's section of BUDGET from its current counts, keeping the other sections and
    # the file's order. A commit that changes the table states why.
    function write_budget()
        section = budget_section()
        update_in_place(section) && return BUDGET
        table = isfile(BUDGET) ? TOML.parsefile(BUDGET) : Dict{String, Any}()
        table[host_key()] = section
        header = """
        # Operation budget of the dense point loop of every speed-bench cell, per host (architecture,
        # vector register width in bits and LLVM's CPU name), checked by the item "point loop
        # operation budget" of codeshape_tests.jl. Each count is per iteration of the vectorized
        # loop: `fdiv` instructions, `llvm.sqrt` calls, calls other than LLVM intrinsics, and branches
        # in the optimized IR, and stack loads and stores (`stack_loads`, `stack_stores`: spills and
        # reloads) in the native code. A count above its entry fails. `CodeShape.write_budget()`
        # writes the host's section; a commit that changes an entry states why.
        """
        open(BUDGET, "w") do io
            print(io, header)
            TOML.print(io, table; sorted = true)
        end
        return BUDGET
    end

    # The cells of the functionals `FUNCTIONALS[part:parts:end]` (share `part` of `parts`) on their own draw of points: `@allocated` of
    # `xc_evaluate!`, measured inside a compiled function after a first call, is 0, and AllocCheck
    # proves the call for the cell's argument types. Returns the cells that allocate and the cells
    # seen. `grid_populations` reads the oracle grid from `Main`, which the caller includes (`GRID`) first,
    # so that the functions it defines are in the world of this call.
    function allocation_part(part, parts)
        function allocated(out, f, k, x)
            xc_evaluate!(out, f, k, x...)
            return @allocated xc_evaluate!(out, f, k, x...)
        end
        allocating, seen = String[], String[]
        for fi in part:parts:length(FUNCTIONALS), (si, spin) in enumerate(SPINS)
            name = FUNCTIONALS[fi]
            pops = grid_populations(PureXC, name, spin)
            for T in PRECISIONS
                x = draw(T === Float64 ? pops.f64 : pops.f32, POINTS, T, spin, cell_seed(fi, si, string(T)))
                f = getfield(PureXC, Symbol(name))(T)
                for k in ORDERS
                    out = xc_outputs(f, Val(k), x...)
                    bytes = allocated(out, f, Val(k), x)
                    bytes == 0 || push!(allocating, string(cell_key(name, spin, k, T), ": ", bytes, " bytes"))
                    # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
                    if length(x) == 1
                        @test (@test_noalloc xc_evaluate!(out, f, Val(k), x[1])) === out
                    elseif length(x) == 2
                        @test (@test_noalloc xc_evaluate!(out, f, Val(k), x[1], x[2])) === out
                    else
                        @test (@test_noalloc xc_evaluate!(out, f, Val(k), x[1], x[2], x[3])) === out
                    end
                    push!(seen, cell_key(name, spin, k, T))
                end
            end
            # Release what AllocCheck and StrictMode cached for this functional's cells, which bounds the peak memory.
            StrictMode.clear_cache!()
            GC.gc()
        end
        return allocating, seen
    end

    # The checks of the items "point loops vectorize at the host's width", "dense and checked point
    # loops agree bit for bit" and "point loop operation budget" on the cells of share `part` of
    # `parts`; the checks that cover every cell regardless of the share are in the item "code-shape
    # tables" of codeshape_tests.jl.
    function check_vectorize(part, parts)
        s = shape(part, parts)
        host = host_key()
        bits = vector_bits(isa_key())
        vetted = host in VETTED
        scalar_dense, unlisted, stale = String[], String[], String[]
        for (name, spin, k, T) in cells(part, parts)
            key = cell_key(name, spin, k, T)
            E = s.evaltype[key] == "Float64" ? Float64 : Float32
            @test s.evaltype[key] in ("Float64", "Float32")
            any(>=(2), arithmetic_lanes(s.ir["dense " * key], E)) || push!(scalar_dense, "dense " * key)
            for kernel in ("dense", "raised", "gathered", "fused")
                loop = kernel * " " * key
                file = ir_file(kernel, key)
                haskey(s.ir, file) || continue
                vectorized = vectorized_at(kernel_regions(s.ir[file], kernel), E, bits)
                listed = haskey(KNOWN_SCALAR, loop) && host in KNOWN_SCALAR[loop][2]
                !vectorized && !listed && push!(unlisted, loop)
                vectorized && listed && push!(stale, loop)
            end
        end
        # On any host: every dense loop computes in vectors; a raised-point kernel exists for the cells
        # that test a raised seed.
        @test count(startswith("dense "), keys(s.ir)) == length(cells(part, parts))
        @test isempty(scalar_dense)
        @test all(k -> haskey(s.ir, ir_file(split(k, ' '; limit = 2)...)), filter(k -> key_in_share(last(split(k, ' '; limit = 2)), part, parts), collect(keys(KNOWN_SCALAR))))
        isempty(scalar_dense) || println("dense loops with no vector arithmetic:\n  ", join(scalar_dense, "\n  "))
        if vetted
            @test isempty(unlisted)
            @test isempty(stale)
            isempty(unlisted) || println("loops that do not vectorize at ", bits, " bits and whose KNOWN_SCALAR entry does not name ", host, ":\n  ", join(unlisted, "\n  "))
            isempty(stale) || println("loops whose KNOWN_SCALAR entry names ", host, " and that vectorize there:\n  ", join(stale, "\n  "))
        else
            @warn "codeshape: the host $host (instruction set $(isa_key()), CPU $(Sys.CPU_NAME)) is not vetted; the width and KNOWN_SCALAR checks are not made"
            @test_skip host in VETTED
        end
        return nothing
    end

    function check_equal(part, parts)
        s = shape(part, parts)
        differ = String[]
        for c in cells(part, parts)
            key = cell_key(c...)
            results = s.equal[key]
            @test sort(first.(results)) == sort([POINTS, SMALL...])
            for (n, same) in results
                same || push!(differ, string(key, " at n = ", n))
            end
        end
        @test isempty(differ)
        isempty(differ) || println("dense and checked outputs differ:\n  ", join(differ, "\n  "))
        return nothing
    end

    function check_budget(part, parts)
        host = host_key()
        budget = TOML.parsefile(BUDGET)
        if !(host in VETTED)
            @warn "codeshape: no operation budget exists for the host $host (instruction set $(isa_key()), CPU $(Sys.CPU_NAME)) in $BUDGET"
            @test_skip host in VETTED
        else
            section = budget[host]
            counts = budget_section(part, parts)
            @test sort(filter(k -> key_in_share(k, part, parts), collect(keys(section)))) == sort(collect(keys(counts)))
            over, differ, equal = String[], String[], 0
            for (key, c) in counts, op in BUDGETED
                haskey(section, key) || continue
                limit = section[key][op]
                c[op] == limit ? (equal += 1) : push!(differ, string(key, ": ", op, " ", c[op], ", recorded ", limit))
                c[op] > limit && push!(over, string(key, ": ", op, " ", c[op], " > ", limit))
            end
            @test isempty(over)
            println("operation counts on ", host, ": ", equal, " equal the record, ", length(differ), " differ", isempty(differ) ? "" : ":\n  ", join(sort(differ), "\n  "))
            isempty(over) || println("counts above the budget of ", host, ":\n  ", join(over, "\n  "))
        end
        return nothing
    end
end
# The code-shape items of codeshape_part_<k>_tests.jl each cover the cells of one of two shares of
# FUNCTIONALS, so that each file stays within the time and memory budget of a test file. This item
# holds the checks that cover every cell: the tables name only bench cells, and the host-independent
# limits on them hold. 33 functionals, each with 2 spin cases, 3 orders and 2 precisions; a functional
# appended to FUNCTIONALS adds 12. The allocation checks of codeshape_alloc_<k>_tests.jl cover them in
# ten shares.
@testitem "code-shape tables" setup = [CodeShape] begin
    using .CodeShape
    using TOML
    keys_of_cells = Set(CodeShape.cell_key(c...) for c in CodeShape.cells())
    @test length(CodeShape.cells()) == 396
    @test all(k -> last(split(k, ' '; limit = 2)) in keys_of_cells, keys(CodeShape.KNOWN_SCALAR))
    @test all(e -> all(in(CodeShape.VETTED), e[2]), values(CodeShape.KNOWN_SCALAR))
    @test length(CodeShape.KNOWN_SCALAR) <= CodeShape.KNOWN_SCALAR_MAX
    budget = TOML.parsefile(CodeShape.BUDGET)
    @test sort(collect(keys(budget))) == sort(collect(CodeShape.VETTED))
    host = CodeShape.host_key()
    host in CodeShape.VETTED && @test all(in(keys_of_cells), keys(budget[host]))
end
