@testmodule CodeShape begin
    using PureXC
    using TOML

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
    cells() = [(name, spin, k, T) for name in FUNCTIONALS for spin in SPINS for k in ORDERS for T in PRECISIONS]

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
    # `_evaluate_points!`) or `raised` (`_raised_points_dense!`, which runs only on the blocks where a
    # point raised a seed). A reason is the loop-vectorize remarks LLVM emits when it compiles the
    # kernel (`JULIA_LLVM_ARGS="-pass-remarks-missed=loop-vectorize -pass-remarks-analysis=loop-vectorize"`),
    # with the call the optimizer leaves out of line in the loop where there is one, as measured on
    # M1. The table may only shrink: on a vetted host, a loop that does not vectorize and whose entry
    # does not name the host fails, and a loop that vectorizes and whose entry names the host fails
    # until the host is removed from the entry (and the entry, when no host is left); the table may
    # hold no more than KNOWN_SCALAR_MAX entries.
    const COST = "LLVM: the cost-model indicates that vectorization is not beneficial"
    const SELECT = "LLVM: Control flow cannot be substituted for a select; call instruction cannot be vectorized; instruction cannot be vectorized"
    const CALL_P86_RESTRICTED = "calls `_p86_scaled_restricted`, not inlined; " * SELECT
    const CALL_P86_POLARIZED = "calls `_p86_scaled_polarized`, not inlined; " * SELECT
    const CALL_LYP_SPLIT = "calls `_lyp_split_derive`, not inlined; " * SELECT
    const AARCH64 = (M1,)
    const BOTH = (M1, ZNVER5)
    const KNOWN_SCALAR = Dict{String, Tuple{String, Tuple{Vararg{String}}}}(
        "raised pbe_x restricted 1 Float32" => ("LLVM: Cannot vectorize early exit loop with more than one early exit; Control flow cannot be substituted for a select; could not determine number of loop iterations; the cost-model indicates that vectorization is not beneficial; value that could not be identified as reduction is used outside the loop", AARCH64),
        "raised pbe_x restricted 2 Float32" => (COST, AARCH64),
        "raised pbe_x polarized 1 Float32" => (COST, AARCH64),
        "raised pbe_x polarized 2 Float32" => ("LLVM: Control flow cannot be substituted for a select; call instruction cannot be vectorized; instruction cannot be vectorized; the cost-model indicates that vectorization is not beneficial", AARCH64),
        "raised pbe_c restricted 1 Float32" => (SELECT, BOTH),
        "raised pbe_c polarized 1 Float32" => (SELECT, BOTH),
        "raised b88_x restricted 1 Float64" => (COST, AARCH64),
        "raised b88_x polarized 1 Float64" => (COST, AARCH64),
        "raised lyp_c restricted 0 Float64" => (COST, AARCH64),
        "raised lyp_c restricted 0 Float32" => (COST, AARCH64),
        "raised lyp_c restricted 1 Float64" => (COST, AARCH64),
        "raised lyp_c restricted 1 Float32" => (COST, AARCH64),
        "raised lyp_c restricted 2 Float64" => (COST, AARCH64),
        "raised lyp_c restricted 2 Float32" => (COST, AARCH64),
        "raised lyp_c polarized 0 Float64" => (COST, AARCH64),
        "raised lyp_c polarized 0 Float32" => (COST, AARCH64),
        "raised lyp_c polarized 1 Float64" => (CALL_LYP_SPLIT, BOTH),
        "raised lyp_c polarized 1 Float32" => (CALL_LYP_SPLIT, BOTH),
        "raised lyp_c polarized 2 Float64" => (CALL_LYP_SPLIT, BOTH),
        "raised lyp_c polarized 2 Float32" => (CALL_LYP_SPLIT, BOTH),
        "raised b3lyp restricted 0 Float64" => (COST, AARCH64),
        "raised b3lyp restricted 0 Float32" => (COST, AARCH64),
        "raised b3lyp restricted 1 Float64" => (COST, AARCH64),
        "raised b3lyp restricted 1 Float32" => (COST, AARCH64),
        "raised b3lyp restricted 2 Float64" => (COST, AARCH64),
        "raised b3lyp restricted 2 Float32" => (COST, AARCH64),
        "raised b3lyp polarized 0 Float64" => (COST, AARCH64),
        "raised b3lyp polarized 0 Float32" => (COST, AARCH64),
        "raised b3lyp polarized 1 Float64" => (CALL_LYP_SPLIT, BOTH),
        "raised b3lyp polarized 1 Float32" => (CALL_LYP_SPLIT, BOTH),
        "raised b3lyp polarized 2 Float64" => (CALL_LYP_SPLIT, BOTH),
        "raised b3lyp polarized 2 Float32" => (CALL_LYP_SPLIT, BOTH),
        "raised b2plyp restricted 0 Float64" => (COST, AARCH64),
        "raised b2plyp restricted 0 Float32" => (COST, AARCH64),
        "raised b2plyp restricted 1 Float64" => (COST, AARCH64),
        "raised b2plyp restricted 1 Float32" => (COST, AARCH64),
        "raised b2plyp restricted 2 Float64" => (COST, AARCH64),
        "raised b2plyp restricted 2 Float32" => (COST, AARCH64),
        "raised b2plyp polarized 0 Float64" => (COST, AARCH64),
        "raised b2plyp polarized 0 Float32" => (COST, AARCH64),
        "raised b2plyp polarized 1 Float64" => (CALL_LYP_SPLIT, BOTH),
        "raised b2plyp polarized 1 Float32" => (CALL_LYP_SPLIT, BOTH),
        "raised b2plyp polarized 2 Float64" => (CALL_LYP_SPLIT, BOTH),
        "raised b2plyp polarized 2 Float32" => (CALL_LYP_SPLIT, BOTH),
        "raised p86_c restricted 0 Float64" => (CALL_P86_RESTRICTED, BOTH),
        "raised p86_c restricted 0 Float32" => (CALL_P86_RESTRICTED, BOTH),
        "raised p86_c restricted 1 Float64" => (CALL_P86_RESTRICTED, BOTH),
        "raised p86_c restricted 1 Float32" => (CALL_P86_RESTRICTED, BOTH),
        "raised p86_c restricted 2 Float64" => (CALL_P86_RESTRICTED, BOTH),
        "raised p86_c restricted 2 Float32" => (CALL_P86_RESTRICTED, BOTH),
        "raised p86_c polarized 0 Float64" => (CALL_P86_POLARIZED, BOTH),
        "raised p86_c polarized 0 Float32" => (CALL_P86_POLARIZED, BOTH),
        "raised p86_c polarized 1 Float64" => (CALL_P86_POLARIZED, BOTH),
        "raised p86_c polarized 1 Float32" => (CALL_P86_POLARIZED, BOTH),
        "raised p86_c polarized 2 Float64" => (CALL_P86_POLARIZED, BOTH),
        "raised p86_c polarized 2 Float32" => (CALL_P86_POLARIZED, BOTH),
        "raised mpw91_x restricted 0 Float32" => (COST, BOTH),
        "raised mpw91_x restricted 1 Float64" => (COST, AARCH64),
        "raised mpw91_x restricted 1 Float32" => (COST, AARCH64),
        "raised mpw91_x restricted 2 Float64" => ("LLVM: Control flow cannot be substituted for a select; call instruction cannot be vectorized; cannot prove it is safe to reorder floating-point operations; instruction cannot be vectorized; the cost-model indicates that vectorization is not beneficial", BOTH),
        "raised mpw91_x restricted 2 Float32" => (SELECT, BOTH),
        "raised mpw91_x polarized 0 Float64" => (COST, AARCH64),
        "raised mpw91_x polarized 1 Float64" => (COST, AARCH64),
        "raised mpw91_x polarized 1 Float32" => (COST, AARCH64),
        "raised mpw91_x polarized 2 Float64" => (SELECT, BOTH),
        "raised mpw91_x polarized 2 Float32" => (SELECT, BOTH),
        "raised dsd_pbep86 restricted 0 Float64" => (CALL_P86_RESTRICTED, BOTH),
        "raised dsd_pbep86 restricted 0 Float32" => (CALL_P86_RESTRICTED, BOTH),
        "raised dsd_pbep86 restricted 1 Float64" => (CALL_P86_RESTRICTED, BOTH),
        "raised dsd_pbep86 restricted 1 Float32" => (CALL_P86_RESTRICTED, BOTH),
        "raised dsd_pbep86 restricted 2 Float64" => (CALL_P86_RESTRICTED, BOTH),
        "raised dsd_pbep86 restricted 2 Float32" => (CALL_P86_RESTRICTED, BOTH),
        "raised dsd_pbep86 polarized 0 Float64" => (CALL_P86_POLARIZED, BOTH),
        "raised dsd_pbep86 polarized 0 Float32" => (CALL_P86_POLARIZED, BOTH),
        "raised dsd_pbep86 polarized 1 Float64" => (CALL_P86_POLARIZED, BOTH),
        "raised dsd_pbep86 polarized 1 Float32" => (CALL_P86_POLARIZED, BOTH),
        "raised dsd_pbep86 polarized 2 Float64" => (CALL_P86_POLARIZED, BOTH),
        "raised dsd_pbep86 polarized 2 Float32" => (CALL_P86_POLARIZED, BOTH),
        "raised mpw2plyp restricted 0 Float64" => (COST, AARCH64),
        "raised mpw2plyp restricted 1 Float64" => (COST, AARCH64),
        "raised mpw2plyp restricted 1 Float32" => (COST, AARCH64),
        "raised mpw2plyp restricted 2 Float64" => (SELECT, BOTH),
        "raised mpw2plyp restricted 2 Float32" => (SELECT, BOTH),
        "raised mpw2plyp polarized 0 Float64" => (COST, AARCH64),
        "raised mpw2plyp polarized 1 Float64" => (CALL_LYP_SPLIT, BOTH),
        "raised mpw2plyp polarized 1 Float32" => (CALL_LYP_SPLIT, BOTH),
        "raised mpw2plyp polarized 2 Float64" => (CALL_LYP_SPLIT, BOTH),
        "raised mpw2plyp polarized 2 Float32" => (CALL_LYP_SPLIT, BOTH),
    )
    const KNOWN_SCALAR_MAX = 88

    # The output of the child process, run once per process (`shape`).
    const SHAPE = Ref{Any}(nothing)

    # In a child process started with `--check-bounds=auto` and `--code-coverage=none`, the settings
    # of a normal session (the suite's `--check-bounds=yes` keeps bounds checks that stop
    # vectorization, and coverage adds a counter update to every loop body), for every cell on the
    # bench's points: whether the outputs of `xc_evaluate!` with `Array` inputs (the dense loop)
    # and with views of them (the checked loop) are `isequal`, at POINTS and at each n of SMALL; the
    # evaluation type of the cell; and the optimized LLVM IR of `_evaluate_points!` and, where the
    # cell tests functionals for a raised seed, of `_raised_points_dense!`, written to `dir`.
    function child_script(dir)
        return """
        using PureXC, InteractiveUtils
        iszero(Base.JLOptions().check_bounds) || error("the child process does not run with --check-bounds=auto")
        iszero(Base.JLOptions().code_coverage) || error("the child process runs with code coverage")
        include($(repr(GRID)))
        include($(repr(POINTS_FILE)))
        first_points(a::AbstractVector, n) = a[1:n]
        first_points(a::AbstractMatrix, n) = a[:, 1:n]
        function evaluated(f, k, x)
            out = xc_outputs(f, k, x...)
            xc_evaluate!(out, f, k, x...)
            return out
        end
        function ir(g, types)
            io = IOBuffer()
            code_llvm(io, g, types; optimize = true, debuginfo = :none)
            return String(take!(io))
        end
        for (fi, name) in enumerate($(FUNCTIONALS)), (si, spin) in enumerate($(SPINS))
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
                    fs isa Tuple{} || write(joinpath($(repr(dir)), "raised " * key * ".ll"), ir(PureXC._raised_points_dense!, Base.typesof(out, R, fe, Val(k), fs, UInt64(0), x...)))
                end
            end
        end
        """
    end

    # (; equal = key => [(n, isequal)], evaltype = key => type, ir = "<kernel> <key>" => optimized IR).
    function shape()
        isnothing(SHAPE[]) || return SHAPE[]
        dir = mktempdir()
        cmd = `$(Base.julia_cmd()) --color=no --check-bounds=auto --code-coverage=none --project=$(Base.active_project()) -e $(child_script(dir))`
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
        ir = Dict(chopsuffix(file, ".ll") => read(joinpath(dir, file), String) for file in readdir(dir))
        rm(dir; recursive = true)
        return SHAPE[] = (; equal, evaltype, ir)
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
    # sqrt intrinsic) on vectors of the type `T` in the vectorized loop bodies of `ir`.
    function arithmetic_lanes(ir::AbstractString, T::Type)
        name = T === Float64 ? "double" : T === Float32 ? "float" : error("codeshape: no IR name for ", T)
        arith = Regex("= (?:fadd|fsub|fmul|fdiv|fneg)(?: [a-z]+)* <(\\d+) x $name>|= (?:tail )?call(?: [a-z]+)* <(\\d+) x $name> @llvm\\.(?:fma|fmuladd|sqrt)\\.")
        return Set(parse(Int, something(m[1], m[2])) for r in vector_regions(ir) for l in r for m in eachmatch(arith, l))
    end
    # Whether that arithmetic fills a register of `bits` bits.
    vectorized_at(ir::AbstractString, T::Type, bits::Int) = bits ÷ (8 * sizeof(T)) in arithmetic_lanes(ir, T)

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

    # The operation counts of every cell's dense point loop on this host.
    budget_section() = Dict(key => operation_counts(shape().ir["dense " * key]) for key in (cell_key(c...) for c in cells()))

    # Writes this host's section of BUDGET from its current counts, keeping the other sections. A
    # commit that changes the table states why.
    function write_budget()
        table = isfile(BUDGET) ? TOML.parsefile(BUDGET) : Dict{String, Any}()
        table[host_key()] = budget_section()
        header = """
        # Operation budget of the dense point loop of every speed-bench cell, per host (architecture,
        # vector register width in bits and LLVM's CPU name), checked by the item "point loop
        # operation budget" of codeshape_tests.jl. Each count is per iteration of the vectorized
        # loop: `fdiv` instructions, `llvm.sqrt` calls, calls other than LLVM intrinsics, and branches.
        # A count above its entry fails. `CodeShape.write_budget()` writes the host's section; a commit that
        # changes an entry states why.
        """
        open(BUDGET, "w") do io
            print(io, header)
            TOML.print(io, table; sorted = true)
        end
        return BUDGET
    end
end

@testitem "point loops vectorize at the host's width" setup = [CodeShape] begin
    using .CodeShape
    s = CodeShape.shape()
    host = CodeShape.host_key()
    bits = CodeShape.vector_bits(CodeShape.isa_key())
    vetted = host in CodeShape.VETTED
    scalar_dense, unlisted, stale = String[], String[], String[]
    for (name, spin, k, T) in CodeShape.cells()
        key = CodeShape.cell_key(name, spin, k, T)
        E = s.evaltype[key] == "Float64" ? Float64 : Float32
        @test s.evaltype[key] in ("Float64", "Float32")
        any(>=(2), CodeShape.arithmetic_lanes(s.ir["dense " * key], E)) || push!(scalar_dense, "dense " * key)
        for kernel in ("dense", "raised")
            loop = kernel * " " * key
            haskey(s.ir, loop) || continue
            vectorized = CodeShape.vectorized_at(s.ir[loop], E, bits)
            listed = haskey(CodeShape.KNOWN_SCALAR, loop) && host in CodeShape.KNOWN_SCALAR[loop][2]
            !vectorized && !listed && push!(unlisted, loop)
            vectorized && listed && push!(stale, loop)
        end
    end
    # On any host: every dense loop computes in vectors; a raised-point kernel exists for the cells
    # that test a raised seed.
    @test count(startswith("dense "), keys(s.ir)) == length(CodeShape.cells())
    @test isempty(scalar_dense)
    @test all(k -> haskey(s.ir, k), keys(CodeShape.KNOWN_SCALAR))
    @test all(e -> all(in(CodeShape.VETTED), e[2]), values(CodeShape.KNOWN_SCALAR))
    @test length(CodeShape.KNOWN_SCALAR) <= CodeShape.KNOWN_SCALAR_MAX
    isempty(scalar_dense) || println("dense loops with no vector arithmetic:\n  ", join(scalar_dense, "\n  "))
    if vetted
        @test isempty(unlisted)
        @test isempty(stale)
        isempty(unlisted) || println("loops that do not vectorize at ", bits, " bits and whose KNOWN_SCALAR entry does not name ", host, ":\n  ", join(unlisted, "\n  "))
        isempty(stale) || println("loops whose KNOWN_SCALAR entry names ", host, " and that vectorize there:\n  ", join(stale, "\n  "))
    else
        @warn "codeshape: the host $host (instruction set $(CodeShape.isa_key()), CPU $(Sys.CPU_NAME)) is not vetted; the width and KNOWN_SCALAR checks are not made"
        @test_skip host in CodeShape.VETTED
    end
end

@testitem "dense and checked point loops agree bit for bit" setup = [CodeShape] begin
    using .CodeShape
    s = CodeShape.shape()
    differ = String[]
    for c in CodeShape.cells()
        key = CodeShape.cell_key(c...)
        results = s.equal[key]
        @test sort(first.(results)) == sort([CodeShape.POINTS, CodeShape.SMALL...])
        for (n, same) in results
            same || push!(differ, string(key, " at n = ", n))
        end
    end
    @test isempty(differ)
    isempty(differ) || println("dense and checked outputs differ:\n  ", join(differ, "\n  "))
end

@testitem "point loop operation budget" setup = [CodeShape] begin
    using .CodeShape
    using TOML
    host = CodeShape.host_key()
    budget = TOML.parsefile(CodeShape.BUDGET)
    @test sort(collect(keys(budget))) == sort(collect(CodeShape.VETTED))
    if !(host in CodeShape.VETTED)
        @warn "codeshape: no operation budget exists for the host $host (instruction set $(CodeShape.isa_key()), CPU $(Sys.CPU_NAME)) in $(CodeShape.BUDGET)"
        @test_skip host in CodeShape.VETTED
    else
        section = budget[host]
        counts = CodeShape.budget_section()
        @test sort(collect(keys(section))) == sort(collect(keys(counts)))
        over = String[]
        for (key, c) in counts, op in CodeShape.OPERATIONS
            haskey(section, key) || continue
            limit = section[key][op]
            c[op] > limit && push!(over, string(key, ": ", op, " ", c[op], " > ", limit))
        end
        @test isempty(over)
        isempty(over) || println("counts above the budget of ", host, ":\n  ", join(over, "\n  "))
    end
end
