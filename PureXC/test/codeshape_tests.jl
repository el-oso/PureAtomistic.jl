@testmodule CodeShape begin
    using PureXC
    using TOML

    # The cells of the speed bench (`bench/libxc_speed.jl`): every functional of its FUNCTIONALS, in
    # its order, each spin case, order and precision. `shape` checks that the bench's list is this one.
    const FUNCTIONALS = (
        "lda_x", "lda_c_pw", "lda_c_pw_mod", "lda_c_vwn", "lda_c_vwn_rpa", "pbe_x", "pbe_c", "pbe",
        "b88_x", "lyp_c", "b3lyp", "b2plyp", "lda_c_pz", "p86_c", "mpw91_x", "dsd_pbep86", "mpw2plyp",
    )
    const SPINS = (:restricted, :polarized)
    const ORDERS = (0, 1, 2)
    const PRECISIONS = (Float64, Float32)
    const BENCH = joinpath(dirname(@__DIR__), "bench", "libxc_speed.jl")
    const GRID = joinpath(@__DIR__, "libxc", "grid.jl")
    const BUDGET = joinpath(@__DIR__, "codeshape_budget.toml")

    # The bench's seed and its draw of the points of a cell: POINTS points with replacement from the
    # population of the functional and spin case, seeded by SEED + 100·(functional index) +
    # 10·(spin index) + (1 for Float32). The comparison of the dense and checked loops also runs on
    # the first n points of that draw for each n in SMALL, counts that are not a multiple of the
    # vector width times the interleave count.
    const SEED = 20261121
    const POINTS = 4096
    const SMALL = (1, 7, 65)

    cell_key(name, spin, k, T) = string(name, " ", spin, " ", k, " ", T)
    cells() = [(name, spin, k, T) for name in FUNCTIONALS for spin in SPINS for k in ORDERS for T in PRECISIONS]

    # The host's instruction set as the architecture and the width in bits of its floating-point
    # vector registers: 128 for aarch64 (NEON), 512 for x86-64 with AVX-512, 256 with AVX2.
    function isa_key()
        C = Base.BinaryPlatforms.CPUID
        Sys.ARCH === :aarch64 && return "aarch64-128"
        Sys.ARCH === :x86_64 || error("codeshape: no vector width is defined for ", Sys.ARCH)
        C.test_cpu_feature(C.JL_X86_avx512f) && return "x86_64-512"
        C.test_cpu_feature(C.JL_X86_avx2) && return "x86_64-256"
        error("codeshape: an x86-64 host without AVX2 has no vector width defined here")
    end
    vector_bits(isa) = parse(Int, last(split(isa, '-')))

    # The loops that are allowed not to vectorize, as "<kernel> <cell>" => (reason, ISAs on which the
    # loop was measured scalar). The kernel is `dense` (the dense point loop of `_evaluate_points!`)
    # or `raised` (`_raised_points_dense!`, which runs only on the blocks where a point raised a
    # seed). A reason is the loop-vectorize remarks LLVM emits when it compiles the kernel
    # (`JULIA_LLVM_ARGS="-pass-remarks-missed=loop-vectorize -pass-remarks-analysis=loop-vectorize"`),
    # with the call the optimizer leaves out of line in the loop where there is one. The table may
    # only shrink: a loop that does not vectorize and is not listed fails, the table may hold no more
    # than KNOWN_SCALAR_MAX entries, and a listed loop that vectorizes on an ISA its entry names fails
    # until that ISA is removed from the entry (and the entry, when no ISA is left).
    const COST = "LLVM: the cost-model indicates that vectorization is not beneficial"
    const SELECT = "LLVM: Control flow cannot be substituted for a select; call instruction cannot be vectorized; instruction cannot be vectorized"
    const CALL_P86_RESTRICTED = "calls `_p86_scaled_restricted`, not inlined; " * SELECT
    const CALL_P86_POLARIZED = "calls `_p86_scaled_polarized`, not inlined; " * SELECT
    const CALL_LYP_SPLIT = "calls `_lyp_split_derive`, not inlined; " * SELECT
    const AARCH64 = ("aarch64-128",)
    const KNOWN_SCALAR = Dict{String, Tuple{String, Tuple{Vararg{String}}}}(
        "raised pbe_x restricted 1 Float32" => ("LLVM: Cannot vectorize early exit loop with more than one early exit; Control flow cannot be substituted for a select; could not determine number of loop iterations; the cost-model indicates that vectorization is not beneficial; value that could not be identified as reduction is used outside the loop", AARCH64),
        "raised pbe_x restricted 2 Float32" => (COST, AARCH64),
        "raised pbe_x polarized 1 Float32" => (COST, AARCH64),
        "raised pbe_x polarized 2 Float32" => ("LLVM: Control flow cannot be substituted for a select; call instruction cannot be vectorized; instruction cannot be vectorized; the cost-model indicates that vectorization is not beneficial", AARCH64),
        "raised pbe_c restricted 1 Float32" => (SELECT, AARCH64),
        "raised pbe_c polarized 1 Float32" => (SELECT, AARCH64),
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
        "raised lyp_c polarized 1 Float64" => (CALL_LYP_SPLIT, AARCH64),
        "raised lyp_c polarized 1 Float32" => (CALL_LYP_SPLIT, AARCH64),
        "raised lyp_c polarized 2 Float64" => (CALL_LYP_SPLIT, AARCH64),
        "raised lyp_c polarized 2 Float32" => (CALL_LYP_SPLIT, AARCH64),
        "raised b3lyp restricted 0 Float64" => (COST, AARCH64),
        "raised b3lyp restricted 0 Float32" => (COST, AARCH64),
        "raised b3lyp restricted 1 Float64" => (COST, AARCH64),
        "raised b3lyp restricted 1 Float32" => (COST, AARCH64),
        "raised b3lyp restricted 2 Float64" => (COST, AARCH64),
        "raised b3lyp restricted 2 Float32" => (COST, AARCH64),
        "raised b3lyp polarized 0 Float64" => (COST, AARCH64),
        "raised b3lyp polarized 0 Float32" => (COST, AARCH64),
        "raised b3lyp polarized 1 Float64" => (CALL_LYP_SPLIT, AARCH64),
        "raised b3lyp polarized 1 Float32" => (CALL_LYP_SPLIT, AARCH64),
        "raised b3lyp polarized 2 Float64" => (CALL_LYP_SPLIT, AARCH64),
        "raised b3lyp polarized 2 Float32" => (CALL_LYP_SPLIT, AARCH64),
        "raised b2plyp restricted 0 Float64" => (COST, AARCH64),
        "raised b2plyp restricted 0 Float32" => (COST, AARCH64),
        "raised b2plyp restricted 1 Float64" => (COST, AARCH64),
        "raised b2plyp restricted 1 Float32" => (COST, AARCH64),
        "raised b2plyp restricted 2 Float64" => (COST, AARCH64),
        "raised b2plyp restricted 2 Float32" => (COST, AARCH64),
        "raised b2plyp polarized 0 Float64" => (COST, AARCH64),
        "raised b2plyp polarized 0 Float32" => (COST, AARCH64),
        "raised b2plyp polarized 1 Float64" => (CALL_LYP_SPLIT, AARCH64),
        "raised b2plyp polarized 1 Float32" => (CALL_LYP_SPLIT, AARCH64),
        "raised b2plyp polarized 2 Float64" => (CALL_LYP_SPLIT, AARCH64),
        "raised b2plyp polarized 2 Float32" => (CALL_LYP_SPLIT, AARCH64),
        "raised p86_c restricted 0 Float64" => (CALL_P86_RESTRICTED, AARCH64),
        "raised p86_c restricted 0 Float32" => (CALL_P86_RESTRICTED, AARCH64),
        "raised p86_c restricted 1 Float64" => (CALL_P86_RESTRICTED, AARCH64),
        "raised p86_c restricted 1 Float32" => (CALL_P86_RESTRICTED, AARCH64),
        "raised p86_c restricted 2 Float64" => (CALL_P86_RESTRICTED, AARCH64),
        "raised p86_c restricted 2 Float32" => (CALL_P86_RESTRICTED, AARCH64),
        "raised p86_c polarized 0 Float64" => (CALL_P86_POLARIZED, AARCH64),
        "raised p86_c polarized 0 Float32" => (CALL_P86_POLARIZED, AARCH64),
        "raised p86_c polarized 1 Float64" => (CALL_P86_POLARIZED, AARCH64),
        "raised p86_c polarized 1 Float32" => (CALL_P86_POLARIZED, AARCH64),
        "raised p86_c polarized 2 Float64" => (CALL_P86_POLARIZED, AARCH64),
        "raised p86_c polarized 2 Float32" => (CALL_P86_POLARIZED, AARCH64),
        "raised mpw91_x restricted 0 Float32" => (COST, AARCH64),
        "raised mpw91_x restricted 1 Float64" => (COST, AARCH64),
        "raised mpw91_x restricted 1 Float32" => (COST, AARCH64),
        "raised mpw91_x restricted 2 Float64" => ("LLVM: Control flow cannot be substituted for a select; call instruction cannot be vectorized; cannot prove it is safe to reorder floating-point operations; instruction cannot be vectorized; the cost-model indicates that vectorization is not beneficial", AARCH64),
        "raised mpw91_x restricted 2 Float32" => (SELECT, AARCH64),
        "raised mpw91_x polarized 0 Float64" => (COST, AARCH64),
        "raised mpw91_x polarized 1 Float64" => (COST, AARCH64),
        "raised mpw91_x polarized 1 Float32" => (COST, AARCH64),
        "raised mpw91_x polarized 2 Float64" => (SELECT, AARCH64),
        "raised mpw91_x polarized 2 Float32" => (SELECT, AARCH64),
        "raised dsd_pbep86 restricted 0 Float64" => (CALL_P86_RESTRICTED, AARCH64),
        "raised dsd_pbep86 restricted 0 Float32" => (CALL_P86_RESTRICTED, AARCH64),
        "raised dsd_pbep86 restricted 1 Float64" => (CALL_P86_RESTRICTED, AARCH64),
        "raised dsd_pbep86 restricted 1 Float32" => (CALL_P86_RESTRICTED, AARCH64),
        "raised dsd_pbep86 restricted 2 Float64" => (CALL_P86_RESTRICTED, AARCH64),
        "raised dsd_pbep86 restricted 2 Float32" => (CALL_P86_RESTRICTED, AARCH64),
        "raised dsd_pbep86 polarized 0 Float64" => (CALL_P86_POLARIZED, AARCH64),
        "raised dsd_pbep86 polarized 0 Float32" => (CALL_P86_POLARIZED, AARCH64),
        "raised dsd_pbep86 polarized 1 Float64" => (CALL_P86_POLARIZED, AARCH64),
        "raised dsd_pbep86 polarized 1 Float32" => (CALL_P86_POLARIZED, AARCH64),
        "raised dsd_pbep86 polarized 2 Float64" => (CALL_P86_POLARIZED, AARCH64),
        "raised dsd_pbep86 polarized 2 Float32" => (CALL_P86_POLARIZED, AARCH64),
        "raised mpw2plyp restricted 0 Float64" => (COST, AARCH64),
        "raised mpw2plyp restricted 1 Float64" => (COST, AARCH64),
        "raised mpw2plyp restricted 1 Float32" => (COST, AARCH64),
        "raised mpw2plyp restricted 2 Float64" => (SELECT, AARCH64),
        "raised mpw2plyp restricted 2 Float32" => (SELECT, AARCH64),
        "raised mpw2plyp polarized 0 Float64" => (COST, AARCH64),
        "raised mpw2plyp polarized 1 Float64" => (CALL_LYP_SPLIT, AARCH64),
        "raised mpw2plyp polarized 1 Float32" => (CALL_LYP_SPLIT, AARCH64),
        "raised mpw2plyp polarized 2 Float64" => (CALL_LYP_SPLIT, AARCH64),
        "raised mpw2plyp polarized 2 Float32" => (CALL_LYP_SPLIT, AARCH64),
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
        using PureXC, InteractiveUtils, Random
        iszero(Base.JLOptions().check_bounds) || error("the child process does not run with --check-bounds=auto")
        iszero(Base.JLOptions().code_coverage) || error("the child process runs with code coverage")
        include($(repr(GRID)))
        function populations(name, spin)
            f64, f32 = getfield(PureXC, Symbol(name))(Float64), getfield(PureXC, Symbol(name))(Float32)
            pts = grid_points(PureXC.family(f64), spin)
            above = filter(p -> is_above(p, thresholds_of(f64)), pts)
            to32(p) = map(x -> x isa Tuple ? Float32.(x) : Float32(x), p)
            function ok32(p)
                q = to32(p)
                is_above(q, thresholds_of(f32)) || return false
                try
                    xc_derivatives(f32, Val(2), q...)
                catch err
                    err isa ArgumentError || rethrow()
                    return false
                end
                return true
            end
            return (; f64 = above, f32 = filter(ok32, above))
        end
        function arrays(pop, idx, ::Type{T}, spin) where {T}
            gga = length(first(pop)) == 2
            if spin === :restricted
                ρ = T[pop[i][1] for i in idx]
                return gga ? (ρ, T[pop[i][2] for i in idx]) : (ρ,)
            end
            ρ = Matrix{T}(undef, 2, length(idx))
            σ = Matrix{T}(undef, 3, length(idx))
            for (j, i) in pairs(idx)
                ρ[:, j] .= pop[i][1]
                gga && (σ[:, j] .= pop[i][2])
            end
            return gga ? (ρ, σ) : (ρ,)
        end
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
            pops = populations(name, spin)
            for T in $(PRECISIONS)
                pop = T === Float64 ? pops.f64 : pops.f32
                x = arrays(pop, rand(Xoshiro($SEED + 100 * fi + 10 * si + (T === Float32)), eachindex(pop), $POINTS), T, spin)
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

    # The bench's FUNCTIONALS, read from its source.
    function bench_functionals()
        for ex in Meta.parseall(read(BENCH, String)).args
            Meta.isexpr(ex, :const) && Meta.isexpr(ex.args[1], :(=)) && ex.args[1].args[1] === :FUNCTIONALS &&
                return Tuple(ex.args[1].args[2].args)
        end
        error("codeshape: ", BENCH, " defines no FUNCTIONALS")
    end

    # (; equal = key => [(n, isequal)], evaltype = key => type, ir = "<kernel> <key>" => optimized IR).
    function shape()
        isnothing(SHAPE[]) || return SHAPE[]
        bench_functionals() == FUNCTIONALS || error("codeshape: the bench's FUNCTIONALS differ from CodeShape.FUNCTIONALS")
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

    # Whether a vectorized loop body of `ir` holds floating-point arithmetic (an IEEE operation, or
    # an fma, fmuladd or sqrt intrinsic) on vectors of the type `T` filling a register of `bits` bits.
    function vectorized_at(ir::AbstractString, T::Type, bits::Int)
        name = T === Float64 ? "double" : T === Float32 ? "float" : error("codeshape: no IR name for ", T)
        lanes = bits ÷ (8 * sizeof(T))
        arith = Regex("= (?:fadd|fsub|fmul|fdiv|fneg)(?: [a-z]+)* <$lanes x $name>|= (?:tail )?call(?: [a-z]+)* <$lanes x $name> @llvm\\.(?:fma|fmuladd|sqrt)\\.")
        return any(r -> any(l -> occursin(arith, l), r), vector_regions(ir))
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

    # The operation counts of every cell's dense point loop on this host.
    budget_section() = Dict(key => operation_counts(shape().ir["dense " * key]) for key in (cell_key(c...) for c in cells()))

    # Writes this host's section of BUDGET from its current counts, keeping the other sections. A
    # commit that changes the table states why.
    function write_budget()
        table = isfile(BUDGET) ? TOML.parsefile(BUDGET) : Dict{String, Any}()
        table[isa_key()] = budget_section()
        header = """
        # Operation budget of the dense point loop of every speed-bench cell, per instruction set
        # (architecture and vector register width in bits), checked by the item "point loop operation
        # budget" of codeshape_tests.jl. Each count is per iteration of the vectorized loop: `fdiv`
        # instructions, `llvm.sqrt` calls, calls other than LLVM intrinsics, and branches. A count
        # above its entry fails. `CodeShape.write_budget()` writes the host's section; a commit that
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
    isa = CodeShape.isa_key()
    bits = CodeShape.vector_bits(isa)
    unlisted, stale = String[], String[]
    for (name, spin, k, T) in CodeShape.cells()
        key = CodeShape.cell_key(name, spin, k, T)
        E = s.evaltype[key] == "Float64" ? Float64 : Float32
        @test s.evaltype[key] in ("Float64", "Float32")
        for kernel in ("dense", "raised")
            loop = kernel * " " * key
            haskey(s.ir, loop) || continue
            vectorized = CodeShape.vectorized_at(s.ir[loop], E, bits)
            listed = haskey(CodeShape.KNOWN_SCALAR, loop)
            !vectorized && !listed && push!(unlisted, loop)
            vectorized && listed && isa in CodeShape.KNOWN_SCALAR[loop][2] && push!(stale, loop)
        end
    end
    # Every dense loop is checked; a raised-point kernel exists for the cells that test a raised seed.
    @test count(startswith("dense "), keys(s.ir)) == length(CodeShape.cells())
    @test isempty(unlisted)
    @test isempty(stale)
    @test all(k -> haskey(s.ir, k), keys(CodeShape.KNOWN_SCALAR))
    @test length(CodeShape.KNOWN_SCALAR) <= CodeShape.KNOWN_SCALAR_MAX
    isempty(unlisted) || println("loops that do not vectorize at ", bits, " bits and are not in KNOWN_SCALAR:\n  ", join(unlisted, "\n  "))
    isempty(stale) || println("loops in KNOWN_SCALAR that vectorize on ", isa, ":\n  ", join(stale, "\n  "))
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
    isa = CodeShape.isa_key()
    budget = TOML.parsefile(CodeShape.BUDGET)
    if !haskey(budget, isa)
        @warn "codeshape: no operation budget exists for the instruction set $isa in $(CodeShape.BUDGET)"
        @test_skip haskey(budget, isa)
    else
        section = budget[isa]
        counts = CodeShape.budget_section()
        @test sort(collect(keys(section))) == sort(collect(keys(counts)))
        over = String[]
        for (key, c) in counts, op in CodeShape.OPERATIONS
            haskey(section, key) || continue
            limit = section[key][op]
            c[op] > limit && push!(over, string(key, ": ", op, " ", c[op], " > ", limit))
        end
        @test isempty(over)
        isempty(over) || println("counts above the budget of ", isa, ":\n  ", join(over, "\n  "))
    end
end
