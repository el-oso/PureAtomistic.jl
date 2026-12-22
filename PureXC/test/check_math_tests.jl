# The checker of the math files, `gen/check_math.jl`. The two example files of `math/FORMAT.md`
# (`math/lda/slater_x.toml`, `math/gga/pbe_x.toml`) are its fixtures.

@testmodule CheckMathSupport begin
    include(joinpath(@__DIR__, "..", "gen", "check_math.jl"))
    using .CheckMath

    const MATH = joinpath(@__DIR__, "..", "math")
    const SLATER = read(joinpath(MATH, "lda", "slater_x.toml"), String)
    const PBE = read(joinpath(MATH, "gga", "pbe_x.toml"), String)

    # The problems of `text` written as the file `<name>.toml`.
    function problems(text::String, name::String = "slater_x")
        mktempdir() do dir
            path = joinpath(dir, name * ".toml")
            write(path, text)
            return check_math(path)
        end
    end

    # The problems of `SLATER` with `from` replaced by `to`.
    edited(from, to) = problems(replace(SLATER, from => to; count = 1))
    has(errs, part) = any(e -> occursin(part, e), errs)
end

@testitem "check_math accepts the two example files" setup = [CheckMathSupport] begin
    using .CheckMathSupport: CheckMath, MATH
    @test isempty(CheckMath.check_math(joinpath(MATH, "lda", "slater_x.toml")))
    @test isempty(CheckMath.check_math(joinpath(MATH, "gga", "pbe_x.toml")))
end

@testitem "check_math rejects comments" setup = [CheckMathSupport] begin
    using .CheckMathSupport: edited, has
    @test has(edited("[define]", "# why\n[define]"), "no comments")
    @test has(edited("\"eps\"", "\"eps # x\""), "no comments")
end

@testitem "check_math rejects unknown keys, frames and result keys" setup = [CheckMathSupport] begin
    using .CheckMathSupport: edited, has, problems, SLATER
    @test has(edited("format = 1", "format = 1\nauthor = \"x\""), "unknown key `author`")
    @test has(edited("[define]", "[code]\nz = \"1\"\n[define]"), "unknown table `code`")
    @test has(edited("[define]", "[define.inner]\nz = \"1\"\n[define]"), "unknown table `define.inner`")
    @test has(edited("id = 1", "id = \"1\""), "id must be an integer")
    @test has(edited("[define]", "[define]\nz = [\"a\", 1]"), "not a string, an integer or an array of strings")
    @test has(edited("[define]", "[define]\nz = 1"), "[define].z: must be a string")
    @test has(edited("id = 1", "id = 1\nuse = \"slater_x\""), "use must be an array of strings")
    @test has(edited("id = 1", "id = 1\nuse = [\"a\\n\"]"), "not a string, an integer or an array of strings")
    @test has(problems("[define\nx = 1"), "unsupported table header")
    @test has(edited("[result]", "[define]\n[result]"), "is given twice")
    @test has(edited("id = 1", "id = 1\nid = 1"), "is given twice")
    @test has(edited("doi = []", "doi = [\"10.1/a\" \"10.1/b\"]"), "is not a string, an integer or an array")
    @test has(edited("frame = \"lda_x\"", "frame = \"nope\""), "frame must be one of")
    @test has(edited("energy_per_particle = \"eps\"", "enhancement = \"eps\""), "unknown key `enhancement`")
    @test has(edited("energy_per_particle = \"eps\"", ""), "missing key `energy_per_particle`")
    @test has(edited("format = 1\n", ""), "missing key `format`")
    @test has(edited("name = \"slater_x\"", "name = \"other\""), "is not the file name")
    @test has(edited("[define]", "[variant.v]\nlibxc = \"a\"\nid = 2\nbogus = \"1\"\n[define]"), "neither libxc, id nor a parameter")
    @test has(problems(replace(SLATER, "[result]" => "[thresholds]\nn_min = \"1e-10\"\nbad = \"x\"\n[result]")), "[thresholds].bad")
end

@testitem "check_math rejects non-whitelisted nodes" setup = [CheckMathSupport] begin
    using .CheckMathSupport: edited, has
    @test has(edited("\"ax * cbrt(n)\"", "\"ax * sec(n)\""), "call `sec` is not allowed")
    @test has(edited("\"ax * cbrt(n)\"", "\"ax * n[1]\""), "does not parse")
    @test has(edited("\"ax * cbrt(n)\"", "\"ax * 0.5\""), "literal is not allowed")
    @test has(edited("\"ax * cbrt(n)\"", "\"n > 1\""), "comparison is allowed only")
    @test has(edited("\"ax * cbrt(n)\"", "\"ifelse(n > 1, ax, 2.0)\""), "literal is not allowed")
    @test has(edited("\"ax * cbrt(n)\"", "\"x = 1\""), "does not parse")
    @test has(edited("\"ax * cbrt(n)\"", "\"n < 1 ? 2 : 3\""), "does not parse")
    @test has(edited("\"ax * cbrt(n)\"", "\"\\\"s\\\"\""), "does not parse")
    @test has(edited("\"ax * cbrt(n)\"", "\"(1 +\""), "does not parse")
    @test has(edited("\"ax * cbrt(n)\"", "\"sqrt(n, n)\""), "`sqrt` takes one argument")
    @test has(edited("\"ax * cbrt(n)\"", "\"1.5//2\""), "integer literals")
    @test has(edited("\"ax * cbrt(n)\"", "\"1.5\""), "decimal literal is not allowed")
    @test isempty(edited("\"ax * cbrt(n)\"", "\"ifelse(n < 1, ax, poly(n, 1, 2, 3)) + min(n, 2) + erf(atan(exp(log(sqrt(n)))))\""))
end

@testitem "check_math rejects undefined and cyclic names" setup = [CheckMathSupport] begin
    using .CheckMathSupport: edited, has
    @test has(edited("\"ax * cbrt(n)\"", "\"ax * cbrt(m)\""), "undefined name `m`")
    @test has(edited("energy_per_particle = \"eps\"", "energy_per_particle = \"epsilon\""), "undefined name `epsilon`")
    @test has(edited("[define]", "[define]\na = \"b\"\nb = \"a\""), "depends on itself")
    @test has(edited("[define]", "[define]\nn = \"1\""), "defined twice or is an input")
    @test has(edited("[define]", "[define]\nsqrt = \"1\""), "reserved name")
    @test has(edited("ax = \"-(3//4) * cbrt(3 / pi)\"", "ax = \"cbrt(n)\""), "undefined name `n`")
    @test isempty(edited("[define]", "[define]\nb = \"a + 1\"\na = \"n\""))
end

@testitem "check_math accepts the examples of FORMAT.md" setup = [CheckMathSupport] begin
    using .CheckMathSupport: MATH, problems
    text = read(joinpath(MATH, "FORMAT.md"), String)
    blocks = [String(m[1]) for m in eachmatch(r"```toml\n(format = 1\n.*?)```"s, text)]
    @test length(blocks) == 4
    for b in blocks
        @test isempty(problems(b, String(match(r"name = \"([a-z0-9_]*)\"", b)[1])))
    end
end

@testitem "check_math checks arrays, components, channels and sources" setup = [CheckMathSupport] begin
    using .CheckMathSupport: MATH, has, problems
    text = read(joinpath(MATH, "FORMAT.md"), String)
    block(name) = String(match(Regex("```toml\\n(format = 1\\nname = \"$name\".*?)```", "s"), text)[1])
    series, screened = block("series_xc"), block("screened_xc")
    general(from, to) = problems(replace(series, from => to; count = 1), "series_xc")
    mix(from, to) = problems(replace(screened, from => to; count = 1), "screened_xc")
    @test isempty(general("[\"0.8\", \"0.5\"]", "[\n  \"0.8\",\n  \"0.5\",\n]"))
    @test isempty(general("\"n * lda", "\"0 * root(v, 0, inf, v * exp(v) - x_a) + 0 * sum(cx * s^css, cx, css) + n * lda"))
    @test has(general("[\"0.8\", \"0.5\"]", "[[\"0.8\", \"0.5\"]]"), "a one-dimensional array")
    @test has(general("\"n * lda", "\"cx + n * lda"), "only as an argument of an array function")
    @test has(general("\"n * lda", "\"root(x, 0, 1, x) + n * lda"), "is already a name")
    @test has(general("\"n * lda", "\"integral(v, 0, 1, n) + n * lda"), "does not contain `v`")
    @test has(general("\"n * lda", "\"x_s + n * lda"), "undefined name `x_s`")
    @test has(general("Fx_s = \"", "Fx_s = \"n * "), "undefined name `n`")
    @test has(general("Fx_s = ", "Fx = "), "does not end in _s")
    @test has(general("frame = \"general\"", "frame = \"general\"\ndimension = 2\nexternal = [\"nope\"]"), "`nope` is not in [params]")
    @test has(general("spin_enhancement_x = ", "spin_potential = "), "stands alone")
    @test isempty(general("[result]\nspin_enhancement_x = \"Fx_s\"\nenergy_per_volume = \"ess_a + ess_b + eos * poly(gos * xav2 / (1 + gos * xav2), cop)\"", "[result]\npotential = \"n * eos\""))
    @test has(general("[result]", "[result]\npotential = \"n\""), "stands alone")
    @test has(general("[define]", "[variant.v]\nlibxc = \"v\"\nid = 2\ncx = [\"1\"]\n[define]"), "the shape differs")
    @test has(general("checked = \"libxc\"", "checked = \"paper\""), "needs its DOI")
    @test has(general("[source]\ndoi = []\nchecked = \"libxc\"\n", ""), "missing table [source]")
    @test has(mix("sr = \"-a0\"\n", ""), "no weight for `sr`")
    @test has(mix("kind = \"erf\"", "kind = \"other\""), "is not a kind")
    @test has(mix("kind = \"erf\"\n", ""), "beta needs kind and omega")
    @test has(mix("of = \"wpbeh_x\"\n", ""), "needs `of`")
end

# `check_math` and `main` read files and are judged by the scan of the policy alone, as `convert_all`.
@testitem "check_math: StrictMode signatures" tags = [:checks] setup = [CheckMathSupport] begin
    using StrictModeTest
    using .CheckMathSupport: CheckMath
    C = CheckMath
    sigs = Tuple[
        (C.both_channels, (Symbol,)),
        (C.frame_dimensions, (Symbol,)),
        (C.walk_arguments!, (Vector{String}, Vector{Symbol}, C.Tree, String, C.Scope, Int)),
        (C.check_array!, (Vector{String}, C.Tree, String, C.Scope, Symbol, Bool)),
        (C.walk_sum!, (Vector{String}, Vector{Symbol}, C.Tree, String, C.Scope)),
        (C.walk_bound!, (Vector{String}, Vector{Symbol}, C.Tree, String, C.Scope, Symbol)),
        (C.parse_strings, (String,)),
        (C.open_brackets, (String,)),
        (C.check_entries!, (Vector{String}, C.Item, String)),
        (C.check_source!, (Vector{String}, C.Table, String, Bool)),
        (C.check_term_key!, (Vector{String}, String, String, String, Bool, Bool, C.Scope)),
        (C.check_terms!, (Vector{String}, C.Doc, C.Scope)),
        (C.component_aliases!, (Vector{String}, C.Doc)),
        (C.check_component!, (Vector{String}, C.Table, String, Symbol, C.Scope, C.Scope)),
        (C.check_weights!, (Vector{String}, C.Doc, Vector{String}, C.Scope)),
        (C.check_result!, (Vector{String}, C.Doc, Symbol, C.Scope, C.Scope)),
        (C.check_top!, (Vector{String}, C.Table, String)),
        (C.dimension!, (Vector{String}, C.Table, Symbol)),
        (C.check_formula!, (Vector{String}, C.Doc, Symbol, Int, Vector{String}, Vector{String})),
        (C.walk!, (Vector{String}, Vector{Symbol}, C.Tree, String, C.Scope, Bool)),
        (C.read_tree, (String,)),
        (C.check_value!, (Vector{String}, String, String, C.Scope, Bool)),
        (C.unescape, (String,)),
        (C.parse_item, (String,)),
        (C.read_doc!, (Vector{String}, String)),
        (C.strings_of!, (Vector{String}, C.Table, String)),
        (C.string_at!, (Vector{String}, C.Table, String)),
        (C.integer_at, (C.Table, String)),
        (C.strings_at!, (Vector{String}, C.Table, String)),
        (C.check_names!, (Vector{String}, Set{Symbol}, String, Vector{String})),
        (C.visit!, (Dict{Symbol, Int}, Dict{Symbol, Vector{Symbol}}, Symbol)),
        (C.channel_inputs, (Symbol, Int)),
        (C.total_inputs, (Symbol, Int)),
        (C.check_acyclic!, (Vector{String}, Dict{Symbol, Vector{Symbol}})),
        (C.check_variant!, (Vector{String}, String, C.Table, Dict{String, String}, Dict{Symbol, Tuple{Int, Int}})),
        (C.check_tables!, (Vector{String}, C.Doc, Symbol)),
        (C.check_doc!, (Vector{String}, C.Doc, String)),
    ]
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end

# The reader of the files and that of the expressions are the checker's own: every math file and hints file gives the
# tables of Julia's TOML parser, and every expression the tree of Julia's parser.
@testitem "check_math reads files and expressions as Julia does" setup = [CheckMathSupport] begin
    using .CheckMathSupport: CheckMath, MATH
    using TOML
    C = CheckMath
    # Julia reads the literal -1 as a number and one beyond Int64 as a macro call.
    same(::C.Tree, x) = false
    same(t::C.Tree, x::Integer) = x < 0 ? C.is_call(t, :-, 1) && same(t.args[1], -x) : t.kind === :integer && parse(BigInt, t.text) == x
    same(t::C.Tree, x::Symbol) = t.kind === :name && t.name === x
    same(t::C.Tree, x::Expr) = x.head === :macrocall ? t.kind === :integer && t.text == x.args[3] :
        x.head === :call && t.kind === :call && t.name === x.args[1] && length(t.args) == length(x.args) - 1 && all(i -> same(t.args[i], x.args[i + 1]), eachindex(t.args))
    for s in ("-2^2", "a^-b^c", "a - b + c + d", "(a + b) + c", "a / b * c * d", "-3//4*x", "2^-3//4", "a*-b", "f(a, -1)", "a <= b + 1", "sum( a , b )", "+a - (-b)")
        @test same(C.read_tree(s), Meta.parse(s))
    end
    @test all(s -> C.read_tree(s).kind === :none, ("", "a +", "2x", "a b", "a[1]", "a < b < c", "f(a)(b)", "f(a", "a = 1", "a // * b", "é"))
    value(i) = i.kind === :string ? i.text : i.kind === :integer ? i.number : i.kind === :strings ? i.list : i.rows
    hints = joinpath(MATH, "..", "gen", "hints")
    files = [joinpath(d, f) for d in (joinpath.(MATH, ("lda", "gga", "mgga", "hyb"))..., hints) for f in readdir(d) if endswith(f, ".toml")]
    different = String[]
    for file in files
        errs = String[]
        doc, reference = C.read_doc!(errs, read(file, String)), TOML.parsefile(file)
        isempty(errs) || push!(different, file)
        for (name, t) in doc
            r = foldl((d, k) -> d[k], split(name, '.'; keepempty = false); init = reference)
            all(k -> r[k] == value(t[k]), keys(t)) || push!(different, "$file [$name]")
            for (k, i) in t, s in (k == "doi" ? String[] : i.kind === :string ? [i.text] : i.kind === :strings ? i.list : reduce(vcat, i.rows; init = String[]))
                x = Meta.parse(s; raise = false)
                x isa Union{Integer, Symbol, Expr} && !(x isa Expr && x.head in (:incomplete, :error)) || continue
                same(C.read_tree(s), x) || push!(different, "$file [$name]: $s")
            end
        end
    end
    @test isempty(different) || error(join(first(different, 20), "\n"))
end
