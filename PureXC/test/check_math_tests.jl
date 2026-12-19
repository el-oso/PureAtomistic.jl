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
    @test has(edited("[define]", "[define]\nz = [\"a\", 1]"), "not a string, an integer or a one-line array")
    @test has(edited("[define]", "[define]\nz = 1"), "[define].z: must be a string")
    @test has(edited("id = 1", "id = 1\nuse = \"slater_x\""), "use must be an array of strings")
    @test has(edited("id = 1", "id = 1\nuse = [\"a\\n\"]"), "not a string, an integer or a one-line array")
    @test has(problems("[define\nx = 1"), "not TOML")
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
    @test has(edited("\"ax * cbrt(n)\"", "\"ax * sin(n)\""), "call `sin` is not allowed")
    @test has(edited("\"ax * cbrt(n)\"", "\"ax * n[1]\""), "node `ref` is not allowed")
    @test has(edited("\"ax * cbrt(n)\"", "\"ax * 0.5\""), "literal is not allowed")
    @test has(edited("\"ax * cbrt(n)\"", "\"n > 1\""), "comparison is allowed only")
    @test has(edited("\"ax * cbrt(n)\"", "\"ifelse(n > 1, ax, 2.0)\""), "literal is not allowed")
    @test has(edited("\"ax * cbrt(n)\"", "\"x = 1\""), "node `=` is not allowed")
    @test has(edited("\"ax * cbrt(n)\"", "\"n < 1 ? 2 : 3\""), "node `if` is not allowed")
    @test has(edited("\"ax * cbrt(n)\"", "\"\\\"s\\\"\""), "literal is not allowed")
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

@testitem "check_math: StrictMode signatures" tags = [:checks] setup = [CheckMathSupport] begin
    using StrictModeTest
    using .CheckMathSupport: CheckMath
    C = CheckMath
    sigs = Tuple[
        (C.check_math, (String,)),
        (C.main, (Vector{String},)),
        (C.walk!, (Vector{String}, Vector{Symbol}, Any, String, Bool)),
        (C.check_value!, (Vector{String}, String, String, Set{Symbol}, Bool)),
        (C.unescape, (String,)),
        (C.parse_item, (SubString{String},)),
        (C.read_doc!, (Vector{String}, String)),
        (C.strings_of!, (Vector{String}, C.Table, String)),
        (C.string_at!, (Vector{String}, C.Table, String)),
        (C.integer_at, (C.Table, String)),
        (C.strings_at!, (Vector{String}, C.Table, String)),
        (C.check_names!, (Vector{String}, Set{Symbol}, String, Dict{String, String})),
        (C.visit!, (Dict{Symbol, Int}, Dict{Symbol, Vector{Symbol}}, Symbol)),
        (C.frame_inputs, (Symbol,)),
        (C.frame_results, (Symbol,)),
        (C.check_acyclic!, (Vector{String}, Dict{Symbol, Vector{Symbol}})),
        (C.check_variant!, (Vector{String}, String, C.Table, Dict{String, String})),
        (C.check_tables!, (Vector{String}, C.Doc, Symbol)),
        (C.check_doc!, (Vector{String}, C.Doc, String)),
    ]
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end
