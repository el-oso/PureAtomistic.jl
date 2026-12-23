@testitem "ExplicitImports" tags = [:checks] begin
    using ExplicitImports
    @test isnothing(check_no_stale_explicit_imports(PureXC))
    @test isnothing(check_all_explicit_imports_via_owners(PureXC))
    @test isnothing(check_no_self_qualified_accesses(PureXC))
    @test isnothing(
        check_all_qualified_accesses_are_public(PureXC, pathof(PureXC); from = (PureXC,), allow_internal_accesses = false)
    )
end

@testitem "Aqua" tags = [:checks] begin
    using Aqua
    Aqua.test_all(PureXC; persistent_tasks = false)
end

# Precompiles the package again, in a new package that depends on it.
@testitem "Aqua: persistent tasks" tags = [:exhaustive] begin
    using Aqua
    Aqua.test_persistent_tasks(PureXC)
end

# The package's closure holds no binary besides the standard libraries'.
@testitem "core closure is binary-free" tags = [:checks] begin
    using Pkg, TOML
    root = dirname(dirname(pathof(PureXC)))
    script = """
    using Pkg, TOML
    Pkg.activate(temp = true)
    Pkg.develop(PackageSpec(path = ARGS[1]))
    Pkg.instantiate()
    man = TOML.parsefile(joinpath(dirname(Base.active_project()), "Manifest.toml"))["deps"]
    std = Set(string(u) for u in keys(Pkg.Types.stdlibs()))
    for (name, entries) in man, e in entries
        e["uuid"] in std && continue
        endswith(name, "_jll") && println("JLL ", name)
        dir = dirname(dirname(Base.locate_package(Base.PkgId(Base.UUID(e["uuid"]), name))))
        isfile(joinpath(dir, "Artifacts.toml")) && println("ARTIFACTS ", name)
    end
    println("DONE ", length(man))
    """
    out = withenv(() -> read(`$(Base.julia_cmd()) --startup-file=no -e $script $root`, String), "JULIA_PKG_PRECOMPILE_AUTO" => "0")
    @test occursin(r"^DONE \d+$"m, out)
    @test !occursin(r"^(JLL|ARTIFACTS) "m, out)
end

# Libxc is a reference for comparison only; it never enters the package or its test environment.
@testitem "Libxc is not a dependency" tags = [:checks] begin
    using TOML
    root = dirname(dirname(pathof(PureXC)))
    for file in ("Project.toml", joinpath("test", "Project.toml"))
        proj = TOML.parsefile(joinpath(root, file))
        for section in ("deps", "weakdeps", "extras", "sources", "compat")
            @test !haskey(get(proj, section, Dict{String, Any}()), "Libxc")
            @test !haskey(get(proj, section, Dict{String, Any}()), "Libxc_jll")
        end
    end
end

# Every `(@ref)` in a docstring parses as a Markdown link. Underscores before a link can pair with
# those inside its text as emphasis, so the link is never parsed and its raw text reaches the docs,
# where VitePress fails the build on the dead link.
@testitem "docstring @ref links parse" begin
    using Markdown
    unparsed = String[]
    for (binding, multidoc) in Base.Docs.meta(PureXC), docstr in values(multidoc.docs)
        text = join(string.(docstr.text))
        refs = count("(@ref", text)
        refs == 0 && continue
        links = Ref(0)
        walk(x) = begin
            x isa AbstractVector && return foreach(walk, x)
            x isa Markdown.Link && startswith(x.url, "@ref") && (links[] += 1)
            for f in (:content, :text, :items, :rows)
                hasproperty(x, f) && (v = getproperty(x, f); v isa AbstractVector && foreach(walk, v))
            end
        end
        foreach(walk, Markdown.parse(text).content)
        links[] == refs || push!(unparsed, "$binding: $refs `(@ref` in the text, $(links[]) parsed links")
    end
    @test isempty(unparsed)
    isempty(unparsed) || foreach(println, unparsed)
end
