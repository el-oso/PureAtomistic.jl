using Documenter, DocumenterVitepress, Literate, PureXC

# The example scripts in `examples/` run here: Literate executes each one with `src/examples/` as the working directory and
# writes its page there. An error in a script stops the build.
const EXAMPLES = ["one_point_and_grid", "functionals", "derivatives", "device", "libxc_terms"]
const EXAMPLES_OUT = joinpath(@__DIR__, "src", "examples")
mkpath(EXAMPLES_OUT)
for name in EXAMPLES
    Literate.markdown(joinpath(@__DIR__, "examples", name * ".jl"), EXAMPLES_OUT; execute = true, credit = false)
end

# The page of the generated functionals is written from their table, so that it always lists what the package has. The file is
# not committed.
open(joinpath(@__DIR__, "src", "generated.md"), "w") do io
    checked = Dict(:values_checked => "values checked against Libxc and 256 bits", :formula_checked => "values checked against 256 bits only", :values_off => "differs from Libxc for a reason not known, agrees with 256 bits", :speed_checked => "values and speed checked")
    write(io, read(joinpath(@__DIR__, "generated_head.md"), String))
    for (family, title) in (("lda", "LDA"), ("gga", "GGA"), ("mgga", "Meta-GGA"), ("hyb", "Hybrids"))
        rows = [r for r in MATH_FUNCTIONALS if isfile(joinpath(pkgdir(PureXC), "math", family, "$(r.file).toml"))]
        println(io, "\n## ", title, "\n\n| name | Libxc identifier | number | inputs | status |\n|---|---|---|---|---|")
        for r in sort(rows; by = r -> r.name)
            println(io, "| `", r.name, "` | `", r.libxc, "` | ", r.id, " | `:", r.inputs, "` | ", checked[r.status], " |")
        end
    end
end

# The site lives in the `PureXC/` folder of the gh-pages branch, next to the sites of the other
# packages. `deploy_url` gives VitePress the matching base path, and `dirname` in `deploydocs` the
# matching folder; the two must agree.
makedocs(;
    sitename = "PureXC",
    authors = "el_oso",
    modules = [PureXC],
    repo = Documenter.Remotes.GitHub("el-oso", "PureAtomistic.jl"),
    warnonly = true,
    checkdocs = :public,
    format = DocumenterVitepress.MarkdownVitepress(;
        repo = "github.com/el-oso/PureAtomistic.jl",
        devbranch = "main",
        devurl = "dev",
        deploy_url = "https://el-oso.github.io/PureAtomistic.jl/PureXC",
    ),
    draft = false,
    source = "src",
    build = "build",
    # The header bar shows one entry per top-level item, so related pages sit in groups.
    pages = [
        "Home" => "index.md",
        "Start" => ["getting-started.md", "examples.md", ["examples/$name.md" for name in EXAMPLES]...],
        "Guide" => [
            "Outputs and layout" => "outputs.md",
            "Thresholds and domain" => "thresholds.md",
            "Evaluation" => "evaluation.md",
            "Generated functionals" => "generated.md",
            "Nonlocal correlation" => "nlc.md",
            "Graphics processors" => "gpu.md",
        ],
        "Reference" => [
            "API" => "api.md",
            "Accuracy and speed" => "accuracy.md",
            "Glossary" => "glossary.md",
        ],
        "Development" => [
            "Two-room process" => "process.md",
        ],
    ],
)

DocumenterVitepress.deploydocs(;
    repo = "github.com/el-oso/PureAtomistic.jl",
    devbranch = "main",
    push_preview = true,
    dirname = "PureXC",
)
