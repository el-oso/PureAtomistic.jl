using Documenter, DocumenterVitepress, PureXC

# The page of the generated functionals is written from their table, so that it always lists what the package has. The file is
# not committed.
open(joinpath(@__DIR__, "src", "generated.md"), "w") do io
    checked = Dict(:values_checked => "values checked against Libxc and 256 bits, speed not yet measured", :formula_checked => "values checked against 256 bits only, speed not yet measured", :values_off => "differs from Libxc for a reason not known, agrees with 256 bits, speed not yet measured", :speed_checked => "values and speed checked")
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
    pages = [
        "Home" => "index.md",
        "Generated functionals" => "generated.md",
        "Outputs and layout" => "outputs.md",
        "Thresholds and domain" => "thresholds.md",
        "Evaluation" => "evaluation.md",
        "Accuracy and speed" => "accuracy.md",
        "Nonlocal correlation" => "nlc.md",
        "Two-room process" => "process.md",
        "Glossary" => "glossary.md",
        "API" => "api.md",
    ],
)

DocumenterVitepress.deploydocs(;
    repo = "github.com/el-oso/PureAtomistic.jl",
    devbranch = "main",
    push_preview = true,
    dirname = "PureXC",
)
