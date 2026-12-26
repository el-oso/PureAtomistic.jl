using Documenter, DocumenterVitepress, QuantumEngine

# The site lives in the `QuantumEngine/` folder of the gh-pages branch, next to the sites of the
# other packages. `deploy_url` gives VitePress the matching base path, and `dirname` in
# `deploydocs` the matching folder; the two must agree.
makedocs(;
    sitename = "QuantumEngine",
    authors = "el_oso",
    modules = [QuantumEngine],
    repo = Documenter.Remotes.GitHub("el-oso", "PureAtomistic.jl"),
    warnonly = true,
    format = DocumenterVitepress.MarkdownVitepress(;
        repo = "github.com/el-oso/PureAtomistic.jl",
        devbranch = "main",
        devurl = "dev",
        deploy_url = "https://el-oso.github.io/PureAtomistic.jl/QuantumEngine",
    ),
    draft = false,
    source = "src",
    build = "build",
    # The header bar shows one entry per top-level item, so related pages sit in groups.
    pages = [
        "Home" => "index.md",
        "Guide" => [
            "Input files" => "input.md",
            "Command line" => "cli.md",
            "Basis sets" => "basis.md",
            "Self-consistent field" => "scf.md",
            "Density functional theory" => "dft.md",
            "Correlation" => "correlation.md",
            "Dispersion" => "dispersion.md",
            "Solvation" => "solvation.md",
            "Embedding" => "embedding.md",
            "Graphics processors" => "gpu.md",
            "Geometry" => "geometry.md",
            "Vibrations" => "vibrations.md",
            "Excited states and spectroscopy" => "response.md",
            "Dynamics" => "dynamics.md",
            "Real-space analysis" => "analysis.md",
        ],
        "Reference" => [
            "API" => "api.md",
            "Integrals" => "integrals.md",
            "Nuclear gradients" => "gradients.md",
        ],
        "Development" => [
            "Dependencies" => "dependencies.md",
            "Parity with the oracle" => "parity.md",
        ],
    ],
)

DocumenterVitepress.deploydocs(;
    repo = "github.com/el-oso/PureAtomistic.jl",
    devbranch = "main",
    push_preview = true,
    dirname = "QuantumEngine",
)
