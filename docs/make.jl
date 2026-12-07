# Build the documentation (HTML in docs/build):
#
#   julia --project=docs -e 'using Pkg; Pkg.instantiate()'
#   julia --project=docs docs/make.jl
#
# The pages of experiments/ and results/ point to the LaTeX table bodies and figures written by the analyses
# (experiments/tables); they are not copied into the documentation.

using Documenter, DocumenterCitations, BCDMO

bib = CitationBibliography(joinpath(@__DIR__, "src", "refs.bib"); style=:numeric)

makedocs(
    root = @__DIR__,
    sitename = "BCDMO",
    modules = [BCDMO],
    plugins = [bib],
    checkdocs = :exports,
    # overwrite docs/build instead of deleting it: on Windows the running docs/serve.jl holds the folder, and the
    # open page is not left without files during the build
    clean = false,
    remotes = nothing,
    format = Documenter.HTML(prettyurls=false, edit_link=nothing, mathengine=Documenter.KaTeX(), lang="en",
                             repolink="https://github.com/lizet1910/BCDMO"),
    pages = [
        "Home" => "index.md",
        "Installation" => "installation.md",
        "Quick start" => "quickstart.md",
        "Method" => [
            "Algorithm 1" => "method/algorithm.md",
            "Measures and subproblem" => "method/subproblem.md",
            "Compared methods" => "method/steepest_descent.md",
            "Test problems" => "method/problems.md",
            "Cost measures" => "method/costs.md",
        ],
        "Experiments" => [
            "Pipeline" => "experiments/pipeline.md",
            "Running" => "experiments/running.md",
            "Main text" => "experiments/main_text.md",
            "Supplementary material" => "experiments/supplementary.md",
        ],
        "Results" => [
            "Validation" => "results/validation.md",
            "Tables and figures" => "results/tables.md",
        ],
        "API reference" => "api.md",
        "References" => "references.md",
    ],
)
