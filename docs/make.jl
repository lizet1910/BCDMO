# Build the documentation (HTML in docs/build; pages in Portuguese until the final version of the paper):
#
#   julia --project=docs -e 'using Pkg; Pkg.instantiate()'
#   julia --project=docs docs/make.jl
#
# The pages of experiments/ and results/ include the LaTeX table bodies and figures written by the
# analyses (experiments/tables) when they exist; they are not copied into the documentation.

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
    format = Documenter.HTML(prettyurls=false, edit_link=nothing, mathengine=Documenter.KaTeX(), lang="pt-BR",
                             repolink="https://github.com/lizet1910/BCDMO"),
    pages = [
        "Início" => "index.md",
        "Instalação" => "installation.md",
        "Início rápido" => "quickstart.md",
        "Método" => [
            "Algoritmo 1" => "method/algorithm.md",
            "Medidas e subproblema" => "method/subproblem.md",
            "Métodos comparados" => "method/steepest_descent.md",
            "Problemas-teste" => "method/problems.md",
            "Medidas de custo" => "method/costs.md",
        ],
        "Experimentos" => [
            "Pipeline" => "experiments/pipeline.md",
            "Execução" => "experiments/running.md",
            "Texto principal" => "experiments/main_text.md",
            "Material suplementar" => "experiments/supplementary.md",
        ],
        "Resultados" => [
            "Validação" => "results/validation.md",
            "Tabelas e figuras" => "results/tables.md",
        ],
        "Referência da API" => "api.md",
        "Referências" => "references.md",
    ],
)
