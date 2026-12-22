using Documenter
using DocumenterCitations
using QuasilinearEnsembles

bib = CitationBibliography(joinpath(@__DIR__, "src", "references.bib"); style = :authoryear)

DocMeta.setdocmeta!(QuasilinearEnsembles, :DocTestSetup, :(using QuasilinearEnsembles); recursive=true)

makedocs(sitename = "QuasilinearEnsembles.jl",
         authors = "Navid C. Constantinou",
         modules = [QuasilinearEnsembles],
         format = Documenter.HTML(prettyurls = get(ENV, "CI", "false") == "true",
                                  mathengine = Documenter.MathJax3()),
         pages = ["Home" => "index.md",
                  "Theory" => "theory.md",
                  "Projections" => "projections.md",
                  "Linearised advection" => "linearized_advection.md",
                  "Stochastic forcing" => "stochastic_forcing.md",
                  "Ensemble QL model" => "ensemble_model.md",
                  "Linear stability" => "linear_stability.md",
                  "API" => "api.md",
                  "References" => "references.md"],
         plugins = [bib],
         warnonly = [:missing_docs],
         checkdocs = :exports)

deploydocs(repo = "github.com/navidcy/QuasilinearEnsembles.jl.git",
           devbranch = "main",
           push_preview = true)
