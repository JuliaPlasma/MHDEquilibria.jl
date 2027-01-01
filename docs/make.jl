using MHDEquilibria
using Documenter

DocMeta.setdocmeta!(
    MHDEquilibria, :DocTestSetup, :(using MHDEquilibria); recursive = true)

makedocs(;
    modules = [MHDEquilibria],
    authors = "Michael Kraus",
    repo = Remotes.GitHub("JuliaPlasma", "MHDEquilibria.jl"),
    sitename = "MHDEquilibria.jl",
    checkdocs = :exports,
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://JuliaPlasma.github.io/MHDEquilibria.jl",
        edit_link = "main",
        assets = String[]
    ),
    pages = ["Home" => "index.md"]
)

deploydocs(;
    repo = "github.com/JuliaPlasma/MHDEquilibria.jl",
    devbranch = "main"
)
