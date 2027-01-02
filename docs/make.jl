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
    pages = [
        "Home" => "index.md",
        "Manual" => [
            "First example" => "manual/first_example.md",
            "The problem" => "manual/problem.md",
            "Folded maps" => "manual/fold.md",
            "Extending the package" => "manual/extending.md",
            "Conventions" => "manual/conventions.md"
        ],
        "Mathematics" => [
            "Coordinates and field" => "mathematics/field.md",
            "Energy, force and second derivative" => "mathematics/energy.md",
            "The quadrature" => "mathematics/quadrature.md",
            "The sign of the Jacobian" => "mathematics/jacobian.md"
        ],
        "Reference" => "reference.md"
    ]
)

deploydocs(;
    repo = "github.com/JuliaPlasma/MHDEquilibria.jl",
    devbranch = "main"
)
