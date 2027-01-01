using Documenter
using MHDEquilibria
using Test

DocMeta.setdocmeta!(
    MHDEquilibria, :DocTestSetup, :(using MHDEquilibria); recursive = true)

doctest(MHDEquilibria)
