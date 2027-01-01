using Aqua
using MHDEquilibria
using Test

Aqua.test_all(MHDEquilibria)

# Documenter's `checkdocs` reports a docstring that the manual leaves out, but not a public name
# without a docstring.
@test isempty(Docs.undocumented_names(MHDEquilibria))
