using ExplicitImports
using MHDEquilibria
using Test

const NON_PUBLIC_QUALIFIED = (
    :derivative,        # ForwardDiff
    :gradient,          # ForwardDiff
    :front             # Base
)

test_explicit_imports(MHDEquilibria;
    all_qualified_accesses_are_public = (; ignore = NON_PUBLIC_QUALIFIED))
