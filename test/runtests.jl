using SafeTestsets

const GROUPS = isempty(ARGS) ? ["core", "slow"] : ARGS

if "core" in GROUPS
    @safetestset "Quadrature" include("quadrature.jl")
    @safetestset "Profiles" include("profiles.jl")
    @safetestset "Energy density" include("flux_surface/density.jl")
    @safetestset "Energy, force and Hessian–vector product" include("flux_surface/energy.jl")
    @safetestset "Aqua" include("quality/aqua.jl")
    @safetestset "ExplicitImports" include("quality/explicit_imports.jl")
end
if "doctests" in GROUPS
    @safetestset "Doctests" include("quality/doctests.jl")
end
