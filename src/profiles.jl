"""
    PrescribedPressure(p)

The pressure ``p(\\rho)`` as a function of the surface label. It does not change when the surfaces move, so
the energy density is ``|\\mathbf B|^2/2 - p``. Zero pressure is `PrescribedPressure(ρ -> 0)`.

```jldoctest
julia> MHDEquilibria.pressure(PrescribedPressure(ρ -> (1 - ρ^2) / 4), 0.0)
0.25
```
"""
struct PrescribedPressure{F}
    p::F
end

"""
    MHDEquilibria.pressure(profile, ρ)

The pressure on the surface `ρ`. A type of pressure profile is a type with a method of this function.
[`NestedEquilibrium`](@ref) calls it once for each radial quadrature point.
"""
pressure(profile::PrescribedPressure, ρ) = profile.p(ρ)

# The values of a profile at the radii, in the number type of the radii.
function profile_values(name, f, ρ::Vector{T}) where {T}
    values = T[f(r) for r in ρ]
    all(isfinite, values) ||
        throw(ArgumentError("the profile $name is not finite at a radial quadrature point"))
    return values
end

pressure_values(profile, ρ) = profile_values("pressure", r -> pressure(profile, r), ρ)
