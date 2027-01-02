"""
    AbstractNestedModel

A model of a plasma with nested flux surfaces: the fields that describe a state, and an energy density that
depends on their values and derivatives at one point.

A subtype defines two methods:

- [`MHDEquilibria.fields(model)`](@ref MHDEquilibria.fields), the fields and the derivatives that the
  density needs;
- [`MHDEquilibria.density(model, q, map, data, r)`](@ref MHDEquilibria.density), the energy density.

[`NestedEquilibrium`](@ref) takes the model as the keyword `model`. The energy, the force and the
Hessian–vector product follow from these two methods.
"""
abstract type AbstractNestedModel end

# The value and the three first derivatives, as orders in (ρ, θ, ζ).
const GEOMETRY = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))

"""
    MHDEquilibria.fields(model)

The fields of the model as a named tuple. Each entry is a tuple of operators, and an operator is a tuple of
derivative orders in ``(\\rho, \\theta, \\zeta)``: `(0, 0, 0)` is the value and `(0, 1, 0)` the derivative in
``\\theta``.

The operators of all fields, in this order, give the entries of the vector `q` that
[`MHDEquilibria.density`](@ref) takes. The order of the fields is the order of the unknowns.

The first two fields are the coordinates `X¹` and `X²` of the map, each with its value and its derivatives in
``\\rho``, ``\\theta`` and ``\\zeta``. [`MHDEquilibria.kinematics`](@ref) reads them as the entries 1 to 8.

```jldoctest
julia> MHDEquilibria.fields(IdealMHD()).λ
((0, 1, 0), (0, 0, 1))
```
"""
function fields end

"""
    MHDEquilibria.density(model, q, map, data, r)

The energy per ``\\mathrm d\\rho\\,\\mathrm d\\theta\\,\\mathrm d\\zeta`` at one point.

- `q` is a static vector with the values of the operators of
  [`MHDEquilibria.fields(model)`](@ref MHDEquilibria.fields).
- `map` is the reference map and `data = CoordinateMaps.at(map, ζ)` its data at the angle ``\\zeta``.
- `r = (; ρ, Φ′, χ′, p)` holds the radius and the profiles there: the derivatives ``\\Phi'`` and ``\\chi'`` of
  the toroidal and the poloidal flux over ``2\\pi``, and the pressure ``p``.

A method accepts dual numbers in `q`, because the force and the Hessian–vector product are its derivatives
by `ForwardDiff`. It does not test the sign of the Jacobian.
"""
function density end

"""
    IdealMHD()

Ideal magnetohydrodynamics with the fields `X¹`, `X²` and the stream function `λ`. The energy density per
volume is ``|\\mathbf B|^2/2 - p`` in units with ``\\mu_0 = 1``, and the field is

```math
\\mathbf B = \\frac{1}{\\mathcal J}\\bigl[(\\chi' - \\Phi'\\lambda_\\zeta)\\,\\mathbf e_\\theta
  + \\Phi'(1 + \\lambda_\\theta)\\,\\mathbf e_\\zeta\\bigr].
```

The vector `q` has ten entries, ``(X^1, X^1_\\rho, X^1_\\theta, X^1_\\zeta, X^2, X^2_\\rho, X^2_\\theta,
X^2_\\zeta, \\lambda_\\theta, \\lambda_\\zeta)``.
"""
struct IdealMHD <: AbstractNestedModel end

fields(::IdealMHD) = (X¹ = GEOMETRY, X² = GEOMETRY, λ = ((0, 1, 0), (0, 0, 1)))

"""
    e_θ, e_ζ, 𝒥 = MHDEquilibria.kinematics(map, data, q)

The tangent vectors ``\\mathbf e_\\theta = \\partial_\\theta\\mathbf x`` and ``\\mathbf e_\\zeta =
\\partial_\\zeta\\mathbf x`` in Cartesian components, and the Jacobian ``\\mathcal J = \\mathbf
e_\\rho\\cdot(\\mathbf e_\\theta\\times\\mathbf e_\\zeta)`` with its sign.

It reads the entries 1 to 8 of `q`: the value and the derivatives in ``\\rho``, ``\\theta`` and ``\\zeta`` of `X¹`,
and then those of `X²`. `data` is `CoordinateMaps.at(map, ζ)`.

```jldoctest
julia> using CoordinateMaps

julia> q = [2.5, 0.5, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0];

julia> e_θ, e_ζ, 𝒥 = MHDEquilibria.kinematics(Cylindrical(), CoordinateMaps.at(Cylindrical(), 0.0), q);

julia> 𝒥
0.625
```
"""
@inline function kinematics(map, data, q)
    F = CoordinateMaps.DF(map, data, q[1], q[5])
    F₁, F₂, F₃ = F[:, 1], F[:, 2], F[:, 3]
    e_θ = q[3] * F₁ + q[7] * F₂
    e_ζ = q[4] * F₁ + q[8] * F₂ + F₃
    return e_θ, e_ζ, (q[2] * q[7] - q[3] * q[6]) * dot(F₁, cross(F₂, F₃))
end

@inline function density(::IdealMHD, q, map, data, r)
    e_θ, e_ζ, 𝒥 = kinematics(map, data, q)
    b = (r.χ′ - r.Φ′ * q[10]) * e_θ + r.Φ′ * (1 + q[9]) * e_ζ
    return dot(b, b) / 2𝒥 - r.p * 𝒥
end
