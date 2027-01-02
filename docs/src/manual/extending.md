# Extending the package

The energy, the force and the Hessian–vector product contain no physics. They call the functions of this table,
and a new method is enough for a new component:

| component | methods |
|:--|:--|
| a model | [`MHDEquilibria.fields`](@ref) and [`MHDEquilibria.density`](@ref), for a subtype of [`AbstractNestedModel`](@ref) |
| a pressure profile | [`MHDEquilibria.pressure`](@ref), for any type |
| a basis | `ndofs`, `tabulate` and the table of `FunctionSpacesBase`; see *Extending the package* there |
| a map | `at`, `to_cartesian` and `DF` of `CoordinateMaps`; see *Extending the package* there |

A basis for this package takes its points as a tuple of three vectors, ``\rho``, ``\theta`` and ``\zeta``, and its
operators are tuples of three orders. A map for this package accepts coordinates in `Float16`: the constructor of a
problem evaluates `DF` once there, to find the number type of the data of the map.

## A complete pressure type

A pressure type holds its parameters and has a method for the pressure on one surface:

```@example extending
using MHDEquilibria

struct PowerLaw{T}
    p₀::T
    α::T
end

MHDEquilibria.pressure(profile::PowerLaw, ρ) = profile.p₀ * (1 - ρ^2)^profile.α
nothing # hide
```

The constructor of a problem calls it once per radial quadrature point and converts the result to the number type
of the quadrature. This type holds a pressure that does not depend on the map, as [`PrescribedPressure`](@ref)
does.

## A complete model

The energy does not change when a function of ``\rho`` is added to ``\lambda``, because only ``\lambda_\theta`` and
``\lambda_\zeta`` enter. The second derivative of the energy is thus singular. The following model adds the term
``\varepsilon\rho\lambda^2/2`` to the density of [`IdealMHD`](@ref). It selects one function ``\lambda``, at the price
of a small change of the energy.

The density needs the value of ``\lambda``, so the model names one more operator. It stands after the two others, so the
entries 1 to 10 of `q` are those of [`IdealMHD`](@ref), and the value of ``\lambda`` is the entry 11:

```@example extending
struct Anchored{T} <: AbstractNestedModel
    ε::T
end

function MHDEquilibria.fields(::Anchored)
    (; X¹, X², λ) = MHDEquilibria.fields(IdealMHD())
    return (; X¹, X², λ = (λ..., (0, 0, 0)))
end

function MHDEquilibria.density(model::Anchored, q, map, data, r)
    return MHDEquilibria.density(IdealMHD(), q, map, data, r) + model.ε * r.ρ * q[11]^2 / 2
end
nothing # hide
```

The rules for a model:

- the first two fields are `X¹` and `X²` with the four operators of [`IdealMHD`](@ref);
- `density` accepts dual numbers in `q`, and it returns an energy per
  ``\mathrm d\rho\,\mathrm d\theta\,\mathrm d\zeta``, with the factor ``\mathcal J`` and without a quadrature weight;
- `density` does not test ``\mathcal J``, because the functions of this package do. For a density of its own,
  [`MHDEquilibria.kinematics`](@ref) gives the tangent vectors and the Jacobian.

A model can also have more fields. Each new field has a name and its operators in `fields`, and an entry in `bases`
and in `spaces`.

## Use and test

The torus of the [first example](first_example.md) with the new model and the new pressure:

```@example extending
using FunctionSpacesBase, SpectralBases, CoordinateMaps
using ForwardDiff
using LinearAlgebra: norm

breaks = [0.0, 0.5, 1.0]
basis = SplineFourierBasis(breaks, 3, DoubleFourierBasis(2, 0))
x = range(0, 1, 11)
B = SpectralBases.radial_matrix(tabulate(basis, (x, [0.0], [0.0])), 0)
column(m, sine) = findfirst(==((; k = (m, 0), sine)), modes(basis))

c = (X¹ = zeros(nbasis(basis)), X² = zeros(nbasis(basis)), λ = zeros(nbasis(basis)))
c.X¹[:, column(0, false)] .= 2
c.X¹[:, column(1, false)] = B \ (x / 2)
c.X²[:, column(1, true)] = B \ (x / 2)
c.λ[:, column(1, true)] = B \ (x / 10)

function problem(model)
    spaces = (X¹ = first(regular_space(basis, c.X¹[end, :])),
        X² = first(regular_space(basis, c.X²[end, :])), λ = first(regular_space(basis)))
    return NestedEquilibrium(Cylindrical(), (X¹ = basis, X² = basis, λ = basis), spaces,
        ToroidalQuadrature(breaks, 5, 24, 1); model,
        Φ′ = ρ -> ρ, ι = ρ -> 1 - ρ^2 / 2, pressure = PowerLaw(0.1, 1.5))
end

eq = problem(Anchored(0.01))
y = MHDEquilibria.unknowns(eq, c)
W, g = energy_and_force(eq, y)
W
```

**The test that each model must pass** compares the force with the derivative of the energy, and the
Hessian–vector product with the derivative of the force, in the number types that the model claims:

```@example extending
v = cos.(eachindex(y))
slope = ForwardDiff.derivative(t -> energy(eq, y + t * v), 0.0)
curvature = ForwardDiff.derivative(t -> last(energy_and_force(eq, y + t * v)), 0.0)

abs(sum(g .* v) - slope) < 1000eps() * norm(g) * norm(v),
norm(hessian_product(eq, y, v) - curvature) < 2000eps() * norm(curvature)
```

It fails for a density that is not differentiable or that loses the dual numbers. It does **not** see a wrong density:
the derivatives of a wrong energy are consistent too. Compare the density itself with a second formula, or the energy
with a closed form.

For this model, the second derivative along a constant ``\lambda`` is zero up to round-off without the new term, and
positive with it:

```@example extending
constant = (; c..., λ = zero(c.λ))
constant.λ[:, column(0, false)] .= 1
origin = (; c..., λ = zero(c.λ))
w = MHDEquilibria.unknowns(eq, constant) - MHDEquilibria.unknowns(eq, origin)

sum(w .* hessian_product(problem(IdealMHD()), y, w)), sum(w .* hessian_product(eq, y, w))
```

The second number is ``(2\pi)^2\varepsilon\int_0^1\rho\,\mathrm d\rho = 2\pi^2\varepsilon``.
