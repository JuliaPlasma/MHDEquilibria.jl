# First example

This page computes the energy and the force of a torus with circular cross-sections,

```math
X^1 = R + a\rho\cos\theta, \qquad X^2 = a\rho\sin\theta, \qquad R = 2,\ a = \tfrac12,
```

in cylinder coordinates: ``X^1`` is the distance from the axis of symmetry and ``X^2`` the height.

## Bases and coefficients

The fields are the two coordinates `X¹` and `X²` and the stream function `λ`. Each has a basis. Here all three
share one, cubic splines in ``\rho`` times Fourier functions in ``\theta``:

```@example first
using MHDEquilibria, FunctionSpacesBase, SpectralBases, CoordinateMaps

breaks = [0.0, 0.5, 1.0]
basis = SplineFourierBasis(breaks, 3, DoubleFourierBasis(2, 0))
bases = (X¹ = basis, X² = basis, λ = basis)
modes(basis)
```

The coefficients of a field are a matrix with one column per mode. Those of a radial factor follow from its
values at a few radii:

```@example first
x = range(0, 1, 11)
B = SpectralBases.radial_matrix(tabulate(basis, (x, [0.0], [0.0])), 0)

function field(factors...)
    C = zeros(nbasis(basis))
    for (m, sine, f) in factors
        k = findfirst(==((; k = (m, 0), sine)), modes(basis))
        C[:, k] = B \ f.(x)
    end
    return C
end

c = (X¹ = field((0, false, ρ -> 2), (1, false, ρ -> ρ / 2)),
    X² = field((1, true, ρ -> ρ / 2)),
    λ = field())
nothing # hide
```

## Conditions at the axis and at the boundary

`regular_space` of `SpectralBases` gives the coefficients of the functions that are smooth at the axis. Its
second argument fixes the values at the boundary ``\rho = 1``. The stream function has no boundary condition:

```@example first
spaces = (X¹ = first(regular_space(basis, c.X¹[end, :])),
    X² = first(regular_space(basis, c.X²[end, :])),
    λ = first(regular_space(basis)))
nothing # hide
```

## The problem

The quadrature has 5 points in each radial cell, 24 in ``\theta`` and, for an axisymmetric torus, one in
``\zeta``. The first problem has the toroidal flux ``\Phi' = \rho``, no poloidal flux and no pressure:

```@example first
quadrature = ToroidalQuadrature(breaks, 5, 24, 1)
eq = NestedEquilibrium(Cylindrical(), bases, spaces, quadrature;
    Φ′ = ρ -> ρ, ι = ρ -> 0, pressure = PrescribedPressure(ρ -> 0))
y = MHDEquilibria.unknowns(eq, c)
length(y)
```

`y` is the vector of the unknowns that a minimiser changes. The field is
``\mathbf B = \Phi'\mathbf e_\zeta/\mathcal J`` with ``|\mathbf e_\zeta| = X^1`` and
``\mathcal J = a^2\rho X^1``. The energy is then

```math
W = \int_0^1\!\!\int_0^{2\pi}\!\!\int_0^{2\pi} \frac{\rho^2\,(X^1)^2}{2a^2\rho\,X^1}
  \,\mathrm d\theta\,\mathrm d\zeta\,\mathrm d\rho
  = (2\pi)^2\,\frac{R}{2a^2}\int_0^1\rho\,\mathrm d\rho = \frac{\pi^2R}{a^2} = 8\pi^2 .
```

The code gives the same number:

```@example first
energy(eq, y), 8π^2
```

## The force

With a rotational transform and a pressure, the circles are no equilibrium, and the force is not zero:

```@example first
eq = NestedEquilibrium(Cylindrical(), bases, spaces, quadrature;
    Φ′ = ρ -> ρ, ι = ρ -> 1 - ρ^2 / 2, pressure = PrescribedPressure(ρ -> (1 - ρ^2) / 10))
W, g = energy_and_force(eq, y)
W, maximum(abs, g)
```

`g` is the gradient of the energy in the unknowns. Along a direction ``v``, ``g\cdot v`` is the slope of the
energy. A central difference confirms this:

```@example first
v = cos.(eachindex(y))
slope = (energy(eq, y + 1e-5 * v) - energy(eq, y - 1e-5 * v)) / 2e-5
isapprox(sum(g .* v), slope; rtol = 1e-7)
```

A small step against the gradient lowers the energy:

```@example first
energy(eq, y - 1e-4 * g) < W
```

The product of the second derivative with a vector is the derivative of the gradient:

```@example first
Hv = hessian_product(eq, y, v)
difference = (last(energy_and_force(eq, y + 1e-5 * v)) - last(energy_and_force(eq, y - 1e-5 * v))) / 2e-5
isapprox(Hv, difference; rtol = 1e-6)
```

[The problem](problem.md) describes each argument, and [Folded maps](fold.md) what the functions return for a
map that is not valid.
