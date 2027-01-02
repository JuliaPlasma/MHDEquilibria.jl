# Folded maps

Nested surfaces need a map whose Jacobian ``\mathcal J`` is positive away from the axis. The energy density
``|\mathbf b|^2/2\mathcal J - p\,\mathcal J`` has values for a negative ``\mathcal J`` too, and they have no lower
bound. A minimiser that steps over ``\mathcal J = 0`` would find a lower energy without a meaning. The functions of
this package therefore test the sign first:

| function | at a fold |
|:--|:--|
| [`energy`](@ref) | `Inf` |
| [`energy_and_force`](@ref) | `Inf` and `nothing` |
| [`hessian_product`](@ref) | throws a `DomainError` |

There is no force at a fold, and not an array of `NaN`, so that no solver can take it for a step. A line search
sees `Inf` and shortens its step.

## An example

The torus of the [first example](first_example.md), with a second harmonic in the height ``X^2``:

```@example fold
using MHDEquilibria, FunctionSpacesBase, SpectralBases, CoordinateMaps

breaks = [0.0, 0.5, 1.0]
basis = SplineFourierBasis(breaks, 3, DoubleFourierBasis(2, 0))
bases = (X¹ = basis, X² = basis, λ = basis)
x = range(0, 1, 11)
B = SpectralBases.radial_matrix(tabulate(basis, (x, [0.0], [0.0])), 0)
column(m, sine) = findfirst(==((; k = (m, 0), sine)), modes(basis))

# X¹ = 2 + ρ cos(θ)/2 and X² = ±ρ sin(θ)/2 + s ρ² sin(2θ)
function torus(s; sign = 1)
    c = (X¹ = zeros(nbasis(basis)), X² = zeros(nbasis(basis)), λ = zeros(nbasis(basis)))
    c.X¹[:, column(0, false)] .= 2
    c.X¹[:, column(1, false)] = B \ (x / 2)
    c.X²[:, column(1, true)] = B \ (sign * x / 2)
    c.X²[:, column(2, true)] = B \ (s * x .^ 2)
    spaces = (X¹ = first(regular_space(basis, c.X¹[end, :])),
        X² = first(regular_space(basis, c.X²[end, :])), λ = first(regular_space(basis)))
    eq = NestedEquilibrium(Cylindrical(), bases, spaces, ToroidalQuadrature(breaks, 5, 24, 1);
        Φ′ = ρ -> ρ, ι = ρ -> 1, pressure = PrescribedPressure(ρ -> 0))
    return eq, MHDEquilibria.unknowns(eq, c)
end

energy(torus(0.1)...), energy(torus(0.5)...)
```

The second map folds:

```@example fold
energy_and_force(torus(0.5)...)
```

[`MHDEquilibria.jacobian_extrema`](@ref) gives the smallest and the largest ``\mathcal J/\rho`` at the quadrature
points, and so the distance to a fold:

```@example fold
MHDEquilibria.jacobian_extrema(torus(0.1)...), MHDEquilibria.jacobian_extrema(torus(0.5)...)
```

## What the test covers

- **The quantity is ``\mathcal J/\rho``.** The Jacobian itself vanishes at the axis of every map.
- **The bound is relative.** A map is refused if the smallest ``\mathcal J/\rho`` is at most `100 * eps` times the
  largest ``|\mathcal J/\rho|``. The size of the torus does not matter.
- **A left-handed map is refused like a fold**, because ``\mathcal J`` is negative everywhere. For such a map, change
  the sign of ``\theta`` or exchange the orientation of the cross-section:

```@example fold
energy(torus(0.0; sign = -1)...)
```

- **Only the quadrature points are tested. Nothing is known between them.** A map can fold between two points, and
  the energy is then finite. The same map on a coarser and a finer quadrature can give different answers near a
  fold. For a final state, evaluate `jacobian_extrema` of a problem with more points.
- **The test is local.** Two parts of the torus that overlap have a positive Jacobian and pass.
- **A `NaN` is no fold.** It passes to the energy and to the force, so that its source stays visible.

[The sign of the Jacobian](../mathematics/jacobian.md) gives the reasons.
