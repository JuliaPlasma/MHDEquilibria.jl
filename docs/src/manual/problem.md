# The problem

```julia
NestedEquilibrium(map, bases, spaces, quadrature; Φ′, pressure, ι | current, model = IdealMHD())
```

The examples of this page use a torus with an elliptic cross-section that turns once along the torus. Its
shape repeats after half of the torus, so it has two field periods:

```@example problem
using MHDEquilibria, FunctionSpacesBase, SpectralBases, CoordinateMaps

breaks = [0.0, 0.5, 1.0]
basis = SplineFourierBasis(breaks, 3, DoubleFourierBasis(2, 1; nfp = 2))

# The functions in `factors` belong to the modes cos(mθ - nζ), or sin(mθ - nζ) for `sine = true`.
function field(factors...)
    x = range(0, 1, 11)
    B = SpectralBases.radial_matrix(tabulate(basis, (x, [0.0], [0.0])), 0)
    C = zeros(nbasis(basis))
    for (m, n, sine, f) in factors
        C[:, findfirst(==((; k = (m, -n), sine)), modes(basis))] = B \ f.(x)
    end
    return C
end

c = (X¹ = field((0, 0, false, ρ -> 2), (1, 0, false, ρ -> ρ / 2), (1, 2, false, ρ -> ρ / 10)),
    X² = field((1, 0, true, ρ -> ρ / 2), (1, 2, true, ρ -> -ρ / 10)),
    λ = field((1, 0, true, ρ -> ρ / 20)))
bases = (X¹ = basis, X² = basis, λ = basis)
spaces = (X¹ = first(regular_space(basis, c.X¹[end, :])),
    X² = first(regular_space(basis, c.X²[end, :])),
    λ = first(regular_space(basis)))
profiles = (Φ′ = ρ -> ρ, ι = ρ -> 1 - ρ^2 / 2, pressure = PrescribedPressure(ρ -> (1 - ρ^2) / 10))

eq = NestedEquilibrium(Cylindrical(), bases, spaces, ToroidalQuadrature(breaks, 5, 16, 9; nfp = 2);
    profiles...)
y = MHDEquilibria.unknowns(eq, c)
energy(eq, y)
```

## The map

The map is an `AbstractReferenceMap` of `CoordinateMaps`. It takes ``X^1``, ``X^2`` and ``\zeta`` to a point
in space: `Cylindrical()` for a torus, `StraightCylinder(L)` for a periodic cylinder, and a `GFrame` for the
frame along a closed curve. The coordinates ``(X^1, X^2, \zeta)`` must be right-handed, and the torus must
run in this orientation: see [Folded maps](fold.md).

The numbers in the map have the number type of the quadrature, as those of the bases do. For a problem in
`Float32`, write `StraightCylinder(3.0f0)`: the constructor refuses `StraightCylinder(3.0)`. `Cylindrical()` has no
numbers and fits to every type. A map with numbers in `Float16` is the exception: the constructor cannot tell it from
a map without numbers and accepts it, and the energy is then only as accurate as these numbers.

## Fields, bases and spaces

`bases` and `spaces` have one entry per field of the model, in any order. [`IdealMHD`](@ref) has the fields
`X¹`, `X²` and `λ`. The fields can have different bases. All bases and spaces have the number type of the
quadrature.

A space is an `AffineSpace` of `FunctionSpacesBase`: the coefficients ``c_0 + Ey`` that satisfy linear
conditions, with the unknowns ``y``. The vector of unknowns of the problem holds those of `X¹`, then those of
`X²`, then those of `λ`. Two functions change between unknowns and coefficients:

```@example problem
coefficients(eq, y).X¹ ≈ vec(c.X¹), MHDEquilibria.unknowns(eq, coefficients(eq, y)) ≈ y
```

## Two ways to fix the boundary

**In the space.** `regular_space(basis, boundary)` puts the values at ``\rho = 1`` into ``c_0``. They are no
unknowns, and no step of a minimiser changes them. The problem above does this.

**Among the unknowns.** `regular_space(basis)` leaves the values at ``\rho = 1`` free. A caller that wants
them fixed does not change them and leaves out their entries of the force. In return, these entries are
available: they are the derivatives of the energy in the boundary. For two or more radial cells, the boundary
value of a mode is the last unknown of its block:

```@example problem
space, blocks = regular_space(basis)
free = NestedEquilibrium(Cylindrical(), bases, (X¹ = space, X² = space, λ = space), eq.quadrature;
    profiles...)
z = MHDEquilibria.unknowns(free, c)
n = FunctionSpacesBase.nunknowns(space)
boundary = [last.(blocks); n .+ last.(blocks)]      # of X¹ and of X²
interior = setdiff(eachindex(z), boundary)

energy(free, z) ≈ energy(eq, y),
last(energy_and_force(free, z))[interior] ≈ last(energy_and_force(eq, y))
```

The stream function has no condition at the boundary in either way. Its mean on a surface does not enter the
energy, so the unknowns of the mode ``m = n = 0`` of ``\lambda`` have no force.

## Profiles

All profiles are functions of the surface label ``\rho``, and the problem stores their values at the radial
quadrature points in the number type of the quadrature. A profile that is not finite there throws an
`ArgumentError`.

| keyword | meaning |
|:--|:--|
| `Φ′` | ``\Phi'(\rho)``. The toroidal flux through the surface ``\rho`` is ``2\pi\Phi(\rho)``. |
| `pressure` | the pressure profile, such as [`PrescribedPressure`](@ref) |
| `ι` | the rotational transform ``\iota(\rho) = \chi'/\Phi'`` |
| `current` | the toroidal current inside the surface ``\rho`` |

For a field that is regular at the axis, ``\Phi'`` vanishes there like ``\rho``.

**Exactly one** of `ι` and `current` is given. With `ι`, the poloidal flux ``2\pi\chi`` follows from
``\chi' = \iota\Phi'``. With `current`, the flux ``\chi'`` is an unknown of the physical problem that depends on
the map. **This package stores the current and does not use it:** ``\chi'`` starts at zero, and the energy is that
for ``\chi' = 0``. A caller can set the vector:

```@example problem
given = NestedEquilibrium(Cylindrical(), bases, spaces, eq.quadrature;
    Φ′ = profiles.Φ′, pressure = profiles.pressure, current = ρ -> ρ^2)
before = energy(given, y)
given.χ′ .= eq.χ′
before < energy(given, y), energy(given, y) == energy(eq, y)
```

An evaluation changes nothing in the problem, so several tasks can use one problem at the same time. A caller
that sets `χ′` does this between evaluations.

## Units

The magnetic permeability is ``\mu_0 = 1``. Lengths have the unit of ``X^1``, ``X^2`` and the map. For a field in
tesla and a pressure in pascal, divide the field by ``\sqrt{\mu_0}``: give ``\Phi'/\sqrt{\mu_0}`` with ``\Phi'``
in weber. A current in ampere is multiplied by ``\sqrt{\mu_0}``, because ``\nabla\times\mathbf B = \mu_0\mathbf J``
becomes ``\nabla\times(\mathbf B/\sqrt{\mu_0}) = \sqrt{\mu_0}\,\mathbf J``. The energy is then in joule, for lengths in
metre.

## The quadrature

`ToroidalQuadrature(breaks, nρ, nθ, nζ; nfp)` takes `nρ` Gauss–Legendre points in each radial cell, and `nθ` and
`nζ` points in the angles, with ``\zeta`` on one field period. The breaks are those of the splines.
They run from 0 to 1 for the energy of the whole plasma; the constructor does not test these two ends.

The number of points is the choice of the caller. The energy density contains ``1/\mathcal J``, so no number of
points is exact. A start for splines of the degree ``d`` and modes up to ``M`` and ``N`` is

```math
n_\rho = d + 2, \qquad n_\theta = 4M + 1, \qquad n_\zeta = 4N + 1 .
```

It is a rule of thumb and no bound. Then increase the numbers until the energy does not change any more at
the accuracy that the application needs. For the torus of this page:

```@example problem
function with(points)
    quadrature = ToroidalQuadrature(breaks, points...; nfp = 2)
    problem = NestedEquilibrium(Cylindrical(), bases, spaces, quadrature; profiles...)
    return energy(problem, y)
end
reference = with((12, 64, 33))
[points => abs(with(points) / reference - 1) for points in ((3, 5, 3), (4, 7, 5), (5, 9, 5), (5, 17, 9))]
```

The cost grows with the product of the three numbers. A single point in ``\zeta`` is enough for an axisymmetric
torus in cylinder coordinates.

## Field periods

`nfp` of the quadrature is the number of equal parts of the torus of which one is integrated. The weights hold for
the full torus, so `energy` is always the energy of the full torus. This is right only if the fields and the map
repeat after each part, and the constructor tests it at the quadrature points:

- each basis is evaluated with one vector of coefficients at ``\zeta`` and at ``\zeta + 2\pi/n_\mathrm{fp}``;
- the metric of the map is compared at the same angles, in one point of the cross-section.

This is a sample with one tolerance and no proof. In `Float32` it can accept a map with a wrong period if the size of
the torus is far from 1. This was observed for a major radius of ``10^4`` and more, and for one of ``10^{-4}``. For a
small torus, choose the unit of length so that the size is near 1. For a large one another unit does not help: a
variation of the map that is small relative to the torus passes in every unit, such as a wave of ``10^{-5}`` on a major
radius of 1. `Float64` has a smaller tolerance and detects it.

Any divisor of the number of field periods is possible, and `nfp = 1` integrates over the full torus and is never
refused. The same torus with both choices:

```@example problem
full = NestedEquilibrium(Cylindrical(), bases, spaces, ToroidalQuadrature(breaks, 5, 16, 18); profiles...)
energy(full, y) ≈ energy(eq, y)
```

Three field periods do not fit to this basis:

```@example problem
try
    NestedEquilibrium(Cylindrical(), bases, spaces, ToroidalQuadrature(breaks, 5, 16, 9; nfp = 3); profiles...)
catch e
    showerror(stdout, e)
end
```

## Number types and cost

The package runs with every floating-point type that the bases and the map support; its tests use `Float32`,
`Float64` and `BigFloat`. A vector of unknowns needs a concrete real element type, such as that of the problem
or a dual number. An evaluation allocates the arrays of the values at all quadrature points.
