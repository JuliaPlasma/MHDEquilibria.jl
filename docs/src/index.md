# MHDEquilibria

```@docs
MHDEquilibria
```

An equilibrium with nested flux surfaces is a map of a solid torus whose surfaces of constant radius are the
flux surfaces. It makes the energy ``\int |\mathbf B|^2/2 - p\,\mathrm dV`` stationary. This package evaluates
the discrete energy, its gradient in the unknowns (the *force*) and the product of its second derivative
with a vector. It has no solver: a minimiser takes these three functions.

Three things come from other packages and enter by their interfaces only:

- **the bases** of the fields, such as the splines times Fourier functions of `SpectralBases`;
- **the conditions** at the axis and at the boundary, as an `AffineSpace` of `FunctionSpacesBase`;
- **the map** from the coordinates of a cross-section to space, a reference map of `CoordinateMaps`.

The manual starts with a [first example](manual/first_example.md). It then describes
[the problem and its arguments](manual/problem.md), [what happens where a map folds](manual/fold.md),
[how a package adds a model or a pressure](manual/extending.md) and [the conventions](manual/conventions.md).

The mathematical half derives what the code evaluates: [the coordinates and the field](mathematics/field.md),
[the energy and its derivatives](mathematics/energy.md), [the quadrature](mathematics/quadrature.md) and
[the sign of the Jacobian](mathematics/jacobian.md).

The [reference](reference.md) holds the docstrings of all public names.
