- **The energy of nested flux surfaces, its force and its Hessian–vector product.** `NestedEquilibrium`
  joins a reference map of `CoordinateMaps`, one basis and one `AffineSpace` per field, a quadrature and the
  profiles. `energy`, `energy_and_force` and `hessian_product` evaluate the discrete energy of ideal MHD with
  a prescribed pressure on the full torus. Exactly one of the rotational transform and the toroidal current is
  given; the current is stored and does not enter the energy yet.
- **A folded or left-handed map has the energy `Inf` and no force.** `hessian_product` throws a `DomainError`
  there. `MHDEquilibria.jacobian_extrema` gives the smallest and the largest `𝒥/ρ` at the quadrature points.
- **`ToroidalQuadrature`, a product quadrature on one field period.** It has Gauss–Legendre points in each
  radial cell, midpoints in the angles and the weights of the full torus. The constructor of a problem compares
  the bases and the metric of the map at a few points one field period apart, and refuses those that differ there.
- **Models and pressure profiles of other packages.** A subtype of `AbstractNestedModel` with methods of
  `MHDEquilibria.fields` and `MHDEquilibria.density` is a model, and a type with a method of
  `MHDEquilibria.pressure` is a pressure profile.
- **The package requires Julia 1.13.** `CoordinateMaps` and `FunctionSpacesBase` come from their repositories
  through `[sources]`.
