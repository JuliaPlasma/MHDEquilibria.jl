# MHDEquilibria

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaPlasma.github.io/MHDEquilibria.jl/dev/)
[![Build Status](https://github.com/JuliaPlasma/MHDEquilibria.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaPlasma/MHDEquilibria.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Documentation](https://github.com/JuliaPlasma/MHDEquilibria.jl/actions/workflows/Documenter.yml/badge.svg?branch=main)](https://github.com/JuliaPlasma/MHDEquilibria.jl/actions/workflows/Documenter.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JuliaPlasma/MHDEquilibria.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaPlasma/MHDEquilibria.jl)

Magnetohydrodynamic equilibria in three dimensions in Julia: the energy of nested flux surfaces, its
force and its Hessian–vector product.

- `NestedEquilibrium`: the discrete energy of ideal MHD with a prescribed pressure, for any reference map of
  [CoordinateMaps](https://github.com/JuliaDEC/CoordinateMaps.jl) and any basis with the interface of
  [FunctionSpacesBase](https://github.com/JuliaDEC/FunctionSpacesBase.jl), such as those of
  [SpectralBases](https://github.com/JuliaDEC/SpectralBases.jl).
- `energy`, `energy_and_force` and `hessian_product`: the energy, its gradient in the unknowns, and the
  product of its second derivative with a vector. A folded map has the energy `Inf` and no force.
- `ToroidalQuadrature`: Gauss–Legendre points in the radius and midpoints in the angles, on one field period.
- `AbstractNestedModel`: a model of another package needs its fields and one energy density.

The package has no solver. The [documentation](https://JuliaPlasma.github.io/MHDEquilibria.jl/dev/) starts
with an example that computes the energy and the force of a torus, and derives the mathematics of the
methods.

The package requires Julia 1.13. It is under construction and is not registered.
