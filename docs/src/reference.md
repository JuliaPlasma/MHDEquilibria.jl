# Reference

The names with the prefix `MHDEquilibria.` are public and not exported.

## The problem

```@docs
NestedEquilibrium
ToroidalQuadrature
MHDEquilibria.nodes(::ToroidalQuadrature)
MHDEquilibria.weights(::ToroidalQuadrature)
```

## Evaluation

```@docs
energy
energy_and_force
hessian_product
MHDEquilibria.jacobian_extrema
```

## Unknowns and coefficients

`coefficients` and `nunknowns` are functions of `FunctionSpacesBase`, which exports the first one.

```@docs
MHDEquilibria.coefficients(::NestedEquilibrium, ::AbstractVector)
MHDEquilibria.unknowns
MHDEquilibria.nunknowns(::NestedEquilibrium)
```

## Pressure profiles

```@docs
PrescribedPressure
MHDEquilibria.pressure
```

## Models

```@docs
AbstractNestedModel
IdealMHD
MHDEquilibria.fields
MHDEquilibria.density
MHDEquilibria.kinematics
```
