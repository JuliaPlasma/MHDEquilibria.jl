"""
Magnetohydrodynamic equilibria in three dimensions in Julia: the energy of nested flux surfaces, its
force and its Hessian–vector product.

The package exports the types [`NestedEquilibrium`](@ref), [`ToroidalQuadrature`](@ref),
[`PrescribedPressure`](@ref), [`AbstractNestedModel`](@ref) and [`IdealMHD`](@ref), and the functions
[`energy`](@ref), [`energy_and_force`](@ref) and [`hessian_product`](@ref).
"""
module MHDEquilibria

using CoordinateMaps: CoordinateMaps, AbstractReferenceMap
using ForwardDiff: ForwardDiff
using FunctionSpacesBase: FunctionSpacesBase, FieldLayout, FieldSpace, MultiFieldSpace,
                          assemble_dual!, eval_and_derivs!, field_view, ndofs, tabulate
using LinearAlgebra: cross, dot
using QuadratureRules: GaussLegendreQuadrature
using StaticArrays: SVector
import FunctionSpacesBase: coefficients, nodes, nunknowns, weights

export AbstractNestedModel, IdealMHD, PrescribedPressure, ToroidalQuadrature,
       NestedEquilibrium
export energy, energy_and_force, hessian_product
public fields, density, kinematics, pressure, unknowns, jacobian_extrema

include("quadrature.jl")
include("profiles.jl")
include("flux_surface/density.jl")
include("flux_surface/energy.jl")

end
