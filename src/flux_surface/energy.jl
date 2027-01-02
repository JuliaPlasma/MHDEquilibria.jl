"""
    NestedEquilibrium(map, bases, spaces, quadrature;
        Φ′, pressure, ι | current, model = IdealMHD())

The discrete energy of nested flux surfaces ``\\mathbf x(\\rho, \\theta, \\zeta) = \\mathbf f(X^1, X^2, \\zeta)``
as a function of a vector of unknowns. [`energy`](@ref), [`energy_and_force`](@ref) and
[`hessian_product`](@ref) evaluate it.

- `map` is an `AbstractReferenceMap` of `CoordinateMaps`, the function ``\\mathbf f``.
- `bases` and `spaces` are named tuples with one basis and one `AffineSpace` for each field of the model:
  `X¹`, `X²` and `λ` for [`IdealMHD`](@ref). The order of the entries is free. A basis takes its points as a
  tuple of three vectors, and the space holds its boundary values and its conditions at the axis.
- `quadrature` is a [`ToroidalQuadrature`](@ref). Its breaks are those of the radial functions, because the
  Gauss points are exact only between two breaks.
- `Φ′` is the function ``\\Phi'(\\rho)``, the derivative of the toroidal flux over ``2\\pi``.
- `pressure` is a pressure profile, such as [`PrescribedPressure`](@ref).
- `ι` is the rotational transform as a function of ``\\rho``, and `current` the toroidal current. **Exactly
  one** of them is given.
- `model` is an [`AbstractNestedModel`](@ref).

With `ι`, the derivative ``\\chi'`` of the poloidal flux over ``2\\pi`` is ``\\iota\\Phi'``. With `current`, it
is zero, and nothing in this package changes it: the values of the current are stored and do not enter the
energy.

A problem `eq` has the properties `eq.spaces`, `eq.quadrature`, `eq.Φ′`, `eq.χ′` and `eq.current`. The
profiles are vectors with one value per radial quadrature point, and `eq.current` is `nothing` where ``\\iota``
is given. An evaluation reads `eq.χ′` and changes nothing in the problem.

Throws an `ArgumentError`

- if none or both of `ι` and `current` are given;
- if the names in `bases` or `spaces` are not those of the fields of the model, or if the first two fields of
  the model are not `X¹` and `X²` with their value and first derivatives;
- if a basis, a space or the map has another number type than the quadrature. A map without numbers of its own,
  such as `Cylindrical()`, fits to every type. A map with numbers in `Float16` is not refused, and its precision
  limits that of the energy;
- if a profile is not finite at a radial quadrature point;
- if the values of a basis or the metric of the map do not repeat after one field period of the quadrature, at
  the points where the constructor compares them.

Throws a `DimensionMismatch` if a basis and its space have different numbers of coefficients.
"""
struct NestedEquilibrium{T, M <: AbstractNestedModel, R <: AbstractReferenceMap, D,
    TT <: NamedTuple, ST <: NamedTuple, L <: FieldLayout, C <: Union{Nothing, Vector{T}}}
    model::M
    map::R
    data::Vector{D}         # the data of the map at each ζ
    tables::TT
    spaces::ST
    layout::L
    quadrature::ToroidalQuadrature{T}
    Φ′::Vector{T}
    χ′::Vector{T}
    p::Vector{T}
    current::C
end

function NestedEquilibrium(
        map::AbstractReferenceMap, bases::NamedTuple, spaces::NamedTuple,
        quadrature::ToroidalQuadrature{T}; Φ′, pressure, ι = nothing, current = nothing,
        model::AbstractNestedModel = IdealMHD()) where {T}
    isnothing(ι) == isnothing(current) &&
        throw(ArgumentError("give exactly one of the profiles ι and current"))
    operators = fields(model)
    names = keys(operators)
    names[1:min(2, end)] == (:X¹, :X²) && operators[1] == operators[2] == GEOMETRY ||
        throw(ArgumentError("the first two fields of the model are not X¹ and X² with the " *
                            "operators $GEOMETRY"))
    bases = in_order(bases, operators, "bases")
    spaces = in_order(spaces, operators, "spaces")
    for name in names
        b, S = bases[name], spaces[name]
        eltype(b) === eltype(S) === T || throw(ArgumentError(
            "the basis and the space of $name have the number types $(eltype(b)) and " *
            "$(eltype(S)), and the quadrature has $T"))
        ndofs(b) == ndofs(S) || throw(DimensionMismatch(
            "the basis of $name has $(ndofs(b)) functions, and its space has $(ndofs(S)) " *
            "coefficients"))
    end
    check_number_type(map, T)
    check_periods(map, bases, quadrature)

    ρ, _, ζ = nodes(quadrature)
    Φ = profile_values("Φ′", Φ′, ρ)
    χ = isnothing(ι) ? zero(Φ) : profile_values("ι", ι, ρ) .* Φ
    I = isnothing(current) ? nothing : profile_values("current", current, ρ)
    p = pressure_values(pressure, ρ)
    data = [CoordinateMaps.at(map, z) for z in ζ]
    tables = Base.map(b -> tabulate(b, nodes(quadrature)), bases)
    layout = FieldLayout(MultiFieldSpace(
        Base.map(S -> FieldSpace{T}((nunknowns(S),)), spaces)))
    return NestedEquilibrium(
        model, map, data, tables, spaces, layout, quadrature, Φ, χ, p, I)
end

# The entries of `given` in the order of the fields of `like`.
function in_order(given::NamedTuple, like::NamedTuple{names}, what) where {names}
    issetequal(keys(given), names) || throw(ArgumentError(
        "the $what have the names $(keys(given)), and the fields of the model are $names"))
    return NamedTuple{names}(given)
end

# A map has no common function for the number type of its data. At a point in `Float16`, the narrowest type,
# the derivative has the type of the data, or `Float16` if the map has no numbers of its own.
function check_number_type(map, ::Type{T}) where {T}
    x = one(Float16)
    S = eltype(CoordinateMaps.DF(map, CoordinateMaps.at(map, x), x, x / 2))
    S === T || S === Float16 ||
        throw(ArgumentError(
            "the map has the number type $S, and the quadrature has $T"))
    return nothing
end

# One field period of the quadrature stands for all of them only if the bases and the metric of the map
# repeat after it. The bases have no common function for their number of field periods, so the values
# decide.
function check_periods(map, bases, Q::ToroidalQuadrature{T}) where {T}
    Q.nfp == 1 && return nothing
    ρ, θ, ζ = nodes(Q)
    next = ζ .+ 2 * T(π) / Q.nfp
    repeats(a, b) = maximum(abs, a - b) ≤ sqrt(eps(T)) * maximum(abs, a)
    # The derivative in ζ, because all values of a mode can be zero at the points.
    operators = ((0, 0, 0), (0, 0, 1))
    for (name, basis) in pairs(bases)
        c = T[cos(T(k) + T(k)^2 / 7) for k in 1:ndofs(basis)]       # no symmetry, and no zero
        here, there = Base.map((ζ, next)) do z
            table = tabulate(basis, (ρ, θ, z))
            stack(eval_and_derivs!(
                Base.map(_ -> Array{T}(undef, size(table)), operators), table, c, operators))
        end
        repeats(here, there) || throw(ArgumentError(
            "the basis of $name does not repeat after one field period, 1/$(Q.nfp) of the torus"))
    end
    metric(z) = CoordinateMaps.g♭(map, CoordinateMaps.at(map, z), one(T), one(T) / 2)
    all(repeats(metric(a), metric(b)) for (a, b) in zip(ζ, next)) || throw(ArgumentError(
        "the map does not repeat after one field period, 1/$(Q.nfp) of the torus"))
    return nothing
end

"""
    FunctionSpacesBase.nunknowns(eq::NestedEquilibrium)

The length of a vector of unknowns: the sum of the numbers of unknowns of the spaces.
"""
nunknowns(eq::NestedEquilibrium) = length(eq.layout)

# The parts of a vector of unknowns that belong to the fields.
function parts(eq, y)
    isconcretetype(eltype(y)) && eltype(y) <: Real || throw(ArgumentError(
        "the unknowns have the element type $(eltype(y)), which is not a concrete real type"))
    names = keys(eq.spaces)
    return NamedTuple{names}(map(name -> field_view(y, eq.layout, name), names))
end

"""
    coefficients(eq::NestedEquilibrium, y)

The coefficients of all fields that belong to the unknowns `y`, as a named tuple of vectors in the order of
the fields of the model.

Throws an `ArgumentError` if the element type of `y` is not a concrete real type, and a `DimensionMismatch`
if `y` does not have the length `nunknowns(eq)`. A `NaN` passes to the result.
"""
function coefficients(eq::NestedEquilibrium, y::AbstractVector)
    map(FunctionSpacesBase.extend, eq.spaces, parts(eq, y))
end

"""
    MHDEquilibria.unknowns(eq::NestedEquilibrium, c)

The unknowns that belong to the coefficients `c`, a named tuple with one array per field in any order.

If the coefficients satisfy the conditions of the spaces, this inverts
[`coefficients`](@ref coefficients(::NestedEquilibrium, ::AbstractVector)). For other coefficients it gives
the unknowns of the nearest ones that do.
"""
function unknowns(eq::NestedEquilibrium, c::NamedTuple)
    ordered = in_order(c, eq.spaces, "coefficients")
    return vcat(map((S, a) -> FunctionSpacesBase.coordinates(S, vec(a)),
        values(eq.spaces), values(ordered))...)
end

# The vector q at all quadrature points, for the coefficients `c` of the fields.
function states(eq, c)
    u = map(eq.tables, fields(eq.model), c) do table, operators, a
        arrays = map(_ -> Array{eltype(a)}(undef, size(table)), operators)
        eval_and_derivs!(arrays, table, a, operators)
    end
    return SVector.(foldl((a, b) -> (a..., b...), values(u))...)
end

# The transpose of `states` and of the map from the unknowns to the coefficients.
function pullback(eq, u)
    operators = values(fields(eq.model))
    offsets = Base.front(cumsum((0, map(length, operators)...)))
    g = map(operators, offsets, values(eq.tables), values(eq.spaces)) do ops, l, table, S
        v = ntuple(k -> getindex.(u, l + k), length(ops))
        c̄ = assemble_dual!(zeros(eltype(eltype(u)), ndofs(table)), table, v, ops)
        FunctionSpacesBase.restrict(S, c̄)
    end
    return vcat(g...)
end

# `f(I, data, r)` at the quadrature point with the indices I, times the weight.
function weighted(f::F, eq) where {F}
    ρ, θ, ζ = nodes(eq.quadrature)
    w = weights(eq.quadrature)
    return map(CartesianIndices((length(ρ), length(θ), length(ζ)))) do I
        i = I[1]
        w[i] * f(I, eq.data[I[3]], (; ρ = ρ[i], Φ′ = eq.Φ′[i], χ′ = eq.χ′[i], p = eq.p[i]))
    end
end

# 𝒥/ρ at the quadrature points: 𝒥 itself vanishes at the axis.
function relative_jacobian(eq, q)
    ρ = first(nodes(eq.quadrature))
    return map(I -> kinematics(eq.map, eq.data[I[3]], q[I])[3] / ρ[I[1]], CartesianIndices(q))
end

"""
    low, high = MHDEquilibria.jacobian_extrema(eq::NestedEquilibrium, y)

The smallest and the largest value of ``\\mathcal J/\\rho`` at the quadrature points. The Jacobian ``\\mathcal J``
vanishes at the axis, and the quotient does not where the map is regular.

Both are positive for a valid map. **Nothing is known between the quadrature points:** a map can fold there
while `low` is positive.
"""
function jacobian_extrema(eq::NestedEquilibrium, y::AbstractVector)
    return extrema(relative_jacobian(eq, states(eq, coefficients(eq, y))))
end

# Whether 𝒥/ρ is not positive at a point, up to round-off. A `NaN` is no fold: it passes to the results.
function folds(eq::NestedEquilibrium{T}, q) where {T}
    low, high = extrema(relative_jacobian(eq, q))
    return low ≤ 100 * eps(T) * max(abs(low), abs(high)) && !any(u -> any(isnan, u), q)
end

total(eq, q) = sum(weighted((I, data, r) -> density(eq.model, q[I], eq.map, data, r), eq))

force(eq, q, data, r) = ForwardDiff.gradient(q -> density(eq.model, q, eq.map, data, r), q)

"""
    energy(eq::NestedEquilibrium, y)

The energy on the full torus for the unknowns `y`, the quadrature of the
[`MHDEquilibria.density`](@ref) of the model.

The energy is `Inf` where the map folds or is left-handed: where the smallest ``\\mathcal J/\\rho`` at the
quadrature points is at most `100 * eps` times the largest ``|\\mathcal J/\\rho|``. See
[`MHDEquilibria.jacobian_extrema`](@ref).

Throws an `ArgumentError` if the element type of `y` is not a concrete real type, and a `DimensionMismatch`
if `y` does not have the length `nunknowns(eq)`. A `NaN` in `y` gives `NaN`.
"""
function energy(eq::NestedEquilibrium, y::AbstractVector)
    q = states(eq, coefficients(eq, y))
    return folds(eq, q) ? eltype(eltype(q))(Inf) : total(eq, q)
end

"""
    W, g = energy_and_force(eq::NestedEquilibrium, y)

The [`energy`](@ref) `W` and its gradient `g` in the unknowns. The gradient is exact for the discrete energy.
It points uphill: a step that lowers the energy goes along `-g`.

Where the map folds or is left-handed, `W` is `Inf` and `g` is `nothing`. The errors are those of
[`energy`](@ref), and a `NaN` in `y` gives `NaN` in both results.
"""
function energy_and_force(eq::NestedEquilibrium, y::AbstractVector)
    q = states(eq, coefficients(eq, y))
    folds(eq, q) && return eltype(eltype(q))(Inf), nothing
    return total(eq, q),
    pullback(eq, weighted((I, data, r) -> force(eq, q[I], data, r), eq))
end

"""
    hessian_product(eq::NestedEquilibrium, y, v)

The product of the second derivative of the [`energy`](@ref) at `y` with the vector `v`, without a matrix.

Throws a `DomainError` where the map folds or is left-handed, because the energy has no second derivative
there. `v` has the same conditions as `y`, and the other errors are those of [`energy`](@ref).
"""
function hessian_product(eq::NestedEquilibrium, y::AbstractVector, v::AbstractVector)
    δq = states(eq, map(FunctionSpacesBase.embed, eq.spaces, parts(eq, v)))
    q = states(eq, coefficients(eq, y))
    folds(eq, q) && throw(DomainError(extrema(relative_jacobian(eq, q)),
        "the map folds or is left-handed: the smallest 𝒥/ρ at the quadrature points is not " *
        "positive, and the energy has no second derivative"))
    u = weighted(eq) do I, data, r
        ForwardDiff.derivative(t -> force(eq, q[I] + t * δq[I], data, r), zero(r.ρ))
    end
    return pullback(eq, u)
end
