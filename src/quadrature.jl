"""
    ToroidalQuadrature(breaks, nρ, nθ, nζ; nfp = 1)

A product quadrature for functions of ``(\\rho, \\theta, \\zeta)``: `nρ` Gauss–Legendre points in each cell
between two `breaks`, and the midpoints of `nθ` and `nζ` equal steps in the angles. The points in
``\\zeta`` lie on one of `nfp` field periods, ``0 < \\zeta < 2\\pi/n_\\mathrm{fp}``.

The weights are those of the integral over the **full torus** in
``\\mathrm d\\rho\\,\\mathrm d\\theta\\,\\mathrm d\\zeta``. They hold for an integrand that repeats after
one field period. [`NestedEquilibrium`](@ref) tests this for its bases and its map at a few points.

[`nodes`](@ref nodes(::ToroidalQuadrature)) gives the points, and
[`weights`](@ref weights(::ToroidalQuadrature)) one weight per radius. The number type is that of the
breaks; integers give `Float64`.

Throws an `ArgumentError` if the element type of the breaks is not a concrete real type, if the breaks are
not at least two finite and strictly increasing numbers, if the first break is negative, or if one of the
four integers is not positive.

```jldoctest
julia> using FunctionSpacesBase: nodes, weights

julia> Q = ToroidalQuadrature([0, 0.5, 1], 2, 8, 5; nfp = 3);

julia> map(length, nodes(Q))
(4, 8, 5)

julia> 8 * 5 * sum(weights(Q)) ≈ (2π)^2
true
```
"""
struct ToroidalQuadrature{T <: AbstractFloat}
    ρ::Vector{T}
    θ::Vector{T}
    ζ::Vector{T}
    w::Vector{T}        # the weight of a point depends on its radius only
    nfp::Int

    function ToroidalQuadrature(
            breaks::AbstractVector, nρ::Integer, nθ::Integer, nζ::Integer;
            nfp::Integer = 1)
        # `float(Real)` is `Float64`, so the element type itself is tested.
        S = eltype(breaks)
        isconcretetype(S) && S <: Real && float(S) <: AbstractFloat || throw(ArgumentError(
            "the breaks have the element type $S, which is not a concrete real type"))
        T = float(S)
        all(≥(1), (nρ, nθ, nζ, nfp)) || throw(ArgumentError(
            "the numbers of points and of field periods must be positive, not $((nρ, nθ, nζ, nfp))"))
        # A product of two counts can wrap in a small integer type.
        nρ, nθ, nζ, nfp = Int(nρ), Int(nθ), Int(nζ), Int(nfp)
        x = convert(Vector{T}, breaks)
        length(x) ≥ 2 && first(x) ≥ 0 && all(isfinite, x) && all(>(0), diff(x)) ||
            throw(ArgumentError("the breaks must be at least two finite, strictly increasing " *
                                "numbers, and the first one must not be negative"))
        rule = GaussLegendreQuadrature(T, nρ)
        cells = zip(x[1:(end - 1)], x[2:end])
        ρ = [a + (b - a) * t for t in nodes(rule), (a, b) in cells]
        w = [(b - a) * t for t in weights(rule), (a, b) in cells]
        midpoints(n, period) = [period * (2i - 1) / 2n for i in 1:n]
        turn = 2 * T(π)
        return new{T}(vec(ρ), midpoints(nθ, turn), midpoints(nζ, turn / nfp),
            vec(w) * (turn^2 / (nθ * nζ)), nfp)
    end
end

"""
    nodes(quadrature::ToroidalQuadrature)

The points as a tuple of three vectors, ``\\rho``, ``\\theta`` and ``\\zeta``. The quadrature points are all
combinations of their entries.
"""
nodes(Q::ToroidalQuadrature) = (Q.ρ, Q.θ, Q.ζ)

"""
    weights(quadrature::ToroidalQuadrature)

One weight per radius: all points on one surface have the same weight.
"""
weights(Q::ToroidalQuadrature) = Q.w
