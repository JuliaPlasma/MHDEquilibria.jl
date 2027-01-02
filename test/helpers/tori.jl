# Tori and cylinders with coefficients that are exact up to round-off. A test file includes this file and
# loads the packages of the line below itself.
using CoordinateMaps, FunctionSpacesBase, LinearAlgebra, MHDEquilibria, SpectralBases

relative(a, b) = Float64(norm(a - b) / norm(b))

"A vector without a symmetry and without a zero."
wave(::Type{T}, n, s) where {T} = T[cos(T(s) * k + T(k)^2 / 7) for k in 1:n]

"""
The coefficients of ``offset + \\sum a_{mn} r_m f_{mn}`` with ``r_0 = 1`` and ``r_m = ρ`` for ``m > 0``.
`amplitudes` maps `(m, n * nfp, sine)` to ``a_{mn}``. The coefficients of the function ρ are the nodes of the
splines.
"""
function linear(b::SplineFourierBasis{T}, amplitudes; offset = 0) where {T}
    C = zeros(T, nbasis(b))
    for (k, mode) in enumerate(modes(b))
        m, n = mode.k[1], -mode.k[2]
        radial = m == 0 ? one.(nodes(b.radial)) : nodes(b.radial)
        C[:, k] = T(get(amplitudes, (m, n, mode.sine), 0)) .* radial
        (m, n, mode.sine) == (0, 0, false) && (C[:, k] .= offset)
    end
    return C
end

const PROFILES = (; Φ′ = ρ -> ρ / 2, ι = ρ -> (1 + ρ^2) / 3,
    pressure = PrescribedPressure(ρ -> (1 - ρ^2) / 8))

"A problem with a fixed boundary, and its unknowns. The modes of the shape are those of `linear`."
function torus(::Type{T}, map; offset, x¹, x², λ = Dict(), nfp = 1, mmax = 2, N = 1,
        breaks = T[0, 1 / 2, 1], points = (5, 16, 8), quadrature_nfp = nfp, given = PROFILES,
        model = IdealMHD()) where {T}
    b = SplineFourierBasis(breaks, 3, DoubleFourierBasis{T}(mmax, N; nfp))
    c = (X¹ = linear(b, x¹; offset), X² = linear(b, x²), λ = linear(b, λ))
    spaces = (X¹ = first(regular_space(b, c.X¹[end, :])),
        X² = first(regular_space(b, c.X²[end, :])), λ = first(regular_space(b)))
    Q = ToroidalQuadrature(breaks, points...; nfp = quadrature_nfp)
    eq = NestedEquilibrium(map, (X¹ = b, X² = b, λ = b), spaces, Q; model, given...)
    return eq, MHDEquilibria.unknowns(eq, c)
end

"An elliptic torus without λ: the semi-axes are `a` and `b`, and `offset` is the value of X¹ on the axis."
function ellipse(T, map, offset, a, b; kwargs...)
    torus(T, map; offset, x¹ = Dict((1, 0, false) => a),
        x² = Dict((1, 0, true) => b), kwargs...)
end

"Two field periods, sine and cosine parts of every field, and every sort of derivative."
function shaped(T, map, offset; kwargs...)
    torus(T, map; offset, nfp = 2, points = (5, 16, 9),
        x¹ = Dict((1, 0, false) => 0.5, (1, 2, false) => 0.1, (1, 2, true) => 0.03),
        x² = Dict((1, 0, true) => 0.6, (1, 2, true) => -0.1, (1, 2, false) => 0.02),
        λ = Dict((1, 0, true) => 0.1, (1, 2, false) => 0.07), kwargs...)
end

"""
The circle of the radius `R` as a G-frame with the radial and the vertical direction. It turns as the
cylindrical map does, and `bump` adds a wave with `nfp` periods to its radius.
"""
function circle(::Type{T}, R, nfp, bump = 0) where {T}
    n = 7
    ζ = [2 * T(π) * (2j - 1) / (2n * nfp) for j in 1:n]
    turn = [z + 2 * T(π) * k / nfp for z in ζ, k in 0:(nfp - 1)]
    N = stack(z -> [cos(z), -sin(z), zero(T)], vec(turn))
    axis = stack(z -> (T(R) + T(bump) * cos(nfp * z)) * [cos(z), -sin(z), zero(T)], vec(turn))
    return GFrame(ζ, axis, N, stack(_ -> T[0, 0, 1], vec(turn)), nfp)
end

"Three maps that repeat after half of the torus, each with a value of X¹ on the axis."
function maps(T)
    (("cylinder", StraightCylinder(T(3)), 0), ("cylindrical", Cylindrical(), 2),
        ("frame", circle(T, 2, 2, 1 // 10), 0))
end
