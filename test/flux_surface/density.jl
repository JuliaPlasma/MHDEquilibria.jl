using CoordinateMaps, ForwardDiff, LinearAlgebra, MHDEquilibria, StaticArrays, Test

include("../helpers/tori.jl")

# A point where no entry of q and no profile is zero, and no two are equal up to the sign.
const Z = 7 // 10
function point(T, offset)
    SVector{10, T}(offset + 0.33, 0.5, -0.2, 0.1, 0.25, 0.3, 0.6, -0.15, 0.12, 0.22)
end
surface(T) = (; ρ = T(0.55), Φ′ = T(0.4), χ′ = T(0.35), p = T(0.7))
function ℓ(map, q)
    MHDEquilibria.density(IdealMHD(), q, map, CoordinateMaps.at(map, eltype(q)(Z)),
        surface(eltype(q)))
end

"The derivative of the position in (ρ, θ, ζ), with a map to first order in the three variables."
function tangents(map, q::SVector{10, T}) where {T}
    X(u) = SVector(q[1] + dot(q[2:4], u), q[5] + dot(q[6:8], u), T(Z) + u[3])
    x(u) = CoordinateMaps.to_cartesian(map, X(u))
    return ForwardDiff.jacobian(x, zero(SVector{3, T}))
end

@testset "tangents and Jacobian, $(maps(T)[i][1]), $T" for T in (Float32, Float64, BigFloat),
    i in 1:3

    _, map, offset = maps(T)[i]
    q = point(T, offset)
    e_θ, e_ζ, 𝒥 = MHDEquilibria.kinematics(map, CoordinateMaps.at(map, T(Z)), q)
    F = tangents(map, q)
    @test relative(e_θ, F[:, 2]) ≤ 100eps(T)
    @test relative(e_ζ, F[:, 3]) ≤ 100eps(T)
    @test relative(𝒥, det(F)) ≤ 100eps(T)
end

# B = ∇Φ × ∇(θ + λ) - ∇χ × ∇ζ shares no formula with the density.
@testset "the field from the fluxes, $(maps(T)[i][1]), $T" for T in (Float32, Float64, BigFloat),
    i in 1:3

    _, map, offset = maps(T)[i]
    q, r = point(T, offset), surface(T)
    F = tangents(map, q)
    ∇ρ, ∇θ, ∇ζ = eachrow(inv(F))
    B = cross(r.Φ′ * ∇ρ, (1 + q[9]) * ∇θ + q[10] * ∇ζ) - cross(r.χ′ * ∇ρ, ∇ζ)
    @test ℓ(map, q) isa T
    @test relative(ℓ(map, q), (dot(B, B) / 2 - r.p) * det(F)) ≤ 200eps(T)
end

# The reference has the error h² = 1e-38 and the round-off 2⁻²⁵⁶/h² = 1e-39.
@testset "derivatives against differences, $(maps(T)[i][1]), $T" for T in (Float32, Float64),
    i in 1:3

    _, map, offset = maps(T)[i]
    _, exact_map, _ = maps(BigFloat)[i]
    q = point(T, offset)
    r, r_big = surface(T), Base.map(big, surface(T))
    f(q) = MHDEquilibria.density(IdealMHD(), q, map, CoordinateMaps.at(map, T(Z)), r)
    data = CoordinateMaps.at(exact_map, big(T(Z)))
    F(q) = MHDEquilibria.density(IdealMHD(), q, exact_map, data, r_big)
    Q, h = big.(q), big(10.0)^-19
    e(k) = SVector{10, BigFloat}(h * (k == j) for j in 1:10)
    g = [(F(Q + e(k)) - F(Q - e(k))) / 2h for k in 1:10]
    H = [(F(Q + e(k) + e(j)) - F(Q + e(k) - e(j)) - F(Q - e(k) + e(j)) +
          F(Q - e(k) - e(j))) /
         4h^2 for k in 1:10, j in 1:10]
    @test relative(ForwardDiff.gradient(f, q), g) < 200eps(T)
    @test relative(ForwardDiff.hessian(f, q), H) < 1000eps(T)
end
