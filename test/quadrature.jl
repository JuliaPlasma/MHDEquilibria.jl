using FunctionSpacesBase: nodes, weights
using MHDEquilibria
using Test

@testset "exactness on the full torus, $T" for T in (Float32, Float64, BigFloat)
    Q = ToroidalQuadrature(T[0, 1 // 4, 1], 3, 6, 5; nfp = 4)
    ρ, θ, ζ = nodes(Q)
    @test all(x -> x isa Vector{T}, (ρ, θ, ζ, weights(Q)))
    @test map(length, (ρ, θ, ζ, weights(Q))) == (6, 6, 5, 6)
    integral(f) = sum(weights(Q)[i] * f(ρ[i], t, z) for i in eachindex(ρ), t in θ, z in ζ)
    exact = (2 * T(π))^2 / 6
    # Three points per cell are exact up to the degree 5, and n angles up to the mode n - 1.
    @test integral((r, t, z) -> r^5 * (1 + cos(5t) + sin(4 * 4z))) ≈ exact rtol = 100eps(T)
    @test !isapprox(integral((r, t, z) -> 7r^6 / 6), exact; rtol = 1e-4)
    @test integral((r, t, z) -> r^5 * cos(6t)) ≈ -exact rtol = 100eps(T)
    @test integral((r, t, z) -> r^5 * cos(4 * 5z)) ≈ -exact rtol = 100eps(T)
end

@testset "the points, $T" for T in (Float32, Float64, BigFloat)
    ρ, θ, ζ = nodes(ToroidalQuadrature(T[1 // 2, 1, 3], 2, 6, 5; nfp = 4))
    # The Gauss points of two points per cell, in both cells of different widths.
    d = 1 / (2 * sqrt(T(3)))
    @test ρ ≈ T[3 // 4 - d / 2, 3 // 4 + d / 2, 2 - 2d, 2 + 2d] rtol = 8eps(T)
    @test θ ≈ [T(π) * (2i - 1) / 6 for i in 1:6] rtol = 8eps(T)
    @test ζ ≈ [T(π) * (2i - 1) / 20 for i in 1:5] rtol = 8eps(T)
end

@testset "breaks that are refused" begin
    short = ([0.0], Float64[])
    unordered = ([0.0, 1.0, 1.0], [0.0, 1.0, 0.5])
    outside = ([0.0, NaN], [0.0, Inf], [-1.0, 1.0])
    for breaks in (short..., unordered..., outside...)
        @test_throws r"^ArgumentError: the breaks must be" ToroidalQuadrature(breaks, 2, 4, 4)
    end
    for breaks in (Real[0, 1.0], Any[0.0, 1.0], [0.0, 1.0 + 0im])
        @test_throws r"^ArgumentError: the breaks have the element type" ToroidalQuadrature(
            breaks, 2, 4, 4)
    end
end

@testset "numbers that are refused" begin
    for k in 1:4, bad in (0, -1)

        n = ntuple(i -> i == k ? bad : 2, 4)
        @test_throws r"^ArgumentError: the numbers of points and of field periods" ToroidalQuadrature(
            [0.0, 1.0], n[1:3]...; nfp = n[4])
    end
end

@testset "counts of a small integer type, $S" for S in (Int8, UInt8, Int32)
    # The product 100 * 64 does not fit into 8 bits.
    counts = (3, 100, 64)
    Q = ToroidalQuadrature([0.0, 0.5, 1.0], S.(counts)...; nfp = S(5))
    reference = ToroidalQuadrature([0.0, 0.5, 1.0], counts...; nfp = 5)
    @test nodes(Q) == nodes(reference)
    @test weights(Q) == weights(reference)
    @test 100 * 64 * sum(weights(Q)) ≈ (2π)^2
end

@testset "integer breaks" begin
    @test ToroidalQuadrature([0, 1], 2, 4, 4) isa ToroidalQuadrature{Float64}
    @test nodes(ToroidalQuadrature([0, 1], 2, 4, 4)) ==
          nodes(ToroidalQuadrature([0.0, 1.0], 2, 4, 4))
end
