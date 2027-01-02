using CoordinateMaps, FunctionSpacesBase, MHDEquilibria, Test

include("helpers/tori.jl")

function problem(T; given...)
    first(ellipse(T, Cylindrical(), 2, 0.5, 0.5; given = (; PROFILES..., given...)))
end

@testset "pressure" begin
    @test MHDEquilibria.pressure(PrescribedPressure(ρ -> 1 - ρ^2), 0.5) == 0.75
end

@testset "a profile that is not finite, $bad" for bad in (NaN, Inf, -Inf)
    # Bad at the last points only, so that a test of the first value does not see it.
    f = ρ -> ρ < 0.9 ? 1.0 : bad
    @test_throws r"^ArgumentError: the profile Φ′ is not finite" problem(Float64; Φ′ = f)
    @test_throws r"^ArgumentError: the profile ι is not finite" problem(Float64; ι = f)
    @test_throws r"^ArgumentError: the profile current is not finite" problem(
        Float64; ι = nothing, current = f)
    @test_throws r"^ArgumentError: the profile pressure is not finite" problem(
        Float64; pressure = PrescribedPressure(f))
end

@testset "the number type is that of the quadrature, $T" for T in (Float32, Float64, BigFloat)
    eq = problem(T; Φ′ = ρ -> 2, ι = ρ -> 3, pressure = PrescribedPressure(ρ -> 0))
    @test eq.Φ′ isa Vector{T} && all(==(2), eq.Φ′)
    @test eq.χ′ isa Vector{T} && all(==(6), eq.χ′)
    eq = problem(T; ι = nothing, current = ρ -> 4)
    @test eq.χ′ isa Vector{T} && all(iszero, eq.χ′)
    @test eq.current isa Vector{T} && all(==(4), eq.current)
end
