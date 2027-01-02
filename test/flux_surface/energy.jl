using CoordinateMaps, ForwardDiff, FunctionSpacesBase, LinearAlgebra, MHDEquilibria,
      SpectralBases,
      Test
using FunctionSpacesBase: nunknowns
using MHDEquilibria: jacobian_extrema, unknowns

include("../helpers/tori.jl")

# ------------------------------------------------------------------------------------------ models
"Ideal MHD with a fourth field μ and the term μ²ρ/2."
struct WithPotential <: AbstractNestedModel end
function MHDEquilibria.fields(::WithPotential)
    (; MHDEquilibria.fields(IdealMHD())..., μ = ((0, 0, 0),))
end
function MHDEquilibria.density(::WithPotential, q, map, data, r)
    return MHDEquilibria.density(IdealMHD(), q, map, data, r) + q[11]^2 * r.ρ / 2
end

"Ideal MHD with an error of 1e-6 in the metric element g_θθ: the control of the tests of the derivatives."
struct WrongMetric <: AbstractNestedModel end
MHDEquilibria.fields(::WrongMetric) = MHDEquilibria.fields(IdealMHD())
function MHDEquilibria.density(::WrongMetric, q, map, data, r)
    e_θ, _, 𝒥 = MHDEquilibria.kinematics(map, data, q)
    wrong = (r.χ′ - r.Φ′ * q[10])^2 * dot(e_θ, e_θ) / 2𝒥
    return MHDEquilibria.density(IdealMHD(), q, map, data, r) + wrong / 10^6
end

"A model whose fields are given by the test."
struct Misfit{F} <: AbstractNestedModel
    fields::F
end
MHDEquilibria.fields(model::Misfit) = model.fields

# ------------------------------------------------------------------------------------------ values
@testset "closed form of a circular torus, $T" for T in (Float32, Float64, BigFloat)
    R, a = T(2), T(0.5)
    points = T == BigFloat ? 200 : 64
    eq, y = ellipse(T, Cylindrical(), R, a, a; mmax = 1, N = 0, points = (12, points, 1))
    # The integrals over θ of R + aρ cosθ and of its inverse are elementary; Gauss does the one over ρ.
    Φ′, ι, p = PROFILES.Φ′, PROFILES.ι, PROFILES.pressure.p
    integrand(ρ) = Φ′(ρ)^2 * R / (2a^2 * ρ) - p(ρ) * a^2 * ρ * R +
                   (ι(ρ) * Φ′(ρ))^2 * ρ / (2sqrt(R^2 - a^2 * ρ^2))
    Q = ToroidalQuadrature(T[0, 1], 40, 1, 1)
    exact = sum(weights(Q) .* integrand.(nodes(Q)[1]))
    @test energy(eq, y) isa T
    @test relative(energy(eq, y), exact) ≤ (T == BigFloat ? 1e-25 : 200eps(T))
end

@testset "closed form of a circular cylinder, $T" for T in (Float32, Float64, BigFloat)
    a, h = T(0.5), T(3) / (2 * T(π))
    eq, y = ellipse(T, StraightCylinder(T(3)), 0, a, a)
    # ∫ hΦ′²/(2a²ρ) + ρχ′²/2h - p h a² ρ dρ, a polynomial in ρ, by hand
    exact = (2 * T(π))^2 * (h / (16a^2) + T(17) / (24 * 72h) - h * a^2 / 32)
    @test relative(energy(eq, y), exact) ≤ 200eps(T)
end

@testset "one geometry in two maps, $T" for T in (Float32, Float64)
    shape = (;
        N = 3, points = (5, 16, 15), x¹ = Dict((1, 0, false) => 0.5, (1, 3, false) => 0.1),
        x² = Dict((1, 0, true) => 0.6, (1, 3, true) => -0.1),
        λ = Dict((1, 0, true) => 0.1, (1, 3, true) => 0.07))
    W₁, g₁ = energy_and_force(torus(T, Cylindrical(); offset = 2, shape...)...)
    W₂, g₂ = energy_and_force(torus(T, circle(T, 2, 3); offset = 0, shape...)...)
    @test relative(W₁, W₂) ≤ 200eps(T)
    @test relative(g₁, g₂) ≤ 2000eps(T)
end

# The metric of the frame depends on ζ, and that of the cylindrical map does not. The wave of the axis is in
# the frame for the first problem, and in X¹ for the second one.
@testset "a map whose metric depends on ζ, $T" for T in (Float32, Float64)
    _, frame, offset = maps(T)[3]
    eq, y = shaped(T, frame, offset)
    wave_in_X¹ = Dict((0, 2, false) => 0.1, (1, 0, false) => 0.5, (1, 2, false) => 0.1,
        (1, 2, true) => 0.03)
    other, z = shaped(T, Cylindrical(), 2; x¹ = wave_in_X¹)
    @test relative(energy(eq, y), energy(other, z)) ≤ 200eps(T)
    @test relative([jacobian_extrema(eq, y)...], [jacobian_extrema(other, z)...]) ≤
          200eps(T)
end

@testset "one field period and the full torus, $T" for T in (Float32, Float64)
    shape = (x¹ = Dict((1, 0, false) => 0.5, (1, 2, false) => 0.1),
        x² = Dict((1, 0, true) => 0.6, (1, 2, true) => -0.1), λ = Dict((1, 2, true) => 0.1))
    period = torus(
        T, Cylindrical(); offset = 2, nfp = 2, N = 1, points = (5, 16, 9), shape...)
    full = torus(
        T, Cylindrical(); offset = 2, nfp = 1, N = 2, points = (5, 16, 18), shape...)
    @test relative(energy(period...), energy(full...)) ≤ 200eps(T)
end

# ------------------------------------------------------------------------------------- derivatives
const CASES = [[(T, i) for T in (Float32, Float64) for i in 1:3]; (BigFloat, 2)]

@testset "force and Hessian–vector product, $(maps(T)[i][1]), $T" for (T, i) in CASES
    _, map, offset = maps(T)[i]
    # A small problem is enough for the slow arithmetic of BigFloat.
    size = T == BigFloat ? (; mmax = 1, points = (2, 6, 5)) : (;)
    eq, y = shaped(T, map, offset; size...)
    gradient(y) = ForwardDiff.gradient(y -> energy(eq, y), y)
    W, g = energy_and_force(eq, y)
    @test W == energy(eq, y)
    @test g isa Vector{T} && length(g) == nunknowns(eq) == length(y)
    @test relative(g, gradient(y)) ≤ 1000eps(T)
    @test norm(g) > 0.01

    v, w = wave(T, length(y), 1 // 2), wave(T, length(y), 17 // 10)
    Hv = hessian_product(eq, y, v)
    @test Hv isa Vector{T}
    @test relative(Hv, ForwardDiff.derivative(t -> gradient(y + t * v), zero(T))) ≤
          2000eps(T)
    @test abs(dot(w, Hv) - dot(v, hessian_product(eq, y, w))) ≤
          2000eps(T) * norm(w) * norm(Hv)
end

@testset "control: an error in the metric" begin
    eq, y = shaped(Float64, Cylindrical(), 2)
    wrong, _ = shaped(Float64, Cylindrical(), 2; model = WrongMetric())
    g = last(energy_and_force(eq, y))
    @test relative(g, ForwardDiff.gradient(y -> energy(wrong, y), y)) > 1000eps()
    @test relative(last(energy_and_force(wrong, y)),
        ForwardDiff.gradient(y -> energy(wrong, y), y)) ≤ 1000eps()
end

@testset "a model of another package" begin
    eq, y = shaped(Float64, Cylindrical(), 2)
    b = SplineFourierBasis([0.0, 0.5, 1.0], 3, DoubleFourierBasis(2, 1; nfp = 2))
    S = first(regular_space(b))
    four = NestedEquilibrium(
        Cylindrical(), (X¹ = b, X² = b, λ = b, μ = b), (; eq.spaces..., μ = S),
        eq.quadrature; model = WithPotential(), PROFILES...)
    # For μ = 3 + ρ cosθ, the integral of μ²ρ/2 over the torus is (2π)² (9/4 + 1/16).
    μ = linear(b, Dict((1, 0, false) => 1); offset = 3)
    exact = 37 * Float64(π)^2 / 4
    added = energy(four, unknowns(four, (; coefficients(eq, y)..., μ))) - energy(eq, y)
    @test relative(added, exact) ≤ 1000eps()
    z = [y; wave(Float64, nunknowns(S), 1 // 5)]
    gradient(z) = ForwardDiff.gradient(z -> energy(four, z), z)
    g = last(energy_and_force(four, z))
    @test relative(g, gradient(z)) ≤ 1000eps()
    v = wave(Float64, length(z), 1 // 2)
    exact = ForwardDiff.derivative(t -> gradient(z + t * v), 0.0)
    @test relative(hessian_product(four, z, v), exact) ≤ 2000eps()
end

# -------------------------------------------------------------------------------------------- fold
@testset "fold, left-handed and flat maps, $T" for T in (Float32, Float64, BigFloat)
    for (name, x²) in (("fold", Dict((1, 0, true) => 0.6, (2, 0, true) => 1.2)),
        ("left-handed", Dict((1, 0, true) => -0.6)), ("flat", Dict()))
        @testset "$name" begin
            eq, y = torus(T, Cylindrical(); offset = 2, x¹ = Dict((1, 0, false) => 0.5), x²)
            low, high = jacobian_extrema(eq, y)
            @test low ≤ 0
            @test (high > 0) == (name == "fold")
            @test energy(eq, y) isa T && energy(eq, y) == Inf
            W, g = energy_and_force(eq, y)
            @test W isa T && W == Inf && g === nothing
            @test_throws r"^DomainError with .*\nthe map folds or is left-handed" hessian_product(
                eq, y, y)
        end
    end
    eq, y = ellipse(T, Cylindrical(), 2, 0.5, 0.5)
    # 𝒥/ρ = a²(R + aρ cosθ), at the largest radius and the angles that are nearest to 0 and π
    ρ, θ, _ = nodes(eq.quadrature)
    low, high = jacobian_extrema(eq, y)
    @test low ≈ (2 - ρ[end] * cos(θ[1]) / 2) / 4 rtol = 200eps(T)
    @test high ≈ (2 + ρ[end] * cos(θ[1]) / 2) / 4 rtol = 200eps(T)
end

@testset "the size of the torus, $T, $scale" for T in (Float32, Float64),
    scale in (1e-3, 1e3)

    eq, y = ellipse(T, Cylindrical(), 2scale, scale / 2, scale / 2)
    @test isfinite(energy(eq, y))
    @test last(energy_and_force(eq, y)) isa Vector{T}
end

@testset "the bound of the test for a fold, $T" for T in (Float32, Float64)
    # 𝒥/ρ = a²(R + aρ cosθ). This R makes the smallest value δ/2 times the largest, up to δ².
    ρ, θ, _ = nodes(ToroidalQuadrature([0, 0.5, 1], 5, 16, 8))
    thin(δ) = ellipse(T, Cylindrical(), (1 + δ) * ρ[end] * cos(θ[1]) / 2, 0.5, 0.5)
    inside, outside = thin(50eps(T)), thin(5000eps(T))
    low, high = jacobian_extrema(inside...)
    @test 0 < low < 100eps(T) * high
    @test energy(inside...) == Inf
    low, high = jacobian_extrema(outside...)
    @test low > 100eps(T) * high
    @test isfinite(energy(outside...))
end

@testset "a thin first cell" begin
    # In Float32 the smallest 𝒥 is 3e-8, less than 100 eps times the largest; 𝒥/ρ is 0.5.
    eq, y = ellipse(Float32, Cylindrical(), 2, 0.5, 0.5; mmax = 1, N = 0,
        breaks = Float32[0, 1e-6, 1], points = (4, 8, 1))
    @test isfinite(energy(eq, y))
end

# ------------------------------------------------------------------------------- the constructor
angular(M, N, nfp; kwargs...) = DoubleFourierBasis(M, N; nfp, kwargs...)
spline(breaks, angular) = SplineFourierBasis(breaks, 3, angular)
const BASIS = spline([0.0, 1.0], angular(1, 1, 2))
const SPACE = first(regular_space(BASIS))
const SINGLE = spline(Float32[0, 1], DoubleFourierBasis{Float32}(1, 1; nfp = 2))
const QUADRATURE = ToroidalQuadrature([0.0, 1.0], 4, 8, 5; nfp = 2)
const GIVEN = (; Φ′ = ρ -> ρ, pressure = PrescribedPressure(ρ -> 0))
all_fields(x) = (X¹ = x, X² = x, λ = x)
function make(; map = Cylindrical(), bases = all_fields(BASIS), spaces = all_fields(SPACE),
        quadrature = QUADRATURE, kwargs...)
    return NestedEquilibrium(map, bases, spaces, quadrature; GIVEN..., kwargs...)
end

@testset "exactly one of ι and the current" begin
    @test_throws r"^ArgumentError: give exactly one" make()
    @test_throws r"^ArgumentError: give exactly one" make(; ι = ρ -> 1, current = ρ -> 1)
    ρ = nodes(QUADRATURE)[1]
    eq = make(; current = ρ -> ρ^2)
    @test all(iszero, eq.χ′) && eq.current ≈ ρ .^ 2
    eq = make(; ι = ρ -> 2 + ρ)
    @test eq.χ′ ≈ (2 .+ ρ) .* ρ && eq.current === nothing
end

@testset "χ′ is a vector that a caller can set" begin
    eq, y = shaped(Float64, Cylindrical(), 2)
    given = (; Φ′ = PROFILES.Φ′, pressure = PROFILES.pressure, current = ρ -> ρ)
    other, _ = shaped(Float64, Cylindrical(), 2; given)
    @test energy(other, y) < energy(eq, y)
    other.χ′ .= eq.χ′
    @test energy(other, y) == energy(eq, y)
end

@testset "names of the fields" begin
    for bad in ((X¹ = BASIS, X² = BASIS), (; all_fields(BASIS)..., μ = BASIS),
        (X¹ = BASIS, X² = BASIS, μ = BASIS))
        @test_throws r"^ArgumentError: the bases have the names" make(; ι = one, bases = bad)
    end
    bad = (X¹ = SPACE, X² = SPACE, μ = SPACE)
    @test_throws r"^ArgumentError: the spaces have the names" make(; ι = one, spaces = bad)
    eq = make(; ι = one)
    @test_throws r"^ArgumentError: the coefficients have the names" unknowns(eq, (;
        X¹ = zeros(4)))
end

@testset "the order of the named tuples" begin
    y = wave(Float64, 3nunknowns(SPACE), 1 // 3)
    eq = make(; ι = one)
    turned = make(; ι = one, bases = (λ = BASIS, X¹ = BASIS, X² = BASIS),
        spaces = (X² = SPACE, λ = SPACE, X¹ = SPACE))
    c = coefficients(eq, y)
    @test keys(c) == (:X¹, :X², :λ)
    @test coefficients(turned, y) == c
    @test energy(turned, y) === energy(eq, y)
    @test unknowns(eq, c) ≈ y rtol = 1e-14
    @test unknowns(eq, (; c.λ, c.X², c.X¹)) == unknowns(eq, c)
    @test unknowns(eq, map(a -> reshape(a, nbasis(BASIS)), c)) == unknowns(eq, c)
end

@testset "different bases for the fields" begin
    b = spline([0.0, 1.0], angular(2, 0, 2))
    S = first(regular_space(b))
    eq = make(; ι = one, bases = (; all_fields(BASIS)..., λ = b), spaces = (;
        all_fields(SPACE)..., λ = S))
    y = unknowns(eq,
        (X¹ = linear(BASIS, Dict((1, 0, false) => 0.5); offset = 2),
            X² = linear(BASIS, Dict((1, 0, true) => 0.6)), λ = linear(b, Dict((
                1, 0, true) => 0.1))))
    @test length(y) == nunknowns(eq) == 2nunknowns(SPACE) + nunknowns(S)
    g = last(energy_and_force(eq, y))
    @test relative(g, ForwardDiff.gradient(y -> energy(eq, y), y)) ≤ 1000eps()
end

@testset "the first two fields of a model" begin
    G = MHDEquilibria.fields(IdealMHD()).X¹
    for fields in ((X¹ = G,), (X² = G, X¹ = G), (X¹ = G, λ = G), (X¹ = G, X² = G[1:3]),
        (X¹ = G[[1, 3, 2, 4]], X² = G))
        given = map(_ -> BASIS, fields), map(_ -> SPACE, fields)
        @test_throws r"^ArgumentError: the first two fields of the model" make(;
            ι = one, model = Misfit(fields), bases = given[1], spaces = given[2])
    end
end

@testset "number types and sizes" begin
    message = r"^ArgumentError: the basis and the space of λ have the number types"
    S = first(regular_space(SINGLE))
    @test_throws message make(; ι = one, bases = (; all_fields(BASIS)..., λ = SINGLE))
    @test_throws message make(; ι = one, spaces = (; all_fields(SPACE)..., λ = S))
    @test_throws message make(; ι = one, bases = (; all_fields(BASIS)..., λ = SINGLE),
        spaces = (; all_fields(SPACE)..., λ = S))
    other = spline([0.0, 1.0], angular(2, 1, 2))
    @test_throws r"^DimensionMismatch: the basis of λ has" make(;
        ι = one, bases = (; all_fields(BASIS)..., λ = other))
end

@testset "the number type of the map, $T" for T in (Float32, Float64, BigFloat)
    b = SplineFourierBasis(T[0, 1], 3, DoubleFourierBasis{T}(1, 1; nfp = 2))
    given = (;
        ι = one, bases = all_fields(b), spaces = all_fields(first(regular_space(b))),
        quadrature = ToroidalQuadrature(T[0, 1], 4, 8, 5; nfp = 2))
    @test make(; given...) isa NestedEquilibrium{T}
    for S in (Float32, Float64, BigFloat), i in (1, 3)

        map = maps(S)[i][2]
        if S == T
            @test make(; given..., map) isa NestedEquilibrium{T}
        else
            @test_throws r"^ArgumentError: the map has the number type" make(; given..., map)
        end
    end
end

@testset "field periods" begin
    quadrature(nfp, nζ = 5) = ToroidalQuadrature([0.0, 1.0], 4, 8, nζ; nfp)
    @test_throws r"^ArgumentError: the basis of X¹ does not repeat" make(;
        ι = one, quadrature = quadrature(3))
    b = spline([0.0, 1.0], angular(1, 1, 1))
    @test_throws r"^ArgumentError: the basis of λ does not repeat" make(;
        ι = one, bases = (; all_fields(BASIS)..., λ = b))
    @test_throws r"^ArgumentError: the map does not repeat" make(;
        ι = one, map = circle(Float64, 2, 5, 0.1))
    @test make(; ι = one, map = circle(Float64, 2, 2, 0.1)) isa NestedEquilibrium
    @test make(; ι = one, quadrature = quadrature(1, 9)) isa NestedEquilibrium

    # With one point in ζ, a single mode is zero at all points, up to round-off. Its derivative is not.
    for (nfp, parity, fits) in ((2, :sine, true), (1, :cosine, false))
        b = spline([0.0, 1.0], angular(0, 1, nfp; parity))
        S = first(regular_space(b))
        given = (; ι = one, quadrature = quadrature(2, 1),
            bases = (; all_fields(BASIS)..., λ = b), spaces = (;
                all_fields(SPACE)..., λ = S))
        if fits
            @test make(; given...) isa NestedEquilibrium
        else
            @test_throws r"^ArgumentError: the basis of λ does not repeat" make(; given...)
        end
    end
end

# --------------------------------------------------------------------------------- the unknowns
@testset "unknowns that are refused" begin
    eq, y = shaped(Float64, Cylindrical(), 2)
    functions = (
        z -> energy(eq, z), z -> energy_and_force(eq, z), z -> coefficients(eq, z),
        z -> jacobian_extrema(eq, z), z -> hessian_product(eq, z, y), z -> hessian_product(eq, y, z))
    for f in functions
        @test_throws r"^DimensionMismatch: .* the vector has the length" f(y[2:end])
        @test_throws r"^DimensionMismatch: .* the vector has the length" f([y; 0.0])
        for S in (Real, Any, ComplexF64)
            @test_throws r"^ArgumentError: the unknowns have the element type" f(Vector{S}(y))
        end
    end
end

@testset "integer unknowns, $T" for T in (Float32, Float64, BigFloat)
    size = T == BigFloat ? (; mmax = 1, points = (2, 6, 5)) : (;)
    eq, y = shaped(T, Cylindrical(), 2; size...)
    k, x = ones(Int, length(y)), ones(T, length(y))
    @test all(c -> c isa Vector{T}, coefficients(eq, k))
    @test coefficients(eq, k) == coefficients(eq, x)
    @test energy(eq, k) isa T && first(energy_and_force(eq, k)) isa T
    @test hessian_product(eq, y, k) isa Vector{T}
    @test hessian_product(eq, y, k) == hessian_product(eq, y, x)
end

@testset "unknowns of another precision" begin
    eq, y = shaped(Float32, Cylindrical(), 2)
    W, g = energy_and_force(eq, Float64.(y))
    @test W isa Float64 && g isa Vector{Float64}
    @test W ≈ energy(eq, y) rtol = 100eps(Float32)
    @test hessian_product(eq, y, Float64.(y)) isa Vector{Float64}
end

@testset "NaN passes" begin
    eq, y = shaped(Float64, Cylindrical(), 2)
    folded, z = torus(Float64, Cylindrical(); offset = 2, x¹ = Dict((1, 0, false) => 0.5),
        x² = Dict((1, 0, true) => -0.6))
    # An unknown of each field. On the folded map a NaN of λ does not reach 𝒥.
    for (problem, x) in ((eq, y), (folded, z)), k in (3, length(x) ÷ 2, length(x))

        bad = copy(x)
        bad[k] = NaN
        @test isnan(energy(problem, bad))
        W, g = energy_and_force(problem, bad)
        @test isnan(W) && any(isnan, g)
        @test any(isnan, hessian_product(problem, bad, x))
    end
    bad = copy(y)
    bad[3] = NaN
    @test any(isnan, hessian_product(eq, y, bad))
end

# ------------------------------------------------------------------------- state, tasks and types
@testset "an evaluation changes nothing" begin
    eq, y = shaped(Float64, Cylindrical(), 2)
    v = wave(Float64, length(y), 1 // 2)
    state(eq) = (eq.Φ′, eq.χ′, nodes(eq.quadrature)..., weights(eq.quadrature),
        (S.c₀ for S in eq.spaces)..., (S.E for S in eq.spaces)...)
    before = map(copy, (state(eq)..., y, v))
    results() = (energy(eq, y), energy_and_force(eq, y), hessian_product(eq, y, v))
    first_results = results()
    @test (state(eq)..., y, v) == before
    @test results() == first_results
end

@testset "tasks" begin
    eq, y = shaped(Float64, Cylindrical(), 2)
    reference = energy_and_force(eq, y)
    @test all(==(reference), fetch.([Threads.@spawn energy_and_force(eq, y) for _ in 1:4]))
end

@testset "inferred types" begin
    eq, y = shaped(Float64, Cylindrical(), 2)
    @test (@inferred energy(eq, y)) isa Float64
    @test (@inferred hessian_product(eq, y, y)) isa Vector{Float64}
    @test (@inferred unknowns(eq, coefficients(eq, y))) isa Vector{Float64}
    Allowed = Tuple{Float64, Union{Nothing, Vector{Float64}}}
    @test only(Base.return_types(energy_and_force, typeof((eq, y)))) <: Allowed
end
