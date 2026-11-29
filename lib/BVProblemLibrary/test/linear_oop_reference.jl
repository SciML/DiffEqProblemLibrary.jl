using BVProblemLibrary: prob_bvp_linear_2_oop, prob_bvp_linear_3, prob_bvp_linear_3_oop
using BVProblemLibrary: prob_bvp_linear_8_oop, prob_bvp_linear_12_oop
using Test: @test, @testset

@testset "Problem 2 at nonunit parameter" begin
    p = 4
    prob = prob_bvp_linear_2_oop
    left, right = prob.tspan
    @test first(prob.f.analytic(nothing, p, left)) ≈ 1
    @test iszero(first(prob.f.analytic(nothing, p, right)))

    t = (left + right) / 2
    expected_derivative = -exp(t / p) / (p * expm1(1 / p))
    @test last(prob.f.analytic(nothing, p, t)) ≈ expected_derivative

    for large_p in (1.0e16, 1.0e17)
        @test prob.f.analytic(nothing, large_p, t) ≈ [0.5, -1.0]
    end
end

@testset "Problem 3 at nonunit parameter" begin
    p = 2
    # y(t) = cos(πt) has state [1, 0] and second derivative -π² at t = 0.
    u = [1.0, 0.0]
    du = similar(u)
    prob_bvp_linear_3.f(du, u, p, 0.0)
    @test du ≈ [0.0, -π^2]
    @test prob_bvp_linear_3_oop.f(u, p, 0.0) ≈ [0.0, -π^2]
end

@testset "Problem 8 at large parameter" begin
    @test prob_bvp_linear_8_oop.f.analytic(nothing, 1.0e17, 0.5) ≈ [1.5, 1.0]
end

@testset "Problem 12 at small parameter" begin
    left, right = prob_bvp_linear_12_oop.tspan
    @test prob_bvp_linear_12_oop.f.analytic(nothing, 1.0e-6, left) ≈ [-1.0, 0.0]
    @test prob_bvp_linear_12_oop.f.analytic(nothing, 1.0e-6, right) ≈ [0.0, 1000.0]
end
