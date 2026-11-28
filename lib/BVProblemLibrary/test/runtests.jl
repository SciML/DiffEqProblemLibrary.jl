# The test is simply that all of the examples build!
using BVProblemLibrary

# Check that there are no undefined exports, stale dependencies, etc.
# Ambiguity checks are disabled since tests fail due to ambiguities
# in dependencies
using Aqua
Aqua.test_all(BVProblemLibrary; ambiguities = false)

using Test

@testset "Elastica" begin
    prob = elastica
    @test length(prob.u0) == 4
    @test prob.p == [-10.0, 0.0]

    u = copy(prob.u0)
    u[1] = π / 6
    u[2] = 0.25
    du = fill!(similar(prob.u0), NaN)
    @test begin
        prob.f(du, u, prob.p, first(prob.tspan))
        du ≈ [0.25, -5.0, sqrt(3) / 2, 0.5]
    end

    endpoints = [[0.1, 0.2, 0.3, 0.4], [0.5, 0.6, 0.7, 0.8]]
    residual = fill!(similar(prob.u0), NaN)
    @test begin
        prob.f.bc(residual, endpoints, prob.p, prob.tspan)
        residual == [0.8, 0.6, 0.3, 0.4]
    end
end
