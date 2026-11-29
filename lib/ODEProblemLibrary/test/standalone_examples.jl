using OrdinaryDiffEqTsit5: Tsit5, solve
using Test

@testset "Standalone examples" begin
    src = joinpath(@__DIR__, "..", "src")

    @testset "Enright–Pryce" begin
        examples = Module(:EnrightPryceExamples)
        Base.include(examples, joinpath(src, "enright_pryce.jl"))

        @testset "NF1 forcing" begin
            prob = examples.nf1prob
            @test prob.f(prob.u0, prob.p, 0.75) == [0.0, 1.0]
            @test prob.f(prob.u0, prob.p, 1.25) == [0.0, -1.0]
        end

        @testset "NF4 reference solution" begin
            prob = examples.nf4prob
            @test prob.u0 == [1.0]
            @test prob.tspan == (0.0, 20.0)
            @test only(prob.f([1 / 21], prob.p, 10.0)) ≈ -2 / 21 - 600 / 101
            @test only(prob.f([1 / 21], prob.p, 10.25)) ≈ -2 / 21

            sol = solve(prob, Tsit5(); tstops = [10.0], abstol = 1e-16, reltol = 1e-10)
            @test only(sol(10.0)) ≈ 1 / 21 rtol = 1e-7
            @test sol.t[end] == 20.0
            @test only(sol.u[end]) ≈ exp(-20) / 21 rtol = 3e-6
        end
    end

    @testset "Slider-crank" begin
        examples = Module(:SliderCrankExample)
        Base.include(examples, joinpath(src, "m.jl"))
        @test length(examples.someprob.u0) == 13
    end
end
