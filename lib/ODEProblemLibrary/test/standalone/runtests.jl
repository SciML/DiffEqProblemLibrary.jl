using ModelingToolkit: ODEProblem
using ModelingToolkit.Symbolics: diff2term
import OrdinaryDiffEqNonlinearSolve # Enables the mass-matrix solver's nonlinear initialization.
using OrdinaryDiffEqRosenbrock: Rodas5P
using OrdinaryDiffEqRosenbrock.SciMLBase: successful_retcode
using OrdinaryDiffEqTsit5: Tsit5, solve
using SymbolicIndexingInterface: variable_index
using Test

@testset "Standalone examples" begin
    src = joinpath(@__DIR__, "..", "..", "src")

    @testset "Enright–Pryce" begin
        examples = Module(:EnrightPryceExamples)
        Base.include(examples, joinpath(src, "enright_pryce.jl"))

        @testset "NF1 forcing" begin
            prob = examples.nf1prob
            indices = [variable_index(prob.f.sys, v) for v in examples.y[1:2]]
            @test prob.f(prob.u0, prob.p, 0.75)[indices] == [0.0, 1.0]
            @test prob.f(prob.u0, prob.p, 1.25)[indices] == [0.0, -1.0]

            with_tgrad = ODEProblem{false}(prob.f.sys, examples.y[1:2] .=> 0.0, prob.tspan; tgrad = true)
            @test with_tgrad.f.tgrad(with_tgrad.u0, with_tgrad.p, 0.75) == [0.0, 0.0]
            @test with_tgrad.f.tgrad(with_tgrad.u0, with_tgrad.p, 1.25) == [0.0, 0.0]
        end

        @testset "NC5 initial acceleration" begin
            prob = examples.nc5prob
            du = prob.f(prob.u0, prob.p, first(prob.tspan))
            velocities = diff2term.(first.(vec(examples.y0′)))
            acceleration = [du[variable_index(examples.nc5sys, v)] for v in velocities]

            # Inertial Newtonian accelerations minus the Sun's acceleration,
            # calculated independently from the published C5 initial positions and masses.
            reference = [
                -0.08199352101507891 -0.025492805665643742 -0.004555636470139172 0.00314619177995651 0.001000665967106789
                -0.08019118427187293 -0.02291720203573386 -0.0059184147537744095 -0.00026045289660826327 -0.001545410283195206
                -0.03239921762000388 -0.008373139365033144 -0.002527210420061689 -0.0001873268586033629 -0.0008243937227819001
            ]
            @test acceleration ≈ vec(reference) rtol = 1.0e-12
        end

        @testset "NF4 reference solution" begin
            prob = examples.nf4prob
            @test prob.u0 == [1.0]
            @test prob.tspan == (0.0, 20.0)
            @test only(prob.f([1 / 21], prob.p, 10.0)) ≈ -2 / 21 - 600 / 101
            @test only(prob.f([1 / 21], prob.p, 10.25)) ≈ -2 / 21

            with_jac = ODEProblem{false}(prob.f.sys, [examples.y[1] => 1.0], prob.tspan; jac = true)
            @test only(with_jac.f.jac(with_jac.u0, with_jac.p, 9.0)) == 0
            @test only(with_jac.f.jac(with_jac.u0, with_jac.p, 11.0)) == -2

            sol = solve(prob, Tsit5(); tstops = [10.0], abstol = 1.0e-16, reltol = 1.0e-10)
            @test only(sol(10.0)) ≈ 1 / 21 rtol = 1.0e-7
            @test sol.t[end] == 20.0
            @test only(sol.u[end]) ≈ exp(-20) / 21 rtol = 3.0e-6
        end

        @testset "NF5 RHS at integer times" begin
            prob = examples.nf5prob
            state = [2.0]
            # The terms cancel in pairs at t = 10. The sums at t = 1 and t = 19
            # have opposite signs and the same magnitude.
            edge_rhs = only(state) * (4 / 3) * sum(cbrt, 1:18) / sum(i -> i^(4 / 3), 1:19)
            for (t, reference) in ((1.0, -edge_rhs), (10.0, 0.0), (19.0, edge_rhs))
                rhs = only(prob.f(state, prob.p, t))
                @test isfinite(rhs)
                @test rhs ≈ reference atol = 1.0e-14
            end
        end
    end

    @testset "Slider-crank" begin
        examples = Module(:SliderCrankExample)
        Base.include(examples, joinpath(src, "m.jl"))
        prob = examples.someprob
        @test length(prob.u0) == 13
        @test prob.tspan == (0.0, 0.1)
        @test maximum(abs, prob[examples.PLC]) < 1.0e-10

        sol = solve(prob, Rodas5P(); abstol = 1.0e-10, reltol = 1.0e-10, saveat = [0.0, 0.05, 0.1])
        @test successful_retcode(sol)
        @test sol.t == [0.0, 0.05, 0.1]
        @test all(r -> maximum(abs, r) < 1.0e-10, sol[examples.PLC])

        # Endpoint values from SOLUT in the IVP Test Set's crank.f.
        reference = (
            examples.ϕ₂ => -0.331173498825626,
            examples.x₃ => 0.169737332842786,
            examples.q₁ => 0.1893192899613509e-3,
            examples.q₂ => 0.2375751249879174e-4,
            examples.q₃ => -0.5323896770569702e-5,
            examples.q₄ => -0.8363313279112129e-5,
            examples.λ₁ => -62.32935833287916,
            examples.λ₂ => -163.7920993367306,
            examples.λ₃ => 25.29857947066878,
        )
        for (var, expected) in reference
            @test sol[var][end] ≈ expected rtol = 1.0e-5
        end
    end

    @testset "ROBER DAE" begin
        examples = Module(:RoberDAEExample)
        Base.include(examples, joinpath(src, "rober_dae.jl"))
        prob = examples.roberprob
        sol = solve(prob, Rodas5P(); abstol = 1.0e-8, reltol = 1.0e-8, save_everystep = false)
        @test successful_retcode(sol)
        @test sol.t[end] == 1.0e5
        @test sol[examples.y₁][end] ≈ 0.017865921 rtol = 1.0e-6
    end

    @testset "Andrews' squeezing mechanism" begin
        examples = Module(:AndrewsExample)
        Base.include(examples, joinpath(src, "andrews_mechanism.jl"))
        prob = examples.andrewsprob
        sol = solve(prob, Rodas5P(); abstol = 1.0e-8, reltol = 1.0e-8, save_everystep = false)
        @test successful_retcode(sol)
        @test sol.t[end] == 0.03
        @test sol[examples.p1][end] ≈ 15.81077119629904 rtol = 1.0e-5
    end

    @testset "Thermal fluid pipe" begin
        examples = Module(:ThermalFluidExample)
        Base.include(examples, joinpath(src, "thermal_fluid.jl"))
        prob = examples.thermalprob
        @test length(prob.u0) == 40
        sol = solve(prob, Rodas5P(); abstol = 1.0e-6, reltol = 1.0e-6, saveat = 100)
        @test successful_retcode(sol)
        @test sol.t[end] == 19 * 3600.0
        @test sol[examples.thermalsys.pipe.outlet.T][end] ≈ 66.38244 atol = 1.0e-3
    end
end
