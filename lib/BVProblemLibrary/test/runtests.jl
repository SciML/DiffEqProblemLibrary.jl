using Pkg
using BVProblemLibrary
using DiffEqBase: ODEProblem, build_solution
using SafeTestsets, Test

const TEST_GROUP = get(ENV, "GROUP", "All")

function activate_qa_env()
    Pkg.activate(joinpath(@__DIR__, "qa"))
    Pkg.develop(Pkg.PackageSpec(path = dirname(@__DIR__)))
    return Pkg.instantiate()
end

# The Core test is simply that all of the examples build (load the module).
if TEST_GROUP == "Core" || TEST_GROUP == "All"
    @time @testset "Load Tests" begin
        @test BVProblemLibrary isa Module
    end

    @testset "Elastica" begin
        prob = elastica
        @test length(prob.u0) == 4
        @test first(prob.u0) == 0.1
        @test prob.p == [-10.0, 0.0]

        u = copy(prob.u0)
        u[1] = π / 6
        u[2] = 0.25
        du = fill!(similar(prob.u0), NaN)
        @test begin
            prob.f(du, u, prob.p, first(prob.tspan))
            du ≈ [0.25, -5.0, sqrt(3) / 2, 0.5]
        end
        @test begin
            fill!(du, NaN)
            prob.f(du, u, [-10.0, 4.0], first(prob.tspan))
            du ≈ [0.25, -5.0 - 2 * sqrt(3), sqrt(3) / 2, 0.5]
        end

        u_a = [0.1, 0.2, 0.3, 0.4]
        u_b = [0.5, 0.6, 0.7, 0.8]
        times = [2.0, 2.5, 3.0]
        ode_prob = ODEProblem(prob.f.f, prob.u0, (first(times), last(times)), prob.p)
        sol = build_solution(ode_prob, nothing, times, [u_a, prob.u0, u_b])
        @test prob.f.bcresid_prototype === nothing
        residual = fill!(similar(prob.u0), NaN)
        @test begin
            prob.f.bc(residual, sol, prob.p, sol.t)
            residual == [0.3, 0.4, 0.8, 0.6]
        end
    end
end

# Quality assurance: no undefined exports, stale dependencies, etc.
if TEST_GROUP == "QA" || TEST_GROUP == "All"
    activate_qa_env()
    @time @safetestset "Aqua" include("qa/qa.jl")
end
