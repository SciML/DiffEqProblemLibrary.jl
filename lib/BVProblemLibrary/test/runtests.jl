using Pkg
using BVProblemLibrary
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
end

# Quality assurance: no undefined exports, stale dependencies, etc.
if TEST_GROUP == "QA" || TEST_GROUP == "All"
    activate_qa_env()
    @time @safetestset "Aqua" include("qa/qa.jl")
end
