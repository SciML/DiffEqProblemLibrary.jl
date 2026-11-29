using Pkg
using BVProblemLibrary
using SafeTestsets, Test

const TEST_GROUP = get(ENV, "GROUP", "All")

function activate_qa_env()
    Pkg.activate(joinpath(@__DIR__, "qa"))
    Pkg.develop(Pkg.PackageSpec(path = dirname(@__DIR__)))
    return Pkg.instantiate()
end

if TEST_GROUP == "Core" || TEST_GROUP == "All"
    # Check that all of the examples build (load the module).
    @time @testset "Load Tests" begin
        @test BVProblemLibrary isa Module
    end
    @time @safetestset "Out-of-place linear BVP" include("linear_oop_convergence.jl")
    @time @safetestset "Linear BVP analytical references" include("linear_oop_reference.jl")
    @time @safetestset "Linear BVP callback parity" include("linear_oop_callbacks.jl")
end

# Quality assurance: no undefined exports, stale dependencies, etc.
if TEST_GROUP == "QA" || TEST_GROUP == "All"
    activate_qa_env()
    @time @safetestset "Aqua" include("qa/qa.jl")
end
