using Pkg
using ODEProblemLibrary
using SafeTestsets, Test

const TEST_GROUP = get(ENV, "GROUP", "All")

function activate_qa_env()
    Pkg.activate(joinpath(@__DIR__, "qa"))
    Pkg.develop(Pkg.PackageSpec(path = dirname(@__DIR__)))
    return Pkg.instantiate()
end

if TEST_GROUP == "Core" || TEST_GROUP == "All"
    @time @testset "Load Tests" begin
        @test ODEProblemLibrary isa Module
    end
    @time @safetestset "Filament" include("filament.jl")

    # Give the child process its own dependency versions and a writable project.
    standalone = joinpath(@__DIR__, "standalone")
    script = joinpath(standalone, "runtests.jl")
    @time mktempdir() do project
        cp(joinpath(standalone, "Project.toml"), joinpath(project, "Project.toml"))
        run(`$(Base.julia_cmd()) --startup-file=no --project=$project -e 'using Pkg; Pkg.instantiate(); include(only(ARGS))' $script`)
    end
end

# Quality assurance: no undefined exports, stale dependencies, etc.
if TEST_GROUP == "QA" || TEST_GROUP == "All"
    activate_qa_env()
    @time @safetestset "Aqua" include("qa/qa.jl")
end
