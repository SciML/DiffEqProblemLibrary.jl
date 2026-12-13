using Pkg
using SafeTestsets, Test
using SciMLTesting

const GROUP = current_group()
const LIB_DIR = joinpath(dirname(@__DIR__), "lib")

function activate_qa_env()
    qa_dir = joinpath(@__DIR__, "qa")
    return activate_group_env(qa_dir; parent = dirname(@__DIR__))
end

# The root umbrella package's own test: it re-exports each sublibrary, so the test
# is that the whole thing builds with no implicit or stale explicit imports. The old
# runtests.jl ran this body for GROUP=All, GROUP=Core, and GROUP=QA alike, so it is
# wired as the `qa` body, listed in `all`, and reached for GROUP=Core via an umbrella.
function qa_group()
    activate_qa_env()
    return @time @safetestset "ExplicitImports" include("qa/qa.jl")
end

function core_group()
    return @testset "Local jump library resolution" begin
        project = Base.active_project()
        root = dirname(@__DIR__)
        jump_path = joinpath(LIB_DIR, "JumpProblemLibrary")
        mktempdir() do env
            try
                Pkg.activate(env)
                Pkg.develop([Pkg.PackageSpec(path = root), Pkg.PackageSpec(path = jump_path)])
                jump = only(pkg for pkg in values(Pkg.dependencies()) if pkg.name == "JumpProblemLibrary")
                @test jump.source == jump_path
            finally
                Pkg.activate(project)
            end
        end
    end
end

@time begin
    # Route a requested monorepo sublibrary test group to its local package.
    base_group, test_group = detect_sublibrary_group(GROUP, LIB_DIR)

    if !isempty(base_group) && isdir(joinpath(LIB_DIR, base_group))
        Pkg.activate(joinpath(LIB_DIR, base_group))
        withenv("GROUP" => test_group) do
            Pkg.test(base_group, julia_args = ["--check-bounds=auto", "--compiled-modules=yes", "--depwarn=yes"], force_latest_compatible_version = false, allow_reresolve = true)
        end
    else
        run_tests(;
            core = core_group,
            qa = qa_group,
            all = ["Core", "QA"],
            umbrellas = Dict("Core" => ["Core", "QA"]),
        )
    end
end # @time
