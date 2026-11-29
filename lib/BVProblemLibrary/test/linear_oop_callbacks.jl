using BVProblemLibrary: BVProblemLibrary
using DiffEqBase: SciMLBase
using Test: @test, @testset

@testset "Problem $i" for i in 1:18
    inplace = getproperty(BVProblemLibrary, Symbol("prob_bvp_linear_", i))
    outofplace = getproperty(BVProblemLibrary, Symbol("prob_bvp_linear_", i, "_oop"))
    @test SciMLBase.isinplace(inplace)
    @test !SciMLBase.isinplace(outofplace)
    @test inplace.tspan == outofplace.tspan
    @test inplace.u0 == outofplace.u0
    @test inplace.p == outofplace.p

    left, right = inplace.tspan
    t = (2 * left + right) / 3
    p = 0.8
    u = [0.25, -0.5]
    du = similar(u)
    inplace.f(du, u, p, t)
    derivative = outofplace.f(u, p, t)
    @test derivative isa AbstractVector && derivative == du

    states = (u, [-1.5, 0.125])
    for (bc!, bc, state) in zip(inplace.f.bc, outofplace.f.bc, states)
        residual = zeros(1)
        bc!(residual, state, p)
        actual = bc(state, p)
        @test actual isa AbstractVector && actual == residual
    end
end
