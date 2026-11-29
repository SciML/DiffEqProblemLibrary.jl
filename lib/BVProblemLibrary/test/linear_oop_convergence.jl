using BVProblemLibrary: prob_bvp_linear_1_oop
using BoundaryValueDiffEqMIRK: MIRK4
using DiffEqBase: SciMLBase
using DiffEqDevTools: test_convergence
using Test: @test

@test !SciMLBase.isinplace(prob_bvp_linear_1_oop)
dts = 1 .// 2 .^ (3:-1:1)
sim = test_convergence(
    dts, prob_bvp_linear_1_oop, MIRK4();
    adaptive = false, abstol = 1.0e-10, reltol = 1.0e-10
)
@test all(SciMLBase.successful_retcode, sim.solutions)
@test sim.𝒪est[:final] ≈ 4 atol = 0.4
