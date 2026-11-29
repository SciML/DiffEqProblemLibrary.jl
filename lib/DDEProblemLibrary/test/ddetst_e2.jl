using DDEProblemLibrary, Test

@testset "E2 delayed history and derivative" begin
    value_times = Float64[]
    derivative_times = Float64[]

    function history(p, s; idxs)
        @test idxs == 1
        push!(value_times, s)
        return 0.33 + 0.5 * s + s^2
    end

    function history(p, s, ::Type{Val{1}}; idxs)
        @test idxs == 1
        push!(derivative_times, s)
        return 0.5 + 2 * s
    end

    prob = prob_dde_DDETST_E2
    t = 0.75
    u = [0.5, 1.25]
    du = zeros(2)
    prob.f(du, u, history, prob.p, t)

    @test value_times ≈ [t - 0.42]
    @test derivative_times ≈ [t - 0.42]
    # At s = 0.33, the documented equation uses a history value of 0.6039
    # and a history derivative of 1.16.
    @test du ≈ [-1.73395, 0.125]
end
