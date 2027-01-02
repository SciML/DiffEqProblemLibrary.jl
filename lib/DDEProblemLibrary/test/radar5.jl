using DDEProblemLibrary, Test

@testset "RADAR5 Oregonator right-hand side" begin
    # F(1), F(2) of FCN in RADAR5-V2.1/OREGONATOR/dr-oregon.f
    k₁, k₂, k₃, k₄, f, A, B = 1.34, 1.6e9, 8.0e3, 4.0e7, 1.0, 6.0e-2, 6.0e-2
    y2_lag = 3.0e-6
    h(p, t; idxs = nothing) = idxs == 2 ? y2_lag : [0.0, y2_lag]
    u = [2.0e-8, 7.0e-6]
    expected = [
        k₁ * A * u[2] - k₂ * u[1] * y2_lag + k₃ * B * u[1] - 2 * k₄ * u[1]^2,
        -k₁ * A * u[2] - k₂ * u[1] * y2_lag + f * k₃ * B * u[1],
    ]
    prob = DDEProblemLibrary.prob_dde_RADAR5_oregonator
    du = zeros(2)
    prob.f(du, u, h, prob.p, 1.0)
    @test du ≈ expected rtol = 1.0e-12
end

@testset "RADAR5 Robertson definition" begin
    prob = DDEProblemLibrary.prob_dde_RADAR5_robertson

    # RADAR5-V2.1/ROBERTSON/Problem. The driver dr-roberts.f next to it runs
    # tau = 1.0e-3 up to 1.0e11 instead.
    τ = 1.0e-2
    @test prob.constant_lags == [τ]
    @test prob.tspan == (0.0, 1.0e10)
    @test prob.u0 == [1.0, 0.0, 0.0]
    @test prob.h(prob.p, -τ; idxs = 2) == 0.0

    # F(1), F(2), F(3) of FCN in RADAR5-V2.1/ROBERTSON/dr-roberts.f
    a, b, c = 4.0e-2, 1.0e4, 3.0e7
    y2_lag = 3.0e-5
    t = 1.0
    lag_times = Float64[]
    h(p, s; idxs = nothing) = (push!(lag_times, s); idxs == 2 ? y2_lag : [0.0, y2_lag, 0.0])
    u = [0.9, 2.0e-5, 0.1]
    expected = [
        -a * u[1] + b * y2_lag * u[3],
        a * u[1] - b * y2_lag * u[3] - c * u[2]^2,
        c * u[2]^2,
    ]
    du = zeros(3)
    prob.f(du, u, h, prob.p, t)
    @test du ≈ expected rtol = 1.0e-12
    @test lag_times == [t - τ]
end
