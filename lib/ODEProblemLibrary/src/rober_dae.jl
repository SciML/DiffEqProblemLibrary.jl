using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D

@variables y₁(t) = 1.0 y₂(t) = 0.0 y₃(t) [guess = 0.0]
@parameters k₁ = 0.04 k₂ = 3.0e7 k₃ = 1.0e4

eqs = [
    D(y₁) ~ -k₁ * y₁ + k₃ * y₂ * y₃
    D(y₂) ~ k₁ * y₁ - k₃ * y₂ * y₃ - k₂ * y₂^2
    0 ~ y₁ + y₂ + y₃ - 1
]

robersys = System(eqs, t; name = :rober)
roberprob = ODEProblem(mtkcompile(robersys), [], (0.0, 1.0e5))
