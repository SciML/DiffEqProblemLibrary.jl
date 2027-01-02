#=
The following examples are taken from the source code of the delay differential equation
solver RADAR5 by Nicola Guglielmi and Ernst Hairer:
http://www.unige.ch/~hairer/radar5-v2.1.tar
=#

# OREGONATOR example
let α = 1.8, β = 20, γ = 0.002, r = 50_000, s = 100_000
    global function f_dde_RADAR5_waltman!(du, u, h, p, t)
        # time of switches
        t₀, t₁ = p.t₀, p.t₁

        # precalculations
        u₁u₂ = u[1] * u[2]
        a = r * u₁u₂
        b = s * u[1] * u[4]

        du[1] = -a - b
        du[3] = a

        if t < t₀
            du[2] = -a
            du[5] = 0
        else
            v = h(p, u[5])
            v₁v₂ = v[1] * v[2]
            du[2] = -a + α * r * v₁v₂
            du[5] = (u₁u₂ + u[3]) / (v₁v₂ + v[3])
        end

        if t < t₁
            du[4] = -b - γ * u[4]
            du[6] = 0
        else
            w = h(p, u[6])
            du[4] = -b - γ * u[4] + β * r * w[1] * w[2]
            du[6] = (1.0e-12 + u[2] + u[3]) / (1.0e-12 + w[2] + w[3])
        end

        return nothing
    end
end

function h_dde_RADAR5_waltman(p, t)
    t ≤ 0 || error("history function is only implemented for t ≤ 0")

    return [p.ϕ₀, 1.0e-15, 0.0, 0.0, 0.0, 0.0]
end

"""
    prob_dde_RADAR5_oregonator

Delay differential equation model from chemical kinetics, given by

```math
\\begin{align*}
  u_1'(t) &= k_1 A u_2(t) - k_2 u_1(t) u_2(t - τ) + k_3 B u_1(t) - 2 k_4 u_1(t)^2, \\\\
  u_2'(t) &= - k_1 A u_2(t) - k_2 u_1(t) u_2(t - τ) + f k_3 B u_1(t),
\\end{align*}
```

for ``t \\in [0, 100.5]`` with history function

```math
\\begin{align*}
  ϕ_1(t) &= 10^{-10}, \\\\
  ϕ_2(t) &= 10^{-5},
\\end{align*}
```

for ``t ≤ 0``, where ``k_1 = 1.34``, ``k_2 = 1.6×10^9``, ``k_3 = 8000``, ``k_4 = 4×10^7``,
``k_5 = 1``, ``f = 1``, ``A = 0.06``, ``B = 0.06``, and ``τ = 0.15``.

# References

Epstein, I. and Luo, Y. (1991). Differential delay equations in chemical kinetics. Nonlinear
models, Journal of Chemical Physics (95), pp. 244-254.
"""
const prob_dde_RADAR5_oregonator = let k₁ = 1.34, k₂ = 1.6e9, k₃ = 8_000, k₄ = 4.0e7, f = 1,
        A = 0.06, B = 0.06, τ = 0.15

    global function f_dde_RADAR5_oregonator!(du, u, h, p, t)
        # past value of the second component
        v = h(p, t - τ; idxs = 2)

        # precalculations
        a = k₁ * A * u[2]
        c = k₂ * u[1] * v
        b = k₃ * B * u[1]

        du[1] = a - c + b - 2 * k₄ * u[1]^2
        du[2] = -a - c + f * b

        return nothing
    end

    global function h_dde_RADAR5_oregonator(p, t; idxs::Union{Nothing, Int} = nothing)
        t ≤ 0 || error("history function is only implemented for t ≤ 0")

        return if idxs === nothing
            [1.0e-10, 1.0e-5]
        elseif idxs == 2
            1.0e-5
        else
            error("history function is only implemented for the second component")
        end
    end

    DDEProblem(
        f_dde_RADAR5_oregonator!, h_dde_RADAR5_oregonator, (0.0, 100.5);
        constant_lags = [τ]
    )
end

# ROBERTSON example
"""
    prob_dde_RADAR5_robertson

Delay differential equation model of a chemical reaction with steady state solution, given
by

```math
\\begin{align*}
  u_1'(t) &= - a u_1(t) + b u_2(t - τ) u_3(t), \\\\
  u_2'(t) &=   a u_1(t) - b u_2(t - τ) u_3(t) - c u_2(t)^2, \\\\
  u_3'(t) &= c u_2(t)^2,
\\end{align*}
```

for ``t \\in [0, 10^{10}]`` with history function ``ϕ_1(0) = 1``, ``ϕ_2(t) = 0`` for
``t \\in [-τ, 0]``, and ``ϕ_3(0) = 0``, where ``a = 0.04``, ``b = 10_000``,
``c = 3×10^7``, and ``τ = 0.01``.

The delay and time span are those of the problem statement `ROBERTSON/Problem` distributed
with RADAR5. The driver `ROBERTSON/dr-roberts.f` next to it instead runs ``τ = 0.001`` up
to ``t = 10^{11}``.

!!! warning

    The slowly varying solution towards the steady state is unstable. Linearized in
    ``u_2``, a perturbation ``δ`` satisfies

    ```math
    δ'(t) = - 2 c u_2(t) δ(t) - b u_3(t) δ(t - τ),
    ```

    and the delayed term takes over as ``u_3`` grows. A method that resolves the delay
    therefore diverges long before the end of the time span: in `Float64` typically near
    ``t = 8`` to ``10`` for ``τ = 0.01``, and near ``t = 20`` for ``τ = 0.001``. Following
    the slowly varying solution up to ``t = 10^{10}`` relies on an implicit method like
    the one in RADAR5, which takes steps much larger than ``τ`` and thereby damps the
    unstable mode. Otherwise shorten the time span with `remake`.

# References

Guglielmi, N. and Hairer, E. (2001). Implementing Radau IIA methods for stiff delay
differential equations, Computing (67), pp. 1-12.
"""
const prob_dde_RADAR5_robertson = let a = 0.04, b = 10_000, c = 3.0e7, τ = 0.01
    global function f_dde_RADAR5_robertson!(du, u, h, p, t)
        # past value of the second component
        v = h(p, t - τ; idxs = 2)

        # precalculations
        x = a * u[1] - b * v * u[3]
        y = c * u[2]^2

        du[1] = -x
        du[2] = x - y
        du[3] = y

        return nothing
    end

    global function h_dde_RADAR5_robertson(p, t; idxs::Union{Nothing, Int} = nothing)
        -τ ≤ t ≤ 0 || error("history function is only implemented for t ∈ [-τ, 0]")

        return if idxs === nothing
            [1.0, 0.0, 0.0]
        elseif idxs == 2
            0.0
        else
            error("history function is only implemented for the second component")
        end
    end

    DDEProblem(
        f_dde_RADAR5_robertson!, h_dde_RADAR5_robertson, (0.0, 1.0e10);
        constant_lags = [τ]
    )
end

# WALTMAN example
"""
    prob_dde_RADAR5_waltman

Delay differential equation model of antibody production, given by

```math
\\begin{align*}
  u_1'(t) &= - r u_1(t) u_2(t) - s u_1(t) u_4(t), \\\\
  u_2'(t) &= - r u_1(t) u_2(t) + α r u_1(u_5(t)) u_2(u_5(t)) & [t ≥ t_0], \\\\
  u_3'(t) &= r u_1(t) u_2(t), \\\\
  u_4'(t) &= - s u_1(t) u_4(t) - γ u_4(t) + β r u_1(u_6(t)) u_2(u_6(t)) & [t > t_1], \\\\
  u_5'(t) &= [t ≥ t_0] \\frac{u_1(t) u_2(t) + u_3(t)}{u_1(u_5(t)) u_2(u_5(t)) + u_3(u_5(t))}, \\\\
  u_6'(t) &= [t ≥ t_1] \\frac{10^{-12} + u_2(t) + u_3(t)}{10^{-12} + u_2(u_6(t)) + u_3(u_6(t))},
\\end{align*}
```

for ``t \\in [0, 300]`` with history function

```math
\\begin{align*}
  ϕ_1(t) &= ϕ_0, &
  ϕ_2(t) &= 10^{-15}, \\\\
  ϕ_3(t) &= 0, &
  ϕ_4(t) &= 0, \\\\
  ϕ_5(t) &= 0, &
  ϕ_6(t) &= 0,
\\end{align*}
```

for ``t ≤ 0``, where ``α = 1.8``, ``β = 20``, ``γ = 0.002``, ``r = 5×10^4``,
``s = 10^5``, ``t_0 = 32``, ``t_1 = 119``, and ``ϕ_0 = 0.75×10^{-4}``.

# References

Waltman, P. (1978). A threshold model of antigen-stimulated antibody production, Theoretical
Immunology (8), pp. 437-453.
"""
const prob_dde_RADAR5_waltman = DDEProblem(
    f_dde_RADAR5_waltman!,
    (p, t) -> h_dde_RADAR5_waltman(p, 0.0),
    h_dde_RADAR5_waltman, (0.0, 300.0),
    (ϕ₀ = 0.75e-4, t₀ = 32, t₁ = 119);
    dependent_lags = (
        (u, p, t) -> t - u[5],
        (u, p, t) -> t - u[6],
    ),
    order_discontinuity_t0 = 1
)
const prob_dde_RADAR5_waltman_1 = prob_dde_RADAR5_waltman

"""
    prob_dde_RADAR5_waltman_2

Same delay differential equation as [`prob_dde_RADAR5_waltman`](@ref) with ``t_0 = 32``,
``t_1 = 111``, and ``ϕ_0 = 0.5×10^{-4}``.

# References

Waltman, P. (1978). A threshold model of antigen-stimulated antibody production, Theoretical
Immunology (8), pp. 437-453.
"""
const prob_dde_RADAR5_waltman_2 = remake(
    prob_dde_RADAR5_waltman;
    p = (ϕ₀ = 0.5e-4, t₀ = 32, t₁ = 111)
)

"""
    prob_dde_RADAR5_waltman_3

Same delay differential equation as [`prob_dde_RADAR5_waltman`](@ref) with ``t_0 = 33``,
``t_1 = 145``, and ``ϕ_0 = 10^{-5}``.

# References

Waltman, P. (1978). A threshold model of antigen-stimulated antibody production, Theoretical
Immunology (8), pp. 437-453.
"""
const prob_dde_RADAR5_waltman_3 = remake(
    prob_dde_RADAR5_waltman;
    p = (ϕ₀ = 1.0e-5, t₀ = 33, t₁ = 145)
)

"""
    prob_dde_RADAR5_waltman_4

Same delay differential equation as [`prob_dde_RADAR5_waltman`](@ref) with ``t_0 = 34``,
``t_1 = 163``, and ``ϕ_0 = 0.75×10^{-5}``.

# References

Waltman, P. (1978). A threshold model of antigen-stimulated antibody production, Theoretical
Immunology (8), pp. 437-453.
"""
const prob_dde_RADAR5_waltman_4 = remake(
    prob_dde_RADAR5_waltman;
    p = (ϕ₀ = 0.75e-5, t₀ = 34, t₁ = 163)
)

"""
    prob_dde_RADAR5_waltman_5

Same delay differential equation as [`prob_dde_RADAR5_waltman`](@ref) with ``t_0 = 35``,
``t_1 = 197``, and ``ϕ_0 = 0.5×10^{-5}``.

# References

Waltman, P. (1978). A threshold model of antigen-stimulated antibody production, Theoretical
Immunology (8), pp. 437-453.
"""
const prob_dde_RADAR5_waltman_5 = remake(
    prob_dde_RADAR5_waltman;
    p = (ϕ₀ = 0.5e-5, t₀ = 35, t₁ = 197)
)
