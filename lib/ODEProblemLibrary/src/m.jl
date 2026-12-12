using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D
using LinearAlgebra
@parameters(
    m₁ = 0.36,
    m₂ = 0.151104,
    m₃ = 0.075552,
    l₁ = 0.15,
    l₂ = 0.3,
    J₁ = 0.002727,
    J₂ = 0.0045339259,
    EE = 0.2e12,
    NUE = 0.3,
    BB = 0.008,
    HH = 0.008,
    ρ = 7870.0,
    γ = 0.0,
    Ω = 150.0,
)

FACM = ρ * BB * HH * l₂
FACK = EE * BB * HH / l₂
FACB = BB * HH * l₂

MQ = zeros(Num, 4, 4)
MQ[1, 1] = FACM * 0.5
MQ[2, 2] = FACM * 0.5
MQ[3, 3] = FACM * 8.0
MQ[3, 4] = FACM * 1.0
MQ[4, 3] = FACM * 1.0
MQ[4, 4] = FACM * 2.0

KQ = zeros(Num, 4, 4)
KQ[1, 1] = FACK * π^4 / 24.0 * (HH / l₂)^2
KQ[2, 2] = FACK * π^4 * 2.0 / 3.0 * (HH / l₂)^2
KQ[3, 3] = FACK * 16.0 / 3.0
KQ[3, 4] = -FACK * 8.0 / 3.0
KQ[4, 3] = -FACK * 8.0 / 3.0
KQ[4, 4] = FACK * 7.0 / 3.0

BQ = zeros(Num, 4, 4)
BQ[1, 3] = -FACB * 16.0 / π^3
BQ[1, 4] = FACB * (8.0 / π^3 - 1.0 / π)
BQ[2, 4] = FACB * 0.5 / π
BQ[3, 1] = FACB * 16.0 / π^3
BQ[4, 1] = -FACB * (8.0 / π^3 - 1.0 / π)
BQ[4, 2] = -FACB * 0.5 / π

c1 = zeros(Num, 4)
c2 = zeros(Num, 4)
c12 = zeros(Num, 4)
c21 = zeros(Num, 4)
c1[3] = FACB * 2.0 / 3.0
c1[4] = FACB * 1.0 / 6.0
c2[1] = FACB * 2.0 / π
c12[3] = l₂ * FACB * 1.0 / 3.0
c12[4] = l₂ * FACB * 1.0 / 6.0
c21[1] = l₂ * FACB * 1.0 / π
c21[2] = -l₂ * FACB * 0.5 / π

DQ = zeros(Num, 4, 4)
# OPTIONAL DAMPING
# DQ[1,1] = 5.0
# DQ[2,2] = 25.0
# DQ[3,3] = 0.5*2.308375455264791e2
# DQ[3,4] = -0.5*2.62688487992052e2
# DQ[4,3] = -0.5*2.626884879920526e2
# DQ[4,4] = 0.5*4.217421837156818e2

# Prescribe only the independent elastic coordinates and velocities. The constraints
# determine the remaining values during initialization.
# Prefer q₄ as a differential state to avoid division by sin(ϕ₂) at the initial angle.
@variables begin
    ϕ₁(t), [guess = 0.0]
    ϕ₂(t), [guess = 0.0, state_priority = -10]
    x₃(t), [guess = 0.450016933]
    q₁(t) = 0.0
    q₂(t) = 0.0
    q₃(t) = 1.03339863e-5
    q₄(t) = 1.69327969e-5, [state_priority = 10]
    dϕ₁(t), [guess = 150.0]
    dϕ₂(t), [guess = -74.99576703969453, state_priority = -10]
    dx₃(t), [guess = -2.68938671997904e-6]
    dq₁(t) = 0.444896112581599
    dq₂(t) = 0.00463433931923867
    dq₃(t) = -1.78591076000055e-6
    dq₄(t) = -2.68938671997904e-6, [state_priority = 10]
    λ₁(t), [guess = -6.552727150584648e-8]
    λ₂(t), [guess = 382.4589509350831]
    λ₃(t), [guess = -4.635908708561371e-9]
end

# Define problem equations:

cosp1 = cos(ϕ₁)
cosp2 = cos(ϕ₂)
sinp1 = sin(ϕ₁)
sinp2 = sin(ϕ₂)
cosp12 = cos(ϕ₁ - ϕ₂)
sinp12 = sin(ϕ₁ - ϕ₂)

P = [ϕ₁, ϕ₂, x₃]
Q = [q₁, q₂, q₃, q₄]
X = [P..., Q...]
V = [dϕ₁, dϕ₂, dx₃]
QD = [dq₁, dq₂, dq₃, dq₄]
DX = [V..., QD...]

# Evaluate scalar products and quadratic forms.
c1TQ = dot(c1, Q)
c1TQD = dot(c1, QD)
c2TQ = dot(c2, Q)
c2TQD = dot(c2, QD)
c12TQ = dot(c12, Q)
c12TQD = dot(c12, QD)
MQQ = zeros(Num, length(Q))
KQQ = zeros(Num, length(Q))
DQQD = zeros(Num, length(Q))
QTBQ = zeros(Num, length(Q))
BQQD = zeros(Num, length(Q))
for I in 1:length(Q)
    MQQ[I] = dot(MQ[:, I], Q)
    KQQ[I] = dot(KQ[:, I], Q)
    DQQD[I] = dot(DQ[:, I], QD)
    QTBQ[I] = dot(Q, BQ[:, I])
    BQQD[I] = dot(BQ[I, :], QD)
end
QTMQQ = dot(Q, MQQ)
QDTMQQ = dot(QD, MQQ)
QDTBQQD = dot(QD, BQQD)

# Compute mass matrix.
AM = zeros(Num, 7, 7) # NP×NP
AM[1, 1] = J₁ + m₂ * l₁^2
AM[1, 2] = 0.5 * l₁ * l₂ * m₂ * cosp12
AM[2, 2] = J₂
AM[1, 3] = 0.0
AM[2, 3] = 0.0
AM[3, 1] = 0.0
AM[3, 2] = 0.0
AM[3, 3] = m₃
AM[1, 2] = AM[1, 2] + ρ * l₁ * (sinp12 * c2TQ + cosp12 * c1TQ)
AM[2, 2] = AM[2, 2] + QTMQQ + 2.0 * ρ * c12TQ
for I in 1:length(Q)
    AM[1, 3 + I] = ρ * l₁ * (-sinp12 * c1[I] + cosp12 * c2[I])
    AM[2, 3 + I] = ρ * c21[I] + ρ * QTBQ[I]
    AM[3, 3 + I] = 0.0
end
for I in 1:length(Q)
    for J in 1:I
        AM[3 + J, 3 + I] = MQ[J, I]
    end
end
for I in 1:size(AM, 1)
    for J in (I + 1):size(AM, 2)
        AM[J, I] = AM[I, J]
    end
end

KU = 4
KV = 0

# Compute constraint matrix.
QKU = KU > 0 ? Q[KU] : Num(0)
QKV = KV > 0 ? Q[KV] : Num(0)
GP = zeros(Num, 3, 7)
GP[1, 1] = l₁ * cosp1
GP[1, 2] = l₂ * cosp2 + QKU * cosp2 - QKV * sinp2
GP[1, 3] = 0.0
GP[2, 1] = l₁ * sinp1
GP[2, 2] = l₂ * sinp2 + QKU * sinp2 + QKV * cosp2
GP[2, 3] = 1.0
GP[3, 1] = 1.0
GP[3, 2] = 0.0
GP[3, 3] = 0.0
for I in 1:length(Q)
    GP[1, 3 + I] = 0.0
    GP[2, 3 + I] = 0.0
    GP[3, 3 + I] = 0.0
end
if KU != 0
    GP[1, 3 + KU] = sinp2
    GP[2, 3 + KU] = -cosp2
end
if KV != 0
    GP[1, 3 + KV] = cosp2
    GP[2, 3 + KV] = sinp2
end

# Forces - rigid motion entries.
F = zeros(Num, 7)
F[1] = -0.5 * l₁ * γ * (m₁ + 2.0 * m₂) * cosp1 +
    -0.5 * l₁ * l₂ * m₂ * V[2] * V[2] * sinp12
F[2] = -0.5 * l₂ * γ * m₂ * cosp2 +
    0.5 * l₁ * l₂ * m₂ * V[1] * V[1] * sinp12
F[3] = 0.0
# Superposition of flexible motion (term f^e).
F[1] += ρ * l₁ * V[2] * V[2] * (-sinp12 * c1TQ + cosp12 * c2TQ) +
    - 2.0 * ρ * l₁ * V[2] * (cosp12 * c1TQD + sinp12 * c2TQD)
F[2] += ρ * l₁ * V[1] * V[1] * (sinp12 * c1TQ - cosp12 * c2TQ) +
    - 2.0 * ρ * V[2] * c12TQD - 2.0 * V[2] * QDTMQQ +
    - ρ * QDTBQQD - ρ * γ * (cosp2 * c1TQ - sinp2 * c2TQ)
# Coriolis and gravity terms flexible motion (Gamma).
for I in 1:length(Q)
    F[3 + I] = V[2] * V[2] * MQQ[I] +
        + ρ * (
        V[2] * V[2] * c12[I] +
            l₁ * V[1] * V[1] * (cosp12 * c1[I] + sinp12 * c2[I]) +
            2.0 * V[2] * BQQD[I]
    ) +
        - ρ * γ * (sinp2 * c1[I] + cosp2 * c2[I])
end
# Stiffness + damping terms - K q - D q`.
for I in 1:length(Q)
    F[3 + I] = F[3 + I] - KQQ[I] - DQQD[I]
end

#if IPAR[1] == 1
#    # Nonlinear stiffness term
#    FACK = 0.5*EE*BB*HH/l₂^2*π^2
#    FACB = 80.0/(π^2*9.0)
#    F[4] -= FACK*(Q[1]*Q[4]-FACB*Q[2]*(-4*Q[3]+2*Q[4]))
#    F[5] -= FACK*(4*Q[2]*Q[4]-FACB*Q[1]*(-4*Q[3]+2*Q[4]))
#    F[6] -= FACK*4.0*FACB*Q[1]*Q[2]
#    F[7] -= FACK*(0.5*Q[1]^2+2*Q[2]^2-2*FACB*Q[1]*Q[2])
#end

# Position-level holonomic constraints.
PLC = [
    l₁ * sinp1 + (l₂ + QKU) * sinp2 + QKV * cosp2,
    x₃ - l₁ * cosp1 - (l₂ + QKU) * cosp2 + QKV * sinp2,
    ϕ₁ - Ω * t,
]

multipliers = [λ₁, λ₂, λ₃]
eqs = [
    D.(X) .~ DX
    AM * D.(DX) .~ F - transpose(GP) * multipliers
    zeros(3) .~ PLC
]

@mtkcompile sys = System(eqs, t)
someprob = ODEProblem(sys, [], (0.0, 0.1))
