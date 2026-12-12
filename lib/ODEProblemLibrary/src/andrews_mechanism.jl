using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D

const am_m1 = 0.04325
const am_m2 = 0.00365
const am_m3 = 0.02373
const am_m4 = 0.00706
const am_m5 = 0.0705
const am_m6 = 0.00706
const am_m7 = 0.05498

const am_xa = -0.06934
const am_ya = -0.00227
const am_xb = -0.03635
const am_yb = 0.03273
const am_xc = 0.014
const am_yc = 0.072

const am_c0 = 4530.0

const am_i1 = 2.194e-6
const am_i2 = 4.41e-7
const am_i3 = 5.255e-6
const am_i4 = 5.667e-7
const am_i5 = 1.169e-5
const am_i6 = 5.667e-7
const am_i7 = 1.912e-5

const am_d = 28.0e-3
const am_da = 0.0115
const am_e = 0.02
const am_ea = 0.01421
const am_rr = 7.0e-3
const am_ra = 9.2e-4
const am_l0 = 0.07785
const am_ss = 35.0e-3
const am_sa = 0.01874
const am_sb = 0.01043
const am_sc = 18.0e-3
const am_sd = 0.02
const am_ta = 0.02308
const am_tb = 9.16e-3
const am_u = 0.04
const am_ua = 0.01228
const am_ub = 4.49e-3
const am_zf = 0.02
const am_zt = 0.04
const am_fa = 0.01421
const am_mom = 33.0e-3

initial_angles = [
    -0.0617138900142764496358948458001, 0.0, 0.455279819163070380255912382449,
    0.222668390165885884674473185609, 0.48736497954384255022559895353, -0.222668390165885884674473185609,
    1.23054744454982119249735015568,
]

tspan = (0.0, 0.03)

@variables begin
    p1(t), [guess = initial_angles[1], state_priority = 10]
    p2(t), [guess = initial_angles[2]]
    p3(t), [guess = initial_angles[3]]
    p4(t), [guess = initial_angles[4]]
    p5(t), [guess = initial_angles[5]]
    p6(t), [guess = initial_angles[6]]
    p7(t), [guess = initial_angles[7]]
    w1(t), [guess = 0.0, state_priority = 10]
    w2(t), [guess = 0.0]
    w3(t), [guess = 0.0]
    w4(t), [guess = 0.0]
    w5(t), [guess = 0.0]
    w6(t), [guess = 0.0]
    w7(t), [guess = 0.0]
    lm1(t), [guess = 98.566870396241089605765498217]
    lm2(t), [guess = -6.12268834425566265503114393122]
    lm3(t), [guess = 0.0]
    lm4(t), [guess = 0.0]
    lm5(t), [guess = 0.0]
    lm6(t), [guess = 0.0]
end

s12 = sin(p1 + p2)
c12 = cos(p1 + p2)
s45 = sin(p4 + p5)
c45 = cos(p4 + p5)
s67 = sin(p6 + p7)
c67 = cos(p6 + p7)

mm11_s = am_m1 * am_ra^2 + am_m2 * (am_rr^2 - 2 * am_da * am_rr * cos(p2) + am_da^2) + am_i1 + am_i2
mm21_s = am_m2 * (am_da^2 - am_da * am_rr * cos(p2)) + am_i2
mm22_s = am_m2 * am_da^2 + am_i2
mm33_s = am_m3 * (am_sa^2 + am_sb^2) + am_i3
mm44_s = am_m4 * (am_e - am_ea)^2 + am_i4
mm54_s = am_m4 * ((am_e - am_ea)^2 + am_zt * (am_e - am_ea) * sin(p4)) + am_i4
mm55_s = am_m4 * (am_zt^2 + 2 * am_zt * (am_e - am_ea) * sin(p4) + (am_e - am_ea)^2) +
    am_m5 * (am_ta^2 + am_tb^2) + am_i4 + am_i5
mm66_s = am_m6 * (am_zf - am_fa)^2 + am_i6
mm76_s = am_m6 * ((am_zf - am_fa)^2 - am_u * (am_zf - am_fa) * sin(p6)) + am_i6
mm77_s = am_m6 * ((am_zf - am_fa)^2 - 2 * am_u * (am_zf - am_fa) * sin(p6) + am_u^2) +
    am_m7 * (am_ua^2 + am_ub^2) + am_i6 + am_i7

Mdv = [
    mm11_s * D(w1) + mm21_s * D(w2),
    mm21_s * D(w1) + mm22_s * D(w2),
    mm33_s * D(w3),
    mm44_s * D(w4) + mm54_s * D(w5),
    mm54_s * D(w4) + mm55_s * D(w5),
    mm66_s * D(w6) + mm76_s * D(w7),
    mm76_s * D(w6) + mm77_s * D(w7),
]

xd_s = am_sd * cos(p3) + am_sc * sin(p3) + am_xb
yd_s = am_sd * sin(p3) - am_sc * cos(p3) + am_yb
lang_s = sqrt((xd_s - am_xc)^2 + (yd_s - am_yc)^2)
force_s = -am_c0 * (lang_s - am_l0) / lang_s
fx_s = force_s * (xd_s - am_xc)
fy_s = force_s * (yd_s - am_yc)

F_s = [
    am_mom - am_m2 * am_da * am_rr * w2 * (w2 + 2 * w1) * sin(p2),
    am_m2 * am_da * am_rr * w1^2 * sin(p2),
    fx_s * (am_sc * cos(p3) - am_sd * sin(p3)) + fy_s * (am_sd * cos(p3) + am_sc * sin(p3)),
    am_m4 * am_zt * (am_e - am_ea) * w5^2 * cos(p4),
    -am_m4 * am_zt * (am_e - am_ea) * w4 * (w4 + 2 * w5) * cos(p4),
    -am_m6 * am_u * (am_zf - am_fa) * w7^2 * cos(p6),
    am_m6 * am_u * (am_zf - am_fa) * w6 * (w6 + 2 * w7) * cos(p6),
]

gp11_s = -am_rr * sin(p1) + am_d * s12
gp12_s = am_d * s12
gp13_s = -am_ss * cos(p3)
gp21_s = am_rr * cos(p1) - am_d * c12
gp22_s = -am_d * c12
gp23_s = -am_ss * sin(p3)
gp31_s = -am_rr * sin(p1) + am_d * s12
gp32_s = am_d * s12
gp34_s = -am_e * c45
gp35_s = -am_e * c45 + am_zt * sin(p5)
gp41_s = am_rr * cos(p1) - am_d * c12
gp42_s = -am_d * c12
gp44_s = -am_e * s45
gp45_s = -am_e * s45 - am_zt * cos(p5)
gp51_s = -am_rr * sin(p1) + am_d * s12
gp52_s = am_d * s12
gp56_s = am_zf * s67
gp57_s = am_zf * s67 - am_u * cos(p7)
gp61_s = am_rr * cos(p1) - am_d * c12
gp62_s = -am_d * c12
gp66_s = -am_zf * c67
gp67_s = -am_zf * c67 - am_u * sin(p7)

GTlam = [
    gp11_s * lm1 + gp21_s * lm2 + gp31_s * lm3 + gp41_s * lm4 + gp51_s * lm5 + gp61_s * lm6,
    gp12_s * lm1 + gp22_s * lm2 + gp32_s * lm3 + gp42_s * lm4 + gp52_s * lm5 + gp62_s * lm6,
    gp13_s * lm1 + gp23_s * lm2,
    gp34_s * lm3 + gp44_s * lm4,
    gp35_s * lm3 + gp45_s * lm4,
    gp56_s * lm5 + gp66_s * lm6,
    gp57_s * lm5 + gp67_s * lm6,
]

g_cons = [
    am_rr * cos(p1) - am_d * c12 - am_ss * sin(p3) - am_xb,
    am_rr * sin(p1) - am_d * s12 + am_ss * cos(p3) - am_yb,
    am_rr * cos(p1) - am_d * c12 - am_e * s45 - am_zt * cos(p5) - am_xa,
    am_rr * sin(p1) - am_d * s12 + am_e * c45 - am_zt * sin(p5) - am_ya,
    am_rr * cos(p1) - am_d * c12 - am_zf * c67 - am_u * sin(p7) - am_xa,
    am_rr * sin(p1) - am_d * s12 - am_zf * s67 + am_u * cos(p7) - am_ya,
]

pvec = [p1, p2, p3, p4, p5, p6, p7]
wvec = [w1, w2, w3, w4, w5, w6, w7]
eqs = vcat(
    [D(pvec[i]) ~ wvec[i] for i in 1:7],
    [Mdv[i] ~ F_s[i] - GTlam[i] for i in 1:7],
    [0 ~ g_cons[i] for i in 1:6],
)

andrewssys = System(eqs, t; name = :andrews)
andrewsprob = ODEProblem(mtkcompile(andrewssys), [p1 => initial_angles[1], w1 => 0.0], tspan)
