using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D
using ModelingToolkit.SciMLBase: NoInit

m_flow_source(t) = 2.75
T_source(t) = (t > 12 * 3600) * 56.0 + 12.0

kin_visc_T(t) = Base.evalpoly(t, (1.7631408357540523e-6, -5.370080811089278e-8, 9.716123717408884e-10, -1.0026133706457879e-11, 5.3314727276417426e-14, -1.1234839851121235e-16))
lambda_T(t) = Base.evalpoly(t, (0.5629006705766969, 0.0020279068709168784, -1.0062563416770852e-5, 1.2897392253800033e-8))
Pr_T(t) = Base.evalpoly(t, (13.16752170689066, -0.44417127744757967, 0.008404050163010587, -8.863470332920811e-5, 4.768646349109232e-7, -1.0118106644875023e-9))
rho_T(t) = Base.evalpoly(t, (1000.2325951116328, 0.023413539164149604, -0.006409744347794642, 2.6080324835042614e-5, -6.044425395411031e-8))
rhocp_T(t) = Base.evalpoly(t, (4.214627666511521e6, -2231.4603937975094, 24.38395557668445, -0.38966541680495925, 0.00253794535147662, -5.87929402490914e-6))

@connector function FluidPort(; name, p = 101325.0, m = 0.0, T = 0.0)
    sts = @variables p(t) = p m(t) = m [connect = Flow] T(t) = T [connect = Stream]
    System(Equation[], t, sts, []; name = name)
end

@connector function VectorHeatPort(; name, N = 100, T0 = 0.0, Q0 = 0.0)
    sts = @variables (T(t))[1:N] = fill(T0, N) (Q(t))[1:N] = fill(Q0, N) [connect = Flow]
    System(Equation[], t, [T; Q], []; name = name)
end

@register_symbolic Dxx_coeff(u, d, T)
function Dxx_coeff(u, d, T)
    Re = abs(u) * d / kin_visc_T(T) + 0.1
    return if Re < 1000.0
        (d^2 / 4) * u^2 / 48 / 0.14e-6
    else
        d * u * (1.17e9 * Re^(-2.5) + 0.41)
    end
end

@register_symbolic Nusselt(Re, Pr, f)
function Nusselt(Re, Pr, f)
    return if Re <= 2300.0
        3.66
    elseif Re <= 3100.0
        3.5239 * (Re / 1000)^4 - 45.158 * (Re / 1000)^3 + 212.13 * (Re / 1000)^2 -
            427.45 * (Re / 1000) + 316.08
    else
        f / 8 * ((Re - 1000) * Pr) / (1 + 12.7 * (f / 8)^(1 / 2) * (Pr^(2 / 3) - 1))
    end
end

@register_symbolic Churchill_f(Re, epsilon, d)
function Churchill_f(Re, epsilon, d)
    theta_1 = (-2.457 * log(((7 / Re)^0.9) + (0.27 * (epsilon / d))))^16
    theta_2 = (37530 / Re)^16
    return 8 * ((((8 / Re)^12) + (1 / ((theta_1 + theta_2)^1.5)))^(1 / 12))
end

function FluidRegion(;
        name, L = 1.0, dn = 0.05, N = 100, T0 = 0.0,
        lumped_T = 50, diffusion = true, e = 1.0e-4
    )
    @named inlet = FluidPort()
    @named outlet = FluidPort()
    @named heatport = VectorHeatPort(N = N)

    dx = L / N
    c = [-1 / 8, -3 / 8, -3 / 8]
    A = pi * dn^2 / 4

    p = @parameters C_shift = 0.0 Rw = 0.0
    @variables begin
        (T(t))[1:N] = fill(T0, N)
        Twall(t)[1:N] = fill(T0, N)
        (S(t))[1:N] = fill(T0, N)
        (C(t))[1:N] = fill(1.0, N)
        u(t) = 1.0e-6
        Re(t) = 1000.0
        Dxx(t) = 0.0
        Pr(t) = 1.0
        alpha(t) = 1.0
        f(t) = 1.0
    end

    sts = vcat(T, Twall, S, C, Num[u], Num[Re], Num[Dxx], Num[Pr], Num[alpha], Num[f])

    eqs = Equation[
        Re ~ 0.1 + dn * abs(u) / kin_visc_T(lumped_T)
        Pr ~ Pr_T(lumped_T)
        f ~ Churchill_f(Re, e, dn)
        alpha ~ Nusselt(Re, Pr, f) * lambda_T(lumped_T) / dn
        Dxx ~ diffusion * Dxx_coeff(u, dn, lumped_T)
        inlet.m ~ -outlet.m
        inlet.p ~ outlet.p
        inlet.T ~ instream(inlet.T)
        outlet.T ~ T[N]
        u ~ inlet.m / rho_T(inlet.T) / A
        [C[i] ~ dx * A * rhocp_T(T[i]) for i in 1:N]
        [S[i] ~ heatport.Q[i] for i in 1:N]
        [Twall[i] ~ heatport.T[i] for i in 1:N]

        [
            S[i] ~
                (1 / (1 / (alpha * dn * pi * dx) + abs(Rw / 1000))) * (Twall[i] - T[i])
                for i in 1:N
        ]

        D(T[1]) ~
            u / dx * (inlet.T - T[1]) + Dxx * (T[2] - T[1]) / dx^2 +
            S[1] / (C[1] - C_shift)
        D(T[2]) ~
            u / dx * (c[1] * inlet.T - sum(c) * T[1] + c[2] * T[2] + c[3] * T[3]) +
            Dxx * (T[1] - 2 * T[2] + T[3]) / dx^2 + S[2] / (C[2] - C_shift)
        [
            D(T[i]) ~
                u / dx *
                (c[1] * T[i - 2] - sum(c) * T[i - 1] + c[2] * T[i] + c[3] * T[i + 1]) +
                Dxx * (T[i - 1] - 2 * T[i] + T[i + 1]) / dx^2 + S[i] / (C[i] - C_shift)
                for i in 3:(N - 1)
        ]
        D(T[N]) ~
            u / dx * (T[N - 1] - T[N]) + Dxx * (T[N - 1] - T[N]) / dx^2 +
            S[N] / (C[N] - C_shift)
    ]

    return System(eqs, t, sts, p; systems = [inlet, outlet, heatport], name = name)
end

@register_symbolic Cn_circular_wall_inner(d, D, cp, ρ)
function Cn_circular_wall_inner(d, D, cp, ρ)
    C = pi / 4 * (D^2 - d^2) * cp * ρ
    return C / 2
end

@register_symbolic Cn_circular_wall_outer(d, D, cp, ρ)
function Cn_circular_wall_outer(d, D, cp, ρ)
    C = pi / 4 * (D^2 - d^2) * cp * ρ
    return C / 2
end

@register_symbolic Ke_circular_wall(d, D, λ)
function Ke_circular_wall(d, D, λ)
    return 2 * pi * λ / log(D / d)
end

function CircularWallFEM(;
        name, L = 100, N = 10, d = 0.05, t_layer = [0.002],
        λ = [50], cp = [500], ρ = [7850], T0 = 0.0
    )
    @named inner_heatport = VectorHeatPort(N = N)
    @named outer_heatport = VectorHeatPort(N = N)
    dx = L / N
    Ne = length(t_layer)
    Nn = Ne + 1
    dn = vcat(d, d .+ 2.0 .* cumsum(t_layer))
    Cn = zeros(Nn)
    Cn[1:Ne] += Cn_circular_wall_inner.(dn[1:Ne], dn[2:Nn], cp, ρ) .* dx
    Cn[2:Nn] += Cn_circular_wall_outer.(dn[1:Ne], dn[2:Nn], cp, ρ) .* dx
    p = @parameters C_shift = 0.0
    Ke = Ke_circular_wall.(dn[1:Ne], dn[2:Nn], λ) .* dx
    @variables begin
        (Tn(t))[1:N, 1:Nn] = fill(T0, N, Nn)
        (Qe(t))[1:N, 1:Ne] = fill(T0, N, Ne)
    end
    sts = [vec(Tn); vec(Qe)]
    e0 = Equation[inner_heatport.T[i] ~ Tn[i, 1] for i in 1:N]
    e1 = Equation[outer_heatport.T[i] ~ Tn[i, Nn] for i in 1:N]
    e2 = Equation[Qe[i, j] ~ Ke[j] * (-Tn[i, j + 1] + Tn[i, j]) for i in 1:N for j in 1:Ne]
    e3 = Equation[
        D(Tn[i, 1]) * (Cn[1] + C_shift) ~ inner_heatport.Q[i] - Qe[i, 1]
            for i in 1:N
    ]
    e4 = Equation[
        D(Tn[i, j]) * Cn[j] ~ Qe[i, j - 1] - Qe[i, j] for i in 1:N
            for j in 2:(Nn - 1)
    ]
    e5 = Equation[D(Tn[i, Nn]) * Cn[Nn] ~ Qe[i, Ne] + outer_heatport.Q[i] for i in 1:N]
    eqs = vcat(e0, e1, e2, e3, e4, e5)
    return System(eqs, t, sts, p; systems = [inner_heatport, outer_heatport], name = name)
end

function CylindricalSurfaceConvection(; name, L = 100, N = 100, d = 1.0, α = 5.0)
    dx = L / N
    S = pi * d * dx
    @named heatport = VectorHeatPort(N = N)
    sts = @variables Tenv(t) = 0.0
    eqs = [
        Tenv ~ 18.0
        [heatport.Q[i] ~ α * S * (heatport.T[i] - Tenv) for i in 1:N]
    ]

    return System(eqs, t, sts, []; systems = [heatport], name = name)
end

function PreinsulatedPipe(;
        name, L = 100.0, N = 100.0, dn = 0.05, T0 = 0.0, t_layer = [0.004, 0.013],
        λ = [50, 0.04], cp = [500, 1200], ρ = [7800, 40], α = 5.0,
        e = 1.0e-4, lumped_T = 50, diffusion = true
    )
    @named inlet = FluidPort()
    @named outlet = FluidPort()
    @named fluid_region = FluidRegion(
        L = L, N = N, dn = dn, e = e, lumped_T = lumped_T, diffusion = diffusion
    )
    @named shell = CircularWallFEM(
        L = L, N = N, d = dn, t_layer = t_layer, λ = λ, cp = cp, ρ = ρ
    )
    @named surfconv = CylindricalSurfaceConvection(
        L = L, N = N, d = dn +
            2.0 * sum(t_layer), α = α
    )
    systems = [fluid_region, shell, inlet, outlet, surfconv]
    eqs = [
        connect(fluid_region.inlet, inlet)
        connect(fluid_region.outlet, outlet)
        connect(fluid_region.heatport, shell.inner_heatport)
        connect(shell.outer_heatport, surfconv.heatport)
    ]
    return System(eqs, t, [], []; systems = systems, name = name)
end

function Source(; name, p_feed = 100000)
    @named outlet = FluidPort()
    sts = @variables m_flow(t) = 1.0e-6
    eqs = [
        m_flow ~ m_flow_source(t)
        outlet.m ~ -m_flow
        outlet.p ~ p_feed
        outlet.T ~ T_source(t)
    ]
    return compose(System(eqs, t, sts, []; name = name), [outlet])
end

function Sink(; name)
    @named inlet = FluidPort()
    eqs = [
        inlet.T ~ instream(inlet.T),
    ]
    return compose(System(eqs, t, [], []; name = name), [inlet])
end

function TestBenchPreinsulated(;
        name, L = 1.0, dn = 0.05, t_layer = [0.0056, 0.013],
        N = 100, diffusion = true, lumped_T = 20
    )
    @named pipe = PreinsulatedPipe(
        L = L, dn = dn, N = N, diffusion = diffusion,
        t_layer = t_layer, lumped_T = lumped_T
    )
    @named source = Source()
    @named sink = Sink()
    subs = [source, pipe, sink]
    eqs = [
        connect(source.outlet, pipe.inlet)
        connect(pipe.outlet, sink.inlet)
    ]
    return compose(System(eqs, t, [], []; name = name), subs)
end

@named testbench = TestBenchPreinsulated(L = 470, N = 10, dn = 0.3127, t_layer = [0.0056, 0.058])
thermalsys = mtkcompile(testbench)
thermalprob = ODEProblem(
    thermalsys, [v => 12.0 for v in unknowns(thermalsys)], (0.0, 19 * 3600.0);
    sparse = true, warn_initialize_determined = false, initializealg = NoInit()
)
