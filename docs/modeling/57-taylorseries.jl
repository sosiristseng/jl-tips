#===
# Taylor models: machine-precision ODE integration

[TaylorSeries.jl](https://github.com/JuliaTaylorseries/TaylorSeries.jl) implements arithmetic on truncated power series. Treating the *solution* of an ODE as a power series in time gives the **Taylor method**: the equations of motion become a recursion for the Taylor coefficients, and each step evaluates that polynomial ("jet") to march forward. Because the local Taylor polynomial converges fast, steps can be large while the accuracy stays at machine precision.

This is a modernization of [a notebook by lbenet](https://gist.github.com/lbenet/616fa81f3c12c9cfcf97) (2016), which used the old `Taylor{T}` type. The integration below reproduces its step sizes *exactly* with the current `Taylor1` API.

===#

#---
using TaylorSeries

#===
## `Taylor1` basics

`Taylor1(N)` is the variable `t`, truncated at order `N`. Any Julia function applied to it returns the Taylor expansion, e.g. `sin(t)` or even compositions like `exp(sin(t))`:
===#

#---
t6 = Taylor1(6)

#---
sin(t6)

#---
exp(sin(t6))

#===
## A Taylor step for the pendulum

We integrate the pendulum equation

$$
\dot{x} = v_x, \qquad \dot{v}_x = -\sin x .
$$

Writing the solution around the current time as power series $x(t) = \sum_k x_k t^k$, $v_x(t) = \sum_k c_k t^k$ and matching powers of $t$ in the equations of motion gives the recursion $x_k = c_{k-1}/k$ and $c_k = -[\sin(x(t))]_{k-1}/k$. The key point: the coefficient of order $k$ only needs the equations of motion *linearized* at the current point, and the nonlinear function (`sin`) is evaluated as a Taylor series. So the ODE itself "writes" the coefficients — no derivatives are ever computed by hand.

Note that `Taylor1` indexing is *by order*: `xT[k]` is the coefficient of $t^k$. Also, avoid naming a variable `order`, which would shadow the exported `order()` accessor.
===#

#---
const orderT = 28  # Taylor order
const epsAbs = 1e-20  # target bound for the last coefficients

## Jet step: fill the Taylor coefficients of x(t) and vx(t) up to `orderT`
function jetstep!(xT::Taylor1{Float64}, vxT::Taylor1{Float64})
    for k in 1:order(xT)
        ## sin(xT) is the Taylor expansion of sin(x(t)); its coefficients up
        ## to order k-1 depend only on coefficients of xT up to order k-1,
        ## which are already final at this point of the loop.
        s = sin(xT)
        xT[k]  =  vxT[k-1] / k
        vxT[k] = -s[k-1]   / k
    end
    return nothing
end

#===
The step size is set by requiring the highest coefficients of the jet (which bound the local truncation error) to stay under `epsAbs`: $h \le (\epsilon/|a_p|)^{1/p}$.
===#

#---
## Largest h such that the last two Taylor coefficients are under epsilon
function stepsize(xT::Taylor1{Float64}, epsilon::Real)
    ord = order(xT)
    h = Inf
    for k in (ord-1, ord)
        c = abs(getcoeff(xT, k))
        c > 0 && (h = min(h, (epsilon/c)^(1/k)))
    end
    return h
end

## Integrate with adaptive Taylor steps, collecting the trajectory
function integrate(x0, vx0, tmax; order=orderT, epsilon=epsAbs)
    tV, xV, vxV = [0.0], [x0], [vx0]
    xT, vxT = Taylor1([x0], order), Taylor1([vx0], order)
    t = 0.0
    while t < tmax
        jetstep!(xT, vxT)
        h = min(stepsize(xT, epsilon), stepsize(vxT, epsilon))
        x0, vx0 = xT(h), vxT(h)  # evaluate the jets at h (Horner)
        t += h
        push!(tV, t); push!(xV, x0); push!(vxV, vx0)
        ## Start a new jet at the new state
        xT, vxT = Taylor1([x0], order), Taylor1([vx0], order)
    end
    return tV, xV, vxV
end

#===
Start the pendulum just next to the *inverted* (unstable) equilibrium, `x0 = pi - 0.001`. The energy $E = v_x^2/2 - \cos x$ is conserved, so the energy drift over a long integration is a good accuracy test. The parameters match the original notebook (`order = 28`, `epsilon = 1e-20`):
===#

#---
x0, vx0 = pi - 0.001, 0.0
tV, xV, vxV = integrate(x0, vx0, 73.0)
energy(x, vx) = 0.5*vx^2 - cos(x)
dE = energy.(xV, vxV) .- energy(x0, vx0)
println("$(length(tV)-1) Taylor steps, min h = $(minimum(diff(tV))), max h = $(maximum(diff(tV)))")
println("max |ΔE| = $(maximum(abs.(dE))) ≈ $(round(maximum(abs.(dE))/eps(energy(x0, vx0)), digits=1)) ulp")

#===
## How does RK4 compare?

RK4 is *not* symmetric, so its energy error accumulates secularly. Fixed steps need orders of magnitude more steps to get an energy error $10^5$ times *worse* than the 107 adaptive Taylor steps above:
===#

#---
## u = (x, vx); fixed-step RK4 for the same equation
pendulum(u) = (u[2], -sin(u[1]))

function rk4step(u, h)
    k1 = pendulum(u)
    k2 = pendulum(u .+ (h/2) .* k1)
    k3 = pendulum(u .+ (h/2) .* k2)
    k4 = pendulum(u .+ h .* k3)
    u .+ (h/6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
end

function rk4_drift(u0, tmax, h)
    t, dEmax = 0.0, 0.0
    E0 = energy(u0...)
    u = u0
    while t < tmax
        u = rk4step(u, h)
        t += h
        dEmax = max(dEmax, abs(energy(u...) - E0))
    end
    return dEmax
end

for h in (0.1, 0.01)
    println("RK4, h = $h ($(ceil(Int, 73/h)) steps): max |ΔE| = $(rk4_drift((x0, vx0), 73.0, h))")
end

#===
## Plotting with PythonPlot.jl
===#

#---
import PythonPlot as plt
using LaTeXStrings

fig, ax = plt.subplots(figsize=(7, 3))
ax.plot(tV, xV, label=L"x(t)")
ax.plot(tV, vxV, label=L"v_x(t)")
ax.set_xlabel(L"t")
ax.legend()
fig

#---
fig2, ax2 = plt.subplots(figsize=(7, 3))
ax2.semilogy(tV, max.(abs.(dE), 1e-17))
ax2.set_xlabel(L"t")
ax2.set_ylabel(L"|E(t) - E(0)|")
fig2

#===
## See also

- [TaylorIntegration.jl](https://github.com/JuliaTaylorseries/TaylorIntegration.jl): production-ready Taylor-method integrators (jet steps derived by automatic differentiation, `taylorMethod`, events, sensitivities...), built on TaylorSeries.jl.
- [TaylorModels.jl](https://github.com/JuliaTaylorseries/TaylorModels.jl): *rigorous* Taylor models with validated bounds.
- For long-time conservative dynamics without Taylor methods, use a symplectic integrator, e.g. `VerletIntegrator` from DifferentialEquations.jl.
===#
