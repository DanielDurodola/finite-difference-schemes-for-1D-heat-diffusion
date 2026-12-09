# Numerical methods

Let x_i=iΔx and t_n=nΔt, and let r=αΔt/Δx².

## FTCS
Forward Euler in time and a centred second difference in space give

θ_i^(n+1)=θ_i^n+r(θ_(i+1)^n−2θ_i^n+θ_(i−1)^n).

For the one-dimensional diffusion operator, von Neumann analysis gives
amplification G=1−4r sin²(kΔx/2). Requiring |G|≤1 for all wavenumbers yields
0≤r≤1/2. Above this limit, high-frequency grid modes grow.

## BTCS
Backward Euler in time and centred space give

−r θ_(i−1)^(n+1)+(1+2r)θ_i^(n+1)−r θ_(i+1)^(n+1)=θ_i^n.

This is a tridiagonal system solved here with SciPy's banded solver. For the
linear diffusion equation its amplification factor has magnitude no greater
than one for every r≥0: it is unconditionally stable. It is first order in
time and second order in space.

## Crank–Nicolson
Averaging the centred spatial operator at n and n+1 gives

−(r/2)θ_(i−1)^(n+1)+(1+r)θ_i^(n+1)−(r/2)θ_(i+1)^(n+1)
=(r/2)θ_(i−1)^n+(1−r)θ_i^n+(r/2)θ_(i+1)^n.

It is second order in time and space and unconditionally stable in the
linear von Neumann sense. Stability does not guarantee monotone, non-
oscillatory behaviour: for sufficiently large r, high-frequency modes can
have negative amplification factors with magnitude below one.

Stability concerns bounded propagation of perturbations. Accuracy concerns
the difference from the exact solution. A stable method can still be very
inaccurate when Δx or Δt is too large. Consistency plus stability implies
convergence for this well-posed linear initial-boundary-value problem.


## Semi-discrete reference for temporal convergence

To isolate time-integration error, keep the spatial grid fixed and solve the
spatially discretised ODE system exactly in time. For the first sine grid mode,
the centred second-difference operator has eigenvalue

λ_h = -4 sin²(π/[2(N−1)]) / Δx².

Therefore the semi-discrete reference is

θ_h(x_i,t) = A sin(π x_i/L) exp(α λ_h t).

This reference contains the spatial discretisation but no time-stepping error.
Comparing FTCS, BTCS, and Crank–Nicolson against it on a fixed grid isolates
their temporal errors and makes their expected first- and second-order time
convergence measurable.
