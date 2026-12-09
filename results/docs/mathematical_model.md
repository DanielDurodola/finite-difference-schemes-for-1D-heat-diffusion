# Physical and mathematical model

The model is one-dimensional conduction in a homogeneous, isotropic rod. The
temperature field is T(x,t), thermal diffusivity is α (m² s⁻¹), x is position
(m), and t is time (s). Fourier's law combined with local energy conservation,
constant material properties, and no internal heat generation gives

∂T/∂t = α ∂²T/∂x².

We write T = T_b + θ, where both ends are maintained at the same fixed
temperature T_b. The excess temperature therefore satisfies θ(0,t)=θ(L,t)=0.
Initially θ(x,0)=A sin(πx/L). Separation of variables gives the exact
single-mode solution θ=A sin(πx/L) exp[-α(π/L)²t].

Assumptions: constant α; no advection, radiation, contact resistance, or
volumetric source; a slender rod with negligible transverse gradients; fixed
Dirichlet endpoints; continuum Fourier conduction. The single sine mode is
chosen because it is an eigenfunction of the second spatial derivative and
therefore admits a closed-form reference solution.
