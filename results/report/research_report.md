# Stability, Accuracy, and Computational Efficiency of Explicit and Implicit Finite-Difference Schemes for One-Dimensional Heat Diffusion

**Daniel Durodola**  
Department of Physics, University of Lagos, Nigeria  
**Manuscript type:** Computational and numerical-methods study  
**Software release:** 1.0.0  
**Date:** 4 December 2026

---

## Abstract

Finite-difference approximations to parabolic partial differential equations exhibit distinct stability, accuracy, and computational-cost characteristics that must be evaluated separately. This study implements and compares three standard schemes for one-dimensional transient heat conduction: forward-time centred-space (FTCS), backward-time centred-space (BTCS), and Crank–Nicolson. A homogeneous rod with constant thermal diffusivity, fixed-temperature endpoints, and a first sine eigenmode as its initial excess-temperature profile provides a closed-form analytical reference. The numerical investigation combines analytical validation, a controlled high-frequency perturbation experiment, a discrete modal amplification test, independent spatial and temporal convergence studies, and repeated runtime measurements. The measured spatial orders are 2.018, 1.963, and 1.990 for FTCS, BTCS, and Crank–Nicolson, respectively. Temporal refinement against an exact-in-time semi-discrete reference gives orders 1.000, 1.000, and 2.007, consistent with the formal time accuracy of the schemes. The highest-grid-mode test at diffusion number r = 0.75 yields amplification factors −1.997, +0.250, and −0.200, respectively, directly exposing FTCS instability and the damping behaviour of the implicit schemes. At r = 5, Crank–Nicolson remains bounded but has a negative amplification factor (−0.818), illustrating that unconditional stability does not imply non-oscillatory damping. Runtime measurements show that the explicit implementation is less expensive per simulated step in the tested implementation, while method selection remains dependent on the required accuracy, admissible time step, and stability constraints. The study provides a reproducible verification benchmark and a transparent comparison of established numerical methods; it does not propose a new discretisation scheme.

**Keywords:** heat equation; finite differences; FTCS; BTCS; Crank–Nicolson; von Neumann stability; convergence order; numerical diffusion; computational efficiency.

## 1. Introduction

Diffusion equations are among the canonical models of continuum physics. They describe the redistribution of conserved quantities under constitutive flux laws and appear in thermal transport, mass diffusion, and related dissipative processes. Although the governing equations are often compact, their numerical solution requires decisions about spatial discretisation, time integration, stability, accuracy, and computational cost.

For the one-dimensional heat equation, three widely used finite-difference schemes provide a useful comparison. FTCS evaluates the spatial derivative at the known time level and advances the solution explicitly. It is straightforward and inexpensive per step, but its time step is constrained by a stability condition. BTCS evaluates the spatial operator at the new time level and requires the solution of a linear system at each step. Crank–Nicolson averages the spatial operator across the old and new time levels; it is second order in time but also requires an implicit solve.

A meaningful comparison must avoid conflating stability with accuracy. An unconditionally stable scheme may still be inaccurate when the grid is too coarse or the time step is too large. Further, Crank–Nicolson can preserve sign-alternating high-frequency components at large time steps even though their amplitudes do not grow. Likewise, a smooth initial condition may fail to excite the modes responsible for a method's instability. These considerations motivate the controlled numerical experiments used here.

The objectives are to: (i) implement the three schemes using a common physical model and spatial grid; (ii) validate the implementations against an analytical solution; (iii) measure high-frequency amplification; (iv) estimate spatial and temporal convergence orders using separate experimental designs; and (v) compare implementation-level runtime and error. The contribution is a reproducible, carefully controlled comparative study rather than a new numerical method or a new stability theorem.

## 2. Physical model and analytical reference

### 2.1 Governing equation

Consider a homogeneous, isotropic rod occupying 0 ≤ x ≤ L. Let T(x,t) denote temperature, k thermal conductivity, ρ density, and c_p specific heat capacity. Under Fourier conduction, constant material properties, negligible transverse temperature gradients, and no internal heat generation, local energy conservation gives

\[
\rho c_p\frac{\partial T}{\partial t}=k\frac{\partial^2T}{\partial x^2}.
\]

Defining thermal diffusivity α = k/(ρc_p) gives

\[
\frac{\partial T}{\partial t}=\alpha\frac{\partial^2T}{\partial x^2},\qquad 0<x<L,\quad t>0. \tag{1}
\]

The endpoints are maintained at a common fixed temperature T_b:

\[
T(0,t)=T(L,t)=T_b. \tag{2}
\]

The initial temperature distribution is

\[
T(x,0)=T_b+A\sin\left(\frac{\pi x}{L}\right), \tag{3}
\]

where A is the initial excess-temperature amplitude.

### 2.2 Excess-temperature transformation

Introduce θ(x,t)=T(x,t)−T_b. Since T_b is constant in space and time, θ satisfies the same diffusion equation as T, while the boundary conditions become homogeneous:

\[
\frac{\partial\theta}{\partial t}=\alpha\frac{\partial^2\theta}{\partial x^2},\quad
\theta(0,t)=\theta(L,t)=0,\quad
\theta(x,0)=A\sin\left(\frac{\pi x}{L}\right). \tag{4}
\]

This transformation is computationally convenient because the fixed-temperature boundary values are represented by zero excess temperature. The physical temperature is recovered from T=T_b+θ.

### 2.3 Analytical solution

The sine profile is selected because it satisfies both homogeneous Dirichlet boundary conditions and is an eigenfunction of the second spatial derivative. Substitution of a separated solution θ=X(x)G(t) into Equation (4) yields the first eigenmode solution

\[
\boxed{\theta(x,t)=A\sin\left(\frac{\pi x}{L}\right)
\exp\left[-\alpha\left(\frac{\pi}{L}\right)^2t\right].} \tag{5}
\]

The corresponding physical temperature is T(x,t)=T_b+θ(x,t). Equation (5) is used as a continuous analytical benchmark for validation and spatial-convergence measurements. The single-mode initial condition is not intended to represent every possible physical temperature profile; it is chosen because its exact evolution is known and therefore provides a stringent code-verification reference.

### 2.4 Baseline parameters and assumptions

The baseline parameters are listed in Table 1.

**Table 1. Baseline physical parameters.**

| Parameter | Symbol | Value | Unit |
|---|---:|---:|---|
| Rod length | L | 1.0 | m |
| Thermal diffusivity | α | 1.0 × 10⁻⁴ | m² s⁻¹ |
| Initial excess amplitude | A | 100 | K |
| Boundary temperature | T_b | 300 | K |
| Baseline final time | t_f | 1000 | s |

The model assumes constant diffusivity, one-dimensional conduction, ideal fixed-temperature boundaries, no advection, no radiation, no contact resistance, and no volumetric heat source. The parameters define a numerical benchmark and are not fitted to a particular material or laboratory apparatus.

## 3. Finite-difference formulation

### 3.1 Spatial and temporal grids

Let N_x equally spaced nodes span the rod. The grid spacing is

\[
\Delta x=\frac{L}{N_x-1},\qquad x_i=i\Delta x,
\]

and the time levels are t_n=nΔt for a nominal time step Δt. Define the diffusion number

\[
r=\frac{\alpha\Delta t}{(\Delta x)^2}. \tag{6}
\]

The centred second-difference approximation to the spatial derivative is

\[
\left.\frac{\partial^2\theta}{\partial x^2}\right|_i
\approx\frac{\theta_{i+1}-2\theta_i+\theta_{i-1}}{(\Delta x)^2}. \tag{7}
\]

The endpoint excess temperatures are set to zero at every time level. Only the N_x−2 interior unknowns are advanced.

### 3.2 FTCS scheme

Forward Euler time integration and the centred spatial difference give

\[
\theta_i^{n+1}=\theta_i^n+r(\theta_{i+1}^n-2\theta_i^n+\theta_{i-1}^n). \tag{8}
\]

All terms on the right-hand side are known at time level n, so no linear system is required. For the one-dimensional diffusion operator, the von Neumann amplification factor is

\[
G_{\mathrm{FTCS}}=1-4r\sin^2\left(\frac{k\Delta x}{2}\right). \tag{9}
\]

Requiring |G|≤1 for all resolvable wavenumbers gives the familiar condition

\[
0\le r\le\frac12. \tag{10}
\]

FTCS is first order in time and second order in space. The implementation rejects r>1/2 by default. Unstable time steps are permitted only when the caller explicitly sets `allow_unstable=True`, as is done in the controlled stability experiment.

### 3.3 BTCS scheme

Backward Euler time integration gives

\[
-r\theta_{i-1}^{n+1}+(1+2r)\theta_i^{n+1}-r\theta_{i+1}^{n+1}=\theta_i^n. \tag{11}
\]

The new-time-level values are coupled, producing a tridiagonal linear system. For linear diffusion, the BTCS amplification factor for a Fourier mode is

\[
G_{\mathrm{BTCS}}=\frac{1}{1+4r\sin^2(k\Delta x/2)}, \tag{12}
\]

which has magnitude no greater than one for r≥0. BTCS is therefore unconditionally stable for this linear problem. Its formal accuracy is first order in time and second order in space.

### 3.4 Crank–Nicolson scheme

Crank–Nicolson averages the spatial operator at time levels n and n+1:

\[
-\frac r2\theta_{i-1}^{n+1}+(1+r)\theta_i^{n+1}-\frac r2\theta_{i+1}^{n+1}
=\frac r2\theta_{i-1}^{n}+(1-r)\theta_i^n+\frac r2\theta_{i+1}^{n}. \tag{13}
\]

Its amplification factor is

\[
G_{\mathrm{CN}}=\frac{1-2r\sin^2(k\Delta x/2)}
{1+2r\sin^2(k\Delta x/2)}. \tag{14}
\]

The magnitude of this factor does not exceed one for r≥0, so Crank–Nicolson is unconditionally stable in the linear von Neumann sense. However, the numerator can be negative. High-frequency components may therefore alternate in sign between time steps while decaying in magnitude. The method is second order in time and second order in space.

### 3.5 Implicit linear algebra

For both implicit schemes, the interior equations form a tridiagonal system. The implementation stores the three diagonals in compact banded form and solves the system using SciPy's `solve_banded` routine. The endpoint values are excluded from the unknown vector and remain fixed at zero excess temperature. The final time is reached exactly by shortening the final step if the requested time interval is not an integer multiple of the nominal step.

## 4. Numerical diagnostics

Let θ_i^num and θ_i^ref denote numerical and reference values on the same grid. The pointwise error is e_i=θ_i^num−θ_i^ref. Three diagnostics are reported:

\[
E_\infty=\max_i|e_i|,\qquad
\mathrm{RMSE}=\sqrt{\frac{1}{N_x}\sum_i e_i^2}, \tag{15}
\]

\[
E_{L_2,\mathrm{rel}}=
\frac{\|\boldsymbol{\theta}^{\mathrm{num}}-\boldsymbol{\theta}^{\mathrm{ref}}\|_2}
{\|\boldsymbol{\theta}^{\mathrm{ref}}\|_2}. \tag{16}
\]

The relative L2 measure is the unweighted discrete vector norm ratio. It is used consistently across methods on a common grid. It should not be confused with a continuous integral norm unless an appropriate quadrature weighting is applied.

## 5. Experimental methodology

### 5.1 Analytical validation

The baseline validation uses N_x=81 and Δt=0.5 s. Since Δx=1/80 m, the diffusion number is r=0.32, within the FTCS stability limit. Each method is integrated to t_f=1000 s and compared with Equation (5). The three error measures in Equations (15)–(16) are written to `results/data/validation.csv`.

### 5.2 Controlled stability experiment

A smooth sine profile alone is not sufficient to reveal the growth of the highest resolvable FTCS mode. The stability experiment therefore uses N_x=51 and superimposes a small grid-scale sine perturbation on the first sine mode:

\[
\theta_i(0)=A\sin\left(\frac{\pi i}{N_x-1}\right)
+10^{-3}\sin\left(\frac{(N_x-2)\pi i}{N_x-1}\right)\;\mathrm{K}. \tag{17}
\]

The perturbation amplitude is 10⁻³ K, small compared with the 100 K primary mode. The final time is 120 s, selected so that each tested nominal time step divides the horizon exactly. The tested diffusion numbers are r∈{0.25, 0.50, 0.75, 2, 5}. The maximum absolute excess temperature over the complete simulation is recorded. The FTCS solver's stability guard is explicitly bypassed for this experiment only.

A second, one-step spectral test isolates the highest interior sine mode m=N_x−2. For this discrete mode, the theoretical amplification factors are

\[
G_{\mathrm{FTCS}}=1-4r s_m,\quad
G_{\mathrm{BTCS}}=\frac{1}{1+4r s_m},\quad
G_{\mathrm{CN}}=\frac{1-2r s_m}{1+2r s_m},\tag{18}
\]

where \(s_m=\sin^2[m\pi/(2(N_x-1))]\). The measured factor is obtained by projecting the updated vector onto the original mode. This directly checks the implemented update operators against their theoretical modal behaviour.

### 5.3 Spatial convergence

Spatial convergence is measured on N_x∈{21,41,81,161}. A common fixed time step is selected from the finest grid so that r=0.01 at N_x=161. The time step is then held constant across all four grids, and the solutions are compared at t=1 s with the continuous analytical solution. This short horizon and small time step are selected to make temporal error subordinate to spatial error. A least-squares fit of log(RMSE) against log(Δx) gives the observed spatial order.

### 5.4 Temporal convergence

Temporal convergence is measured on a fixed grid with N_x=81. The diffusion number is varied over r∈{0.40,0.20,0.10,0.05,0.025}, corresponding to five time-step sizes. Comparison directly with the continuous analytical solution would mix spatial and temporal errors. Instead, the numerical time integrators are compared with the exact-in-time solution of the semi-discrete spatial system.

For the first discrete sine mode, the centred-difference operator has eigenvalue

\[
\lambda_h=-\frac{4}{(\Delta x)^2}
\sin^2\left(\frac{\pi}{2(N_x-1)}\right). \tag{19}
\]

The semi-discrete reference is therefore

\[
\theta_{h,i}(t)=A\sin\left(\frac{\pi x_i}{L}\right)\exp(\alpha\lambda_h t). \tag{20}
\]

Equation (20) retains spatial discretisation but removes time-integration error. Fitting log(RMSE) against log(Δt) estimates the temporal order independently of the spatial-error floor.

### 5.5 Computational efficiency

The efficiency experiment uses N_x∈{51,101,201,401} and r∈{0.20,0.45}, with a 300 s horizon. Each configuration is warmed up once and timed over five measured repetitions using `time.perf_counter`. Median runtime is reported as the primary statistic, alongside the mean, sample standard deviation, minimum, and maximum. The final numerical error is also recorded. These timings include the Python/SciPy implementation and are not intended as hardware-independent complexity constants.

## 6. Results

### 6.1 Analytical validation

**Table 2. Final-time analytical validation for N_x=81 and Δt=0.5 s (r=0.32).**

| Method | Maximum absolute error (K) | RMSE (K) | Relative L2 error |
|---|---:|---:|---:|
| FTCS | 0.004350 | 0.003057 | 1.17 × 10⁻⁴ |
| BTCS | 0.013801 | 0.009698 | 3.70 × 10⁻⁴ |
| Crank–Nicolson | 0.004727 | 0.003321 | 1.27 × 10⁻⁴ |

All three numerical solutions closely reproduce the analytical benchmark at this resolution. FTCS has the lowest RMSE in this particular configuration, followed closely by Crank–Nicolson. BTCS has the largest error for this selected step size. This ordering is not universal: it depends on the grid, time step, final time, and error measure. In particular, a single error comparison should not be used to infer the formal temporal order of a scheme.

### 6.2 Stability and modal amplification

The controlled transient experiment shows that FTCS remains bounded for r=0.25 and r=0.50, but the high-frequency perturbation grows rapidly when r exceeds 0.5. The maximum absolute excess temperature reaches approximately 1.04 × 10⁹ K at r=0.75, 4.67 × 10⁹ K at r=2, and 4.68 × 10⁴ K at r=5. The lower finite-horizon maximum at r=5 compared with r=2 is not evidence of improved stability: the time step is larger, so fewer amplification steps occur during the fixed 120 s horizon. The one-step amplification factors show the per-step instability directly.

BTCS and Crank–Nicolson remain bounded in the same transient tests. The direct highest-mode results are summarised in Table 3.

**Table 3. Highest-grid-mode amplification factors.**

| Diffusion number | FTCS | BTCS | Crank–Nicolson |
|---:|---:|---:|---:|
| r=0.75 | −1.997 | +0.250 | −0.200 |
| r=5.00 | −18.980 | +0.0477 | −0.818 |

For r=0.75, the magnitude of the FTCS amplification factor exceeds one, so the mode grows and changes sign at every step. BTCS and Crank–Nicolson damp the mode. At r=5, Crank–Nicolson's amplification factor is negative but has magnitude below one. This is stable decay with sign alternation, not monotonic damping. BTCS strongly damps the same mode. The numerical factors agree with the theoretical expressions in Equation (18) to the reported precision.

### 6.3 Spatial convergence

**Table 4. Observed spatial convergence orders.**

| Method | Observed order | Log-log R² | Refinement levels |
|---|---:|---:|---:|
| FTCS | 2.018 | 0.999924 | 4 |
| BTCS | 1.963 | 0.999970 | 4 |
| Crank–Nicolson | 1.990 | 0.999998 | 4 |

The measured slopes are close to two for all three methods, consistent with the centred second-order spatial discretisation. BTCS is slightly below two over this finite refinement range; the high log-log fit quality indicates a nearly linear trend in the log-log coordinates, but does not remove finite-resolution and residual temporal-error effects. The spatial study is therefore interpreted as numerical evidence of second-order spatial behaviour over the tested range, not as a proof of asymptotic order.

### 6.4 Temporal convergence

**Table 5. Observed temporal convergence orders using the semi-discrete reference.**

| Method | Observed order | Log-log R² | Formal temporal order |
|---|---:|---:|---:|
| FTCS | 1.000 | 1.000000 | 1 |
| BTCS | 1.000 | 1.000000 | 1 |
| Crank–Nicolson | 2.007 | 0.999990 | 2 |

The temporal refinement recovers the expected first-order behaviour of FTCS and BTCS and second-order behaviour of Crank–Nicolson. The semi-discrete reference is essential here: it removes the spatial truncation component from the measured error, allowing the temporal integration error to dominate. The near-unity fit coefficients of determination indicate a strong power-law trend over the five tested step sizes.

### 6.5 Computational efficiency

At N_x=401 and r=0.20, all methods use 24,000 time steps. The median runtimes and errors are shown in Table 6.

**Table 6. Runtime and RMSE at N_x=401 and r=0.20 (five measured repetitions).**

| Method | Median runtime (s) | Sample standard deviation (s) | RMSE (K) |
|---|---:|---:|---:|
| FTCS | 0.1562 | 0.0029 | 1.6 × 10⁻⁵ |
| BTCS | 0.9428 | 0.0384 | 1.76 × 10⁻⁴ |
| Crank–Nicolson | 1.1499 | 0.0501 | 8.0 × 10⁻⁵ |

For this implementation and configuration, FTCS has the lowest runtime. The implicit methods incur the cost of solving a tridiagonal system at every time step. However, the comparison is not a universal ranking of algorithmic efficiency: the selected diffusion number determines the number of time steps, the linear algebra implementation affects the measured cost, and an implicit method may be advantageous when a larger stable time step is needed. At fixed r and grid size the step count is common, while at fixed target accuracy the schemes may require different resolutions and time steps. Method selection should therefore be based on accuracy and stability requirements as well as runtime.

## 7. Discussion

The experiments demonstrate why numerical methods should be assessed using several complementary diagnostics. The analytical validation confirms that all three implementations reproduce the expected first-mode decay with small error under the baseline configuration. The fact that FTCS slightly outperforms Crank–Nicolson in that one comparison does not contradict the latter's second-order temporal accuracy. Formal order describes asymptotic error scaling as the time step is refined, not the error ranking at one finite step size. The temporal convergence study, designed to isolate time integration error, provides the relevant evidence for that distinction.

The stability experiment deliberately excites a grid-scale mode. This is important because a smooth first eigenmode is not sufficient to expose the FTCS instability threshold: each discrete sine mode evolves independently for this linear constant-coefficient problem, and a low mode can remain well behaved even when the method is unstable to high-frequency perturbations. The measured high-mode amplification factors agree with the von Neumann predictions. FTCS becomes unstable when the highest-mode amplification magnitude exceeds one. BTCS damps the mode for all tested diffusion numbers. Crank–Nicolson also remains bounded, but its negative high-mode factor at large r indicates sign alternation. Thus, unconditional stability must not be interpreted as unconditional monotonicity or high-frequency smoothing.

The spatial and temporal convergence experiments are separated intentionally. A coupled refinement that changes Δx and Δt simultaneously can be useful for an overall error study, but it does not isolate either order without further analysis. Here, the spatial study holds a sufficiently small time step fixed, while the temporal study holds the grid fixed and uses a semi-discrete reference. The observed slopes are consistent with second-order spatial accuracy for all methods and with the expected first- and second-order temporal accuracies.

The runtime experiment shows the cost of the current implementation, not the intrinsic cost of an abstract numerical scheme. The explicit method performs vectorised updates, whereas the implicit methods invoke a banded linear solve at each time step. Further optimisation, such as reusing matrix factorizations for fixed time steps or using a specialised tridiagonal solver, could change the measured timings. Such optimisations would need their own verification tests and should be applied consistently before making stronger performance claims.

## 8. Limitations and scope

Several limitations delimit the conclusions. First, the physical model is linear, one-dimensional, homogeneous, and uses constant thermal diffusivity with ideal fixed-temperature endpoints. It omits variable material properties, nonlinear radiation, advection, internal sources, contact resistance, and multidimensional effects. Second, the initial condition is a single sine eigenmode, chosen for analytical tractability. The controlled high-frequency perturbation supplements this smooth mode for stability testing, but neither profile represents the full range of practical initial and boundary conditions.

Third, the spatial-order estimate is based on four grid levels and a finite time horizon. The time step is deliberately small to reduce temporal contamination, but the measured order remains an empirical slope over a finite range. Fourth, the temporal order is measured using a semi-discrete reference for the first sine mode; it isolates time integration for this eigenmode but does not establish performance for arbitrary initial data or nonlinear equations. Fifth, the runtime experiment uses five repetitions in one execution environment. It reports variability but cannot establish hardware-independent speed rankings. The timings include implementation overhead and are not optimised algorithmic benchmarks.

The study is consequently best understood as a reproducible verification and comparative-methods benchmark for standard finite-difference schemes. It does not claim novelty in the schemes themselves, nor does it establish a new stability result.

## 9. Reproducibility and data availability

The software repository contains the solver implementation, experiment scripts, automated tests, CSV data, figures, and this manuscript. The experiment datasets and environment metadata are regenerated from the repository root with `python scripts/run_all.py`. Figures are then regenerated from the CSV files with `python scripts/generate_figures.py`.

The test suite is run with:

```bash
pytest -q
```

The release test suite completed with 18 passing tests in the reference execution environment. The generated CSV files are retained in `results/data/`, while all figures are retained in `results/figures/`. `run_metadata.json` records the Python version, package versions, platform, and generation timestamp. Runtime values should be regenerated on the machine of interest. A DOI should be cited only after a public archive deposit has been completed and a DOI has been assigned.

## 10. Conclusion

A common one-dimensional heat-diffusion benchmark has been used to compare FTCS, BTCS, and Crank–Nicolson in terms of analytical accuracy, stability, convergence, and implementation-level computational cost. The numerical validation errors are small for the selected baseline. A controlled highest-grid-mode perturbation exposes the FTCS stability restriction and confirms the bounded modal amplification of the implicit schemes. The measured spatial orders are close to two for all three methods, while temporal refinement recovers first-order convergence for FTCS and BTCS and second-order convergence for Crank–Nicolson. The results also show that Crank–Nicolson can exhibit sign-alternating high-frequency decay at large time steps despite remaining linearly stable.

No single method is universally best. FTCS is simple and inexpensive per step but requires a restrictive time step. BTCS provides strong damping and unconditional stability at the cost of an implicit solve and first-order temporal accuracy. Crank–Nicolson improves temporal accuracy but may retain oscillatory high-frequency components for large time steps. A defensible method choice must consider the required accuracy, stability margin, monotonicity, and computational budget together.

## References

1. Crank, J. (1975). *The Mathematics of Diffusion* (2nd ed.). Oxford University Press.
2. Crank, J., & Nicolson, P. (1947). A practical method for numerical evaluation of solutions of partial differential equations of the heat-conduction type. *Proceedings of the Cambridge Philosophical Society, 43*(1), 50–67. https://doi.org/10.1017/S0305004100023197
3. LeVeque, R. J. (2007). *Finite Difference Methods for Ordinary and Partial Differential Equations: Steady-State and Time-Dependent Problems*. Society for Industrial and Applied Mathematics. https://doi.org/10.1137/1.9780898717839
4. Morton, K. W., & Mayers, D. F. (2005). *Numerical Solution of Partial Differential Equations: An Introduction* (2nd ed.). Cambridge University Press.
5. Smith, G. D. (1985). *Numerical Solution of Partial Differential Equations: Finite Difference Methods* (3rd ed.). Oxford University Press.

---

## Figure guide

The repository contains thirteen generated figures. The main manuscript figures are:

- **Figure 1:** Initial excess-temperature distribution (`01_initial_condition.png`).
- **Figure 2:** Time evolution under Crank–Nicolson (`02_temperature_evolution.png`).
- **Figure 3:** Numerical solutions compared with the analytical solution (`03_numerical_vs_analytical.png`).
- **Figure 4:** Final-time error distributions (`04_error_distribution.png`).
- **Figure 5:** Spatial convergence (`05_spatial_convergence.png`).
- **Figure 6:** Temporal convergence against the semi-discrete reference (`06_temporal_convergence.png`).
- **Figure 7:** Controlled stability experiment (`07_stability.png`).
- **Figure 8:** Validation RMSE comparison (`08_method_comparison.png`).
- **Figure 9:** Runtime versus spatial resolution (`09_runtime_resolution.png`).
- **Figure 10:** Accuracy versus computational cost (`10_accuracy_cost.png`).
- **Figure 11:** Magnitude of highest-mode amplification (`11_high_frequency_amplification.png`).
- **Figure 12:** Observed spatial and temporal convergence orders (`12_observed_convergence_orders.png`).
- **Figure 13:** Signed theoretical and measured highest-mode amplification (`13_signed_high_frequency_amplification.png`).
