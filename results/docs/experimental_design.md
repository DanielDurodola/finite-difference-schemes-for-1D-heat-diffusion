# Experimental design

The baseline SI problem uses L=1 m, α=10⁻⁴ m²/s, A=100 K, T_b=300 K and t_final=1000 s. Shorter horizons are used for parameter sweeps.

1. **Analytical validation:** compare final-time numerical excess temperature with the continuous analytical eigenmode and report maximum absolute error, RMSE and relative L2 error.
2. **Stability:** vary r over 0.25, 0.50, 0.75, 2 and 5. The transient stability runs superimpose a small (10⁻³ K) highest-grid sine mode on the smooth first mode, so unstable high-frequency growth is deliberately excited rather than left to round-off. The final time is 120 s so each requested time step divides the horizon exactly. FTCS rejects r>0.5 by default; the stability experiment explicitly opts in to unstable runs. A separate one-step modal test compares measured amplification with theoretical factors.
3. **Spatial convergence:** use Nx=21, 41, 81 and 161 with one fixed, sufficiently small Δt selected from the finest grid (r=0.01 on the finest grid). Compare against the continuous analytical solution. This is designed to make spatial error dominant and estimate spatial order.
4. **Temporal convergence:** hold Nx=81 fixed and use r=0.40, 0.20, 0.10, 0.05 and 0.025. Compare against the exact-in-time solution of the semi-discrete centred-difference operator. This removes the spatial-error floor and isolates time-integration error.
5. **Observed orders:** estimate slopes by least-squares regression of log(RMSE) against log(Δx) or log(Δt); report the fitted R² and refinement levels. These are empirical slopes over the tested range, not universal constants.
6. **Efficiency:** use one warm-up and five measured repetitions. Report median, mean, sample standard deviation, minimum and maximum runtime. Timings are hardware- and load-dependent.
7. **Reproducibility:** `python scripts/run_all.py` regenerates CSV datasets and run metadata; `python scripts/generate_figures.py` regenerates all figures from those datasets.

The solver shortens the final step when necessary to hit the requested final time. For the spatial and temporal convergence sweeps, the selected time steps divide the simulation horizons exactly.
