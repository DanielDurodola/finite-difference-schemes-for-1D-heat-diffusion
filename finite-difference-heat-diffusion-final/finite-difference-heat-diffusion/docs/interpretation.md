# Interpreting the results

Use the CSV files as the numerical record and the figures as visual summaries. FTCS should remain stable for r≤1/2 and amplify sufficiently high-frequency modes when r>1/2. BTCS damps all modes for the linear diffusion problem. Crank–Nicolson is linearly stable but can retain sign-alternating high-frequency components for large time steps.

The stability transient uses a smooth first sine mode; it is complemented by a deliberately excited highest-grid sine mode, which directly tests one-step amplification. The mode experiment is a discrete spectral test, not a substitute for a general nonlinear stability analysis.

The spatial study holds Δt fixed at a small value chosen using the finest grid, so the time error is designed to be smaller than the spatial error. The temporal study fixes the spatial grid and compares with the exact-in-time semi-discrete reference. Read `convergence_orders.csv` together with `convergence.csv`; observed orders depend on the selected refinement range and should be interpreted alongside the log-log fit quality.

Efficiency measurements include solver overhead and are implementation-level comparisons. They are not hardware-independent complexity constants, nor do they compare optimised implementations. Repeat them on the same machine when comparing code revisions.
