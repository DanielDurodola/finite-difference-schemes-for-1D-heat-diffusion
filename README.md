# Stability, Accuracy, and Computational Efficiency of Explicit and Implicit Finite-Difference Schemes for One-Dimensional Heat Diffusion

**A reproducible computational-physics study of FTCS, BTCS, and Crank–Nicolson.**

[![Tests](https://img.shields.io/badge/tests-18%20passed-brightgreen)](#verification)
[![Python](https://img.shields.io/badge/python-%3E%3D3.10-blue)](#installation)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25019180.svg)](https://doi.org/10.5281/zenodo.25019180)
[![SWHID](https://archive.softwareheritage.org/badge/swh:1:dir:7ab251e71ca0182a90083bb25ad209f86f9aa320/)](https://archive.softwareheritage.org/swh:1:dir:7ab251e71ca0182a90083bb25ad209f86f9aa320/)

## Overview

This repository contains an independently implemented finite-difference solver and a reproducible numerical investigation of one-dimensional transient heat diffusion in a homogeneous rod. It compares three standard time-integration schemes:

- **FTCS** — forward-time, centred-space; explicit and conditionally stable.
- **BTCS** — backward-time, centred-space; implicit and unconditionally stable for the linear diffusion problem.
- **Crank–Nicolson** — trapezoidal time-centering; implicit, second-order accurate in time, and unconditionally stable in the linear von Neumann sense.

The study is deliberately designed to separate different numerical questions rather than collapse them into a single error comparison. It includes analytical validation, a controlled high-frequency stability experiment, a discrete modal amplification test, spatial and temporal convergence studies, and repeated runtime measurements. Numerical datasets are retained as CSV files and figures are generated from those datasets.

## Research questions

1. Under what diffusion-number conditions does FTCS remain stable, and how do the implicit methods respond to the same high-frequency perturbation?
2. Do the numerical solutions reproduce the analytical single-mode heat-diffusion solution?
3. Do the measured spatial and temporal convergence orders agree with the formal orders of the schemes?
4. How do accuracy and measured computational cost vary with spatial resolution and time-step selection?
5. What trade-offs distinguish the three methods for this one-dimensional benchmark?

## Physical model

For a homogeneous rod of length \(L\), constant thermal diffusivity \(\alpha\), and no internal heat generation,

\[
\frac{\partial T}{\partial t}=\alpha\frac{\partial^2T}{\partial x^2},\qquad 0<x<L.
\]

The endpoints are maintained at a fixed temperature \(T_b\):

\[
T(0,t)=T(L,t)=T_b.
\]

The initial condition is a single sine mode,

\[
T(x,0)=T_b+A\sin\left(\frac{\pi x}{L}\right).
\]

Defining excess temperature \(\theta=T-T_b\) gives homogeneous Dirichlet boundary conditions and the exact solution

\[
\theta(x,t)=A\sin\left(\frac{\pi x}{L}\right)
\exp\left[-\alpha\left(\frac{\pi}{L}\right)^2t\right].
\]

The baseline parameters are \(L=1\,\mathrm{m}\), \(\alpha=10^{-4}\,\mathrm{m^2/s}\), \(A=100\,\mathrm{K}\), \(T_b=300\,\mathrm{K}\), and \(t_f=1000\,\mathrm{s}\). The model is a verification benchmark, not a calibrated model of a particular material or experiment.

## Numerical methods

With \(\Delta x=L/(N_x-1)\), time step \(\Delta t\), and diffusion number \(r=\alpha\Delta t/\Delta x^2\), the schemes are:

**FTCS**

\[
\theta_i^{n+1}=\theta_i^n+r(\theta_{i+1}^n-2\theta_i^n+\theta_{i-1}^n),
\]

with the one-dimensional stability condition \(0\le r\le 1/2\).

**BTCS**

\[
-r\theta_{i-1}^{n+1}+(1+2r)\theta_i^{n+1}-r\theta_{i+1}^{n+1}=\theta_i^n.
\]

**Crank–Nicolson**

\[
-\frac r2\theta_{i-1}^{n+1}+(1+r)\theta_i^{n+1}-\frac r2\theta_{i+1}^{n+1}
=\frac r2\theta_{i-1}^{n}+(1-r)\theta_i^n+\frac r2\theta_{i+1}^{n}.
\]

All spatial discretisations are second order. FTCS and BTCS are first order in time; Crank–Nicolson is second order in time. The implicit systems are tridiagonal and are solved with SciPy's banded linear solver.

## Repository structure

```text
finite-difference-heat-diffusion/
├── README.md
├── CITATION.cff
├── LICENSE
├── pyproject.toml
├── requirements.txt
├── CHANGELOG.md
├── docs/
│   ├── experimental_design.md
│   ├── interpretation.md
│   ├── mathematical_model.md
│   └── numerical_methods.md
├── report/
│   ├── research_report.md
│   ├── manuscript.docx
│   └── manuscript.pdf
├── scripts/
│   ├── run_all.py
│   ├── run_validation.py
│   ├── run_stability.py
│   ├── run_convergence.py
│   └── run_efficiency.py
├── src/heat_diffusion/
│   ├── analytical.py
│   ├── diagnostics.py
│   ├── experiments.py
│   ├── parameters.py
│   ├── plotting.py
│   ├── schemes.py
│   └── solvers.py
├── tests/
└── results/
    ├── data/
    └── figures/
```

## Installation

Python 3.10 or newer is recommended.

```bash
# Create and activate a virtual environment
python -m venv .venv

# Windows PowerShell
.venv\Scripts\Activate.ps1

# macOS / Linux
source .venv/bin/activate

python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
```

If editable installation is unavailable, install the dependencies and set the source path:

```bash
python -m pip install -r requirements.txt

# Windows PowerShell
$env:PYTHONPATH = "src"

# macOS / Linux
export PYTHONPATH=src
```

## Reproduce the complete study

From the repository root:

```bash
python scripts/run_all.py
python scripts/generate_figures.py
```

The first command regenerates all experiment CSVs and the run metadata record. The second command regenerates all figures from the CSV datasets. Keeping figure generation separate makes it possible to update plots without repeating the numerical experiments. The numerical outputs are deterministic apart from wall-clock timing measurements. Timing values are expected to vary with hardware, operating-system load, Python and numerical-library versions.

Individual experiment commands are also available:

```bash
python scripts/run_validation.py
python scripts/run_stability.py
python scripts/run_convergence.py
python scripts/run_efficiency.py
```

## Experimental design and outputs

### Analytical validation

The baseline validation uses \(N_x=81\) and \(\Delta t=0.5\,\mathrm{s}\), corresponding to \(r=0.32\). Each method is compared at the final time with the continuous analytical solution. The reported metrics are maximum absolute error, root-mean-square error (RMSE), and relative discrete L2 error.

### Stability

The transient stability experiment uses \(N_x=51\), a 120 s horizon, and \(r\in\{0.25,0.50,0.75,2,5\}\). Its initial field is the smooth first sine mode plus a deliberately small \(10^{-3}\,\mathrm{K}\) highest-grid sine mode. This perturbation ensures that the high-frequency instability mechanism is actually excited. FTCS rejects an unstable time step by default; `allow_unstable=True` is exposed only for deliberate stability experiments.

A separate one-step modal test records theoretical and measured amplification factors for the highest interior sine mode. This makes the stability result directly testable against the discrete amplification formula rather than inferred only from a long simulation.

### Spatial convergence

The spatial study uses \(N_x=21,41,81,161\), a common small time step chosen so that the finest grid has \(r=0.01\), and a 1 s horizon. The fixed time step is deliberately small enough that temporal error is subordinate to spatial error over the tested grid range. Errors are measured against the continuous analytical solution.

### Temporal convergence

The temporal study fixes \(N_x=81\) and varies \(r=0.40,0.20,0.10,0.05,0.025\). The reference is the exact-in-time solution of the semi-discrete centred-difference spatial operator. This reference retains spatial discretisation error while removing time-stepping error, allowing temporal orders to be estimated cleanly.

Observed orders are obtained from least-squares fits of \(\log(\mathrm{RMSE})\) against \(\log(\Delta x)\) or \(\log(\Delta t)\). The fitted \(R^2\) and number of refinement levels are reported alongside each slope.

### Efficiency

The efficiency study uses four spatial resolutions, two diffusion numbers, one warm-up, and five measured repetitions per configuration. Median runtime is the primary timing statistic; mean, sample standard deviation, minimum, and maximum are retained for transparency. These are implementation-level timings, not hardware-independent performance constants.

## Key numerical findings

The regenerated reference run gives the following results:

| Study | Method | Observed order / metric | Result |
|---|---|---:|---:|
| Spatial convergence | FTCS | Order | 2.018 |
| Spatial convergence | BTCS | Order | 1.963 |
| Spatial convergence | Crank–Nicolson | Order | 1.990 |
| Temporal convergence | FTCS | Order | 1.000 |
| Temporal convergence | BTCS | Order | 1.000 |
| Temporal convergence | Crank–Nicolson | Order | 2.007 |

At \(N_x=81\), \(\Delta t=0.5\,\mathrm{s}\), the RMSE values are 0.003057 K (FTCS), 0.009698 K (BTCS), and 0.003321 K (Crank–Nicolson). This is a result for that particular configuration and is not a universal ranking of the methods.

At \(r=0.75\), the highest-grid-mode amplification factors are approximately −1.997 (FTCS), +0.250 (BTCS), and −0.200 (Crank–Nicolson). FTCS amplifies the mode, while the implicit methods damp it. At \(r=5\), Crank–Nicolson has a negative amplification factor of approximately −0.818: its magnitude is below one, but the sign alternates from one step to the next.

See `report/research_report.md` and the Word/PDF manuscript for the complete numerical analysis and interpretation.

## Data dictionary

All CSV datasets are in `results/data/`:

- `validation.csv` — final-time errors against the continuous analytical solution.
- `stability.csv` — transient maximum amplitudes, finiteness, and maximum-principle indicator.
- `stability_modes.csv` — theoretical and measured one-step high-frequency amplification factors.
- `convergence.csv` — per-grid and per-time-step error measurements for spatial and temporal studies.
- `convergence_orders.csv` — fitted spatial/temporal orders, log-log fit quality, and refinement levels.
- `efficiency.csv` — step counts, timing repetitions/statistics, and final-time errors.
- `run_metadata.json` — Python, package, platform, and execution timestamp information.

Figures are saved in `results/figures/`. The filenames are numbered and their content is described in the manuscript.

## Verification

Run the test suite from the repository root:

```bash
pytest -q
```

The release test suite contains 18 tests covering the analytical solution, diagnostics, finite-difference operators, stability safeguards, custom initial conditions, and solver behaviour. The reference execution completed with **18 passed**.

## Interpretation and limitations

This is a controlled verification and comparative-methods study. It does not claim a new numerical scheme or a new stability theorem. The physical model is one-dimensional, linear, homogeneous, and uses constant diffusivity and ideal fixed-temperature endpoints. The single-mode analytical benchmark is especially useful for code verification but does not represent arbitrary initial profiles or complex material behaviour.

The observed convergence slopes are empirical fits over finite refinement ranges. The spatial study uses a short 1 s horizon and a deliberately small fixed time step to isolate spatial error; the temporal study uses a semi-discrete reference to isolate time-integration error. Timing comparisons include Python and SciPy implementation overhead and should not be interpreted as asymptotic complexity measurements. Three methods can be ranked differently depending on the required accuracy, time-step constraint, monotonicity, and implementation.

## Citation

If you use this scientific software, numerical methodology,
computational results or visualizations in your research,
please cite:

Durodola, D. O. (2026). *Finite Difference Schemes for
1D Heat Diffusion*. Zenodo.

**DOI:** [10.5281/zenodo.25019180](https://doi.org/10.5281/zenodo.25019180)

## Permanent Archival and Preservation

This scientific software is archived through Zenodo
and Software Heritage to support long-term preservation,
scientific accessibility and computational reproducibility.

- **DOI:** [10.5281/zenodo.25019180](https://doi.org/10.5281/zenodo.25019180)
- **SWHID:** `swh:1:dir:7ab251e71ca0182a90083bb25ad209f86f9aa320`
- **[Software Heritage Archive](https://archive.softwareheritage.org/swh:1:dir:7ab251e71ca0182a90083bb25ad209f86f9aa320/)**

## Author

**Daniel Durodola**  
Department of Physics, University of Lagos, Nigeria

## License

Released under the MIT License. See [LICENSE](LICENSE).
