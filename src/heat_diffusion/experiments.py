from pathlib import Path
import time
import numpy as np
import pandas as pd
from .parameters import HeatProblem
from .analytical import analytical_excess, semidiscrete_excess
from .solvers import solve_heat
from .schemes import ftcs_step, implicit_bands, crank_nicolson_rhs
from scipy.linalg import solve_banded
from .diagnostics import error_metrics


def _write(df, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False)


def run_validation(out):
    p = HeatProblem()
    rows = []
    nx, dt = 81, 0.5
    for method in ("ftcs", "btcs", "crank_nicolson"):
        x, t, sol = solve_heat(method, p, nx, dt)
        exact = analytical_excess(x, p.final_time, p.length, p.diffusivity, p.amplitude)
        rows.append({"method": method, "nx": nx, "dt_s": dt,
                     "diffusion_number": p.diffusivity*dt/(x[1]-x[0])**2,
                     **error_metrics(sol[-1], exact)})
    df = pd.DataFrame(rows)
    _write(df, out/"data/validation.csv")
    return df


def run_stability(out):
    p = HeatProblem(final_time=120.0)
    nx = 51
    dx = p.length/(nx-1)
    rows = []
    grid = np.arange(nx)
    mode_number = nx - 2
    high_mode = np.sin(mode_number*np.pi*grid/(nx-1))
    initial = p.amplitude*np.sin(np.pi*grid/(nx-1)) + 1.0e-3*high_mode
    initial_maximum = float(np.max(np.abs(initial)))
    for r_target in (0.25, 0.50, 0.75, 2.0, 5.0):
        dt = r_target*dx**2/p.diffusivity
        for method in ("ftcs", "btcs", "crank_nicolson"):
            x, t, sol = solve_heat(method, p, nx, dt,
                                   allow_unstable=(method == "ftcs"),
                                   initial_excess=initial)
            maximum = float(np.max(np.abs(sol)))
            rows.append({
                "method": method,
                "requested_r": r_target,
                "actual_r": p.diffusivity*dt/(dx**2),
                "max_abs_excess_at_final_K": float(np.max(np.abs(sol[-1]))),
                "finite": bool(np.all(np.isfinite(sol))),
                "max_abs_any_time_K": maximum,
                # For this diffusion problem, the discrete maximum principle
                # should prevent the solution exceeding its initial maximum.
                "within_initial_maximum": bool(
                    np.all(np.isfinite(sol)) and maximum <= initial_maximum*(1.0+1e-8)
                )
            })
    df = pd.DataFrame(rows)
    _write(df, out/"data/stability.csv")

    # Explicitly excite the highest resolvable sine mode. This avoids relying
    # on round-off noise to reveal the unstable FTCS amplification.
    mode_rows = []
    u_mode = high_mode
    sine_factor = np.sin(mode_number*np.pi/(2*(nx-1)))**2
    for r in (0.25, 0.50, 0.75, 2.0, 5.0):
        for method in ("ftcs", "btcs", "crank_nicolson"):
            if method == "ftcs":
                v_mode = ftcs_step(u_mode, r)
                theoretical = 1.0 - 4.0*r*sine_factor
            elif method == "btcs":
                matrix = implicit_bands(nx-2, r, "btcs")
                v_mode = np.zeros_like(u_mode)
                v_mode[1:-1] = solve_banded((1, 1), matrix, u_mode[1:-1])
                theoretical = 1.0/(1.0 + 4.0*r*sine_factor)
            else:
                matrix = implicit_bands(nx-2, r, "crank_nicolson")
                rhs = crank_nicolson_rhs(u_mode, r)
                v_mode = np.zeros_like(u_mode)
                v_mode[1:-1] = solve_banded((1, 1), matrix, rhs)
                theoretical = (1.0 - 2.0*r*sine_factor)/(1.0 + 2.0*r*sine_factor)
            measured = float(np.dot(v_mode, u_mode)/np.dot(u_mode, u_mode))
            mode_rows.append({
                "method": method, "r": r, "mode_number": mode_number,
                "theoretical_amplification": theoretical,
                "measured_amplification": measured,
                "amplification_magnitude": abs(measured),
                "stable_mode": abs(measured) <= 1.0 + 1e-12
            })
    _write(pd.DataFrame(mode_rows), out/"data/stability_modes.csv")
    return df


def _fit_order(group, x_column="dt_s"):
    """Fit log(RMSE) = order*log(step) + intercept."""
    group = group[np.isfinite(group.rmse) & (group.rmse > 0)]
    slope, intercept = np.polyfit(np.log(group[x_column]), np.log(group.rmse), 1)
    fitted = np.exp(intercept) * group[x_column].to_numpy() ** slope
    residual = np.log(group.rmse.to_numpy()) - np.log(fitted)
    ss_res = float(np.sum(residual**2))
    centred = np.log(group.rmse.to_numpy()) - np.mean(np.log(group.rmse.to_numpy()))
    ss_tot = float(np.sum(centred**2))
    r_squared = 1.0 - ss_res/ss_tot if ss_tot > 0 else 1.0
    return float(slope), float(r_squared)


def run_convergence(out):
    rows = []

    # Spatial refinement: use one sufficiently small fixed time step for every
    # grid. This avoids coupling the time-step size to grid spacing in the
    # spatial-order estimate. The finest grid has r=0.01.
    p_space = HeatProblem(final_time=1.0)
    grids = (21, 41, 81, 161)
    finest_dx = p_space.length/(max(grids)-1)
    dt_space = 0.01*finest_dx**2/p_space.diffusivity
    for nx in grids:
        x = np.linspace(0.0, p_space.length, nx)
        exact = analytical_excess(x, p_space.final_time, p_space.length,
                                  p_space.diffusivity, p_space.amplitude)
        dx = x[1]-x[0]
        for method in ("ftcs", "btcs", "crank_nicolson"):
            xx, tt, sol = solve_heat(method, p_space, nx, dt_space, store_history=False)
            rows.append({"study": "spatial", "method": method, "nx": nx,
                         "dt_s": dt_space, "dx_m": dx,
                         "diffusion_number": p_space.diffusivity*dt_space/dx**2,
                         **error_metrics(sol[-1], exact)})

    # Temporal refinement: fixed spatial grid, with an exact-in-time solution
    # of the semi-discrete spatial operator as the reference.
    p_time = HeatProblem(final_time=500.0)
    nx = 81
    dx = p_time.length/(nx-1)
    for r in (0.40, 0.20, 0.10, 0.05, 0.025):
        dt = r*dx**2/p_time.diffusivity
        for method in ("ftcs", "btcs", "crank_nicolson"):
            x, t, sol = solve_heat(method, p_time, nx, dt, store_history=False)
            reference = semidiscrete_excess(
                x, p_time.final_time, p_time.length, p_time.diffusivity,
                p_time.amplitude, nx
            )
            rows.append({"study": "temporal", "method": method, "nx": nx,
                         "dt_s": dt, "dx_m": dx, "diffusion_number": r,
                         **error_metrics(sol[-1], reference)})

    df = pd.DataFrame(rows)
    _write(df, out/"data/convergence.csv")

    order_rows = []
    for study, x_column in (("spatial", "dx_m"), ("temporal", "dt_s")):
        subset = df[df.study == study]
        for method, group in subset.groupby("method"):
            order, r_squared = _fit_order(group, x_column)
            order_rows.append({"study": study, "method": method,
                               "observed_order": order, "loglog_r_squared": r_squared,
                               "n_refinement_levels": len(group),
                               "fit_variable": x_column})
    orders = pd.DataFrame(order_rows)
    _write(orders, out/"data/convergence_orders.csv")
    return df


def run_efficiency(out):
    p = HeatProblem(final_time=300.0)
    rows = []
    repetitions = 5
    for nx in (51, 101, 201, 401):
        dx = p.length/(nx-1)
        for r in (0.20, 0.45):
            dt = r*dx**2/p.diffusivity
            for method in ("ftcs", "btcs", "crank_nicolson"):
                # Warm-up helps reduce first-call/library initialisation bias.
                x, t, sol = solve_heat(method, p, nx, dt, store_history=False)
                timings = []
                for _ in range(repetitions):
                    start = time.perf_counter()
                    x, t, sol = solve_heat(method, p, nx, dt, store_history=False)
                    timings.append(time.perf_counter()-start)
                exact = analytical_excess(x, p.final_time, p.length,
                                          p.diffusivity, p.amplitude)
                rows.append({
                    "method": method, "nx": nx, "dt_s": dt, "r": r,
                    "n_steps": int(np.ceil(p.final_time/dt)),
                    "repetitions": repetitions,
                    "runtime_s": float(np.median(timings)),
                    "runtime_mean_s": float(np.mean(timings)),
                    "runtime_std_s": float(np.std(timings, ddof=1)),
                    "runtime_min_s": float(np.min(timings)),
                    "runtime_max_s": float(np.max(timings)),
                    **error_metrics(sol[-1], exact)
                })
    df = pd.DataFrame(rows)
    _write(df, out/"data/efficiency.csv")
    return df


def run_all_experiments(out):
    out = Path(out)
    return {"validation": run_validation(out), "stability": run_stability(out),
            "convergence": run_convergence(out), "efficiency": run_efficiency(out)}
