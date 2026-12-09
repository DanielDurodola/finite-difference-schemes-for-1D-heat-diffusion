import numpy as np
from scipy.linalg import solve_banded
from .schemes import diffusion_number, ftcs_step, implicit_bands, crank_nicolson_rhs

def solve_heat(method, problem, nx=51, dt=1.0, *, store_history=True, allow_unstable=False, initial_excess=None):
    """Solve the excess-temperature problem on nx equally spaced nodes.

    Returns (x, times, solution). solution has shape (nt+1, nx) if history
    is stored, otherwise shape (1, nx) containing the final state. A custom
    zero-boundary initial field may be supplied with initial_excess. FTCS
    rejects r > 1/2 unless allow_unstable=True is explicitly requested.
    The requested final time is reached exactly by shortening the last step.
    """
    method = method.lower()
    if method not in {"ftcs", "btcs", "crank_nicolson"}:
        raise ValueError("method must be ftcs, btcs, or crank_nicolson.")
    if nx < 3:
        raise ValueError("nx must be at least 3.")
    if dt <= 0:
        raise ValueError("dt must be positive.")
    x = np.linspace(0.0, problem.length, nx)
    dx = x[1] - x[0]
    maximum_step = min(dt, problem.final_time)
    requested_r = diffusion_number(problem.diffusivity, maximum_step, dx)
    if method == "ftcs" and requested_r > 0.5 + 1e-14 and not allow_unstable:
        raise ValueError(
            f"FTCS requires r <= 0.5 for linear diffusion; requested r={requested_r:.6g}. "
            "Set allow_unstable=True only for deliberate stability experiments."
        )
    nsteps = int(np.ceil(problem.final_time/dt))
    times = np.empty(nsteps + 1)
    times[0] = 0.0
    if initial_excess is None:
        u = problem.amplitude*np.sin(np.pi*x/problem.length)
    else:
        u = np.asarray(initial_excess, dtype=float).copy()
        if u.shape != (nx,) or not np.all(np.isfinite(u)):
            raise ValueError("initial_excess must be a finite one-dimensional array of length nx.")
        if not np.isclose(u[0], 0.0) or not np.isclose(u[-1], 0.0):
            raise ValueError("initial_excess must satisfy zero-excess boundary conditions.")
    u[0] = u[-1] = 0.0
    history = [u.copy()] if store_history else None

    for n in range(nsteps):
        step_dt = min(dt, problem.final_time - times[n])
        r = diffusion_number(problem.diffusivity, step_dt, dx)
        if method == "ftcs":
            unew = ftcs_step(u, r)
        else:
            if method == "btcs":
                ab = implicit_bands(nx-2, r, "btcs")
                rhs = u[1:-1]
            else:
                ab = implicit_bands(nx-2, r, "crank_nicolson")
                rhs = crank_nicolson_rhs(u, r)
            unew = np.zeros_like(u)
            unew[1:-1] = solve_banded((1, 1), ab, rhs)
        u = unew
        times[n+1] = times[n] + step_dt
        if history is not None:
            history.append(u.copy())

    if history is None:
        solution = u[None, :]
        times_out = np.array([problem.final_time])
    else:
        solution = np.asarray(history)
        times_out = times
    return x, times_out, solution
