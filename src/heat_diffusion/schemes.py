"""Finite-difference update operators and their mathematical coefficients."""
import numpy as np

def diffusion_number(alpha, dt, dx):
    if alpha < 0 or dt <= 0 or dx <= 0:
        raise ValueError("alpha must be >= 0; dt and dx must be > 0.")
    return alpha*dt/dx**2

def ftcs_step(u, r):
    """One FTCS step for interior nodes; endpoints are held at zero excess."""
    out = np.zeros_like(u)
    out[1:-1] = u[1:-1] + r*(u[2:] - 2*u[1:-1] + u[:-2])
    return out

def implicit_bands(n_interior, r, method):
    """Return SciPy solve_banded matrix for BTCS or Crank-Nicolson."""
    if n_interior < 1:
        raise ValueError("At least one interior point is required.")
    if method == "btcs":
        lower, diag, upper = -r, 1 + 2*r, -r
    elif method == "crank_nicolson":
        lower, diag, upper = -r/2, 1 + r, -r/2
    else:
        raise ValueError("method must be 'btcs' or 'crank_nicolson'.")
    ab = np.zeros((3, n_interior))
    ab[0, 1:] = upper
    ab[1, :] = diag
    ab[2, :-1] = lower
    return ab

def crank_nicolson_rhs(u, r):
    rhs = u[1:-1].copy()
    rhs += (r/2)*(u[2:] - 2*u[1:-1] + u[:-2])
    return rhs

