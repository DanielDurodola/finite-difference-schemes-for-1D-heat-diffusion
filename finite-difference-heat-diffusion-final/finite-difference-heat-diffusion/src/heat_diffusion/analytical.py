import numpy as np

def analytical_excess(x, t, length, diffusivity, amplitude):
    """Exact excess temperature for the first sine eigenmode."""
    x = np.asarray(x, dtype=float)
    if length <= 0 or diffusivity < 0 or t < 0:
        raise ValueError("Require length > 0, diffusivity >= 0 and t >= 0.")
    return amplitude * np.sin(np.pi*x/length) * np.exp(
        -diffusivity*(np.pi/length)**2*t
    )

def analytical_temperature(x, t, problem):
    return problem.boundary_temperature + analytical_excess(
        x, t, problem.length, problem.diffusivity, problem.amplitude
    )


def semidiscrete_excess(x, t, length, diffusivity, amplitude, nx):
    """Exact-in-time solution of the centred finite-difference spatial system.

    This is the first discrete sine eigenmode. It is useful as a reference
    when isolating time-integration error from spatial discretisation error.
    """
    x = np.asarray(x, dtype=float)
    if length <= 0 or diffusivity < 0 or t < 0 or nx < 3:
        raise ValueError("Require length > 0, diffusivity >= 0, t >= 0 and nx >= 3.")
    dx = length / (nx - 1)
    discrete_eigenvalue = 4.0 * np.sin(np.pi / (2.0 * (nx - 1)))**2 / dx**2
    return amplitude * np.sin(np.pi*x/length) * np.exp(
        -diffusivity * discrete_eigenvalue * t
    )
