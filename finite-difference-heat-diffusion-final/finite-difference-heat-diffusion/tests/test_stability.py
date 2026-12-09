import numpy as np
from heat_diffusion.parameters import HeatProblem
from heat_diffusion.solvers import solve_heat
def test_ftcs_stable_case_remains_finite():
    p=HeatProblem(final_time=10.0)
    _,_,u=solve_heat("ftcs",p,51,0.2*(1/50)**2/p.diffusivity)
    assert np.all(np.isfinite(u))
def test_implicit_schemes_remain_finite_for_large_r():
    p=HeatProblem(final_time=10.0)
    for method in ("btcs","crank_nicolson"):
        _,_,u=solve_heat(method,p,51,5*(1/50)**2/p.diffusivity)
        assert np.all(np.isfinite(u))
def test_ftcs_large_r_amplifies_high_frequency_noise():
    # A grid-scale alternating perturbation is an eigenmode with amplification
    # factor 1 - 4r; for r=0.75 its magnitude is 2.
    from heat_diffusion.schemes import ftcs_step
    u=np.array([0.,1.,-1.,1.,-1.,0.])
    v=ftcs_step(u,0.75)
    assert np.max(np.abs(v)) > np.max(np.abs(u))


def test_implicit_schemes_do_not_amplify_highest_grid_mode():
    from scipy.linalg import solve_banded
    from heat_diffusion.schemes import implicit_bands, crank_nicolson_rhs
    nx = 51
    j = nx - 2
    grid = np.arange(nx)
    u = np.sin(j*np.pi*grid/(nx-1))
    for method in ("btcs", "crank_nicolson"):
        matrix = implicit_bands(nx-2, 5.0, method)
        rhs = u[1:-1] if method == "btcs" else crank_nicolson_rhs(u, 5.0)
        v = np.zeros_like(u)
        v[1:-1] = solve_banded((1, 1), matrix, rhs)
        amplification = np.dot(v, u)/np.dot(u, u)
        assert abs(amplification) <= 1.0 + 1e-12


def test_ftcs_rejects_unstable_step_unless_explicitly_authorised():
    import pytest
    p = HeatProblem(final_time=10.0)
    dt = 0.75*(1/50)**2/p.diffusivity
    with pytest.raises(ValueError, match="allow_unstable=True"):
        solve_heat("ftcs", p, 51, dt)
    _, _, u = solve_heat("ftcs", p, 51, dt, allow_unstable=True)
    assert np.all(np.isfinite(u))


def test_custom_initial_excess_is_validated_and_used():
    import pytest
    p = HeatProblem(final_time=1.0)
    x = np.linspace(0.0, p.length, 11)
    initial = p.amplitude*np.sin(np.pi*x/p.length)
    _, _, solution = solve_heat("btcs", p, 11, 0.1, initial_excess=initial)
    assert np.allclose(solution[0], initial)
    with pytest.raises(ValueError, match="length nx"):
        solve_heat("btcs", p, 11, 0.1, initial_excess=np.zeros(10))


def test_solver_hits_requested_final_time_and_supports_final_only_mode():
    p = HeatProblem(final_time=1.0)
    x, times, solution = solve_heat("btcs", p, 21, 0.3, store_history=False)
    assert solution.shape == (1, 21)
    assert np.isclose(times[-1], p.final_time)
