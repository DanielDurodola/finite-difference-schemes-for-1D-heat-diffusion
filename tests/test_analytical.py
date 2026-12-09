import numpy as np
from heat_diffusion.analytical import analytical_excess
def test_initial_sine_profile():
    x=np.linspace(0,1,101)
    u=analytical_excess(x,0,1,0.1,5)
    assert np.isclose(u[50],5)
    assert np.isclose(u[0],0) and np.isclose(u[-1],0)
def test_decay_rate():
    x=np.array([0.5]); alpha=0.1; L=1; t=2; A=3
    expected=A*np.exp(-alpha*np.pi**2*t)
    assert np.isclose(analytical_excess(x,t,L,alpha,A)[0],expected)


def test_semidiscrete_mode_has_discrete_decay_rate():
    from heat_diffusion.analytical import semidiscrete_excess
    nx = 11
    x = np.linspace(0, 1, nx)
    alpha, t, amplitude = 0.1, 0.5, 2.0
    dx = 1/(nx-1)
    lam_h = 4*np.sin(np.pi/(2*(nx-1)))**2/dx**2
    expected = amplitude*np.sin(np.pi*x)*np.exp(-alpha*lam_h*t)
    actual = semidiscrete_excess(x, t, 1, alpha, amplitude, nx)
    assert np.allclose(actual, expected)
