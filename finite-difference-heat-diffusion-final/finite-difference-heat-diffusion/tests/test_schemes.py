import numpy as np
import pytest
from heat_diffusion.schemes import diffusion_number, ftcs_step, implicit_bands
def test_ftcs_preserves_zero_boundaries():
    u=np.array([0.,1.,0.])
    v=ftcs_step(u,0.2)
    assert v[0]==0 and v[-1]==0
def test_diffusion_number():
    assert diffusion_number(2,0.5,1)==1
def test_invalid_diffusion_number():
    with pytest.raises(ValueError): diffusion_number(-1,1,1)
def test_implicit_matrix_diagonal():
    ab=implicit_bands(3,0.2,"btcs")
    assert np.allclose(ab[1],1.4)



def test_crank_nicolson_rhs_matches_discrete_operator():
    from heat_diffusion.schemes import crank_nicolson_rhs
    u = np.array([0.0, 1.0, 2.0, 1.0, 0.0])
    r = 0.2
    expected = u[1:-1] + (r/2)*(u[2:] - 2*u[1:-1] + u[:-2])
    assert np.allclose(crank_nicolson_rhs(u, r), expected)
