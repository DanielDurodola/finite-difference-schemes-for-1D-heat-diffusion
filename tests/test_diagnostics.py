import numpy as np
import pytest
from heat_diffusion.diagnostics import error_metrics
def test_zero_error():
    x=np.array([1.,2.])
    m=error_metrics(x,x)
    assert m["max_abs_error"]==0 and m["rmse"]==0
def test_known_error():
    m=error_metrics(np.array([2.,4.]),np.array([1.,2.]))
    assert np.isclose(m["max_abs_error"],2)
    assert np.isclose(m["rmse"],np.sqrt(2.5))
def test_shape_mismatch():
    with pytest.raises(ValueError): error_metrics([1],[1,2])
