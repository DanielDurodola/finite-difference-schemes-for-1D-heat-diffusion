import numpy as np

def error_metrics(numerical, exact):
    numerical = np.asarray(numerical, dtype=float)
    exact = np.asarray(exact, dtype=float)
    if numerical.shape != exact.shape:
        raise ValueError("numerical and exact arrays must have the same shape.")
    error = numerical - exact
    max_abs = float(np.max(np.abs(error)))
    rmse = float(np.sqrt(np.mean(error**2)))
    denom = float(np.linalg.norm(exact))
    relative_l2 = float(np.linalg.norm(error)/denom) if denom > 0 else (
        0.0 if np.linalg.norm(error) == 0 else float("inf")
    )
    return {"max_abs_error": max_abs, "rmse": rmse, "relative_l2_error": relative_l2}

def is_finite_and_bounded(u, bound=1e6):
    u = np.asarray(u)
    return bool(np.all(np.isfinite(u)) and np.max(np.abs(u)) < bound)
