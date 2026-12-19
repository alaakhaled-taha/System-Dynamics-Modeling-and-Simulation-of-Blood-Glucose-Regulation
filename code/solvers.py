"""Fixed-step Forward Euler solver.

Contract: solve(f, y0, t_span, h, p, method) -> (t, y)
    t : array of shape (N+1,), t_k = t0 + k*h
    y : array of shape (N+1, n_states)
    method in {"euler"}
"""
import numpy as np


def time_grid(t0, t_end, h):
    """Uniform grid t_k = t0 + k*h. The span must be a whole number of steps."""
    n_steps = int(round((t_end - t0) / h))
    if abs(n_steps * h - (t_end - t0)) > 1e-9 * max(1.0, abs(t_end)):
        raise ValueError(f"step h={h} does not divide the interval [{t0}, {t_end}]")
    return t0 + h * np.arange(n_steps + 1)


def euler(f, y0, t_span, h, p):
    """Forward Euler (order 1): y_{k+1} = y_k + h f(t_k, y_k)."""
    t = time_grid(*t_span, h)
    y = np.empty((t.size, len(y0)))
    y[0] = y0
    for k in range(t.size - 1):
        y[k + 1] = y[k] + h * f(t[k], y[k], p)
    return t, y

def rk2(f, y0, t_span, h, p):
    """RK2 midpoint (order 2)."""
    t = time_grid(*t_span, h)
    y = np.empty((t.size, len(y0)))
    y[0] = y0
    for k in range(t.size - 1):
        k1 = f(t[k], y[k], p)
        k2 = f(t[k] + h / 2, y[k] + (h / 2) * k1, p)
        y[k + 1] = y[k] + h * k2
    return t, y

METHODS = {"euler": euler, "rk2": rk2}


def check_breaks_on_grid(t_span, h, breaks):
    """Every input edge (meal/bolus start and end) must lie on the grid.

    Otherwise a pulse is held for part of a step too long or too short, which adds an
    O(1) error that does not shrink with the step size.
    """
    t0, t_end = t_span
    for b in breaks:
        if t0 < b < t_end:
            k = (b - t0) / h
            if abs(k - round(k)) > 1e-9:
                raise ValueError(f"input edge t = {b} min is not on the grid of step h = {h} min")


def solve(f, y0, t_span, h, p, method="euler"):
    """Dispatcher used by every experiment."""
    if method not in METHODS:
        raise ValueError(f"method must be one of {list(METHODS)}")
    check_breaks_on_grid(t_span, h, p.get("breaks", ()))
    return METHODS[method](f, y0, t_span, h, p)


def run(sc, h, method="euler"):
    """Solve a scenario dict from params.scenario()."""
    return solve(sc["f"], sc["y0"], (0.0, sc["t_end"]), h, sc["p"], method)
