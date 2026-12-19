"""Euler solver tests on a problem with a known solution: dy/dt = -k y, y(0) = 1."""
import numpy as np
import pytest

from metrics import fitted_order
from solvers import solve, time_grid

K = 0.5


def toy(t, y, p):
    return -p["k"] * y


def max_error(h, method="euler"):
    t, y = solve(toy, [1.0], (0.0, 4.0), h, {"k": K}, method)
    return np.max(np.abs(y[:, 0] - np.exp(-K * t)))


def test_euler_first_order():
    e1, e2 = max_error(0.1), max_error(0.01)
    assert 8 < e1 / e2 < 12          # about 10x smaller per 10x smaller h


def test_fitted_order():
    hs = [0.4, 0.2, 0.1, 0.05]
    assert abs(fitted_order(hs, [max_error(h) for h in hs]) - 1.0) < 0.1


def test_grid_must_divide_interval():
    with pytest.raises(ValueError):
        time_grid(0.0, 10.0, 3.0)
    assert time_grid(0.0, 240.0, 0.1).size == 2401


def test_input_edge_must_be_on_grid():
    from params import scenario
    from solvers import run
    with pytest.raises(ValueError):
        run(scenario("meal_L3"), 2.0)   # meal ends at t = 45, not on a 2-min grid
    run(scenario("meal_L3"), 2.5)       # 2.5 divides 30 and 45


def test_euler_unstable_beyond_limit():
    # Euler is stable only for h*k < 2
    t, y = solve(toy, [1.0], (0.0, 100.0), 5.0, {"k": K}, "euler")  # h*k = 2.5
    assert abs(y[-1, 0]) > 1.0


@pytest.mark.parametrize("name", ["ivgtt_L1", "ivgtt_L2", "meal_L3", "t1_bolus_L3"])
def test_models_stay_non_negative(name):
    from params import scenario
    from solvers import run
    t, y = run(scenario(name), 5.0)
    assert np.all(y[:, 0] > 0)
    assert np.all(y[:, 2:] >= -1e-9) if y.shape[1] > 2 else True

def test_rk2_second_order():
    e1, e2 = max_error(0.1, "rk2"), max_error(0.01, "rk2")
    assert 80 < e1 / e2 < 120        # الخطأ يصغر حوالي 100 مرة


def test_rk2_fitted_order():
    hs = [0.4, 0.2, 0.1, 0.05]
    assert abs(fitted_order(hs, [max_error(h, "rk2") for h in hs]) - 2.0) < 0.15


def test_rk2_more_accurate_than_euler():
    assert max_error(0.1, "rk2") < max_error(0.1, "euler")


def test_rk2_runs_on_real_model():
    from params import scenario
    from solvers import run
    t, y = run(scenario("meal_L3"), 5.0, "rk2")
    assert np.all(y[:, 0] > 0)
