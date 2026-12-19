import numpy as np

from models import insulin_input, meal_input, meal_Ra_closed_form, pulse


def test_pulse_edges():
    f = pulse(30.0, 15.0, 2.0)
    assert f(29.999) == 0.0 and f(30.0) == 2.0 and f(44.99) == 2.0 and f(45.0) == 0.0
    # float round-off on a 0.1 grid must not shift the edges
    assert f(300 * 0.1) == 2.0 and f(450 * 0.1) == 0.0


def test_meal_total_carbs():
    D = meal_input(50.0, 30.0, 15.0)
    t = np.arange(0, 100, 0.01)
    assert abs(sum(D(x) for x in t) * 0.01 - 50000.0) < 1.0  # mg


def test_insulin_bolus_total():
    f = insulin_input(basal_rate=11.0, bolus_U=8.0, t_bolus=25.0, duration=5.0)
    assert f(0.0) == 11.0 and f(27.0) == 11.0 + 1600.0


def test_closed_form_Ra_integrates_to_total():
    Ra = meal_Ra_closed_form(50.0, 30.0, 15.0, 0.9, 133.0, 60.0)
    t = np.arange(0, 3000, 0.1)
    total = np.trapezoid([Ra(x) for x in t], t)
    assert abs(total - 0.9 * 50000.0 / 133.0) < 1e-3 * total
