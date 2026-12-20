import numpy as np
import pytest

from metrics import glucose_metrics
from models import L1_simple, L2_minimal, L3_meal_insulin, zero_input
from params import nominal, scenario
from solvers import run


# --- Equilibrium: with no meal or bolus the basal state must not move -------------
def test_equilibrium_L1_L2():
    p = nominal()
    assert np.allclose(L1_simple(0, [p["Gb"]], p), 0)
    assert np.allclose(L2_minimal(0, [p["Gb"], 0, p["Ib"]], p), 0)


def test_equilibrium_L3_healthy():
    p = nominal()
    assert np.allclose(L3_meal_insulin(0, [p["Gb"], 0, p["Ib"], 0, 0, 0, 0], p), 0)


def test_equilibrium_L3_type1_basal():
    sc = scenario("t1_basal_L3")
    sc["p"]["D_meal"] = zero_input
    assert np.allclose(sc["f"](0, sc["y0"], sc["p"]), 0)


def test_type1_no_insulin_is_not_an_equilibrium():
    # Documented: without insulin X drifts to -p3*Ib/p2 and G settles above Gb
    sc = scenario("t1_none_L3")
    sc["p"]["D_meal"] = zero_input
    sc["t_end"] = 2000.0
    t, y = run(sc, 1.0, "ref")
    p = sc["p"]
    x_inf = -p["p3"] * p["Ib"] / p["p2"]
    assert abs(y[-1, 1] - x_inf) < 1e-6
    assert abs(y[-1, 0] - p["p1"] * p["Gb"] / (p["p1"] + x_inf)) < 0.1


# --- Signs ----------------------------------------------------------------------
def test_bolus_raises_then_returns():
    t, y = run(scenario("ivgtt_L2"), 0.5, "rk2")
    assert y[0, 0] > 250 and abs(y[-1, 0] - 92) < 5


def test_larger_p3_speeds_recovery():
    p = nominal()
    t, lo = run(scenario("ivgtt_type2_L2", p3_factor=0.25), 0.5, "rk2")
    t, hi = run(scenario("ivgtt_L2"), 0.5, "rk2")
    assert glucose_metrics(t, hi[:, 0], p["Gb"])["AUC"] < glucose_metrics(t, lo[:, 0], p["Gb"])["AUC"]


def test_phi_zero_slows_recovery():
    p = nominal()
    t, h = run(scenario("meal_L3"), 0.5, "rk2")
    t, t1 = run(scenario("t1_none_L3"), 0.5, "rk2")
    assert glucose_metrics(t, t1[:, 0], p["Gb"])["AUC"] > glucose_metrics(t, h[:, 0], p["Gb"])["AUC"]


def test_bolus_lowers_type1_peak():
    t, a = run(scenario("t1_basal_L3"), 0.5, "rk2")
    t, b = run(scenario("t1_bolus_L3"), 0.5, "rk2")
    assert b[:, 0].max() < a[:, 0].max()


# --- Non-negativity -------------------------------------------------------------
@pytest.mark.parametrize("name", ["ivgtt_L2", "meal_L3", "meal_type2_L3", "t1_none_L3",
                                  "t1_basal_L3", "t1_bolus_L3"])
@pytest.mark.parametrize("method, h", [("euler", 5.0), ("rk2", 5.0), ("rk2", 0.1)])
def test_non_negative(name, method, h):
    t, y = run(scenario(name), h, method)
    assert y[:, 0].min() > 0
    if y.shape[1] > 1:
        assert y[:, 2].min() >= -1e-12
    if y.shape[1] == 7:
        assert y[:, 3:].min() >= -1e-12


# --- Mass balance of the gut model ------------------------------------------------
def test_meal_mass_balance():
    sc = scenario("meal_L3")
    sc["t_end"] = 3000.0
    t, y = run(sc, 0.1, "ref")
    p = sc["p"]
    absorbed = np.trapezoid(y[:, 6] / p["rho_m"], t)
    assert abs(absorbed - p["Cab"] * 50000.0 / p["Vg"]) < 1e-3 * absorbed


# --- E0 consistency: L3 without injection == L2 with closed-form meal -----------
def test_L3_matches_L2_closed_form_meal():
    t, y3 = run(scenario("meal_L3"), 0.1, "ref")
    t, y2 = run(scenario("meal_L2"), 0.1, "ref")
    assert np.max(np.abs(y3[:, 0] - y2[:, 0])) < 1e-4
    assert np.max(np.abs(y3[:, 2] - y2[:, 2])) < 1e-4


# --- Convergence on the real models ---------------------------------------------
@pytest.mark.parametrize("name", ["ivgtt_L2", "meal_L3"])
@pytest.mark.parametrize("method", ["euler", "rk2"])
def test_converges_to_reference(name, method):
    errs = []
    for h in (5.0, 1.0, 0.1):
        t, y = run(scenario(name), h, method)
        t, r = run(scenario(name), h, "ref")
        errs.append(np.max(np.abs(y[:, 0] - r[:, 0])))
    assert errs[0] > errs[1] > errs[2]
