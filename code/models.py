"""Model right-hand sides (L1, L2, L3) and input functions.

Units (see plan, Section 2):
    t      min
    G      mg/dL         plasma glucose
    X      1/min         remote insulin action
    I      uU/mL         plasma insulin (endogenous)
    I_si   uU/mL         subcutaneous insulin depot (concentration equivalent)
    I_pi   uU/mL         plasma insulin coming from injections
    GA1/2  mg/dL         meal absorption stages (concentration equivalent)
    D_meal mg/min        carbohydrate ingestion rate
    I_in   mU/min        insulin injection rate

Contract: every model is f(t, y, p) -> np.ndarray with the same length as y.
Inputs (D_meal, I_in, Ra) are callables stored in p, so the solvers never change.
"""
import numpy as np

# Small tolerance so pulse edges at grid points are not affected by float round-off
_EDGE_TOL = 1e-9


# ---------------------------------------------------------------------------
# Input functions
# ---------------------------------------------------------------------------
def zero_input(t):
    return 0.0


def pulse(start, duration, rate):
    """Rectangular pulse: `rate` for start <= t < start + duration, else 0."""
    end = start + duration

    def f(t):
        return rate if (start - _EDGE_TOL) <= t < (end - _EDGE_TOL) else 0.0

    return f


def meal_input(grams, t0, duration):
    """Carbohydrate ingestion rate D_meal(t) in mg/min (grams eaten over `duration` min)."""
    return pulse(t0, duration, grams * 1000.0 / duration)


def insulin_input(basal_rate=0.0, bolus_U=0.0, t_bolus=0.0, duration=5.0):
    """Injected insulin rate I_in(t) in mU/min: basal infusion plus an optional bolus pulse."""
    bolus = pulse(t_bolus, duration, bolus_U * 1000.0 / duration)

    def f(t):
        return basal_rate + bolus(t)

    return f


def meal_Ra_closed_form(grams, t0, duration, Cab, Vg, rho_m):
    """Closed-form rate of glucose appearance Ra(t) (mg/dL/min) of the two-stage meal chain.

    For an impulse of c mg/dL the chain gives Ra = c * t * exp(-t/rho) / rho^2
    (Hovorka-type gut model; same form as Kanderian et al. 2009, eq. 5).
    For a constant ingestion pulse we convolve that kernel over the pulse:
        Ra(t) = c_rate * [F(t - t0) - F(t - t0 - duration)],
        F(s)  = 1 - exp(-s/rho) * (1 + s/rho)  for s > 0, else 0.
    Used by L1 and L2 so they can run a meal without the gut stocks.
    """
    c_rate = Cab * grams * 1000.0 / duration / Vg  # mg/dL per min of ingestion

    def F(s):
        if s <= 0.0:
            return 0.0
        return 1.0 - np.exp(-s / rho_m) * (1.0 + s / rho_m)

    def Ra(t):
        return c_rate * (F(t - t0) - F(t - t0 - duration))

    return Ra


# ---------------------------------------------------------------------------
# Level L1: simplified, glucose only (1 stock)
# ---------------------------------------------------------------------------
def L1_simple(t, y, p):
    """dG/dt = -(p1 + Xbar) * (G - Gb) + Ra(t). Insulin action frozen at Xbar."""
    G = y[0]
    Ra = p.get("Ra", zero_input)(t)
    dG = -(p["p1"] + p["Xbar"]) * (G - p["Gb"]) + Ra
    return np.array([dG])


# ---------------------------------------------------------------------------
# Level L2: base, Bergman minimal model (3 stocks)
# ---------------------------------------------------------------------------
def L2_minimal(t, y, p):
    """Bergman minimal model with a no-t-factor insulin secretion term.

    dG/dt = -(p1 + X) G + p1 Gb + Ra(t)
    dX/dt = -p2 X + p3 (I - Ib)
    dI/dt = -n I + phi (n Ib + gamma max(G - h, 0))
    """
    G, X, I = y
    Ra = p.get("Ra", zero_input)(t)
    dG = -(p["p1"] + X) * G + p["p1"] * p["Gb"] + Ra
    dX = -p["p2"] * X + p["p3"] * (I - p["Ib"])
    dI = -p["n"] * I + p["phi"] * (p["n"] * p["Ib"] + p["gamma"] * max(G - p["h"], 0.0))
    return np.array([dG, dX, dI])


# ---------------------------------------------------------------------------
# Level L3: refined, meal absorption + subcutaneous insulin (7 stocks)
# ---------------------------------------------------------------------------
def L3_meal_insulin(t, y, p):
    """L2 plus a two-stage gut model and a two-stage SC insulin model (Omwenga et al. 2023)."""
    G, X, I, Isi, Ipi, GA1, GA2 = y
    D = p["D_meal"](t)
    Iin = p["I_in"](t)
    dG = -(p["p1"] + X) * G + p["p1"] * p["Gb"] + GA2 / p["rho_m"]
    dX = -p["p2"] * X + p["p3"] * (I + Ipi - p["Ib"])
    dI = -p["n"] * I + p["phi"] * (p["n"] * p["Ib"] + p["gamma"] * max(G - p["h"], 0.0))
    dIsi = (Iin / p["Icl"] - Isi) / p["rho1"]
    dIpi = (Isi - Ipi) / p["rho2"]
    dGA1 = p["Cab"] * D / p["Vg"] - GA1 / p["rho_m"]
    dGA2 = (GA1 - GA2) / p["rho_m"]
    return np.array([dG, dX, dI, dIsi, dIpi, dGA1, dGA2])


STATE_NAMES = {
    "L1": ["G"],
    "L2": ["G", "X", "I"],
    "L3": ["G", "X", "I", "I_si", "I_pi", "GA1", "GA2"],
}

MODELS = {"L1": L1_simple, "L2": L2_minimal, "L3": L3_meal_insulin}
