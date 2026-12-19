"""Nominal parameters and scenario definitions.

Every value carries its source or "our choice". These are STARTING values, not
validated ones; items marked [VERIFY] must be checked against the original papers
(plan, Section 13) before they go into the report.

Unit conversions (done once, here):
    glucose       mmol/L = mg/dL / 18
    insulin       1 mU/L = 1 uU/mL
    insulin dose  1 U = 1000 mU
    carbohydrate  1 g = 1000 mg
"""
import copy

from models import (
    MODELS,
    insulin_input,
    meal_input,
    meal_Ra_closed_form,
    zero_input,
)

# ---------------------------------------------------------------------------
# Nominal parameter set (healthy adult)
# ---------------------------------------------------------------------------
_W = 70.0        # kg, body weight - assumption
_VOL_GD = 1.9    # dL/kg, glucose distribution volume - common value [VERIFY]; Omwenga 1.93-4.14

NOMINAL = {
    # Basal state
    "Gb": 92.0,          # mg/dL, basal glucose - typical fasting value [VERIFY Bergman 1981]
    "Ib": 11.0,          # uU/mL, basal insulin - typical [VERIFY Bergman 1981]
    # Minimal model (Bergman 1979 / Toffolo 1980)
    "p1": 0.0317,        # 1/min, glucose effectiveness - minimal-model literature [VERIFY]
    "p2": 0.0123,        # 1/min, decay of insulin action - inside Omwenga Tdr 0.0081-0.0223
    "p3": 4.92e-6,       # (uU/mL)^-1 min^-2, insulin action gain - inside p2*Ss range 1.2e-6-2.1e-5
    "n": 0.2659,         # 1/min, insulin clearance - minimal-model literature [VERIFY]
    "gamma": 0.09,       # (uU/mL)/min per mg/dL, secretion gain, no-t form - OUR CALIBRATION
    "phi": 1.0,          # beta-cell factor: 1 healthy, 0 Type 1 - our choice
    # Body
    "W": _W,
    "Vol_gd": _VOL_GD,
    "Vg": _VOL_GD * _W,  # dL, glucose distribution volume = 133 dL
    # Meal (Omwenga et al. 2023, eqs. 7-8, rewritten in mg/dL)
    "Cab": 0.9,          # -, carbohydrate bioavailability - Omwenga (fixed)
    "rho_m": 60.0,       # min, meal absorption time constant - our choice (Omwenga fixes 107; tune 30-107)
    # Subcutaneous insulin (Omwenga et al. 2023, eqs. 3-4, stress and exercise terms removed)
    "rho1": 80.0,        # min, SC depot time constant - Omwenga 40-131
    "rho2": 40.0,        # min, SC-to-plasma time constant - Omwenga 10-70
    "Icl": 1.0,          # L/min, insulin clearance from SC - Omwenga 0.54-2.01
    # L1 only
    "Xbar": 0.012,       # 1/min, frozen insulin action - calibrated against L2/L3 in experiments.py
    # Inputs (callables)
    "D_meal": zero_input,   # mg/min
    "I_in": zero_input,     # mU/min
    "Ra": zero_input,       # mg/dL/min (closed-form meal for L1/L2)
}
NOMINAL["h"] = NOMINAL["Gb"]  # mg/dL, secretion threshold = Gb so the basal state is an equilibrium

# ---------------------------------------------------------------------------
# Experiment settings (plan, Section 4.6)
# ---------------------------------------------------------------------------
IVGTT_DG0 = 170.0       # mg/dL rise; 0.33 g/kg * 70 kg / 133 dL = 174 mg/dL, rounded down
IVGTT_T_END = 240.0     # min
MEAL_GRAMS = 50.0       # g carbohydrate
MEAL_T0 = 30.0          # min
MEAL_DUR = 15.0         # min
MEAL_T_END = 480.0      # min
BOLUS_U = 8.0           # U of rapid insulin
BOLUS_T = 25.0          # min (5 min before the meal)
BOLUS_DUR = 5.0         # min

TYPE2_P3_FACTOR = 0.3     # insulin resistance (meal scenario)
TYPE2_GAMMA_FACTOR = 0.6  # reduced secretion (meal scenario)


def nominal(**changes):
    """Copy of the nominal parameter set with optional changes."""
    p = copy.copy(NOMINAL)
    p.update(changes)
    return p


def scenario(name, **changes):
    """Return a scenario dict: model name, f, p, y0, t_end, label.

    Names:
        ivgtt_L1, ivgtt_L2, ivgtt_type2_L2 (use p3_factor=...)
        meal_L1, meal_L2, meal_L3, meal_type2_L3
        t1_none_L3, t1_basal_L3, t1_bolus_L3
    Keyword `changes` override parameters (e.g. p3=..., Xbar=...).
    """
    p3_factor = changes.pop("p3_factor", 1.0)
    p = nominal()
    Gb, Ib = p["Gb"], p["Ib"]
    breaks = []

    def meal_breaks():
        return [MEAL_T0, MEAL_T0 + MEAL_DUR]

    if name in ("ivgtt_L1", "ivgtt_L2", "ivgtt_type2_L2"):
        model = name.split("_")[-1]
        t_end = IVGTT_T_END
        if name == "ivgtt_type2_L2":
            p["p3"] *= p3_factor
            label = f"Type 2 IVGTT (p3 x {p3_factor:g})"
        else:
            label = "Healthy IVGTT"
        y0 = [Gb + IVGTT_DG0] if model == "L1" else [Gb + IVGTT_DG0, 0.0, Ib]

    elif name in ("meal_L1", "meal_L2"):
        model = name.split("_")[-1]
        t_end = MEAL_T_END
        p["Ra"] = meal_Ra_closed_form(MEAL_GRAMS, MEAL_T0, MEAL_DUR, p["Cab"], p["Vg"], p["rho_m"])
        breaks = meal_breaks()
        label = "Healthy meal (closed-form Ra)"
        y0 = [Gb] if model == "L1" else [Gb, 0.0, Ib]

    elif name in ("meal_L3", "meal_type2_L3"):
        model = "L3"
        t_end = MEAL_T_END
        p["D_meal"] = meal_input(MEAL_GRAMS, MEAL_T0, MEAL_DUR)
        breaks = meal_breaks()
        if name == "meal_type2_L3":
            p["p3"] *= TYPE2_P3_FACTOR
            p["gamma"] *= TYPE2_GAMMA_FACTOR
            label = "Type 2 meal"
        else:
            label = "Healthy meal"
        y0 = [Gb, 0.0, Ib, 0.0, 0.0, 0.0, 0.0]

    elif name in ("t1_none_L3", "t1_basal_L3", "t1_bolus_L3"):
        model = "L3"
        t_end = MEAL_T_END
        p["phi"] = 0.0
        p["D_meal"] = meal_input(MEAL_GRAMS, MEAL_T0, MEAL_DUR)
        breaks = meal_breaks()
        basal = Ib * p["Icl"]  # mU/min; keeps I_pi = Ib at steady state
        if name == "t1_none_L3":
            p["I_in"] = zero_input
            y0 = [Gb, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
            label = "Type 1, no insulin"
        elif name == "t1_basal_L3":
            p["I_in"] = insulin_input(basal_rate=basal)
            y0 = [Gb, 0.0, 0.0, Ib, Ib, 0.0, 0.0]
            label = "Type 1, basal only"
        else:
            p["I_in"] = insulin_input(basal_rate=basal, bolus_U=BOLUS_U, t_bolus=BOLUS_T,
                                      duration=BOLUS_DUR)
            y0 = [Gb, 0.0, 0.0, Ib, Ib, 0.0, 0.0]
            breaks += [BOLUS_T, BOLUS_T + BOLUS_DUR]
            label = "Type 1, basal + 8 U bolus"
    else:
        raise ValueError(f"unknown scenario {name!r}")

    p.update(changes)
    p["breaks"] = sorted(set(breaks))
    return {
        "name": name,
        "model": model,
        "f": MODELS[model],
        "p": p,
        "y0": list(y0),
        "t_end": t_end,
        "label": label,
    }
