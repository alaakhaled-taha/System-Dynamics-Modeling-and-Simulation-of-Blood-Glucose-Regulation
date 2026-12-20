"""Scenario experiments E1-E4, the level comparison E8, and the Euler/RK2 side-by-side runs.

Physiological figures are drawn from the RK2 solution with h = 0.1 min (checked
against the reference solver in accuracy.py). Every scenario is also solved with
Euler and RK2 at h = 0.1, 1 and 5 min, and the outcome metrics are tabulated so the
effect of the method and step size on the conclusions is visible.
"""
import csv
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

import plots as P
from metrics import glucose_metrics
from params import TYPE2_GAMMA_FACTOR, TYPE2_P3_FACTOR, scenario
from solvers import run

RES_DIR = Path(__file__).resolve().parent.parent / "results"

H_MAIN = 0.1
METHOD_MAIN = "rk2"
STEPS = (0.1, 1.0, 5.0)

SCENARIOS = [  # (scenario name, color key)
    ("ivgtt_L2", "healthy"),
    ("ivgtt_type2_L2", "type2"),
    ("meal_L3", "healthy"),
    ("meal_type2_L3", "type2"),
    ("t1_none_L3", "t1_none"),
    ("t1_basal_L3", "t1_basal"),
    ("t1_bolus_L3", "t1_bolus"),
]
TYPE2_IVGTT_FACTORS = (0.4, 0.25, 0.15)


def write_csv(rows, name):
    RES_DIR.mkdir(parents=True, exist_ok=True)
    path = RES_DIR / f"{name}.csv"
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    return path


def solve_main(sc):
    return run(sc, H_MAIN, METHOD_MAIN)


# ---------------------------------------------------------------------------
# L1 calibration: choose Xbar so L1 best matches a more detailed model
# ---------------------------------------------------------------------------
def calibrate_Xbar(l1_name, target_t, target_G):
    def sse(xbar):
        _, y = run(scenario(l1_name, Xbar=xbar), 1.0, "ref")
        return float(np.sum((y[:, 0] - target_G[:: int(round(1.0 / H_MAIN))]) ** 2))

    res = minimize_scalar(sse, bounds=(0.0, 0.05), method="bounded",
                          options={"xatol": 1e-7})
    return float(res.x)


# ---------------------------------------------------------------------------
# E1: healthy IVGTT, L1 vs L2
# ---------------------------------------------------------------------------
def E1_healthy_ivgtt():
    sc2 = scenario("ivgtt_L2")
    t, y = solve_main(sc2)
    xbar = calibrate_Xbar("ivgtt_L1", t, y[:, 0])
    sc1 = scenario("ivgtt_L1", Xbar=xbar)
    t1, y1 = solve_main(sc1)
    Gb, Ib = sc2["p"]["Gb"], sc2["p"]["Ib"]

    fig, ax = P.figure(1, 3, width=7.2, height=2.5)
    a = ax[0, 0]
    a.plot(t, y[:, 0], color=P.LEVEL_COLOR["L2"], label="L2 minimal model")
    a.plot(t1, y1[:, 0], color=P.LEVEL_COLOR["L1"], ls="--", label=f"L1 (Xbar = {xbar:.4f})")
    P.basal_line(a, Gb)
    a.set(title="Glucose G", xlabel="time (min)", ylabel="mg/dL")
    a.legend(loc="upper right")
    a = ax[0, 1]
    a.plot(t, y[:, 1] * 1e3, color=P.LEVEL_COLOR["L2"])
    a.set(title="Insulin action X (L2)", xlabel="time (min)", ylabel="10$^{-3}$ 1/min")
    a = ax[0, 2]
    a.plot(t, y[:, 2], color=P.LEVEL_COLOR["L2"])
    P.basal_line(a, Ib)
    a.set(title="Plasma insulin I (L2)", xlabel="time (min)", ylabel="µU/mL")
    fig.suptitle("E1  Healthy IVGTT (G(0) = Gb + 170 mg/dL), RK2, h = 0.1 min",
                 x=0.01, ha="left", fontsize=P.FONT + 1)
    fig.tight_layout()
    P.save(fig, "fig_E1_ivgtt_L1_L2")
    return {"Xbar_ivgtt": xbar}


# ---------------------------------------------------------------------------
# E2: Type 2 IVGTT, decreasing insulin sensitivity p3
# ---------------------------------------------------------------------------
def E2_type2_ivgtt():
    fig, ax = P.figure(1, 2, width=7.2, height=2.7)
    rows = []
    cases = [("Healthy (p3 x 1)", scenario("ivgtt_L2"))]
    cases += [(f"p3 x {f:g}", scenario("ivgtt_type2_L2", p3_factor=f)) for f in TYPE2_IVGTT_FACTORS]
    for (lab, sc), col in zip(cases, P.BLUE_RAMP):
        t, y = solve_main(sc)
        ax[0, 0].plot(t, y[:, 0], color=col, label=lab)
        ax[0, 1].plot(t, y[:, 2], color=col, label=lab)
        m = glucose_metrics(t, y[:, 0], sc["p"]["Gb"])
        rows.append({"case": lab, **{k: round(v, 3) for k, v in m.items()}})
    P.basal_line(ax[0, 0], sc["p"]["Gb"])
    P.basal_line(ax[0, 1], sc["p"]["Ib"])
    ax[0, 0].set(title="Glucose G", xlabel="time (min)", ylabel="mg/dL")
    ax[0, 1].set(title="Plasma insulin I", xlabel="time (min)", ylabel="µU/mL")
    ax[0, 0].legend(loc="upper right", title="insulin sensitivity", title_fontsize=P.FONT - 1)
    fig.suptitle("E2  Type 2 (insulin resistance) IVGTT, L2, RK2, h = 0.1 min",
                 x=0.01, ha="left", fontsize=P.FONT + 1)
    fig.tight_layout()
    P.save(fig, "fig_E2_ivgtt_type2_L2")
    write_csv(rows, "E2_type2_ivgtt")
    return rows


# ---------------------------------------------------------------------------
# E3: healthy and Type 2 meal, L3
# ---------------------------------------------------------------------------
def E3_meal():
    out = {}
    fig, ax = P.figure(2, 2, width=7.2, height=5.0)
    for name, key, lab in [("meal_L3", "healthy", "Healthy"),
                           ("meal_type2_L3", "type2",
                            f"Type 2 (p3 x {TYPE2_P3_FACTOR:g}, gamma x {TYPE2_GAMMA_FACTOR:g})")]:
        sc = scenario(name)
        t, y = solve_main(sc)
        out[name] = (t, y, sc)
        c = P.SCENARIO_COLOR[key]
        ax[0, 0].plot(t, y[:, 0], color=c, label=lab)
        ax[0, 1].plot(t, y[:, 2], color=c, label=lab)
        ax[1, 0].plot(t, y[:, 1] * 1e3, color=c, label=lab)
    p = out["meal_L3"][2]["p"]
    t, y = out["meal_L3"][:2]
    ax[1, 1].plot(t, y[:, 5], color=P.SLOT[2], label="GA1 (stage 1)")
    ax[1, 1].plot(t, y[:, 6], color=P.SLOT[3], label="GA2 (stage 2)")
    ax[1, 1].plot(t, y[:, 6] / p["rho_m"] * 100, color=P.REF, lw=1.0, ls="--",
                  label="Ra = GA2/rho_m (x100, mg/dL/min)")
    P.basal_line(ax[0, 0], p["Gb"])
    P.basal_line(ax[0, 1], p["Ib"])
    ax[0, 0].set(title="Glucose G", ylabel="mg/dL")
    ax[0, 1].set(title="Plasma insulin I", ylabel="µU/mL")
    ax[1, 0].set(title="Insulin action X", xlabel="time (min)", ylabel="10$^{-3}$ 1/min")
    ax[1, 1].set(title="Gut absorption stages (healthy)", xlabel="time (min)", ylabel="mg/dL")
    ax[0, 0].set_ylim(top=170)
    ax[0, 0].legend(loc="upper right")
    ax[1, 1].set_ylim(top=380)
    ax[1, 1].legend(loc="upper right")
    for a in ax.flat:
        a.axvspan(30, 45, color=P.GRID, alpha=0.6, lw=0, zorder=0)
    fig.suptitle("E3  50 g meal at t = 30 min (shaded), L3, RK2, h = 0.1 min",
                 x=0.01, ha="left", fontsize=P.FONT + 1)
    fig.tight_layout()
    P.save(fig, "fig_E3_meal_L3")

    # One-row version for the two-column report: G, I, X (healthy vs Type 2)
    fig, ax = P.figure(1, 3, width=7.2, height=2.6)
    for name, key, lab in [("meal_L3", "healthy", "Healthy"),
                           ("meal_type2_L3", "type2", "Type 2")]:
        t, y, _ = out[name]
        c = P.SCENARIO_COLOR[key]
        ax[0, 0].plot(t, y[:, 0], color=c, label=lab)
        ax[0, 1].plot(t, y[:, 2], color=c, label=lab)
        ax[0, 2].plot(t, y[:, 1] * 1e3, color=c, label=lab)
    P.basal_line(ax[0, 0], p["Gb"])
    P.basal_line(ax[0, 1], p["Ib"])
    ax[0, 0].set(title="Glucose G", xlabel="time (min)", ylabel="mg/dL", ylim=(88, 160))
    ax[0, 1].set(title="Plasma insulin I", xlabel="time (min)", ylabel="µU/mL")
    ax[0, 2].set(title="Insulin action X", xlabel="time (min)", ylabel="10$^{-3}$ 1/min")
    ax[0, 0].legend(loc="upper right")
    for a in ax.flat:
        a.axvspan(30, 45, color=P.GRID, alpha=0.6, lw=0, zorder=0)
    fig.tight_layout()
    P.save(fig, "fig_E3_meal_L3_row")
    return out


# ---------------------------------------------------------------------------
# E4: Type 1 with and without injected insulin, L3
# ---------------------------------------------------------------------------
def E4_type1():
    fig, ax = P.figure(1, 3, width=7.2, height=2.7)
    t, yh = solve_main(scenario("meal_L3"))
    ax[0, 0].plot(t, yh[:, 0], color=P.NEUTRAL, lw=1.0, ls="--", label="Healthy (reference)")
    for name, key, lab in [("t1_none_L3", "t1_none", "No insulin"),
                           ("t1_basal_L3", "t1_basal", "Basal only"),
                           ("t1_bolus_L3", "t1_bolus", "Basal + 8 U bolus")]:
        sc = scenario(name)
        t, y = solve_main(sc)
        c = P.SCENARIO_COLOR[key]
        ax[0, 0].plot(t, y[:, 0], color=c, label=lab)
        ax[0, 1].plot(t, y[:, 4], color=c, label=lab)
        ax[0, 2].plot(t, y[:, 1] * 1e3, color=c, label=lab)
    Gb, Ib = sc["p"]["Gb"], sc["p"]["Ib"]
    P.basal_line(ax[0, 0], Gb)
    P.basal_line(ax[0, 1], Ib)
    ax[0, 0].set(title="Glucose G", xlabel="time (min)", ylabel="mg/dL")
    ax[0, 1].set(title="Injected plasma insulin I_pi", xlabel="time (min)", ylabel="µU/mL")
    ax[0, 2].set(title="Insulin action X", xlabel="time (min)", ylabel="10$^{-3}$ 1/min")
    handles, labels = ax[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, bbox_to_anchor=(0.5, 0.0))
    fig.suptitle("E4  Type 1 (phi = 0), 50 g meal at t = 30 min, bolus at t = 25 min, "
                 "L3, RK2, h = 0.1 min", x=0.01, ha="left", fontsize=P.FONT + 1)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    P.save(fig, "fig_E4_type1_L3")


# ---------------------------------------------------------------------------
# Euler vs RK2 on every scenario, three step sizes
# ---------------------------------------------------------------------------
def scenario_method_table():
    rows = []
    for name, _ in SCENARIOS:
        sc = scenario(name, p3_factor=0.25) if name == "ivgtt_type2_L2" else scenario(name)
        Gb = sc["p"]["Gb"]
        for method in ("euler", "rk2"):
            for h in STEPS:
                t0 = time.perf_counter()
                t, y = run(sc, h, method)
                dt = time.perf_counter() - t0
                m = glucose_metrics(t, y[:, 0], Gb)
                rows.append({"scenario": sc["label"], "model": sc["model"], "method": method,
                             "h_min": h, **{k: round(v, 2) for k, v in m.items()},
                             "runtime_ms": round(dt * 1e3, 1)})
        t, y = run(sc, 0.1, "ref")
        m = glucose_metrics(t, y[:, 0], Gb)
        rows.append({"scenario": sc["label"], "model": sc["model"], "method": "reference",
                     "h_min": 0.1, **{k: round(v, 2) for k, v in m.items()}, "runtime_ms": ""})
    write_csv(rows, "scenario_metrics_euler_rk2")
    return rows


def methods_figure():
    """G(t) from Euler and RK2 at h = 0.1, 1, 5 min against the reference."""
    names = ["ivgtt_L2", "meal_L3", "t1_bolus_L3"]
    fig, ax = P.figure(len(STEPS), len(names), width=7.2, height=6.6, sharex="col", sharey="col")
    for j, name in enumerate(names):
        sc = scenario(name)
        tr, yr = run(sc, 0.1, "ref")
        for i, h in enumerate(STEPS):
            a = ax[i, j]
            a.plot(tr, yr[:, 0], color=P.REF, lw=0.9, label="reference")
            for method, lab, ls in (("euler", "Euler", "-"), ("rk2", "RK2", "--")):
                t, y = run(sc, h, method)
                a.plot(t, y[:, 0], color=P.METHOD_COLOR[method], ls=ls, lw=1.3, label=lab)
            if i == 0:
                a.set_title(f"{sc['label']} ({sc['model']})")
            if j == 0:
                a.set_ylabel(f"h = {h:g} min\nG (mg/dL)")
            if i == len(STEPS) - 1:
                a.set_xlabel("time (min)")
    ax[0, 0].legend(loc="upper right")
    fig.suptitle("Euler vs RK2 vs reference for three step sizes",
                 x=0.01, ha="left", fontsize=P.FONT + 1)
    fig.tight_layout()
    P.save(fig, "fig_methods_euler_rk2")

    # Zoom on the IVGTT start, where the step-size effect is largest
    sc = scenario("ivgtt_L2")
    tr, yr = run(sc, 0.1, "ref")
    fig, ax = P.figure(1, 2, width=7.2, height=2.7, sharey=True)
    for a, method, lab in ((ax[0, 0], "euler", "Euler"), (ax[0, 1], "rk2", "RK2")):
        a.plot(tr, yr[:, 0], color=P.REF, lw=0.9, label="reference")
        for h, col in zip((5.0, 2.0, 1.0), P.BLUE_RAMP[1:]):
            t, y = run(sc, h, method)
            a.plot(t, y[:, 0], color=col, marker="o", ms=3, lw=1.2, label=f"h = {h:g} min")
        a.set(xlim=(0, 60), title=f"{lab}, healthy IVGTT (L2), first hour", xlabel="time (min)")
    ax[0, 0].set_ylabel("G (mg/dL)")
    ax[0, 0].legend(loc="upper right")
    fig.tight_layout()
    P.save(fig, "fig_methods_ivgtt_zoom")


# ---------------------------------------------------------------------------
# E8: level comparison L1 / L2 / L3
# ---------------------------------------------------------------------------
def E8_levels(xbar_ivgtt):
    rows = []
    fig, ax = P.figure(1, 2, width=7.2, height=2.7)

    def add(sc, a, key, ls="-"):
        t0 = time.perf_counter()
        t, y = run(sc, H_MAIN, METHOD_MAIN)
        dt = time.perf_counter() - t0
        a.plot(t, y[:, 0], color=P.LEVEL_COLOR[key], ls=ls, label=f"{key} ({y.shape[1]} stock{'s' if y.shape[1] > 1 else ''})")
        m = glucose_metrics(t, y[:, 0], sc["p"]["Gb"])
        rows.append({"test": "IVGTT" if "ivgtt" in sc["name"] else "50 g meal", "level": key,
                     "stocks": y.shape[1], "Xbar": round(sc["p"]["Xbar"], 5) if key == "L1" else "",
                     **{k: round(v, 2) for k, v in m.items()},
                     "runtime_ms_rk2_h0.1": round(dt * 1e3, 1)})
        return t, y

    # IVGTT: L3 with no inputs is identical to L2, so only L1 and L2 are shown
    add(scenario("ivgtt_L2"), ax[0, 0], "L2")
    add(scenario("ivgtt_L1", Xbar=xbar_ivgtt), ax[0, 0], "L1", "--")
    # Meal: L3 (gut stocks), L2 (closed-form Ra), L1 (closed-form Ra, frozen X)
    t3, y3 = add(scenario("meal_L3"), ax[0, 1], "L3")
    add(scenario("meal_L2"), ax[0, 1], "L2", ":")
    xbar_meal = calibrate_Xbar("meal_L1", t3, y3[:, 0])
    add(scenario("meal_L1", Xbar=xbar_meal), ax[0, 1], "L1", "--")
    for a in ax.flat:
        P.basal_line(a, 92.0)
        a.set(xlabel="time (min)", ylabel="G (mg/dL)")
        a.legend(loc="upper right")
    ax[0, 0].set_title("IVGTT")
    ax[0, 1].set_title("50 g meal at t = 30 min")
    fig.suptitle("E8  Model levels: L1 simplified, L2 base, L3 refined (RK2, h = 0.1 min)",
                 x=0.01, ha="left", fontsize=P.FONT + 1)
    fig.tight_layout()
    P.save(fig, "fig_E8_levels")
    write_csv(rows, "E8_levels")
    return rows, xbar_meal
