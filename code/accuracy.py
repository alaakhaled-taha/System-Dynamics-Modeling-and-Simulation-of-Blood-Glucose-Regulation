"""E5: accuracy study of Euler and RK2 against the reference solver.

For each scenario and step size, the glucose error is measured on the method's own
grid: E_max = max |G_k - G_ref(t_k)|, E_rms = sqrt(mean (G_k - G_ref(t_k))^2).
Observed order between consecutive steps: p_obs = log(E(h1)/E(h2)) / log(h1/h2).
"""
import time

import numpy as np

import plots as P
from experiments import write_csv
from metrics import errors, fitted_order, observed_order
from params import scenario
from solvers import run

# Every step divides 25, 30, 45, 240 and 480 min, so meal and bolus edges sit on the grid
STEPS = (0.1, 0.25, 0.5, 1.0, 2.5, 5.0)
NAMES = ("ivgtt_L2", "meal_L3", "t1_bolus_L3")


def E5_accuracy():
    rows, order_rows = [], []
    fig, ax = P.figure(1, len(NAMES), width=7.2, height=2.8, sharey=True)
    for j, name in enumerate(NAMES):
        sc = scenario(name)
        a = ax[0, j]
        for method, lab, mk in (("euler", "Euler", "o"), ("rk2", "RK2", "s")):
            Emax, Erms = [], []
            for h in STEPS:
                t_ref, y_ref = run(sc, h, "ref")
                reps = 3
                t0 = time.perf_counter()
                for _ in range(reps):
                    t, y = run(sc, h, method)
                dt = (time.perf_counter() - t0) / reps
                e_max, e_rms = errors(y[:, 0], y_ref[:, 0])
                Emax.append(e_max)
                Erms.append(e_rms)
                rows.append({"scenario": sc["label"], "model": sc["model"], "method": method,
                             "h_min": h, "steps": t.size - 1, "E_max_mgdl": f"{e_max:.3e}",
                             "E_rms_mgdl": f"{e_rms:.3e}", "runtime_ms": round(dt * 1e3, 2)})
            p_obs = observed_order(STEPS, Emax)
            for (h1, h2), po in zip(zip(STEPS[:-1], STEPS[1:]), p_obs):
                order_rows.append({"scenario": sc["label"], "method": method,
                                   "h_pair": f"{h1:g}->{h2:g}", "p_obs_Emax": round(po, 3)})
            order_rows.append({"scenario": sc["label"], "method": method, "h_pair": "fit (all)",
                               "p_obs_Emax": round(fitted_order(STEPS, Emax), 3)})
            a.loglog(STEPS, Emax, marker=mk, ms=5, color=P.METHOD_COLOR[method],
                     label=f"{lab} (slope {fitted_order(STEPS, Emax):.2f})")
        # Guide lines of slope 1 and 2 through the h = 1 point
        hh = np.array([STEPS[0], STEPS[-1]])
        for slope, ref_method in ((1, "euler"), (2, "rk2")):
            e1 = next(float(r["E_max_mgdl"]) for r in rows
                      if r["scenario"] == sc["label"] and r["method"] == ref_method
                      and r["h_min"] == 1.0)
            a.loglog(hh, e1 * (hh / 1.0) ** slope, color=P.NEUTRAL, lw=0.8, ls=":")
            a.annotate(f"order {slope}", (hh[-1], e1 * hh[-1] ** slope), xytext=(-2, 4),
                       textcoords="offset points", ha="right", fontsize=P.FONT - 2,
                       color=P.TEXT_2)
        a.set(title=f"{sc['label']} ({sc['model']})", xlabel="step h (min)")
        a.legend(loc="lower right")
    ax[0, 0].set_ylabel("max |G - G_ref| (mg/dL)")
    fig.suptitle("E5  Global error vs step size (log-log)", x=0.01, ha="left",
                 fontsize=P.FONT + 1)
    fig.tight_layout()
    P.save(fig, "fig_E5_accuracy")
    write_csv(rows, "E5_accuracy")
    write_csv(order_rows, "E5_observed_order")
    return rows, order_rows


def error_in_time_figure():
    """Signed error G - G_ref over time at h = 1 and 5 min (healthy meal, L3)."""
    sc = scenario("meal_L3")
    fig, ax = P.figure(1, 2, width=7.2, height=2.6, sharey=False)
    for a, h in zip(ax.flat, (1.0, 5.0)):
        t_ref, y_ref = run(sc, h, "ref")
        for method, lab in (("euler", "Euler"), ("rk2", "RK2")):
            t, y = run(sc, h, method)
            a.plot(t, y[:, 0] - y_ref[:, 0], color=P.METHOD_COLOR[method], label=lab)
        a.axhline(0, color=P.NEUTRAL, lw=0.8)
        a.set(title=f"Healthy meal (L3), h = {h:g} min", xlabel="time (min)",
              ylabel="G - G_ref (mg/dL)")
        a.legend(loc="upper right")
    fig.tight_layout()
    P.save(fig, "fig_E5_error_vs_time")
