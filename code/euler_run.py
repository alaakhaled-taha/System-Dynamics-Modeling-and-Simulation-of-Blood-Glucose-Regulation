"""Forward Euler results for the three model levels (L1, L2, L3).

Every scenario is solved with Euler at h = 0.1, 1 and 5 min.
Outputs:
    results/euler_metrics.csv          peak, t_peak, t_back, undershoot, AUC, runtime
    figures/fig_euler_L1.png           G(t) for each L1 scenario at the three step sizes
    figures/fig_euler_L2.png
    figures/fig_euler_L3.png

Run:  python euler_run.py
"""
import csv
import time
from pathlib import Path

import plots as P
from metrics import glucose_metrics
from params import scenario
from solvers import run

RES_DIR = Path(__file__).resolve().parent.parent / "results"
STEPS = (0.1, 1.0, 5.0)
STEP_COLOR = {0.1: P.BLUE_RAMP[0], 1.0: P.SLOT[1], 5.0: P.SLOT[2]}
STEP_STYLE = {0.1: "-", 1.0: "--", 5.0: ":"}

LEVELS = {
    "L1": [("ivgtt_L1", {}), ("meal_L1", {})],
    "L2": [("ivgtt_L2", {}), ("ivgtt_type2_L2", {"p3_factor": 0.3}), ("meal_L2", {})],
    "L3": [("meal_L3", {}), ("meal_type2_L3", {}), ("t1_none_L3", {}),
           ("t1_basal_L3", {}), ("t1_bolus_L3", {})],
}


def main():
    rows = []
    for level, items in LEVELS.items():
        fig, axes = P.figure(1, len(items), width=3.0 * len(items), height=2.6, sharey=False)
        for ax, (name, kw) in zip(axes[0], items):
            for h in STEPS:
                sc = scenario(name, **kw)
                t0 = time.perf_counter()
                t, y = run(sc, h, "euler")
                dt = time.perf_counter() - t0
                m = glucose_metrics(t, y[:, 0], sc["p"]["Gb"])
                rows.append({"scenario": sc["label"], "model": level, "method": "euler",
                             "h_min": h, **{k: round(v, 2) for k, v in m.items()},
                             "runtime_ms": round(dt * 1e3, 1)})
                ax.plot(t, y[:, 0], color=STEP_COLOR[h], ls=STEP_STYLE[h], label=f"h = {h:g} min")
            P.basal_line(ax, sc["p"]["Gb"])
            ax.set_title(sc["label"], fontsize=P.FONT)
            ax.set_xlabel("t (min)")
        axes[0, 0].set_ylabel("G (mg/dL)")
        axes[0, 0].legend(loc="upper right")
        fig.suptitle(f"Forward Euler, model {level}, three step sizes",
                     x=0.01, y=1.06, ha="left", fontsize=P.FONT + 1)
        print("saved", P.save(fig, f"fig_euler_{level}"))

    RES_DIR.mkdir(parents=True, exist_ok=True)
    path = RES_DIR / "euler_metrics.csv"
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("saved", path)


if __name__ == "__main__":
    main()
