"""Outcome metrics computed from a glucose curve (plan, Section 7)."""
import numpy as np


def glucose_metrics(t, G, Gb, band=0.10):
    """peak, t_peak, t_back, undershoot, AUC for one run.

    t_back     : first time after the peak with |G - Gb| <= band * Gb (NaN if never)
    undershoot : max(0, Gb - min(G after the peak))
    AUC        : integral of (G - Gb) dt over the run (trapezoid rule), mg/dL*min
    """
    t = np.asarray(t)
    G = np.asarray(G)
    k_peak = int(np.argmax(G))
    after = slice(k_peak, None)
    inside = np.abs(G[after] - Gb) <= band * Gb
    t_back = float(t[after][inside][0]) if inside.any() else float("nan")
    return {
        "peak": float(G[k_peak]),
        "t_peak": float(t[k_peak]),
        "t_back": t_back,
        "undershoot": float(max(0.0, Gb - G[after].min())),
        "min": float(G.min()),
        "final": float(G[-1]),
        "AUC": float(np.trapezoid(G - Gb, t)),
    }


def errors(y_num, y_ref):
    """Max and RMS absolute error between two curves on the same grid."""
    d = np.asarray(y_num) - np.asarray(y_ref)
    return float(np.max(np.abs(d))), float(np.sqrt(np.mean(d ** 2)))


def observed_order(h, E):
    """p_obs between consecutive step sizes: log(E1/E2) / log(h1/h2)."""
    h = np.asarray(h, dtype=float)
    E = np.asarray(E, dtype=float)
    return np.log(E[:-1] / E[1:]) / np.log(h[:-1] / h[1:])


def fitted_order(h, E):
    """Least-squares slope of log E against log h (one number per method)."""
    return float(np.polyfit(np.log(h), np.log(E), 1)[0])
