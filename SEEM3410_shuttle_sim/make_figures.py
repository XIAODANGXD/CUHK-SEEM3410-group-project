#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
make_figures.py -- the three report figures.

Run after `shaw_shuttle_sim.py` works:      python make_figures.py
Writes PNGs at 300 dpi into report_assets/.

  fig1_queue.png     arrivals per 5 min + number waiting over the peak
  fig2_scenarios.png tardiness by scenario, with 95% CI
  fig3_sensitivity.png tardiness vs. how late the students arrive
"""

from __future__ import annotations

import os

# Keep matplotlib's cache inside the project so the script also runs when the
# user profile directory is not writable (locked-down lab machines, sandboxes).
os.environ.setdefault("MPLCONFIGDIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), ".mplcache"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import shaw_shuttle_sim as sim_mod

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "report_assets")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "font.size": 9,
    "axes.titlesize": 9.5,
    "axes.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linewidth": 0.6,
    "legend.frameon": False,
    "legend.fontsize": 8,
})

C_BASE = "#4C72B0"
C_BEST = "#C44E52"
C_ACC = "#55A868"


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def rebuild(**kw):
    """Baseline config, optionally with the arrival profile scaled / shifted."""
    return sim_mod.scaled_config(scale=kw.get("scale", 1.0),
                                 shift=kw.get("shift", 0.0))


def best_policy(cfg=None):
    """Reallocate the deadhead uphill Line 3 :29 run to a :20 downhill run."""
    cfg = cfg or rebuild()
    sim_mod.remove_run(cfg, "L3", at=29.0)
    sim_mod.add_run(cfg, "L3", at=20.0)
    cfg.name = "L3 :29 → :20 downhill"
    return cfg

def queue_series(s: sim_mod.ShawShuttleSim, grid: np.ndarray) -> np.ndarray:
    ts = np.array([t for t, _ in s.queue_trace])
    ns = np.array([n for _, n in s.queue_trace])
    idx = np.clip(np.searchsorted(ts, grid, side="right") - 1, 0, len(ns) - 1)
    return ns[idx]


def windows(cfg):
    return [(a, b) for a, b, _ in cfg.arrival_blocks]


# --------------------------------------------------------------------------- #
# figure 1: demand and queue
# --------------------------------------------------------------------------- #
def fig1(reps: int = 30) -> None:
    cfg = rebuild()
    sims = [sim_mod.ShawShuttleSim(cfg, sim_mod.DEFAULT_SEED + r) for r in range(reps)]
    results = [s.run() for s in sims]

    grid = np.arange(-10.0, 35.01, 0.25)
    q = np.vstack([queue_series(s, grid) for s in sims])
    q_mean = q.mean(axis=0)
    q_lo = np.percentile(q, 10, axis=0)
    q_hi = np.percentile(q, 90, axis=0)

    # arrivals per 5-minute window: observed (from the rate blocks) vs simulated
    bins = [(-10, -5), (-5, 0), (0, 5), (5, 10), (10, 15), (15, 20),
            (20, 25), (25, 30), (30, 35)]
    obs = [sum(r * (b - a) for a, b, r in cfg.arrival_blocks
               if a >= lo - 1e-9 and b <= hi + 1e-9) for lo, hi in bins]
    sim_counts = []
    for lo, hi in bins:
        counts = [sum(1 for st in s.students if lo <= st.arrival < hi) for s in sims]
        sim_counts.append(float(np.mean(counts)))

    labels = ["-10", "-5", "0", "5", "10", "15", "20", "25", "30"]
    centers = np.array([(lo + hi) / 2 for lo, hi in bins])

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(6.6, 4.8), sharex=True,
        gridspec_kw={"height_ratios": [1.0, 1.55], "hspace": 0.12})

    ax1.bar(centers - 1.05, obs, width=2.1, color="#9ecae1", edgecolor="none",
            label="observed (counted)")
    ax1.bar(centers + 1.05, sim_counts, width=2.1, color=C_BASE, alpha=0.85,
            edgecolor="none", label="simulated (mean of %d runs)" % reps)
    ax1.set_ylabel("students / 5 min")
    ax1.set_ylim(0, 19)
    ax1.legend(loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.0))

    ax2.fill_between(grid, q_lo, q_hi, color=C_BASE, alpha=0.18, linewidth=0,
                     label="10-90% of runs")
    ax2.plot(grid, q_mean, color=C_BASE, lw=1.4, label="mean queue")
    ax2.axvline(30, color="0.25", ls="--", lw=1.0)
    ax2.text(30.2, ax2.get_ylim()[1] * 0.82, ":30 class start", fontsize=8,
             color="0.25")

    # downhill departures
    dep = sorted({round(r["scheduled"], 2) for r in results[0]["runs"]
                  if r["direction"] != "up"})
    for i, d in enumerate(dep):
        ax2.axvline(d, color=C_ACC, lw=0.9, alpha=0.75,
                    label="downhill departure" if i == 0 else None)

    ax2.set_ylabel("students waiting")
    ax2.set_xlabel("minutes after the hour  (0 = :00)")
    ax2.set_xlim(-10.5, 35)
    ax2.set_xticks(np.arange(-10, 35, 5))
    ax2.set_xticklabels([f":{int(t) % 60:02d}" for t in np.arange(-10, 35, 5)])
    ax2.legend(loc="upper left", bbox_to_anchor=(0.0, 0.99))

    fig.align_ylabels((ax1, ax2))
    fig.subplots_adjust(left=0.10, right=0.98, top=0.93, bottom=0.13, hspace=0.12)
    path = os.path.join(OUT, "fig1_queue.png")
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    print("wrote", path)


# --------------------------------------------------------------------------- #
# figure 2: scenarios
# --------------------------------------------------------------------------- #
def fig2(reps: int = 30) -> None:
    def s_l7_early():
        c = rebuild()
        sim_mod.shift_run(c, "L7", at=17.0, delta=-5.0)
        c.name = "L7 :17 → :12"
        return c

    scenarios = [
        ("no change", rebuild()),
        ("L7 :17 → :12", s_l7_early()),
        ("L3 :29 → :20 downhill", best_policy()),
        ("both uphill calls → :12 and :21", sim_mod.retime_policy(rebuild())),
    ]
    aggs = [sim_mod.run_replications(c, reps, sim_mod.DEFAULT_SEED) for _, c in scenarios]
    rec_index = 3          # the recommended policy is the last scenario

    names = [n for n, _ in scenarios]
    vals = [a["tardy_prob"].mean * 100 for a in aggs]
    errs = [a["tardy_prob"].halfwidth * 100 for a in aggs]
    base = vals[0]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.8, 2.9),
                                   gridspec_kw={"width_ratios": [1.25, 1.0]})

    y = np.arange(len(names))[::-1]
    colors = []
    for i, v in enumerate(vals):
        if i == 0:
            colors.append("#8c8c8c")          # baseline
        elif v < base - 0.05:
            colors.append(C_ACC)              # improvement
        else:
            colors.append(C_BEST)             # worse than baseline
    ax1.barh(y, vals, color=colors, height=0.6, alpha=0.9)
    ax1.errorbar(vals, y, xerr=errs, fmt="none", ecolor="0.3", capsize=2, lw=0.9)
    ax1.set_yticks(y)
    ax1.set_yticklabels(names, fontsize=8)
    ax1.set_xlabel("P(late for the :30 class), %")
    ax1.set_xlim(0, max(vals) + 8)
    for yy, v in zip(y, vals):
        ax1.text(v + 1.0, yy, f"{v:.1f}", va="center", fontsize=8)
    ax1.set_title("Overall", loc="left")
    ax1.grid(axis="y", visible=False)

    dests = ["Admin", "NA/UC", "YIA"]
    width = 0.36
    xd = np.arange(len(dests))
    base_vals = [aggs[0]["by_dest"][d]["tardy"].mean * 100 for d in dests]
    rec_vals = [aggs[rec_index]["by_dest"][d]["tardy"].mean * 100 for d in dests]
    ax2.bar(xd - width / 2, base_vals, width, color=C_BASE, label="no change")
    ax2.bar(xd + width / 2, rec_vals, width, color=C_BEST,
            label="both uphill calls → :12/:21")
    ax2.set_xticks(xd)
    ax2.set_xticklabels(dests, fontsize=8)
    ax2.set_ylabel("P(late), %")
    ax2.set_ylim(0, max(base_vals + rec_vals) + 12)
    ax2.legend(loc="upper left")
    ax2.set_title("By destination", loc="left")
    ax2.grid(axis="x", visible=False)

    fig.tight_layout()
    path = os.path.join(OUT, "fig2_scenarios.png")
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    print("wrote", path)
    print("\n  scenario | P(late)")
    for n, v in zip(names, vals):
        print(f"  {n:<32} {v:5.1f}%")
    for d, bv, rv in zip(dests, base_vals, rec_vals):
        print(f"  {d:<10} base {bv:5.1f}%  recommended {rv:5.1f}%")


# --------------------------------------------------------------------------- #
# figure 3: sensitivity to when students arrive
# --------------------------------------------------------------------------- #
def fig3(reps: int = 12, shifts=(-4, -3, -2, -1, 0, 1, 2, 3, 4)) -> None:
    base_vals, pol_vals = [], []
    for sh in shifts:
        base_vals.append(
            sim_mod.run_replications(rebuild(shift=float(sh)), reps,
                                     sim_mod.DEFAULT_SEED)["tardy_prob"].mean * 100)
        pol_vals.append(
            sim_mod.run_replications(sim_mod.retime_policy(rebuild(shift=float(sh))),
                                     reps, sim_mod.DEFAULT_SEED)["tardy_prob"].mean * 100)

    fig, ax = plt.subplots(figsize=(6.0, 2.9))
    ax.plot(shifts, base_vals, "o-", color=C_BASE, lw=1.5, ms=4, label="no change")
    ax.plot(shifts, pol_vals, "s-", color=C_BEST, lw=1.5, ms=4,
            label="both uphill calls → :12/:21")
    ax.axvline(0, color="0.6", lw=0.9, ls=":")
    ax.annotate("observed morning", xy=(0, base_vals[shifts.index(0)]),
                xytext=(0.3, base_vals[shifts.index(0)] + 6), fontsize=8,
                color="0.35")
    ax.set_xlabel("shift of the whole arrival profile (minutes; + = students arrive later)")
    ax.set_ylabel("P(late), %")
    ax.set_title("Tardiness vs. a shift of the whole arrival profile", loc="left")
    ax.legend(loc="upper left")
    fig.tight_layout()
    path = os.path.join(OUT, "fig3_sensitivity.png")
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    print("wrote", path)

    print("\n  shift |  base  | policy")
    for sh, b, p in zip(shifts, base_vals, pol_vals):
        print(f"  {sh:+3d}   | {b:5.1f}% | {p:5.1f}%")


if __name__ == "__main__":
    sim_mod.configure_data_source("observed", "data")
    fig1()
    fig2()
    fig3()
