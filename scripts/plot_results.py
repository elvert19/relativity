#!/usr/bin/env python3
"""Plot results/positioning_results.csv -> results/plots/*.png

Run from the project root after `make run`:
    python3 scripts/plot_results.py
Needs: pandas, matplotlib.
"""
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CSV, OUT = "results/positioning_results.csv", "results/plots"
os.makedirs(OUT, exist_ok=True)

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"   # categorical slots 1-3
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"

plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.axisbelow": True, "figure.facecolor": "white", "axes.facecolor": "white",
})

df = pd.read_csv(CSV)
def sel(exp, case=None):
    d = df[df.experiment == exp]
    return d if case is None else d[d.case == case]

def label(ax, x, y, text, color, dx=6, dy=0, ha="left"):
    ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points",
                color=color, fontsize=9, fontweight="bold", va="center", ha=ha)

# ---------------------------------------------------------------- 1
def p_relativity(ax1, ax2):
    a = sel("relativity", "all_uncorrected"); h = sel("relativity", "half_uncorrected")
    ax1.plot(a.x, -a.clock_err_m / 1000, color=BLUE, lw=2, marker="o", ms=6)
    ax1.set_title("Uncorrected relativity: where the error goes", loc="left", fontsize=11, fontweight="bold")
    ax1.set_xlabel("Hours since clocks were synced"); ax1.set_ylabel("Receiver clock error (km)")
    label(ax1, a.x.iloc[-1], -a.clock_err_m.iloc[-1] / 1000, "11.5 km/day", BLUE, dx=-8, dy=14, ha="right")
    ax1.set_ylim(-0.5, 13.5)
    ax1.text(0.03, 0.78, "All satellites drift together:\nthe clock absorbs it,\nposition error = 0 m", transform=ax1.transAxes,
             color=MUTED, fontsize=9, va="top")
    ax2.plot(a.x, a.pos_err_m / 1000, color=BLUE, lw=2, marker="o", ms=6)
    ax2.plot(h.x, h.pos_err_m / 1000, color=ORANGE, lw=2, marker="s", ms=6)
    ax2.set_xlabel("Hours since clocks were synced"); ax2.set_ylabel("Position error (km)")
    ax2.set_title("Position error: all vs half uncorrected", loc="left", fontsize=11, fontweight="bold")
    label(ax2, h.x.iloc[-1], h.pos_err_m.iloc[-1] / 1000, "half uncorrected", ORANGE, dx=-8, dy=14, ha="right")
    ax2.set_ylim(-0.7, 14.5)
    label(ax2, a.x.iloc[-1], 0, "all uncorrected", BLUE, dx=-6, dy=10, ha="right")

# ---------------------------------------------------------------- 2
def p_drift(ax):
    e = sel("drift", "estimate_clock"); i = sel("drift", "ignore_drift")
    ax.plot(i.x, i.pos_err_m / 1000, color=ORANGE, lw=2, marker="s", ms=6)
    ax.plot(e.x, e.pos_err_m / 1000, color=BLUE, lw=2, marker="o", ms=6)
    ax.set_title("Receiver clock drift (100 ns/s)", loc="left", fontsize=11, fontweight="bold")
    ax.set_xlabel("Seconds"); ax.set_ylabel("Position error (km)")
    label(ax, i.x.iloc[-1], i.pos_err_m.iloc[-1] / 1000, "ignore drift", ORANGE, dx=-8, dy=14, ha="right")
    ax.set_ylim(-0.8, 17)
    label(ax, e.x.iloc[-1], 0, "estimate clock every epoch", BLUE, dx=-6, dy=10, ha="right")

# ---------------------------------------------------------------- 3
def p_noise(ax):
    n = sel("noise")
    ax.plot(n.x, n.predicted_pos_err_m, color=BLUE, lw=2)
    ax.plot(n.x, n.pos_err_m, color=ORANGE, lw=0, marker="o", ms=8, mec="white", mew=1.5)
    ax.set_title("Noise: simulation vs σ × PDOP", loc="left", fontsize=11, fontweight="bold")
    ax.set_xlabel("Pseudorange noise σ (m)"); ax.set_ylabel("RMS 3D position error (m)")
    ax.text(0.97, 0.20, "line: σ × PDOP (theory)", transform=ax.transAxes, color=BLUE, fontsize=9, fontweight="bold", ha="right")
    ax.text(0.97, 0.12, "dots: 2000-trial Monte Carlo", transform=ax.transAxes, color=ORANGE, fontsize=9, fontweight="bold", ha="right")

# ---------------------------------------------------------------- 4
def p_timing(ax):
    s = sel("timing", "single_sat"); c = sel("timing", "common_mode")
    ax.plot(s.x, s.predicted_pos_err_m, color=BLUE, lw=2)
    ax.plot(s.x, s.pos_err_m, color=ORANGE, lw=0, marker="o", ms=8, mec="white", mew=1.5)
    ax.plot(c.x, c.pos_err_m, color=AQUA, lw=2, marker="s", ms=6)
    ax.set_title("Satellite timing error → position error", loc="left", fontsize=11, fontweight="bold")
    ax.set_xlabel("Clock error (ns)"); ax.set_ylabel("Position error (m)")
    ax.text(0.04, 0.92, "line: one satellite, linear prediction", transform=ax.transAxes, color=BLUE, fontsize=9, fontweight="bold")
    ax.text(0.04, 0.85, "dots: one satellite, simulation", transform=ax.transAxes, color=ORANGE, fontsize=9, fontweight="bold")
    label(ax, c.x.iloc[-1], 0, "all satellites: 0 m (clock absorbs it)", "#00805f", dx=-6, dy=12, ha="right")

# ---------------------------------------------------------------- 5
def p_geometry(ax):
    g = sel("geometry"); names = {"best_4": "Best 4", "worst_4": "Worst 4", "all_visible": "All 8"}
    cols = {"best_4": BLUE, "worst_4": ORANGE, "all_visible": AQUA}
    bars = ax.bar([names[c] for c in g.case], g.pos_err_m, color=[cols[c] for c in g.case], width=0.55)
    ax.set_title("Same 10 ns error, different geometry", loc="left", fontsize=11, fontweight="bold")
    ax.set_ylabel("Position error (m)"); ax.grid(axis="x", visible=False)
    for b, (_, r) in zip(bars, g.iterrows()):
        ax.text(b.get_x() + b.get_width() / 2, r.pos_err_m + 15, f"{r.pos_err_m:,.1f} m\nPDOP {r.pdop:.1f}",
                ha="center", va="bottom", fontsize=9, color=INK)
    ax.set_ylim(0, g.pos_err_m.max() * 1.22)

# ---------------------------------------------------------------- 6 (derived)
def p_rates(ax):
    GM, c, R, r = 3.986004418e14, 299792458.0, 6378137.0, 26559710.0
    sr = -(GM / r) / (2 * c * c) * 86400e6
    gr = GM / c**2 * (1 / R - 1 / r) * 86400e6
    vals = [sr, gr, sr + gr]; names = ["Velocity\n(special rel.)", "Gravity\n(general rel.)", "Net"]
    ax.bar(names, vals, color=[ORANGE, BLUE, AQUA], width=0.55)
    ax.axhline(0, color=MUTED, lw=1)
    ax.set_title("Why the clocks differ (µs per day)", loc="left", fontsize=11, fontweight="bold")
    ax.set_ylabel("Satellite clock vs ground (µs/day)"); ax.grid(axis="x", visible=False)
    for i, v in enumerate(vals):
        ax.text(i, v + (2 if v > 0 else -2), f"{v:+.2f}", ha="center", va="bottom" if v > 0 else "top", fontsize=10, fontweight="bold")
    ax.set_ylim(-14, 55)

def save(fig, name):
    fig.tight_layout(); fig.savefig(f"{OUT}/{name}.png", dpi=160); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2)); p_relativity(*ax); save(fig, "1_relativity")
fig, ax = plt.subplots(figsize=(5.6, 4.2)); p_drift(ax); save(fig, "2_clock_drift")
fig, ax = plt.subplots(figsize=(5.6, 4.2)); p_noise(ax); save(fig, "3_noise")
fig, ax = plt.subplots(figsize=(5.6, 4.2)); p_timing(ax); save(fig, "4_timing")
fig, ax = plt.subplots(figsize=(5.6, 4.2)); p_geometry(ax); save(fig, "5_geometry")

fig, axs = plt.subplots(2, 4, figsize=(20, 9))
p_rates(axs[0, 0]); p_relativity(axs[0, 1], axs[0, 2]); p_drift(axs[0, 3])
p_noise(axs[1, 0]); p_timing(axs[1, 1]); p_geometry(axs[1, 2])
axs[1, 3].axis("off")
axs[1, 3].text(0, 0.95, "How to read this\n\n"
    "• A clock error common to every satellite\n  is absorbed by the receiver clock.\n\n"
    "• A clock error that differs between\n  satellites becomes position error.\n\n"
    "• Geometry (DOP) multiplies every error.\n\n"
    "• Simulation matches the linear theory\n  (G\u1d40G)\u207b\u00b9G\u1d40\u0394\u03c1.",
    va="top", fontsize=11, color=INK, linespacing=1.3)
fig.suptitle("GPS relativity simulator: results overview (Nairobi, 8 satellites)", x=0.01, ha="left", fontsize=15, fontweight="bold")
save(fig, "overview")
print("wrote", sorted(os.listdir(OUT)))
