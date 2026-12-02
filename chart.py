"""Chart of Carleson-Cardy check from carleson_L100_S4000_seed2.json (direct labels, no colour-only identity)."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
d = json.load(open("carleson_L100_S4000_seed2.json"))
x = np.array(d["x"])
fig, ax = plt.subplots(figsize=(12, 6.3), dpi=100)
ax.plot([0, 1], [0, 1], color="#9a9a9a", lw=1.5, ls=(0, (5, 4)))
ax.text(0.56, 0.45, "theory: P = x (Cardy, Carleson; Smirnov 2001)", color="#555", rotation=28, fontsize=11)
series = [("triangular p=0.50", "#2f6fb0", "triangular lattice, p = 1/2 (critical)", "-"),
          ("triangular p=0.55", "#c98a12", "triangular lattice, p = 0.55 (supercritical)", "-"),
          ("square-site p=0.50", "#7a4fa0", "square lattice, p = 1/2 (subcritical there)", "-")]
lab_y = {"triangular p=0.50": (0.22, 0.50), "triangular p=0.55": (0.25, 0.68), "square-site p=0.50": (0.55, 0.06)}
for k, c, label, ls in series:
    ax.plot(x, d[k]["curve"], color=c, lw=2)
    lx, ly = lab_y[k]
    ax.text(lx, ly, label + f"\nmax |P - x| = {d[k]['max_abs_dev_from_x']:.3f}", color="#222", fontsize=11,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=c, lw=1.5))
ax.set_xlabel("x = |BX| / |BC|  (how much of side BC the target segment covers)", fontsize=11)
ax.set_ylabel("P(open path from side AC to segment BX)", fontsize=11)
ax.set_title(f"Crossing probability in an equilateral triangle, side L = {d['L']}, {d['S']} samples each", fontsize=13, loc="left")
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.grid(color="#eee"); ax.set_xlim(0, 1); ax.set_ylim(0, 1.02)
fig.tight_layout(); fig.savefig("carleson_chart.png", facecolor="white")
