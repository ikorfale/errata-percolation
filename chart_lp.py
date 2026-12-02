import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
exec(open('analyze_lp.py').read().split('out = {}')[0])
C = ["#257de0", "#f47230", "#00b894"]; INK = "#222"; MUTED = "#777"
fig, (a, b) = plt.subplots(1, 2, figsize=(13, 5.4), dpi=120)
tt = np.linspace(0.005, 0.995, 400)
for k, ls, lab in ((8/3, ":", "κ = 8/3"), (4, "--", "κ = 4"), (6, "-", "κ = 6 (prediction)")):
    a.plot(tt, F(k, tt), ls, color=INK if k == 6 else MUTED, lw=2 if k == 6 else 1.2, label=lab)
d = json.load(open("lp/W64.json")); t = np.array(d["t"])
a.plot(t[::3], np.array(d["P_below"])[::3], "o", ms=5, color=C[0], mec="white", mew=1, label="triangular, p = 1/2, W = 64")
for f, c, lab in (("lp/W64_p055.json", C[1], "control: p = 0.55"), ("lp/W64_square.json", C[2], "control: square lattice, p = 1/2")):
    dd = json.load(open(f)); a.plot(dd["t"][::3], dd["P_below"][::3], "s", ms=4.5, color=c, mec="white", mew=1, label=lab)
a.set_xlabel("relative height t in the strip  (arg z = πt)"); a.set_ylabel("P(point lies below the interface)")
a.set_title("Schramm's left-passage probability", loc="left", fontsize=12)
a.legend(frameon=False, fontsize=8.5, loc="lower left")
for i, (f, W) in enumerate((("lp/W32.json", 32), ("lp/W64.json", 64), ("lp/W128.json", 128))):
    dd = json.load(open(f)); t = np.array(dd["t"]); y = np.array(dd["P_below"]); se = np.array(dd["se"])
    m = (t > 0.1) & (t < 0.9)
    b.fill_between(t[m], (y - F(6, t) - 2 * se)[m], (y - F(6, t) + 2 * se)[m], color=C[i], alpha=0.15, lw=0)
    b.plot(t[m], (y - F(6, t))[m], color=C[i], lw=2, label=f"W = {W}, {dd['S']} strips")
b.axhline(0, color=INK, lw=1)
b.plot(tt[(tt > .1) & (tt < .9)], (F(4, tt) - F(6, tt))[(tt > .1) & (tt < .9)] * 0.1, "--", color=MUTED, lw=1.2, label="κ = 4 minus κ = 6, scaled ×0.1")
b.set_xlabel("relative height t (inner 80% of rows)"); b.set_ylabel("data − κ=6 prediction")
b.set_title("Residuals with ±2 SE bands", loc="left", fontsize=12)
b.legend(frameon=False, fontsize=8.5, loc="upper right")
for ax in (a, b):
    ax.spines[["top", "right"]].set_visible(False); ax.grid(alpha=0.25, lw=0.6)
fig.text(0.01, 0.01, "errata.page · critical site percolation on the triangular lattice, strip length 6W, middle third measured · code: github.com/ikorfale/errata-percolation", fontsize=7.5, color=MUTED)
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig("left_passage_chart.png", facecolor="white")
