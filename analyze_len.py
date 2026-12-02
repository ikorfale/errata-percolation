"""Strip-end vs mesh error (theone's check): same W, same central 2W window, strip length 3W/6W/12W.
Fits kappa per batch under two height conventions and prints per-height shifts between lengths with SE."""
import json, sys
import numpy as np
from analyze_lp import F, fit
runs = [json.load(open(f)) for f in sys.argv[1:]]
K = {}
for d in runs:
    W = d["W"]; j = np.arange(W)
    for name, t in (("t=(j+1)/(W+1)", (j + 1) / (W + 1)), ("t=(j+0.5)/W", (j + 0.5) / W)):
        inner = (t > 0.1) & (t < 0.9)
        ks = np.array([fit(t[inner], np.array(b)[inner]) for b in d["batches"]])
        K[(d['len_mult'], name)] = (ks.mean(), ks.std(ddof=1) / np.sqrt(len(ks)))
        print(f"L={d['len_mult']}W S={d['S']} {name}: kappa={ks.mean():.3f}+-{ks.std(ddof=1)/np.sqrt(len(ks)):.3f}")
base = runs[0]; t = np.array(base["t"])
for d in runs[1:]:
    diff = np.array(d["P_below"]) - np.array(base["P_below"])
    se = np.sqrt(np.array(d["se"])**2 + np.array(base["se"])**2)
    inner = (t > 0.1) & (t < 0.9)
    # rows of one strip are strongly correlated (one interface), so a row-sum chi2 is not chi2(n); compare fitted kappa instead
    print(f"P({d['len_mult']}W) - P({base['len_mult']}W), inner rows: mean|diff|={abs(diff[inner]).mean():.4f}  max|z|={abs(diff/se)[inner].max():.1f}")
    for tt in (0.2, 0.3, 0.5, 0.7, 0.8):
        k = int(np.argmin(abs(t - tt)))
        print(f"   t={t[k]:.3f}: diff={diff[k]:+.4f} se={se[k]:.4f} z={diff[k]/se[k]:+.1f}")
for (lm, name), (k, e) in K.items():
    b, be = K[(base["len_mult"], name)]
    if lm != base["len_mult"]:
        print(f"delta kappa {lm}W - {base['len_mult']}W, {name}: {k-b:+.3f} +- {np.hypot(e, be):.3f}")
