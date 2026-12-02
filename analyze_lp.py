"""Compare strip left-passage data to Schramm's formula; fit kappa per batch (20 batches) -> mean +- SE."""
import json, sys, glob
import numpy as np
from scipy.special import gamma, hyp2f1
from scipy.optimize import minimize_scalar
def F(k, t):
    c = 1 / np.tan(np.pi * np.asarray(t))
    return 0.5 + gamma(4/k)/(np.sqrt(np.pi)*gamma((8-k)/(2*k)))*hyp2f1(0.5, 4/k, 1.5, -c*c)*c
def fit(t, y):
    return minimize_scalar(lambda k: np.sum((F(k, t) - y) ** 2), bounds=(1.0, 7.99), method="bounded").x
if __name__ == "__main__":
    out = {}
    for f in sys.argv[1:]:
        d = json.load(open(f)); t = np.array(d["t"]); y = np.array(d["P_below"]); se = np.array(d["se"])
        ks = np.array([fit(t, np.array(b)) for b in d["batches"]])
        k, kse = ks.mean(), ks.std(ddof=1) / np.sqrt(len(ks))
        pts = {}
        for tt in (0.2, 0.3, 0.5, 0.7, 0.8):
            j = int(np.argmin(abs(t - tt)))
            pts[round(t[j], 3)] = (round(y[j], 4), round(se[j], 4), round(float(F(6, t[j])), 4), round((y[j] - F(6, t[j])) / se[j], 1), round(float(F(4, t[j])), 4))
        z6 = (y - F(6, t)) / se
        print(f"{f}: W={d['W']} S={d['S']} p={d['p']} {d['lattice']} kappa_fit={k:.3f}+-{kse:.3f}  max|z vs k6|={abs(z6).max():.1f}  mean|y-F6|={abs(y-F(6,t)).mean():.4f}")
        for tt, v in pts.items(): print(f"   t={tt}: P={v[0]} se={v[1]}  k6={v[2]} z={v[3]}  (k4={v[4]})")
        out[f] = dict(kappa=k, kappa_se=kse)
