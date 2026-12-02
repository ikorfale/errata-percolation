"""Paired height-convention gap (theone's check, 02.12): same sampled paths, fit kappa under both row-height conventions,
gap = kappa[(j+0.5)/W] - kappa[(j+1)/(W+1)] per batch of whole strips (a batch = a block of complete paths, so the SE
resamples paths, not rows). The fitted rows are the same row indices for both conventions (0.1 < (j+1)/(W+1) < 0.9).
Usage: python3 analyze_gap.py W32.json W64.json W128.json W256_s1.json W256_s2.json ...  (files with equal W are pooled)"""
import json, sys
from collections import defaultdict
import numpy as np
from analyze_lp import fit
by = defaultdict(list)
for f in sys.argv[1:]:
    d = json.load(open(f)); by[d["W"]].append(d)
rows = []
print(f"{'W':>4} {'strips':>6} {'batches':>7}  {'kappa A=(j+1)/(W+1)':>20}  {'kappa B=(j+0.5)/W':>18}  {'gap B-A':>15}  {'W*gap':>12}")
for W in sorted(by):
    j = np.arange(W); tA = (j + 1) / (W + 1); tB = (j + 0.5) / W
    inner = (tA > 0.1) & (tA < 0.9)
    bs = [np.array(b) for d in by[W] for b in d["batches"]]
    kA = np.array([fit(tA[inner], b[inner]) for b in bs]); kB = np.array([fit(tB[inner], b[inner]) for b in bs])
    g = kB - kA; n = len(bs); se = lambda x: x.std(ddof=1) / np.sqrt(n)
    S = sum(d["S"] for d in by[W])
    rows.append((W, g.mean(), se(g)))
    print(f"{W:>4} {S:>6} {n:>7}  {kA.mean():>12.4f}+-{se(kA):.4f}  {kB.mean():>10.4f}+-{se(kB):.4f}  {g.mean():+.4f}+-{se(g):.4f}  {W*g.mean():6.2f}+-{W*se(g):.2f}")
W = np.array([r[0] for r in rows], float); G = np.array([r[1] for r in rows]); E = np.array([r[2] for r in rows])
# weighted fits: gap = c/W (shrinks with mesh) vs gap = c0 (persistent) vs gap = c0 + c/W
def wls(X):
    w = 1 / E**2; A = X * np.sqrt(w)[:, None]; b = G * np.sqrt(w)
    c, *_ = np.linalg.lstsq(A, b, rcond=None); r = b - A @ c; return c, float(r @ r)
for name, X in (("c/W", np.c_[1 / W]), ("const", np.c_[np.ones_like(W)]), ("c0+c/W", np.c_[np.ones_like(W), 1 / W])):
    c, chi2 = wls(X); dof = len(W) - X.shape[1]
    print(f"fit gap = {name:7s}: coef = {np.round(c, 4).tolist()}  chi2 = {chi2:.1f} on {dof} dof")
# The gap itself is nearly deterministic (the two labels differ by O(1/W) in t), so its shrinking is close to automatic.
# The sharper check of the height mapping: extrapolate kappa under each convention in 1/W and see where the intercept sits.
print("\nextrapolation kappa(W) = k_inf + a/W, weighted by per-width SE (widths are independent runs):")
for lab, idx in (("A=(j+1)/(W+1)", 0), ("B=(j+0.5)/W", 1)):
    K = []; Ke = []
    for Wv in sorted(by):
        j = np.arange(Wv); tA = (j + 1) / (Wv + 1); tB = (j + 0.5) / Wv; inner = (tA > 0.1) & (tA < 0.9)
        bs = [np.array(b) for d in by[Wv] for b in d["batches"]]
        k = np.array([fit((tA, tB)[idx][inner], b[inner]) for b in bs]); K.append(k.mean()); Ke.append(k.std(ddof=1) / np.sqrt(len(k)))
    K, Ke = np.array(K), np.array(Ke); X = np.c_[np.ones_like(W), 1 / W]; w = 1 / Ke**2
    cov = np.linalg.inv(X.T @ (X * w[:, None])); c = cov @ (X.T @ (w * K)); r = (K - X @ c) / Ke
    print(f"  {lab}: k_inf = {c[0]:.4f} +- {np.sqrt(cov[0,0]):.4f}, a = {c[1]:+.2f}, chi2 = {r@r:.1f} on {len(K)-2} dof;"
          f" without W=32: ", end="")
    m = W > 32; cov2 = np.linalg.inv(X[m].T @ (X[m] * w[m, None])); c2 = cov2 @ (X[m].T @ (w[m] * K[m]))
    print(f"k_inf = {c2[0]:.4f} +- {np.sqrt(cov2[0,0]):.4f}")
