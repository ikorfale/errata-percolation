"""Strip-end replication (PREREG lp/rep/PREREG.md): kappa under convention A per (W, length), contrast 12W-6W per W,
pooled over W=128,256. Batches = blocks of whole strips. Usage: python3 analyze_rep.py lp/rep/*.json"""
import json, sys
from collections import defaultdict
import numpy as np
from analyze_lp import fit
by = defaultdict(list)
for f in sys.argv[1:]:
    d = json.load(open(f)); by[(d["W"], d["len_mult"])].append(d)
K = {}
for (W, L) in sorted(by):
    j = np.arange(W); t = (j + 1) / (W + 1); inner = (t > 0.1) & (t < 0.9)
    bs = [np.array(b) for d in by[(W, L)] for b in d["batches"]]
    k = np.array([fit(t[inner], b[inner]) for b in bs]); K[(W, L)] = (k.mean(), k.std(ddof=1) / np.sqrt(len(k)))
    print(f"W={W:4d} L={L:2d}W strips={sum(d['S'] for d in by[(W,L)]):6d} batches={len(bs):4d} kappa={K[(W,L)][0]:.4f}+-{K[(W,L)][1]:.4f}")
ds = []
for W in sorted({w for w, _ in K}):
    if (W, 6) in K and (W, 12) in K:
        d = K[(W, 12)][0] - K[(W, 6)][0]; s = np.hypot(K[(W, 12)][1], K[(W, 6)][1]); ds.append((d, s))
        print(f"contrast 12W-6W at W={W}: {d:+.4f}+-{s:.4f} ({d/s:+.2f} SE)")
if ds:
    w = np.array([1 / s**2 for _, s in ds]); d = np.array([x for x, _ in ds])
    m = (w * d).sum() / w.sum(); e = w.sum() ** -0.5
    print(f"pooled contrast: {m:+.4f}+-{e:.4f} ({m/e:+.2f} SE); 95% upper bound {m+1.96*e:+.4f}")
