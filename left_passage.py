"""Schramm's left-passage test for the percolation exploration path, in a long strip.
Strip of height W rows (triangular lattice / hexagon cells), length L = 6W. Bottom row forced open,
top row forced closed, each end: lower half open, upper half closed. The interface runs from the left
end to the right end. Map strip {0 < Im w < pi} -> upper half-plane by z = exp(w): the curve goes 0 -> inf,
bottom -> positive real axis, and a point at relative height t has arg z = pi*t. Schramm (2001):
P(curve passes left of z) = 1/2 + G(k) * 2F1(1/2, 4/k; 3/2; -cot^2 th) * cot th,  G = Gamma(4/k)/(sqrt(pi) Gamma((8-k)/(2k))).
"Left of the curve" for z near the positive real axis means z lies on the bottom side, so
P(cell is below the curve) = F_k(pi t). Below = component of non-Y cells (Y = closed cluster of the top)
containing the open boundary (proof: every cell just above the curve belongs to Y).
Usage: python3 left_passage.py W samples seed p [square|tri] [LENMULT] -> json on stdout
LENMULT (default 6): strip length = LENMULT*W; the measured window is always the central 2W columns.
"""
import sys, json
import numpy as np
from scipy import ndimage

W, S, seed, p = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
TRI = np.array([[0, 1, 1], [1, 1, 1], [1, 1, 0]])
if len(sys.argv) > 5 and sys.argv[5] == "square":
    TRI = np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]])
LM = int(sys.argv[6]) if len(sys.argv) > 6 else 6
L = LM * W
rng = np.random.default_rng(seed)
ni, nj = L + 2, W + 2                    # padded: i index 0 and L+1 are ends, j 0 bottom, W+1 top
c0 = 1 + (L - 2 * W) // 2
mid = slice(c0, c0 + 2 * W)              # central 2W columns (= middle third when LM = 6)
acc = np.zeros((S, W))
for s in range(S):
    o = rng.random((ni, nj)) < p
    o[:, 0] = True; o[:, -1] = False
    half = (nj) // 2
    o[0, :half] = True; o[0, half:] = False
    o[-1, :half] = True; o[-1, half:] = False
    lc, _ = ndimage.label(~o, structure=TRI)
    Y = lc == lc[ni // 2, -1]
    lb, _ = ndimage.label(~Y, structure=TRI)
    below = lb == lb[ni // 2, 0]
    acc[s] = below[mid, 1:-1].mean(axis=0)
m = acc.mean(axis=0); se = acc.std(axis=0, ddof=1) / np.sqrt(S)
print(json.dumps({"W": W, "len_mult": LM, "S": S, "seed": seed, "p": p, "lattice": "square" if TRI[0, 2] == 0 else "tri",
                  "batches": [b.mean(axis=0).tolist() for b in np.array_split(acc, 20)],
                  "t": [(j + 1) / (W + 1) for j in range(W)], "P_below": m.tolist(), "se": se.tolist()}))
