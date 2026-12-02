"""Monte Carlo check of Cardy's formula in Carleson's form on critical site percolation.

Equilateral triangle A=(0,0), B=(L,0), C=(0,L) in axial coordinates of the triangular lattice
(site (i,j), i,j>=0, i+j<=L; six neighbours). X on side BC at fraction x from B.
Theorem (Smirnov 2001, Carleson's form of Cardy): P(open path from side AC to segment BX) -> x
as L -> infinity at p = 1/2.

Controls that must fail: the same triangle with only 4 neighbours (square-lattice site
percolation, p_c ~ 0.5927, so p=1/2 is subcritical) and the triangular lattice at p=0.55.
Usage: python3 carleson.py L samples seed
"""
import sys, json
import numpy as np
from scipy import ndimage

TRI = np.array([[0, 1, 1], [1, 1, 1], [1, 1, 0]])   # axial: (+-1,0),(0,+-1),(+1,-1),(-1,+1)
SQ = np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]])


def curve(L, samples, p, struct, rng):
    i, j = np.indices((L + 1, L + 1))
    inside = i + j <= L
    xs = np.arange(L + 1)                     # BC site with index j (from B) -> x = j/L
    bc_i, bc_j = L - xs, xs
    hits = np.zeros(L + 1)
    for _ in range(samples):
        open_ = (rng.random((L + 1, L + 1)) < p) & inside
        lab, _ = ndimage.label(open_, structure=struct)
        ac = np.unique(lab[0, :][lab[0, :] > 0])   # side AC is i = 0
        on = np.isin(lab[bc_i, bc_j], ac) & (lab[bc_i, bc_j] > 0)
        if on.any():
            m = np.argmax(on)                       # first BC site from B in an AC cluster
            hits[m:] += 1
    return xs / L, hits / samples


if __name__ == "__main__":
    L, S, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    rng = np.random.default_rng(seed)
    out = {}
    for name, p, st in (("triangular p=0.50", 0.5, TRI), ("triangular p=0.55", 0.55, TRI),
                        ("square-site p=0.50", 0.5, SQ)):
        x, P = curve(L, S, p, st, rng)
        pts = [0.25, 0.5, 0.75]
        vals = {f"{q}": float(P[int(round(q * L))]) for q in pts}
        se = {f"{q}": float(np.sqrt(vals[f"{q}"] * (1 - vals[f"{q}"]) / S)) for q in pts}
        maxdev = float(np.max(np.abs(P - x)))
        out[name] = {"P": vals, "se": se, "max_abs_dev_from_x": maxdev, "curve": P[::max(1, L // 50)].tolist()}
        print(f"{name:20s} L={L} S={S}  " + "  ".join(f"x={q}: {vals[str(q)]:.3f}±{se[str(q)]:.3f}" for q in pts)
              + f"  max|P-x|={maxdev:.3f}")
    json.dump({"L": L, "S": S, "seed": seed, "x": (np.arange(L + 1) / L)[::max(1, L // 50)].tolist(), **out},
              open(f"carleson_L{L}_S{S}_seed{seed}.json", "w"))
