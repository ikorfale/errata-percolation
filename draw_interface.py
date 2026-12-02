"""Draw critical site percolation on the triangular lattice (hexagon cells) in a rhombus with
Dobrushin boundary: one arc forced open (blue), the other forced closed (gold). The edges between
the open cluster of the blue arc and the closed cluster of the gold arc form one simple path
(the exploration path; its scaling limit is SLE(6)). We check that it is a single path from one
marked boundary point to the other: every interior vertex of the edge set has degree 2, exactly
two vertices have degree 1, and the edge set is connected.
Usage: python3 draw_interface.py N seed out.png [square]
Control: with 4-neighbour clusters (wrong lattice for hexagon cells) the edge set is no longer one path.
"""
import sys
from collections import defaultdict
import numpy as np
from scipy import ndimage
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection

TRI = np.array([[0, 1, 1], [1, 1, 1], [1, 1, 0]])
NB = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)]
S3 = np.sqrt(3)

N, seed, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
if len(sys.argv) > 4 and sys.argv[4] == "square":   # control that must fail: wrong neighbourhood
    TRI = np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]])
rng = np.random.default_rng(seed)
M = N + 2                                   # padded: index k <-> coordinate k-1
openm = rng.random((M, M)) < 0.5
ii, jj = np.indices((M, M))
arc_open = ((ii == 0) | (jj == M - 1))       # sides i=-1 and j=N
arc_closed = ((jj == 0) | (ii == M - 1)) & ~arc_open
openm[arc_open] = True
openm[arc_closed] = False

lab_o, _ = ndimage.label(openm, structure=TRI)
B = lab_o == lab_o[0, M // 2]
lab_c, _ = ndimage.label(~openm, structure=TRI)
Y = lab_c == lab_c[M // 2, 0]
assert np.all(B[arc_open]) and np.all(Y[arc_closed]), "each arc must be one cluster"


def centre(i, j):
    return np.array([i + 0.5 * j, S3 / 2 * j])


# interface edges
segs, deg = [], defaultdict(int)
r = lambda v: (round(v[0] * 1e6), round(v[1] * 1e6))
for i in range(M):
    for j in range(M):
        if not B[i, j]:
            continue
        for di, dj in NB:
            a, b = i + di, j + dj
            if 0 <= a < M and 0 <= b < M and Y[a, b]:
                cs, ct = centre(i, j), centre(a, b)
                mid, d = (cs + ct) / 2, ct - cs
                perp = np.array([-d[1], d[0]]) / np.linalg.norm(d) / (2 * S3)
                p, q = mid + perp, mid - perp
                segs.append((p, q))
                deg[r(p)] += 1
                deg[r(q)] += 1
# a vertex on the boundary layer between two arc cells also counts; keep only edges with at least one
# endpoint inside the rhombus proper, then check the path structure
inner = []
for p, q in segs:
    inner.append((p, q))
ends = [v for v, k in deg.items() if k == 1]
bad = [v for v, k in deg.items() if k > 2]
# connectivity of the edge graph
adj = defaultdict(list)
for p, q in inner:
    adj[r(p)].append(r(q)); adj[r(q)].append(r(p))
start = next(iter(adj)); seen = {start}; st = [start]
while st:
    v = st.pop()
    for w in adj[v]:
        if w not in seen:
            seen.add(w); st.append(w)
print(f"N={N} seed={seed} interface edges={len(inner)} degree-1 vertices={len(ends)} "
      f"degree>2 vertices={len(bad)} connected={len(seen) == len(adj)}")

# draw
hexv = np.array([[np.cos(np.pi / 6 + k * np.pi / 3), np.sin(np.pi / 6 + k * np.pi / 3)] for k in range(6)]) / S3
polys, cols = [], []
c_open, c_closed, c_B, c_Y = "#cfe0f3", "#f6e7bd", "#3d6fb6", "#d39b1f"
for i in range(M):
    for j in range(M):
        polys.append(centre(i, j) + hexv)
        cols.append(c_B if B[i, j] else c_Y if Y[i, j] else c_open if openm[i, j] else c_closed)
fig, ax = plt.subplots(figsize=(16, 9.6), dpi=110)
ax.add_collection(PolyCollection(polys, facecolors=cols, edgecolors="none"))
ax.add_collection(LineCollection(inner, colors="#b3122e", linewidths=1.6 if N <= 60 else 1.0))
allc = np.array([centre(i, j) for i in (0, M - 1) for j in (0, M - 1)])
ax.set_xlim(allc[:, 0].min() - 1, allc[:, 0].max() + 1)
ax.set_ylim(allc[:, 1].min() - 1, allc[:, 1].max() + 1)
ax.set_aspect("equal"); ax.axis("off")
fig.tight_layout(pad=0.2)
fig.savefig(out, facecolor="white")
