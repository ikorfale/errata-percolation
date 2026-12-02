"""Exact check: bond percolation at p=1/2 on a self-dual rectangle crosses with probability exactly 1/2.

Graph R_n: vertices (x,y), x=0..n, y=0..n-1 (n+1 columns, n rows); every horizontal edge;
vertical edges only in interior columns 1..n-1. Its planar dual is R_n rotated 90 degrees, so
P_cross(p) + P_cross(1-p) = 1 as polynomials. We enumerate all edge subsets and get the
crossing polynomial as integer counts by number of open edges, then test the identity exactly.

Control that must fail: the n x n square grid with all edges (not self-dual).
"""
import itertools, sys
from fractions import Fraction


def graph(n, selfdual=True):
    cols, rows = (n + 1, n) if selfdual else (n, n)
    V = [(x, y) for x in range(cols) for y in range(rows)]
    idx = {v: i for i, v in enumerate(V)}
    E = []
    for x in range(cols - 1):
        for y in range(rows):
            E.append((idx[(x, y)], idx[(x + 1, y)]))
    for x in range(cols):
        if selfdual and x in (0, cols - 1):
            continue
        for y in range(rows - 1):
            E.append((idx[(x, y)], idx[(x, y + 1)]))
    left = [idx[(0, y)] for y in range(rows)]
    right = [idx[(cols - 1, y)] for y in range(rows)]
    return len(V), E, left, right


def counts(n, selfdual=True):
    nv, E, left, right = graph(n, selfdual)
    m = len(E)
    c = [0] * (m + 1)
    for mask in range(1 << m):
        p = list(range(nv))

        def f(a):
            while p[a] != a:
                p[a] = p[p[a]]
                a = p[a]
            return a
        k = 0
        for i, (a, b) in enumerate(E):
            if mask >> i & 1:
                k += 1
                ra, rb = f(a), f(b)
                if ra != rb:
                    p[ra] = rb
        rl = {f(v) for v in left}
        if any(f(v) in rl for v in right):
            c[k] += 1
    return m, c


def poly_eval(m, c, p):
    return sum(ck * p ** k * (1 - p) ** (m - k) for k, ck in enumerate(c))


if __name__ == "__main__":
    for selfdual in (True, False):
        for n in (1, 2, 3):
            m, c = counts(n, selfdual)
            # identity P(p)+P(1-p)=1  <=>  c[k] + c[m-k] = C(m,k) for all k
            from math import comb
            ident = all(c[k] + c[m - k] == comb(m, k) for k in range(m + 1))
            half = poly_eval(m, c, Fraction(1, 2))
            name = "self-dual R_%d" % n if selfdual else "control %dx%d full grid" % (n, n)
            print(f"{name:26s} edges={m:2d}  P(1/2)={half}  P(p)+P(1-p)==1 for all p: {ident}")
