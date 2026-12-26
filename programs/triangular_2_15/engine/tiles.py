#!/usr/bin/env python3
"""tiles.py T out [rank]: hexagonal tiles for the triangular torus, in lattice coordinates (u,v) = u(1,0)+v(1/2,sqrt3/2), exact.
The torus is R^2/Z^2 with the form u^2+uv+v^2.
A lattice L with Z^2 < L and index T; the tiles are the T translates (mod Z^2) of the Voronoi cell of L.  rank 0 = smallest diameter.
All vertices are rational; the period P (about 2^27) is a multiple of all denominators, so the integer polygons tile the torus exactly.
File: T P / per tile: n x0 y0 ... (coordinates in [0,2P]) , centre / number of symmetries / permutations of the tiles by elements of the group D6 (12 integer matrices that keep the form) that fix L."""
import sys
from fractions import Fraction as F
from math import lcm
def B(u, v): return u[0]*v[0]+u[1]*v[1]+(u[0]*v[1]+u[1]*v[0])/F(2)      # bilinear form
D6 = [g for g in ((a, b, c, d) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1) for d in (-1, 0, 1)) for a, b, c, d in [g] if a*a+a*c+c*c == 1 == b*b+b*d+d*d and 2*a*b+a*d+b*c+2*c*d == 1]
assert len(D6) == 12
def red(a, b):
    dot = B
    while True:
        if dot(a, a) > dot(b, b): a, b = b, a
        k = round(dot(a, b)/dot(a, a))
        if k == 0: break
        b = (b[0]-k*a[0], b[1]-k*a[1])
    if dot(a, b) < 0: b = (-b[0], -b[1])
    return a, b
def circ(b, c):                                             # circumcentre of 0, b, c (exact)
    m = lambda u: (u[0]+u[1]/F(2), u[1]+u[0]/F(2)); p, q = m(b), m(c); d = 2*(p[0]*q[1]-p[1]*q[0]); R = B(b, b); C = B(c, c)
    return ((q[1]*R-p[1]*C)/d, (p[0]*C-q[0]*R)/d)
def cell(a, b):                                             # Voronoi cell of a reduced basis with a.b >= 0: six neighbours a, b, b-a, ...
    nb = [a, b, (b[0]-a[0], b[1]-a[1])]
    if a[0]*b[1]-a[1]*b[0] < 0: nb = nb[::-1]
    nb += [(-x, -y) for x, y in nb]; v = []
    for i in range(6):
        p = circ(nb[i], nb[(i+1) % 6])
        if not v or p != v[-1]: v.append(p)
    if v[0] == v[-1]: v.pop()
    return v
def lattices(T):
    out = []
    for p in range(1, T+1):
        if T % p: continue
        q = T//p
        for s in range(q): out.append(red((F(1, q), F(s, T)), (F(0), F(1, p))))   # all lattices of index T over Z^2: basis (1/q, s/T), (0, 1/p)
    seen = {}
    for a, b in out:
        assert abs(a[0]*b[1]-a[1]*b[0]) == F(1, T)
        # Z^2 inside L ?
        d = a[0]*b[1]-a[1]*b[0]
        if any(((x*b[1]-y*b[0])/d).denominator != 1 or ((a[0]*y-a[1]*x)/d).denominator != 1 for x, y in ((1, 0), (0, 1))): continue
        v = cell(a, b); r2 = 4*max(B(z, z) for z in v); seen.setdefault((r2, tuple(sorted(v))), (a, b, v))
    return [(k[0], *seen[k]) for k in sorted(seen)]
def main(T, fn, rank=0):
    r2, a, b, v = lattices(T)[rank]; D = 1
    pts = {((i*a[0]+j*b[0]) % 1, (i*a[1]+j*b[1]) % 1) for i in range(T+1) for j in range(T+1)}; assert len(pts) == T
    pts = sorted(pts, key=lambda p: min(B(z, z) for x in (0, 1) for y in (0, 1) for z in [(p[0]-x, p[1]-y)]))
    for p in list(pts)+v: D = lcm(D, p[0].denominator, p[1].denominator)
    P = (1 << 27)//D*D; polys = []; cen = []
    for c in pts:                                            # translate so that all coordinates are in [0, 2P)
        w = [(c[0]+x, c[1]+y) for x, y in v]; s = [1 if min(p[k] for p in w) < 0 else 0 for k in (0, 1)]
        w = [(int((x+s[0])*P), int((y+s[1])*P)) for x, y in w]; polys.append(w); cen.append((int((c[0]+s[0])*P), int((c[1]+s[1])*P)))
        assert all(0 <= x <= 2*P and 0 <= y <= 2*P for x, y in w)
    area2 = sum(v[i][0]*v[(i+1) % len(v)][1]-v[i][1]*v[(i+1) % len(v)][0] for i in range(len(v))); assert area2 == F(2, T)   # ccw, area 1/T
    key = {frozenset((x % P, y % P) for x, y in w): k for k, w in enumerate(polys)}; assert len(key) == T; sym = []
    for a, b, c, d in D6:
        G = lambda x, y: (a*x+b*y, c*x+d*y)
        im = [key.get(frozenset(tuple(z % P for z in G(x, y)) for x, y in w)) for w in polys]
        if None not in im and im[0] == 0 and sorted(im) == list(range(T)): sym.append(im)
    with open(fn, 'w') as o:
        o.write(f'{T} {P}\n')
        for w, c in zip(polys, cen): o.write(f'{len(w)} '+' '.join(f'{x} {y}' for x, y in w)+f' {c[0]} {c[1]}\n')
        o.write(f'{len(sym)}\n'); [o.write(' '.join(map(str, s))+'\n') for s in sym]
    print(f'T={T} rank={rank} diameter={float(r2)**.5:.6f} P={P} vertices={len(v)} symmetries={len(sym)}')
if __name__ == '__main__': main(int(sys.argv[1]), sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 0)
