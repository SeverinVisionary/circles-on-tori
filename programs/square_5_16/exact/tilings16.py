#!/usr/bin/env python3
"""tilings16.py [cert/n16.json]: all tilings of R^2/Z^2, vertex to vertex, by squares and equilateral triangles of side m = (sqrt6-sqrt2)/4, edge directions
15 + 30k degrees, with 16 vertices no two of which are closer than m.  Gaps at a vertex are 60 or 90 degrees, in every cyclic order with sum 360.
Exact: points have coordinates (a + b sqrt3)/4, a mod 4.  Uses no output of the engine.  Then compares with the certificate."""
import sys, json
from itertools import permutations
# m(cos,sin)(15+30k) in units 1/4: pairs (a,b) = a+b sqrt3
A, B, C = (1, 0), (2, -1), (-1, 1); neg = lambda u: (-u[0], -u[1])
D = [(A, B), (C, C), (B, A)]
for k in range(9): x, y = D[k]; D.append((neg(y), x))
r3 = 3**.5; val = lambda u: u[0]+u[1]*r3
add = lambda p, d: tuple(((u[0]+v[0]) % 4, u[1]+v[1]) for u, v in zip(p, d))
def close(p, q):                                              # torus distance < m ?  squared, times 16: exact pairs, no near-ties occur (checked)
    s = 0
    for u, v in zip(p, q): x = (val(u)-val(v)) % 4; x = min(x, 4-x); s += x*x
    t = 16*(2-r3)/4; assert abs(s-t) < 1e-9 or abs(s-t) > 1e-2, (s, t); return s < t-1e-9
gaps = set(permutations((2, 2, 2, 3, 3))) | {(2,)*6, (3,)*4}
stars = sorted({frozenset((s+sum(g[:i])) % 12 for i in range(len(g))) for s in range(12) for g in gaps}, key=sorted)
sols = set(); nodes = 0
def go(pts, star):
    global nodes; nodes += 1
    todo = [p for p in pts if p not in star]
    if not todo:
        if len(pts) == 16: sols.add(frozenset(pts))
        return
    def options(p):
        r = []
        for s in stars:
            new = []; ok = True
            for k in range(12):
                q = add(p, D[k])
                if k in s:
                    if q in star and (k+6) % 12 not in star[q]: ok = False; break
                    if q not in pts and q not in new: new.append(q)
                elif q in pts: ok = False; break
            if ok and len(pts)+len(new) <= 16 and not any(close(a, b) for a in new for b in list(pts)+[c for c in new if c != a]): r.append((s, new))
        return r
    p, op = min(((p, options(p)) for p in todo), key=lambda z: len(z[1]))
    for s, new in op: go(pts | set(new), {**star, p: s})
O = ((0, 0), (0, 0)); go({O}, {})
def d4(g, p):
    x, y = p
    if g & 4: x, y = y, x
    f = lambda u: ((-u[0]) % 4, -u[1])
    return (f(x) if g & 1 else x, f(y) if g & 2 else y)
def canon(S):
    best = None
    for g in range(8):
        T = [d4(g, p) for p in S]
        for q in T: U = tuple(sorted(add(p, (neg(q[0]), neg(q[1]))) for p in T)); best = U if best is None or U < best else best
    return best
def kinds(S):
    r = {}
    for p in S:
        k = [i for i in range(12) if add(p, D[i]) in S]; g = [(k[(i+1) % len(k)]-k[i]) % 12 for i in range(len(k))]; i = g.index(max(g)); t = {4: '4^4', 6: '3^6'}.get(len(k)) or ('3^3.4^2' if g[(i+1) % 5] == 3 or g[i-1] == 3 else '3^2.4.3.4'); r[t] = r.get(t, 0)+1
    return r
cl = {}
for S in sols: cl.setdefault(canon(S), set()).add(S)
print(f'stars {len(stars)}, search nodes {nodes}, point sets through the origin {len(sols)}, classes up to translations and D4: {len(cl)}')
for c, v in sorted(cl.items()):
    sy = [g for g in range(8) if any(frozenset(add(d4(g, p), q) for p in c) == frozenset(c) for q in {add(a, (neg(b[0]), neg(b[1]))) for a in c for b in [d4(g, c[0])]})]; tr = sum(frozenset(add(p, q) for p in c) == frozenset(c) for q in c)
    print(' class: vertex kinds', kinds(frozenset(c)), 'translations in the symmetry group', tr, 'point group order', len(sy), 'symmetry group order', tr*len(sy))
if len(sys.argv) > 1:
    seen = []
    for e in json.load(open(sys.argv[1]))['packings']:         # t = m^2 = (2 - sqrt3)/4, so sqrt3 = 2 - 4t
        assert e['m2poly'] == [1, -16, 16]; from fractions import Fraction as F; S = []
        for q in e['X']:
            z = []
            for f in q:
                c = [F(x) for x in f]+[F(0)]*2; assert e['p'] == [1, -16, 16] and float(F(e['t'][0])) < .1; u = (4*(c[0]+c[1]/2), -c[1]); assert u[0].denominator == u[1].denominator == 1; z.append((int(u[0]) % 4, int(u[1])))
            S.append(tuple(z))
        k = canon(frozenset(S)); assert k in cl; seen.append(sorted(cl).index(k)+1)
    print('certificate packings are the classes', seen, 'ALL CLASSES MET' if sorted(seen) == list(range(1, len(cl)+1)) else 'NOT A BIJECTION')
