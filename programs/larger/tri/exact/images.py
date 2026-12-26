#!/usr/bin/env python3
"""images.py cert.json tiles.txt log...   control (not part of the proof): was anything lost that must be there?
Every packing of the certificate, turned by each of the 12 matrices and moved so that each of its N points in turn lies at the centre of tile 0, is a set the search must admit.
Up to the listed symmetries of the tiles each of these 12N sets must lie in a logged box (fractions; points are taken from the exact enclosures).  Matching alone cannot see lost boxes."""
import sys, json
from fractions import Fraction as Fr
import check as C
def run(cert, tl, logs):
    d = json.load(open(cert)); n = d['N']; pk = [C.Packing(e, n) for e in d['packings']]; h = dict(x.split('=') for x in open(logs[0]).readline().split()[1:]); T, P, c0, ns, D, *_ = C.tiles(tl, Fr(h['f']))
    z = [int(x) for x in open(tl).read().split()]; i = 2; poly = []
    for _ in range(T): k = z[i]; poly.append(frozenset((z[i+1+2*j] % P, z[i+2+2*j] % P) for j in range(k))); i += 2*k+3
    S = {tuple(z[i+1+T*j:i+1+T*j+T]) for j in range(ns)}; G = [g for g in range(12) if tuple(poly.index(m) if (m := frozenset(tuple(c % P for c in C.d6(g, *q)) for q in v)) in poly else -1 for v in poly) in S]
    B = [[[int(x) for x in y.split(',')] for y in l.split()[3:]] for f in logs for l in open(f) if l[0] == 'S']; hit = [set() for _ in B]; lost = tot = 0; eps = Fr(P, 10**9)
    for k, A in enumerate(pk):
        M = [[(a[0]+a[1])/2 for a in q] for q in A.I]
        def inside(g, a):
            Y = [C.d6(g, q[0]-M[a][0], q[1]-M[a][1]) for q in M]; r = False
            for b, X in enumerate(B):
                free = set(range(n))
                for y in Y:
                    f = next((j for j in free if all((c0[i]+y[i]*P-X[j][2*i]+eps) % P <= X[j][2*i+1]-X[j][2*i]+2*eps for i in (0, 1))), None)
                    if f is None: break
                    free.discard(f)
                else: hit[b].add(k); r = True
            return r
        def mul(s, g): p = C.d6(s, *C.d6(g, 1, 2)); return next(x for x in range(12) if C.d6(x, 1, 2) == p)
        ok = {(g, a): inside(g, a) for g in range(12) for a in range(n)}
        for g, a in ok: tot += 1; lost += not any(ok[mul(s, g), a] for s in G)
    print(f'IMAGES N={n} T={T}: {tot} images, lost {lost}; {sum(map(bool, hit))} of {len(B)} boxes contain a packing', 'OK' if not lost else 'LOST'); return lost
if __name__ == '__main__': sys.exit(bool(run(sys.argv[1], sys.argv[2], sys.argv[3:])))
