#!/usr/bin/env python3
"""random_search.py CERTDIR N seconds seed : random starts, ordinary optimiser (sequential linear programs; each step is a true lower bound, so the least distance only grows).
Every end point with least distance >= m - 1e-8 is compared with the certified packings by an equivalence test of its own."""
import sys, json, time
import numpy as np
from fractions import Fraction as Fr
from collections import Counter
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from mpmath import mp, mpf, findroot
mp.dps = 40; cd, N, secs, seed = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(seed)
q = lambda s: mpf(Fr(s).numerator)/Fr(s).denominator
def pts(e): t = findroot(lambda x: sum(c*x**k for k, c in enumerate(e['p'])), q(e['t'][0])); v = lambda z: sum(q(c)*t**k for k, c in enumerate(z)); return np.array([[float(v(a)), float(v(b))] for a, b in e['X']]), float(mp.sqrt(v(e['m2'])))
K = [pts(e) for e in json.load(open(f'{cd}/n{N}.json'))['packings']]; m = K[0][1]
I, J = np.triu_indices(N, 1); SH = np.array([(a, b) for a in (-1, 0, 1) for b in (-1, 0, 1)], float); G = [np.array(g, float) for g in (((1, 0), (0, 1)), ((-1, 0), (0, 1)), ((1, 0), (0, -1)), ((-1, 0), (0, -1)), ((0, 1), (1, 0)), ((0, -1), (1, 0)), ((0, 1), (-1, 0)), ((0, -1), (-1, 0)))]
def rows(x): d = (x[I]-x[J])[:, None]+SH[None]; return d, (d**2).sum(2)
def mind(x): return rows(x % 1)[1].min()**.5
def equiv(x, y, tol=1e-4):
    for g in G:
        z = (x-x[0])@g.T
        for a in range(N):
            d = z[:, None]-(y-y[a])[None]; d = np.abs(d-np.round(d)).max(2)
            if d.min(1).max() < tol: return True
    return False
def improve(x):
    D = .08; v = mind(x)
    for it in range(60):
        x = x % 1; d, s = rows(x); p, k = np.nonzero(s < (v+4*D+.02)**2); n = len(p); w = d[p, k]; r = np.arange(n)
        A = coo_matrix((np.r_[-2*w[:, 0], -2*w[:, 1], 2*w[:, 0], 2*w[:, 1], np.ones(n)], (np.r_[r, r, r, r, r], np.r_[2*I[p], 2*I[p]+1, 2*J[p], 2*J[p]+1, np.full(n, 2*N)])), shape=(n, 2*N+1)).tocsr()
        c = np.zeros(2*N+1); c[-1] = -1; b = [(-D, D)]*(2*N)+[(None, None)]; b[0] = b[1] = (0, 0); R = linprog(c, A_ub=A, b_ub=s[p, k], bounds=b, method='highs')
        if R.status: break
        y = x+R.x[:-1].reshape(N, 2); nv = mind(y); g = nv-v
        if g > 0: x, v = y, nv
        if g < 1e-12 and D < 1e-3: break
        if g < .3*D*.1: D *= .4
        if it > 14 and v < m-.012: break
    return x, v
t0 = time.time(); val = Counter(); hit = Counter(); new = []; runs = 0; best = 0
while time.time()-t0 < secs:
    x, v = improve(rng.random((N, 2))); runs += 1; best = max(best, v); val[round(v, 6)] += 1
    if v > m-1e-8:
        k = next((k for k, (y, _) in enumerate(K) if equiv(x, y)), None); hit[k] += 1
        if k is None: new.append(x.tolist())
print(f'N={N} m={m:.12f} runs {runs} best-m {best-m:+.1e} hits per listed packing {[hit[k] for k in range(len(K))]} UNLISTED {hit[None]} | best values {sorted(val.items(), reverse=True)[:4]}'); [print('NEW', x) for x in new[:2]]
