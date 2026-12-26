#!/usr/bin/env python3
"""make_cert.py N out.json log...   UNTRUSTED finder: floating point, LLL and linear programs propose the certificate; check.py alone decides.
Needs numpy, scipy, mpmath, python-flint.  Reads the boxes (lines S) of the logs, polishes them and writes one entry per different packing."""
import sys, json, itertools, numpy as np
from fractions import Fraction as Fr
from mpmath import mp, mpf, matrix, lu_solve
from flint import fmpz_mat, fmpq_poly, fmpq
from scipy.optimize import linprog
mp.dps = 170; SH = list(itertools.product((-1, 0, 1), repeat=2))
from check import G6
D6 = [np.array(g).reshape(2, 2) for g in G6]; Q = lambda D: np.sqrt(D[..., 0]**2+D[..., 1]**2+D[..., 0]*D[..., 1]); SA = np.array(SH)
def polish(X):
    n = len(X); I, J = np.triu_indices(n, 1); I0, J0 = I, J; I, J = np.repeat(I, 9), np.repeat(J, 9); tr = .02          # every image of every pair
    def dist(X): D = X[I0]-X[J0]; D -= np.round(D); D = (D[:, None]+SA[None]).reshape(-1, 2); return Q(D), D
    d, D = dist(X); cur = d.min()
    for _ in range(80):
        s = np.where(d < cur+3*tr)[0]; r = np.arange(len(s)); u = (D[s]+D[s][:, ::-1]/2)/d[s][:, None]; A = np.zeros((len(s), 2*n+1)); A[:, -1] = 1
        for k in (0, 1): A[r, 2*I[s]+k] = -u[:, k]; A[r, 2*J[s]+k] = u[:, k]
        c = np.zeros(2*n+1); c[-1] = -1; z = linprog(c, A_ub=A, b_ub=d[s], bounds=[(-tr, tr)]*(2*n)+[(None, None)], method='highs')
        if z.status: tr /= 2; continue
        Y = X+z.x[:-1].reshape(n, 2); e, E = dist(Y)
        if e.min() > cur+1e-15: g = e.min()-cur; X, d, D, cur = Y, e, E, e.min(); tr = tr if g > 1e-14 else tr/3
        else: tr /= 3
        if tr < 1e-13: break
    return X
def contacts(X, eps=2e-7):
    n = len(X); D = [(float(Q(X[i]-X[j]+np.array(s))), i, j, s) for i in range(n) for j in range(i) for s in SH]; m = min(D)[0]
    return m, [(i, j, *s) for d, i, j, s in D if d < m+eps]
def refine(X, con):
    n = len(X); u = [mpf(float(z)) for z in X.ravel()][2:]; s = mpf(contacts(X)[0])**2; N = 2*n-2; at = lambda i, k: u[2*i-2+k] if i else mpf(0)
    for it in range(14):
        J = matrix(len(con), N+1); r = matrix(len(con), 1)
        for a, (i, j, *sh) in enumerate(con):
            d = [at(i, k)-at(j, k)+sh[k] for k in (0, 1)]; r[a] = -(d[0]**2+d[1]**2+d[0]*d[1]-s); J[a, N] = -1
            for k in (0, 1):
                if i: J[a, 2*i-2+k] += 2*d[k]+d[1-k]
                if j: J[a, 2*j-2+k] -= 2*d[k]+d[1-k]
        h = lu_solve(J.T*J, J.T*r); u = [x+h[k] for k, x in enumerate(u)]; s += h[N]
        if max(abs(x) for x in h) < mpf(10)**-150: return [mpf(0)]*2+u, s
    raise SystemExit('no convergence')
def rel(v, K=120):
    n = len(v); A = fmpz_mat([[int(i == j) for j in range(n)]+[int(mp.nint(v[i]*mpf(10)**K))] for i in range(n)]).lll(); r = [int(A[0, j]) for j in range(n+1)]
    return r[:n] if max(abs(x) for x in r) < 10**(0.75*K/n) else None
def minpoly(t, top=16):
    for d in range(1, top+1):
        p = rel([t**i for i in range(d+1)])
        if p and p[d]: return p if p[d] > 0 else [-x for x in p]
def field(u, s):
    rng = np.random.default_rng(1)
    for tr in range(8):
        t = s if tr == 0 else sum(int(c)*x for c, x in zip(rng.integers(-2, 3, len(u)), u)); p = minpoly(t); d = len(p)-1 if p else 0; out = []
        for x in u+[s] if p else []:
            r = rel([t**i for i in range(d)]+[x])
            if not r or not r[d]: break
            out.append(fmpq_poly([fmpq(-c, r[d]) for c in r[:d]]))
        else:
            if p: return t, fmpq_poly(p), out
    raise SystemExit('no field')
def entry(X):
    X = (X-X[0]) % 1; X[X > 1-1e-9] -= 1; n = len(X); m, con = contacts(X); u, s = refine(X, con); t, p, c = field(u, s); ev = lambda f: sum(mpf(int(a.p))/int(a.q)*t**k for k, a in enumerate(f.coeffs()))
    rows = []; ex = []
    for i, j, *sh in con:
        w = [c[2*i+k]-c[2*j+k]+sh[k] for k in (0, 1)]; w = [2*w[0]+w[1], 2*w[1]+w[0]]; r = {}
        for k in (0, 1): r[2*i+k] = w[k]; r[2*j+k] = -w[k]
        ex.append({a: x for a, x in r.items() if a > 1})
    A = np.zeros((len(con), 2*n))
    for a, r in enumerate(ex):
        for b, x in r.items(): A[a, b] = float(ev(x))
    A = A[:, 2:]; lam = []
    for k in range(2*n-2):
        for sg in (1, -1):
            b = np.zeros(2*n-2); b[k] = -sg; r = linprog(np.ones(len(con)), A_eq=A.T, b_eq=b, bounds=(0, None), method='highs'); assert r.status == 0
            lam.append({str(a): str(Fr(float(x)).limit_denominator(10**12)) for a, x in enumerate(r.x) if x > 1e-14})
    # strictly positive stress, exact in Q(t): largest smallest entry with sum 1 (floating point), free entries rounded, the others solved for
    q = len(con); r = linprog(np.r_[np.zeros(q), -1], A_eq=np.r_[np.c_[A.T, np.zeros(2*n-2)], [np.r_[np.ones(q), 0]]], b_eq=np.r_[np.zeros(2*n-2), 1], A_ub=np.c_[-np.eye(q), np.ones(q)], b_ub=np.zeros(q), bounds=[(0, None)]*q+[(None, None)], method='highs')
    st = None; print('   largest smallest stress', r.x[-1], 'dimension of stresses', q-np.linalg.matrix_rank(A, tol=1e-8))
    if r.x[-1] > 1e-9:
        from flint import fmpq as Q
        inv = lambda f: f.xgcd(p)[1] if (f % p).degree() >= 0 else None
        M = [[e.get(b, fmpq_poly([0])) for e in ex] for b in range(2, 2*n)]; piv = []; rk = 0
        for col in range(q):
            z = next((i for i in range(rk, len(M)) if (M[i][col] % p).degree() >= 0), None)
            if z is None: continue
            M[rk], M[z] = M[z], M[rk]; g, a, b = M[rk][col].xgcd(p); v = a*(1/g[0]); M[rk] = [(x*v) % p for x in M[rk]]
            for i in range(len(M)):
                if i != rk and M[i][col].degree() >= 0: f = M[i][col]; M[i] = [(x-f*y) % p for x, y in zip(M[i], M[rk])]
            piv.append(col); rk += 1
        st = [None]*q
        for a in range(q):
            if a not in piv: f = Fr(float(r.x[a])).limit_denominator(10**4); st[a] = fmpq_poly([Q(f.numerator, f.denominator)])
        for i, col in enumerate(piv): st[col] = -sum((M[i][a]*st[a] for a in range(q) if a not in piv), fmpq_poly([0])) % p
    P = lambda f: [str(x) for x in f.coeffs()]
    lo = int(mp.floor(t*mpf(10)**30)); xs = [Fr(lo, 10**30), Fr(lo+1, 10**30)]
    return dict(p=[int(x) for x in p.coeffs()], t=[str(x) for x in xs], m2=P(c[-1]), m2poly=minpoly(s), X=[[P(c[2*i]), P(c[2*i+1])] for i in range(n)], contacts=[[int(z) for z in x] for x in con], multipliers=lam, stress=st and [P(f) for f in st]), np.array([float(x) for x in u]).reshape(-1, 2), float(mp.sqrt(s))
def same(A, B):
    for g in D6:
        Y = (A-A[0])@g.T
        for a in range(len(B)):
            D = B[None]-B[a]-Y[:, None]; D -= np.round(D)
            if np.abs(D).max(-1).min(1).max() < 1e-6: return True
    return False
def main():
    n = int(sys.argv[1]); refs = []
    for fn in sys.argv[3:]:
        L = open(fn).read().split('\n'); P = int(dict(x.split('=') for x in L[0].split()[1:])['P'])
        for l in L:
            if l[:1] != 'S': continue
            B = np.array([[int(z) for z in x.split(',')] for x in l.split()[3:]])/P; X = polish(np.c_[B[:, 0]+B[:, 1], B[:, 2]+B[:, 3]]/2)
            if any(same(X, r[1]) for r in refs): continue
            refs.append(entry(X)); e = refs[-1]; print(f'N={n} packing {len(refs)}: m={e[2]:.15f} contacts {len(e[0]["contacts"])} field {e[0]["p"]} m2poly {e[0]["m2poly"]} stress {"yes" if e[0]["stress"] else "NONE"}', flush=True)
    json.dump(dict(N=n, packings=[r[0] for r in refs]), open(sys.argv[2], 'w'), indent=0)
main()
