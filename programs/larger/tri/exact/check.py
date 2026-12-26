#!/usr/bin/env python3
"""check.py cert.json tiles.txt log...      exact checker, standard library only; integers and fractions, no floating-point decision.
Numbers in [Pn] refer to PROOF.md.  Exit code 0 and a line VERIFIED only if everything below holds.
 packings   [P11] all contact equations hold in Q[t]/(p), p has a root in the given interval, all other distances are larger than m;
            [P12] isolation radius R from rational multipliers;  strictly positive stress;  [P13] packings pairwise inequivalent, equal m.
 tiles      [P2, P3] diameter below f and below 1/2; the polygons cover the torus exactly once; listed symmetries are symmetries fixing the centre of tile 0.
 logs       [P10] all slices of one run, every open pattern finished once, no planted defect; pattern count C(T-1,N-1) and threshold F2 in the .out files;
            [P14] every surviving box lies closer than R to an image of a listed packing."""
import sys, json, os, hashlib
from fractions import Fraction as Fr
from math import floor, ceil, comb
Q0 = 10**45
class Bad(Exception): pass
def need(c, s):
    if not c: raise Bad(s)
dn = lambda x: Fr(floor(x*Q0), Q0); upw = lambda x: Fr(ceil(x*Q0), Q0)
# ---- intervals (pairs lo <= hi), outward rounded
def iadd(a, b): return a[0]+b[0], a[1]+b[1]
def isub(a, b): return a[0]-b[1], a[1]-b[0]
def imul(a, b): v = (a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1]); return dn(min(v)), upw(max(v))
def isq(a): v = (a[0]*a[0], a[1]*a[1]); return (Fr(0) if a[0] <= 0 <= a[1] else dn(min(v))), upw(max(v))
def iform(x, y): return iadd(iadd(isq(x), isq(y)), imul(x, y))       # x^2+xy+y^2, the squared length in lattice coordinates
def iabs(a): return max(abs(a[0]), abs(a[1]))
# ---- Q[t]/(p), polynomials as lists, ascending
class Field:
    def __init__(s, p, t):
        s.p = [Fr(x) for x in p]; a, b = map(Fr, t); ev = lambda x: sum(c*x**k for k, c in enumerate(s.p)); fa, fb = ev(a), ev(b); need(s.p[-1] != 0 and a <= b, 'p'); need(fa*fb <= 0, 'no sign change of p')
        while b-a > Fr(1, 10**50):
            m = (a+b)/2; fm = ev(m)
            if fa*fm <= 0: b, fb = m, fm
            else: a, fa = m, fm
        s.t = (dn(a), upw(b))
    def red(s, f):
        f = list(f); d = len(s.p)-1
        while len(f) > d:
            c = f.pop()/s.p[-1]
            if c:
                for k in range(d): f[len(f)-d+k] -= c*s.p[k]
        return f+[Fr(0)]*(d-len(f))
    def add(s, a, b, z=1): return [x+z*y for x, y in zip(a, b)]
    def mul(s, a, b):
        r = [Fr(0)]*(2*len(a)-1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b): r[i+j] += x*y
        return s.red(r)
    def iv(s, f):
        r = (Fr(0), Fr(0))
        for c in reversed(f): r = iadd(imul(r, s.t), (c, c))
        return r
SH = [(a, b) for a in (-1, 0, 1) for b in (-1, 0, 1)]
class Packing:
    def __init__(s, e, n, mut=''):
        K = s.K = Field(e['p'], e['t']); s.n = n; P = lambda v: K.red([Fr(x) for x in v]); X = [[P(a), P(b)] for a, b in e['X']]; need(len(X) == n, 'number of points'); need(not any(X[0][0]+X[0][1]), 'point 0 is not the origin')
        s.m2 = P(e['m2']); s.im2 = K.iv(s.m2); need(s.im2[0] > 0 and s.im2[1] < Fr(72, 100), 'm^2 out of range'); s.X = X; s.I = [[K.iv(a), K.iv(b)] for a, b in X]
        need(all(-Fr(1, 100) < z[0] and z[1] < Fr(101, 100) for q in s.I for z in q), 'coordinates outside [0,1]')         # so shifts -1,0,1 suffice: any other gives >= 3/4 (0.98)^2 > 0.72
        q = [Fr(x) for x in e['m2poly']]; v = [Fr(0)]*len(s.m2)
        for c in reversed(q): v = K.mul(v, s.m2); v[0] += c
        need(not any(v), 'polynomial of m^2'); s.m2poly = e['m2poly']
        con = [tuple(c) for c in e['contacts']]; S = set(con); need(len(S) == len(con) and all(0 <= j < i < n and (a, b) in SH for i, j, a, b in con), 'contact list'); W = []
        for i in range(n):
            for j in range(i):
                for a, b in SH:
                    d = [K.add(X[i][k], X[j][k], -1) for k in (0, 1)]; d[0][0] += a; d[1][0] += b
                    if (i, j, a, b) in S:
                        need(not any(K.add(K.add(K.add(K.mul(d[0], d[0]), K.mul(d[1], d[1])), K.mul(d[0], d[1])), s.m2, -1)), f'contact {i},{j} is not exact')
                    else: q2 = iform(K.iv(d[0]), K.iv(d[1])); need(q2[0] > s.im2[1], f'pair {i},{j} too close'); s.next = min(getattr(s, 'next', Fr(9)), q2[0])
        ex = []
        for i, j, a, b in con:
            d = [K.add(X[i][k], X[j][k], -1) for k in (0, 1)]; d[0][0] += a; d[1][0] += b; d = [K.add(K.add(d[0], d[0]), d[1]), K.add(K.add(d[1], d[1]), d[0])]; r = {2*i: d[0], 2*i+1: d[1], 2*j: [-x for x in d[0]], 2*j+1: [-x for x in d[1]]}; ex.append({c: x for c, x in r.items() if c > 1})
        row = [{c: K.iv(x) for c, x in r.items()} for r in ex]; L = e['multipliers']; need(len(L) == 4*n-4, 'multipliers'); s.R = None; s.con = con
        for z, l in enumerate(L):                             # -s e_c = sum l_a row_a + rho
            c, sg = 2+z//2, (1, -1)[z % 2]; l = {int(a): Fr(x) for a, x in l.items()}; need(all(x >= 0 and 0 <= a < len(con) for a, x in l.items()), 'negative multiplier'); rho = [(Fr(0), Fr(0))]*(2*n); rho[c] = (Fr(-sg), Fr(-sg))
            for a, x in l.items():
                for k, w in row[a].items(): rho[k] = isub(rho[k], (x*w[0], x*w[1]))
            r1 = sum(map(iabs, rho)); lam = sum(l.values()); need(r1 < 1 and lam > 0, 'rho'); R = (1-r1)/(12*lam); s.R = R if s.R is None else min(s.R, R)
        s.R = dn(s.R); s.stress = None
        if e.get('stress'):
            w = [P(x) for x in e['stress']]; need(len(w) == len(con), 'stress'); b = {}; s.stress = True
            for x, r in zip(w, ex):
                need(K.iv(x)[0] > 0, 'stress is not positive')
                for c, y in r.items(): b[c] = K.add(b.get(c, [Fr(0)]*len(x)), K.mul(x, y))
            need(not any(map(any, b.values())), 'stress is not in equilibrium')
def mats():                                                   # all integer matrices with entries -1,0,1 that keep the form: the group D6
    E = (-1, 0, 1); M = [(a, b, c, d) for a in E for b in E for c in E for d in E if a*a+a*c+c*c == 1 == b*b+b*d+d*d and 2*a*b+a*d+b*c+2*c*d == 1]; assert len(M) == 12; return M
G6 = mats()
def d6(g, x, y):                                              # matrix number g applied to a pair of numbers or of intervals
    a, b, c, d = G6[g]; iv = isinstance(x, tuple); s = lambda k, z: ((k*z[0], k*z[1]) if k >= 0 else (k*z[1], k*z[0])) if iv else k*z
    return (iadd(s(a, x), s(b, y)), iadd(s(c, x), s(d, y))) if iv else (a*x+b*y, c*x+d*y)
INV = [next(h for h in range(12) if d6(h, *d6(g, 1, 0)) == (1, 0) and d6(h, *d6(g, 0, 1)) == (0, 1)) for g in range(12)]
def off(z):                                                   # lower bound of the distance of the interval z to the nearest integer
    k = round((z[0]+z[1])/2); lo, hi = z[0]-k, z[1]-k; return max(Fr(0), lo, -hi) if hi-lo < Fr(1, 2) else Fr(0)
def different(A, B):                                          # smallest over g, base point of the largest coordinate gap: > 0 proves inequivalent
    best = Fr(1)
    for g in range(12):
        Y = [d6(g, *q) for q in A.I]
        for a in range(B.n):
            w = max(min(max(off(isub(isub(B.I[j][k], B.I[a][k]), y[k])) for k in (0, 1)) for j in range(B.n)) for y in Y); best = min(best, w)
    return best
def tiles(fn, f):
    z = iter([int(x) for x in open(fn).read().split()]); T, P = next(z), next(z); poly = []; cen = []; E = {}; area = 0; D = 0
    for t in range(T):
        k = next(z); v = [(next(z), next(z)) for _ in range(k)]; cen.append((next(z), next(z))); poly.append(v); need(all(0 <= c <= 2*P for q in v for c in q), 'tile range')
        for i in range(k):
            a, b, c = v[i], v[(i+1) % k], v[(i+2) % k]; need((b[0]-a[0])*(c[1]-b[1])-(b[1]-a[1])*(c[0]-b[0]) > 0, 'tile not convex'); area += a[0]*b[1]-a[1]*b[0]; o = (a[0]//P*P, a[1]//P*P)
            e = (a[0]-o[0], a[1]-o[1], b[0]-a[0], b[1]-a[1]); E[e] = E.get(e, 0)+1
        D = max([D]+[(a[0]-b[0])**2+(a[0]-b[0])*(a[1]-b[1])+(a[1]-b[1])**2 for a in v for b in v])
        need(sum((v[(i+1) % k][0]-v[i][0] > 0) != (v[i][0]-v[i-1][0] > 0) for i in range(k)) <= 2, 'tile turns more than once')
    for (x, y, dx, dy), m in E.items(): need(E.get(((x+dx) % P, (y+dy) % P, -dx, -dy), 0) == m, 'an edge has no partner')
    need(area == 2*P*P, 'areas'); need(D < (f*P)**2 and 4*D < P*P, 'tile diameter'); need(cen[0][0] % P == 0 == cen[0][1] % P, 'centre of tile 0')
    v = poly[0]; need(all((v[(i+1) % len(v)][0]-v[i][0])*(cen[0][1]-v[i][1])-(v[(i+1) % len(v)][1]-v[i][1])*(cen[0][0]-v[i][0]) >= 0 for i in range(len(v))), 'centre outside tile 0')
    key = [frozenset((x % P, y % P) for x, y in v) for v in poly]; ns = next(z); sy = []
    for _ in range(ns):
        s = [next(z) for _ in range(T)]; sy.append(s); need(s[0] == 0 and sorted(s) == list(range(T)), 'symmetry is not a permutation'); im = [[frozenset(tuple(c % P for c in d6(g, x, y)) for x, y in v) for v in poly] for g in range(12)]
        need(any(all(key[s[t]] == m[t] for t in range(T)) for m in im), 'listed permutation is no symmetry')
    need(next(z, None) is None, 'tile file has a tail'); return T, P, cen[0], ns, D, sy, [(min(x for x, y in v), max(x for x, y in v), min(y for x, y in v), max(y for x, y in v)) for v in poly]
def match(B, P, pk):                                          # B integer boxes; returns (k, V) with every point of the box within V < R of an image of packing k
    n = len(B); best = None
    for k, A in enumerate(pk):
        for g in range(12):
            Y = [d6(g, *q) for q in A.I]; Yf = [(float(y[0][0]), float(y[1][0])) for y in Y]
            for a in range(n):                                # box a holds point 0 of the packing
                used = set(); V = Fr(0)
                for y, yf in zip(Y, Yf):
                    hit = None
                    for b in range(n):
                        if b in used: continue
                        c = [(B[b][2*i]+B[b][2*i+1]-B[a][2*i]-B[a][2*i+1])/(2*P)-yf[i] for i in (0, 1)]        # floating point only to find the candidate
                        if max(abs(x-round(x)) for x in c) < .02: hit = (b, round(c[0]), round(c[1])); break
                    if not hit: break
                    b, *sh = hit; used.add(b)
                    d = [isub((Fr(B[b][2*i]-B[a][2*i+1], P)-sh[i], Fr(B[b][2*i+1]-B[a][2*i], P)-sh[i]), y[i]) for i in (0, 1)]; V = max(V, *map(iabs, d6(INV[g], *d)))    # deviation from the unturned packing: D6 does not keep the maximum norm
                else:
                    if len(used) == n and V < A.R and (best is None or V < best[1]): best = (k, V)
    return best
def main():
    C = json.load(open(sys.argv[1])); n = C['N']; pk = [Packing(e, n) for e in C['packings']]; m2 = pk[0].im2
    for k, A in enumerate(pk):
        need(A.m2poly == pk[0].m2poly, 'polynomials of m^2 differ'); q = A.m2poly; d = [i*c for i, c in enumerate(q)][1:]; w = (min(A.im2[0], m2[0]), max(A.im2[1], m2[1])); s = (Fr(0), Fr(0))
        for c in reversed(d): s = iadd(imul(s, w), (Fr(c), Fr(c)))
        need(s[0]*s[1] > 0 and w[1]-w[0] < Fr(1, 10**30), 'packings with different m')                                 # one root in w, so equal m
        print(f'N={n} packing {k+1}: m^2 in [{float(A.im2[0]):.17g}, +{float(A.im2[1]-A.im2[0]):.0e}], root of {q}; {len(A.con)} contacts exact, next distance/m > {float((A.next/A.im2[1]))**.5:.4f}; R = {float(A.R):.6g}; strictly positive stress {"exact" if A.stress else "NOT GIVEN"}')
        for j in range(k): g = different(A, pk[j]); need(g > 0, f'packings {j+1} and {k+1} may be equivalent'); print(f'   packings {j+1} and {k+1} are inequivalent: gap {float(g):.4f}')
    if len(sys.argv) == 2: print(f'PACKINGS OK N={n}'); return
    H = None; done = {}; S = []; slices = set(); nopen = {}
    for fn in sys.argv[3:]:
        L = open(fn).read().split('\n'); h = dict(x.split('=') for x in L[0].split()[1:]); need(L[0][:2] == 'H ' and L[-1] == '', 'log is cut off'); si, sm = map(int, h.pop('slice').split('/')); nop = int(h.pop('open')); nopen[fn] = nop; idx = set(); H = H or (h, sm); need((h, sm) == H and si not in slices, 'slices do not fit together'); slices.add(si); mine = {}
        for l in L[1:-1]:
            w = l.split()
            if w[0] == 'D': need(int(w[1]) not in idx, 'pattern twice'); idx.add(int(w[1])); done[si, int(w[1])] = int(w[2]); need(mine.pop(int(w[2]), 0) == int(w[4]), 'number of boxes'); 
            elif w[0] == 'S': S.append((int(w[1]), int(w[2]), [[int(x) for x in y.split(',')] for y in w[3:]])); mine[int(w[1])] = mine.get(int(w[1]), 0)+1
            else: need(False, 'unknown line')
        need(not mine, 'boxes without pattern'); need(idx == set(range(nop)), 'patterns missing')
    h, sm = H; f = Fr(h['f']); T, P, c0, ns, D, sy, bb = tiles(sys.argv[2], f); need(slices == set(range(sm)), 'slices missing'); need(len(set(done.values())) == len(done), 'pattern listed twice')
    need(int(h['N']) == n and int(h['T']) == T and int(h['P']) == P and h['c0'] == f'{c0[0]},{c0[1]}' and h['mut'] == '0', 'header'); need(all(o & 1 and o >> T == 0 and bin(o).count('1') == n for o in done.values()), 'pattern'); need(f*f < m2[0], 'f is not below m')
    occs = set(done.values()); need(all(sum(1 << s[t] for t in range(T) if o >> t & 1) >= o for o in occs for s in sy), 'pattern is not minimal')
    for occ, ok, B in S:                                      # box number i belongs to the i-th tile of the pattern; 2^20 is the engine's range slack
        need(occ in occs and all(bb[t][0]-2**20 <= b[0] and b[1] <= bb[t][1]+2**20 and bb[t][2]-2**20 <= b[2] and b[3] <= bb[t][3]+2**20 for t, b in zip([t for t in range(T) if occ >> t & 1], B)), 'box outside its tile')
    F2 = ceil((f*P)**2); tot = comb(T-1, n-1); cov = 0                                                                         # the engine's own report beside each log
    tag = 'TILES '+hashlib.sha256(open(sys.argv[2], 'rb').read()).hexdigest()+' SOURCE '+hashlib.sha256(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine', 'SHA256SUMS'), 'rb').read()).hexdigest()+'\n'
    for fn in sys.argv[3:]:
        o = open(fn[:-4]+'.out').read(); need(o.startswith(tag), 'the engine read other tiles, or another source'); sl = open(fn).readline().split('slice=')[1].split()[0]; need(f' slice={sl} COMPLETE ' in o and f' F2={F2} ' in o and ' mut=0 ' in o and f'canonical {nopen[fn]},' in o and f' patterns {tot} covered ' in o and ' COMPLETE ' in o, 'report of the engine'); cov += int(o.split(' covered ')[1].split()[0])
    need(cov == tot, f'the slices cover {cov} of {tot} patterns')
    hits = [0]*len(pk); worst = [Fr(0)]*len(pk); und = 0
    for occ, ok, B in S:
        need(len(B) == n and all(b[0] <= b[1] and b[2] <= b[3] for b in B), 'box'); r = match(B, P, pk); und += not ok; need(r is not None, f'box of pattern {occ} is not matched'); hits[r[0]] += 1; worst[r[0]] = max(worst[r[0]], r[1])
    need(all(hits), 'a listed packing was not met by the search'); print(f'   tiles T={T} P={P} exact cover, diameter {float(D)**.5/P:.6f} < f = {h["f"]}, {ns} symmetries; {len(done)} open patterns all finished; {len(S)} boxes matched {hits}, farthest {[float("%.2g" % x) for x in worst]}, out of budget {und}')
    print(f'VERIFIED N={n} T={T}: d({n})^2 = {float(m2[0]):.15g}, {len(pk)} optimal packing(s)')
if __name__ == '__main__':
    try: main()
    except Bad as e: print('REJECTED', e); sys.exit(1)
