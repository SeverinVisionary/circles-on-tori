#!/usr/bin/env python3
"""controls_pat.py DIR N f T : planted engine defects for a large N, only on the tile patterns that contain a best packing (controls.py runs them on every pattern, too slow for N = 14).
Each of the 12N images of the packing (see exact/images.py) has a pattern; one representative per class under the listed symmetries is searched (PAT), once unchanged and once per defect.
Unchanged: no image may be lost.  With a defect: exact/images.py must report lost images.  DIR holds the binary and the tiles made by run.sh."""
import sys, os, json, subprocess
from fractions import Fraction as Fr
from concurrent.futures import ThreadPoolExecutor
D = os.path.abspath(sys.argv[1]); n, f, T = int(sys.argv[2]), sys.argv[3], int(sys.argv[4]); H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H+'/../exact'); import check as C, images
cert, tl = f'{H}/../exact/cert/n{n}.json', f'{D}/t{T}.txt'; W = f'{D}/controls_pat'; os.makedirs(W, exist_ok=True)
_, P, c0, ns, *_ = C.tiles(tl, Fr(f)); z = [int(x) for x in open(tl).read().split()]; i = 2; poly = []
for _ in range(T): k = z[i]; poly.append([(z[i+1+2*j], z[i+2+2*j]) for j in range(k)]); i += 2*k+3
S = [z[i+1+T*j:i+1+T*j+T] for j in range(ns)]
def inside(v, x, y):
    s = [(b[0]-a[0])*(y-a[1])-(b[1]-a[1])*(x-a[0]) for a, b in zip(v, v[1:]+v[:1])]; return all(t >= 0 for t in s) or all(t <= 0 for t in s)
def tile(x, y): return next(t for t, v in enumerate(poly) if any(inside(v, x+a*P, y+b*P) for a in range(-2, 3) for b in range(-2, 3)))
pats = set()
for e in json.load(open(cert))['packings']:
    M = [[(a[0]+a[1])/2 for a in q] for q in C.Packing(e, n).I]
    for g in range(12):
        for a in M:
            t = [tile(*((c0[i]+y*P) % P for i, y in enumerate(C.d6(g, q[0]-a[0], q[1]-a[1])))) for q in M]; pats.add(min(sum(1 << s[k] for k in t) for s in S if 0 in [s[k] for k in t]))
def one(a):
    m, p = a; log = f'{W}/n{n}_m{m}_{p}.log'; r = subprocess.run([D+'/torus', str(n), f, tl, log, '0/1'], capture_output=True, text=True, env=dict(os.environ, MUT=str(m), PAT=str(p), WID='16384', WLP='0.2', BUD='400000')); return log, r.stdout.strip().split('\n')[-1]
bad = 0; print(f'N={n}: {len(pats)} patterns contain a best packing')
for m, name in ((0, 'unchanged'), (1, 'threshold too large by 1/4000'), (4, 'shifts wrong by 1/4000')):
    with ThreadPoolExecutor(4) as ex: R = list(ex.map(one, [(m, p) for p in sorted(pats)]))
    done = all('COMPLETE' in o for _, o in R); r = subprocess.run([sys.executable, H+'/../exact/images.py', cert, tl, *[l for l, _ in R]], capture_output=True, text=True); o = (r.stdout+r.stderr).strip().split('\n')[-1]
    ok = done and ((r.returncode == 0 and o.endswith('OK')) if m == 0 else (r.returncode == 1 and o.endswith('LOST'))); bad += not ok; print('PASS' if ok else 'FAIL', f'N={n} engine "{name}": {o}', flush=True)
sys.exit(bool(bad))
