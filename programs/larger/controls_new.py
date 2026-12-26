#!/usr/bin/env python3
"""controls_new.py tri|sq N f T DIR LOGDIR [BOXW]   controls of the first program for one size.  DIR holds the binary and tiles of engine/run.sh, LOGDIR the logs of the finished run.
A. The engine on the tile patterns that contain a best packing (one per class under the listed symmetries): unchanged no image may be lost; with a planted engine defect images must be lost.
B. Planted faults in tiles, logs and certificate must be rejected by exact/check.py; the unchanged input must be verified.
(The threshold above the optimum, where nothing may remain, is a full run; its result is in above_optimum.txt.)   Exit code 0 only if every control behaves."""
import sys, os, json, glob, hashlib, subprocess
from fractions import Fraction as Fr
from concurrent.futures import ThreadPoolExecutor
K, n, f, T, D, LD = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), os.path.abspath(sys.argv[5]), os.path.abspath(sys.argv[6]); WID = sys.argv[7] if len(sys.argv) > 7 else '16384'
X = os.path.join(os.path.dirname(os.path.abspath(__file__)), K, 'exact'); sys.path.insert(0, X); import check as C
act, ng = (C.d6, 12) if K == 'tri' else (C.d4, 8); cert, tl = f'{X}/cert/n{n}.json', f'{D}/t{T}.txt'; W = f'{D}/ctl{n}'; os.makedirs(W, exist_ok=True); bad = 0
def say(ok, *a): global bad; bad += not ok; print('PASS' if ok else 'FAIL', f'{K} N={n}', *a, flush=True)
def py(s, *a): r = subprocess.run([sys.executable, f'{X}/{s}.py', *a], capture_output=True, text=True); return r.returncode, (r.stdout+r.stderr).strip().split('\n')[-1]
# A
P, c0 = C.tiles(tl, Fr(f))[1:3]; z = [int(x) for x in open(tl).read().split()]; i = 2; poly = []
for _ in range(T): k = z[i]; poly.append([(z[i+1+2*j], z[i+2+2*j]) for j in range(k)]); i += 2*k+3
S = [z[i+1+T*j:i+1+T*j+T] for j in range(z[i])]
def inside(v, x, y): return all((b[0]-a[0])*(y-a[1])-(b[1]-a[1])*(x-a[0]) >= 0 for a, b in zip(v, v[1:]+v[:1]))
def tile(x, y): return next(t for t, v in enumerate(poly) if any(inside(v, x+a*P, y+b*P) for a in range(-2, 3) for b in range(-2, 3)))
pats = set()
for e in json.load(open(cert))['packings']:
    M = [[(a[0]+a[1])/2 for a in q] for q in C.Packing(e, n).I]
    for g in range(ng):
        for a in M:
            t = [tile(*((c0[i]+y*P) % P for i, y in enumerate(act(g, q[0]-a[0], q[1]-a[1])))) for q in M]; pats.add(min(sum(1 << s[k] for k in t) for s in S))
def one(a):
    m, p = a; log = f'{W}/m{m}_{p}.log'; r = subprocess.run([D+'/torus', str(n), f, tl, log, '0/1'], capture_output=True, text=True, env=dict(os.environ, MUT=str(m), PAT=str(p), WID=WID, WLP='0.12', BUD='400000')); return log, r.stdout.strip().split('\n')[-1]
print(f'{K} N={n}: {len(pats)} patterns contain a best packing', flush=True)
for m, name in ((0, 'unchanged'), (1, 'threshold too large by 1/4000'), (4, 'shifts wrong by 1/4000')):
    with ThreadPoolExecutor(4) as ex: R = list(ex.map(one, [(m, p) for p in sorted(pats)]))
    done = all(' COMPLETE ' in o for _, o in R); rc, o = py('images', cert, tl, *[l for l, _ in R]); say(done and (o.endswith('OK') and rc == 0 if m == 0 else o.endswith('LOST') and rc == 1), f'engine "{name}": {o}')
# B
logs = sorted(glob.glob(f'{LD}/n{n}_t{T}_*of*.log')); txt = open(tl).read(); jobs = []
def case(name, tiles=txt, first=None, c=None, drop=False, good=False): jobs.append((len(jobs), name, tiles, first, c, drop, good))
def do(j):
    q, name, tiles, first, c, drop, good = j; d = f'{W}/p{q}'; os.makedirs(d, exist_ok=True); open(d+'/t', 'w').write(tiles); L = []
    for k, g in enumerate(logs):
        if drop and k == 0: continue
        h = f'{d}/{os.path.basename(g)}'; s = open(g).read(); s, ch = (s, False) if not first or any(x == 'x' for x in L) else ((first(s) or s), first(s) is not None)
        open(h, 'w').write(s); o = open(g[:-4]+'.out').read(); open(h[:-4]+'.out', 'w').write(o.replace(hashlib.sha256(txt.encode()).hexdigest(), hashlib.sha256(tiles.encode()).hexdigest())); L.append(h)
        if ch: first = None                                    # one fault only
    json.dump(c or json.load(open(cert)), open(d+'/c', 'w')); rc, o = py('check', d+'/c', d+'/t', *L); return (rc == 0 and o.startswith('VERIFIED')) if good else (rc == 1 and 'REJECTED' in o), f'{name}: {o}'
def cut(p):
    def h(s): l = s.split('\n'); i = next((i for i, x in enumerate(l) if x[:1] == p), None); return None if i is None else '\n'.join(l[:i]+l[i+1:])
    return h
def grow(s):                                                  # first box list: one box moved by 1/50 of the period
    l = s.split('\n'); i = next((i for i, x in enumerate(l) if x[:1] == 'S'), None)
    if i is None: return None
    w = l[i].split(); b = [int(x) for x in w[4].split(',')]; b[0] += P//50; b[1] += P//50; w[4] = ','.join(map(str, b)); l[i] = ' '.join(w); return '\n'.join(l)
y = txt.split('\n'); g = y[T+2].split() if len(S) == 1 else y[T+3].split(); a = 2 if len(S) == 1 else 3; g[1], g[2] = g[2], g[1]; case('unchanged', good=True)
case('wrong symmetry (two tiles exchanged)', '\n'.join(y[:T+a]+[' '.join(g)]+y[T+a+1:])); v = y[2].split(); v[1] = str(int(v[1])+(2000 if int(v[1]) < 10**6 else -2000)); case('hole in the tiling (one vertex moved by 2000 units)', '\n'.join(y[:2]+[' '.join(v)]+y[3:]))
case('one finished pattern deleted', first=cut('D')); case('one box list deleted', first=cut('S')); case('one box moved', first=grow); case('one slice missing', drop=True)
c = json.load(open(cert)); c['packings'][0]['contacts'].pop(); case('one contact deleted', c=c)
c = json.load(open(cert)); c['packings'][0]['X'][1][0] = ['1/7']; case('one point moved', c=c)
c = json.load(open(cert)); l = c['packings'][0]['multipliers']; l[0] = {k: '-'+x for k, x in l[0].items()}; case('negative multipliers', c=c)
with ThreadPoolExecutor(4) as ex:
    for ok, t in ex.map(do, jobs): say(ok, t)
print('CONTROLS', K, n, 'OK' if not bad else f'{bad} FAILED'); sys.exit(bool(bad))
