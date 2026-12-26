#!/usr/bin/env python3
"""controls.py DIR [N ...]: DIR holds the binary, tiles and logs made by run.sh.  1: f above the optimum must leave no box.  2: planted defects in the engine must be noticed by exact/images.py.
3: planted defects in tiles, logs and certificate must be rejected by exact/check.py.  Exit code 0 only if every control behaves."""
import sys, os, subprocess, json, glob, itertools
D = os.path.abspath(sys.argv[1]); H = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(H, '..', 'exact')
C = {'5': ('0.396144', 9, '0.396143'), '6': ('0.377965', 12, '0.377964'), '8': ('0.333334', 13, '0.333333'), '10': ('0.291798', 16, '0.291797'), '11': ('0.288676', 17, '0.288675'), '15': ('0.250001', 24, '0.249999'), '14': ('0.252021', 24, '0.2520198')}
W = os.path.join(D, 'controls'); os.makedirs(W, exist_ok=True); bad = 0
def say(ok, *a): global bad; bad += not ok; print('PASS' if ok else 'FAIL', *a, flush=True)
def engine(n, f, T, mut, wid): log = f'{W}/e{n}_{mut}.log'; r = subprocess.run([D+'/torus', n, f, f'{D}/t{T}.txt', log, '0/1'], capture_output=True, text=True, env=dict(os.environ, MUT=str(mut), WID=str(wid), WLP='0.2', BUD='400000')); return log, r.stdout.strip().split('\n')[-1]
def py(s, *a): r = subprocess.run([sys.executable, f'{X}/{s}.py', *a], capture_output=True, text=True); return r.returncode, (r.stdout+r.stderr).strip().split('\n')[-1]
for n in sys.argv[2:] or ['5', '6', '8', '10', '11']:
    hi, T, f = C[n]; cert = f'{X}/cert/n{n}.json'
    _, l = engine(n, hi, T, 0, 256); say('surviving patterns 0 boxes 0' in l, f'N={n} f={hi} above the optimum: {l}')
    for m, name in ((1, 'threshold too large by 1/4000'), (4, 'shifts wrong by 1/4000'), (5, 'angle 120 for 60 degrees')):
        if m == 5 and int(n) > 6: continue                    # a wrong torus with many packings: long runs, shown for 5 and 6 only
        log, l = engine(n, f, T, m, 8192); rc, o = py('images', cert, f'{D}/t{T}.txt', log); say(rc != 0 and 'LOST' in o, f'N={n} engine defect "{name}": {o}')
    logs = sorted(glob.glob(f'{D}/n{n}_t{T}_*of*.log')); tl = open(f'{D}/t{T}.txt').read(); rc, o = py('check', cert, f'{D}/t{T}.txt', *logs); say(rc == 0 and o.startswith('VERIFIED'), f'N={n} unchanged: {o}')
    def case(name, tiles=tl, first=None, c=None, drop=False):
        d = f'{W}/p{n}'; os.makedirs(d, exist_ok=True); open(d+'/t', 'w').write(tiles); L = []
        for k, g in enumerate(logs):
            if drop and k == 0 and len(logs) > 1: continue
            q = f'{d}/{os.path.basename(g)}'; s = open(g).read(); open(q, 'w').write(first(s) if first and k == 0 else s)
            import hashlib; o = open(g[:-4]+'.out').read(); a = hashlib.sha256(tl.encode()).hexdigest(); open(q[:-4]+'.out', 'w').write(o.replace(a, hashlib.sha256(tiles.encode()).hexdigest())); L.append(q)      # hash adapted: the content must be what is rejected
        cj = d+'/c'; json.dump(c or json.load(open(cert)), open(cj, 'w')); rc, o = py('check', cj, d+'/t', *L); say(rc != 0 and 'REJECTED' in o, f'N={n} {name}: {o}')
    z = tl.split('\n'); sy = z[T+2].split(); g = list(sy); g[1], g[2] = g[2], g[1]; case('wrong symmetry (two tiles exchanged)', '\n'.join(z[:T+2]+[' '.join(g)]+z[T+3:]))
    v = z[2].split(); v[1] = str(int(v[1])+(2000 if int(v[1]) < 10**6 else -2000)); case('hole in the tiling (one vertex moved by 2000 units)', '\n'.join(z[:2]+[' '.join(v)]+z[3:]))
    def cut(p):
        def h(s): l = s.split('\n'); i = next((i for i, x in enumerate(l) if x[:1] == p), None); return '\n'.join(l[:i]+l[i+1:]) if i is not None else s[:-1]
        return h
    case('missing case (one finished pattern deleted)', first=cut('D')); case('one box deleted', first=lambda s, k=cut('S'): k(s))
    c = json.load(open(cert)); c['packings'][0]['contacts'].pop(); case('one contact deleted', c=c)
    c = json.load(open(cert)); q = c['packings'][0]['X'][1]; q[0], q[1] = q[1], (q[0] if q[0] != q[1] else ['1/5']); q[0] = ['1/7']; case('one point moved', c=c)
    c = json.load(open(cert)); c['packings'][0]['multipliers'][0] = {k: '-'+x for k, x in c['packings'][0]['multipliers'][0].items()}; case('negative multipliers', c=c)
print('CONTROLS', 'OK' if not bad else f'{bad} FAILED'); sys.exit(bool(bad))
