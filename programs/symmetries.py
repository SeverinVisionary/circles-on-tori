#!/usr/bin/env python3
"""symmetries.py      the symmetries of the packings, exact (standard library): the columns "symmetries" and "mirror image" of Tables 1 and 2, Section "Mirror images".
A symmetry x -> Ax+b of the torus that keeps a packing maps p_0 = 0 to some p_j, so b = p_j: there are 8N or 12N candidates (A, j).
A candidate is accepted if every A p_i + p_j equals some p_k modulo 1, as an identity in the number field; it is refused if some A p_i + p_j
differs from every p_k modulo 1 by more than a positive number in one coordinate (intervals).  Anything else is an error.
Prints for each packing the number of symmetries, how many of them have det A = -1, and the least gap of a refused candidate with det A = -1."""
import json, os, sys, importlib.util
from fractions import Fraction as Fr
H = os.path.dirname(os.path.abspath(__file__))
def load(folder):
    s = importlib.util.spec_from_file_location('check_' + folder.replace('/', '_'), os.path.join(H, folder, 'exact', 'check.py')); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
SQ = [((a, 0), (0, d)) for a in (1, -1) for d in (1, -1)] + [((0, b), (c, 0)) for b in (1, -1) for c in (1, -1)]
E = (-1, 0, 1)      # integer matrices that keep x^2 + xy + y^2
TRI = [((a, b), (c, d)) for a in E for b in E for c in E for d in E if a*a + a*c + c*c == 1 == b*b + b*d + d*d and 2*a*b + a*d + b*c + 2*c*d == 1]
assert len(SQ) == 8 and len(TRI) == 12
TABLE = {'sq': {9: ([4], 'differs'), 10: ([40], 'differs'), 11: ([4], 'same'), 12: ([48], 'same'), 13: ([4], 'differs'), 14: ([4], 'same'), 15: ([60], 'same'), 16: ([8, 8, 32], 'same'), 17: ([4], 'differs'), 18: ([8], 'differs')},
         'tri': {8: ([12], 'same'), 10: ([3], 'differs'), 11: ([12], 'same'), 14: ([3], 'differs'), 15: ([12], 'same'), 17: ([3], 'differs'), 18: ([6], 'differs'), 20: ([6], 'differs')}}
def count(m, A, group):
    """(symmetries, those with det -1, least gap of a refused candidate with det -1)"""
    K, X, n = A.K, A.X, A.n; full = mir = 0; least = None; F = [[float(z[0]) for z in q] for q in A.I]
    for M in group:
        det = M[0][0]*M[1][1] - M[0][1]*M[1][0]; img = [[K.add([M[r][0]*c for c in p[0]], [M[r][1]*c for c in p[1]]) for r in (0, 1)] for p in X]
        for j in range(n):
            keep = True; gap = Fr(0)
            for i in range(n):
                y = [K.add(img[i][r], X[j][r]) for r in (0, 1)]; iv = [K.iv(z) for z in y]; found = False; near = None
                for k in range(n):
                    d = [m.isub(iv[r], A.I[k][r]) for r in (0, 1)]; g = max(m.off(d[0]), m.off(d[1])); near = g if near is None else min(near, g)
                    if g == 0:
                        e = [K.add(y[r], X[k][r], -1) for r in (0, 1)]
                        for r in (0, 1): e[r][0] -= round((d[r][0] + d[r][1])/2)
                        found = not any(e[0]) and not any(e[1]); break
                if not found: keep = False; gap = max(gap, near)
            if keep: full += 1; mir += det == -1
            else:
                assert gap > 0, 'neither accepted nor refused'
                if det == -1: least = gap if least is None else min(least, gap)
    return full, mir, least
bad = 0
for kind, group, small in (('sq', SQ, 'square_5_16'), ('tri', TRI, 'triangular_2_15')):
    for n, (sizes, image) in TABLE[kind].items():
        folder = small if n < 17 else 'larger/' + kind; m = load(folder); C = json.load(open(os.path.join(H, folder, 'exact', 'cert', f'n{n}.json'))); r = [count(m, m.Packing(e, n), group) for e in C['packings']]
        ok = sorted(x[0] for x in r) == sizes and all((x[1] > 0) == (image == 'same') for x in r); bad += not ok
        print(kind, n, 'symmetries', [x[0] for x in r], 'with det -1:', [x[1] for x in r], 'gap', [f'{float(x[2]):.4f}' if x[2] is not None else '-' for x in r] if image == 'differs' else '', 'as in the table' if ok else 'NOT AS IN THE TABLE', flush=True)
print('ALL AS IN THE TABLES' if not bad else 'SOMETHING DIFFERS'); sys.exit(bool(bad))
