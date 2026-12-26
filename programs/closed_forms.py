"""closed_forms.py: the exact values in Tables 1 and 2 of the paper are the least distances of the stored packings.  Python 3, standard library, whole numbers and fractions only.
For every packing the certificate gives m^2 as a polynomial in t, where t is the root of an integer polynomial p in a short interval.  Shown here:
  - p has exactly one root in the interval (Sturm);
  - where the table gives a formula: its square y satisfies a(y) = 0 exactly, where a is the polynomial of m^2 in the certificate, a has one root in a short interval, and y and m^2 both lie in it;
  - where the table gives a polynomial: it is that polynomial, and the root is its smallest positive one (Sturm on (0, interval)).
The table T below was typed in by hand from the paper; it holds the squares of the formulas."""
import json, os, sys
from fractions import Fraction as F
from math import isqrt
H = os.path.dirname(os.path.abspath(__file__))
def ev(p, x): return sum((c*x**0 if i == 0 else c*x**i for i, c in enumerate(p)), 0*x)                 # p[0] + p[1] x + ...
def trim(p):
    while p and p[-1] == 0: p = p[:-1]
    return p
def rem(a, b):
    a = trim(list(a))
    while len(a) >= len(b):
        k = a[-1]/b[-1]; d = len(a)-len(b); a = trim([x-(k*b[i-d] if i >= d else 0) for i, x in enumerate(a)][:-1])
    return a
def roots(p, lo, hi):
    """number of different real roots in (lo, hi]"""
    s = [trim([F(c) for c in p])]; s.append(trim([i*c for i, c in enumerate(s[0])][1:]))
    while s[-1]: s.append([-c for c in rem(s[-2], s[-1])])
    def ch(x): v = [w for w in (ev(q, x) for q in s if q) if w]; return sum((a > 0) != (b > 0) for a, b in zip(v, v[1:]))
    return ch(F(lo))-ch(F(hi))
class E:
    """a + b*sqrt(d), where a, b, d are fractions or again numbers of this kind; exact"""
    def __init__(s, a, b, d): s.a, s.b, s.d = a, b, d
    def c(s, o): return o if isinstance(o, E) and o.d is s.d else E(o, 0*s.b, s.d)
    def __add__(s, o): o = s.c(o); return E(s.a+o.a, s.b+o.b, s.d)
    def __mul__(s, o): o = s.c(o); return E(s.a*o.a+s.b*o.b*s.d, s.a*o.b+s.b*o.a, s.d)
    __radd__, __rmul__ = __add__, __mul__
    def __neg__(s): return E(-s.a, -s.b, s.d)
    def __sub__(s, o): return s+(-o)
    def __rsub__(s, o): return -s+o
    def __pow__(s, n): r = E(0*s.a+1, 0*s.b, s.d); [r := r*s for _ in range(n)]; return r
    def zero(s): return all(x.zero() if isinstance(x, E) else x == 0 for x in (s.a, s.b))
def sq(lo, hi, n=10**45): return F(isqrt(int(lo*n*n)), n), F(isqrt(int(hi*n*n)+1)+1, n)
def iv(x):
    """interval that contains x"""
    if not isinstance(x, E): return F(x), F(x)
    a, b, r = iv(x.a), iv(x.b), sq(*iv(x.d)); w = [p*q for p in b for q in r]; return a[0]+min(w), a[1]+max(w)
R3, R33 = F(3), F(33); r3 = E(F(0), F(1), R3); r33 = E(F(0), F(1), R33); W = 1+4*r3; w = E(E(F(0), F(0), R3), E(F(1), F(0), R3), W)
inv = lambda e: E(e.a/(e.a**2-e.b**2*e.d), -e.b/(e.a**2-e.b**2*e.d), e.d)
u = -w+(2+r3); T = {('sq', 9): inv(5+2*r3), ('sq', 10): F(1, 10), ('sq', 11): u*u*F(1, 9), ('sq', 12): F(13, 144), ('sq', 13): [9, -180, 942, -1572, 433], ('sq', 14): [1, -4, -116, -144, 1296],
     ('sq', 15): F(17, 225), ('sq', 16): (2-r3)*F(1, 4), ('sq', 17): [9, -216, 1194, -1584, 853], ('sq', 18): inv(10+4*r3), ('tri', 8): F(1, 9), ('tri', 10): 2-r33*F(1, 3), ('tri', 11): F(1, 12),
     ('tri', 14): (10-r33)*F(1, 67), ('tri', 15): F(1, 16), ('tri', 17): [1, -37, 421, -1449, -1107, 3528, 7731], ('tri', 18): F(1, 19), ('tri', 20): F(1, 21)}
# (sqrt 6 - sqrt 2)^2 / 16 = (2 - sqrt 3) / 4 and sqrt(11/3) = sqrt(33) / 3
bad = 0; seen = 0
for (k, n), y in T.items():
    G = os.path.join(H, 'larger', k) if (k, n) in (('sq', 17), ('sq', 18), ('tri', 17), ('tri', 18), ('tri', 20)) else os.path.join(H, 'square_5_16' if k == 'sq' else 'triangular_2_15')
    for c in json.load(open(f'{G}/exact/cert/n{n}.json'))['packings']:
        p, (lo, hi), m2, a = c['p'], map(F, c['t']), [F(x) for x in c['m2']], c['m2poly']; one = len(p) == 2 or roots(p, lo, hi) == 1 or ev(p, lo) == 0
        A = [F(0)]                                                   # interval for m^2 = m2(t): Horner with intervals
        z = (F(0), F(0))
        for q in reversed(m2): t = [r*s for r in z for s in (lo, hi)]; z = (min(t)+q, max(t)+q)
        e = F(1, 10**20); z = (z[0]-e, z[1]+e); uniq = roots(a, *z) == 1
        if isinstance(y, list): ok = one and uniq and (a == y or a == [-x for x in y]) and roots(y, 0, z[0]) == 0; s = 'smallest positive root of the polynomial'
        else: v = ev(a, y) if isinstance(y, E) else ev(a, y); i = iv(y); ok = one and uniq and (v.zero() if isinstance(v, E) else v == 0) and z[0] < i[0] and i[1] < z[1]; s = 'formula exact'
        print(k, n, s if ok else 'FAILED'); bad += not ok; seen += 1
bad += seen != 20                                                    # eighteen cases, three packings for 16 on the square torus
print('ALL OK' if not bad else f'{bad} FAILED'); sys.exit(bool(bad))
