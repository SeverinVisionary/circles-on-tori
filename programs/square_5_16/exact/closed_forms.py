#!/usr/bin/env python3
"""closed_forms.py [N ...]: the closed forms and minimal polynomials of m, compared with the polynomials of m^2 in the certificates (sympy, exact)."""
import sys, json, os, sympy as sp
x = sp.Symbol('x'); r = sp.sqrt
CF = {5: 1/r(5), 8: (r(3)-1)/2, 9: 1/r(5+2*r(3)), 10: 1/r(10), 11: (2+r(3)-r(1+4*r(3)))/3, 12: r(13)/12, 15: r(17)/15, 16: (r(6)-r(2))/4}
for n in map(int, sys.argv[1:] or [5, 6, 8, 9, 10, 11, 12, 13, 14, 15, 16]):
    e0 = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cert', f'n{n}.json')))['packings'][0]; q = e0['m2poly']; t0 = sum(sp.Rational(z) for z in e0['t'])/2; v = sum(sp.Rational(c)*t0**k for k, c in enumerate(e0['m2']))
    p = sp.Poly(q[::-1], x); irr = len(sp.factor_list(p)[1]) == 1 and sp.factor_list(p)[1][0][1] == 1; e = sp.Poly(p.as_expr().subs(x, x**2), x); fs = [f for f, k in sp.factor_list(e)[1]]
    al = [z for z in p.nroots(n=40) if z.is_real]; m2 = [z for z in al if abs(z-v) < 1e-20]; assert len(m2) == 1; m = sp.sqrt(m2[0]); f = [g for g in fs if abs(sp.N(g.as_expr().subs(x, m), 40)) < 1e-25]; assert len(f) == 1
    s = f'N={n}: m = {sp.N(m, 30)}; m^2 has the {"irreducible" if irr else "REDUCIBLE"} polynomial {p.as_expr()}; m has minimal polynomial {f[0].as_expr()}; real roots of the first polynomial: {[str(sp.N(z, 8)) for z in al]}'
    if n in CF: ok = sp.Poly(sp.minimal_polynomial(CF[n], x), x) == f[0] or sp.Poly(-sp.minimal_polynomial(CF[n], x), x) == f[0]; s += f'; closed form {CF[n]}: same minimal polynomial {ok}, difference {sp.N(CF[n]-m, 3) if abs(sp.N(CF[n]-m, 30)) > 1e-28 else 0}'
    print(s)
