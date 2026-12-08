"""Re-factor every polynomial at every prime used in its S_n certificate with sympy and compare
with the stored degree patterns.   usage: crosscheck.py b [b ...]"""
import sys, json
from sympy import Poly, symbols

x = symbols('x')
for a in sys.argv[1:]:
    data = json.load(open('base%s.json' % a))
    P, cert = data['factor'], data['certificate']
    want = {}
    for p, pat in cert['irreducible']:
        want[p] = pat
    for v in cert['blocks'].values():
        want[v[0]] = v[1]
    want[cert['jordan'][0]] = cert['jordan'][2]
    want[cert['odd'][0]] = cert['odd'][1]
    ok = True
    for p, pat in sorted(want.items()):
        c, fs = Poly(P[::-1], x, modulus=p).factor_list()
        got = sorted(g.degree() for g, e in fs for _ in range(e))
        good = got == pat and all(e == 1 for _, e in fs)
        ok &= good
        print('base', a, 'degree', len(P) - 1, 'p =', p, 'match:', good, flush=True)
    print('base', a, 'ALL MATCH' if ok else 'MISMATCH', flush=True)
