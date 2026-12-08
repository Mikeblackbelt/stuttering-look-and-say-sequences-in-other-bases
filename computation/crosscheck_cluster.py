"""Cluster version of crosscheck.py: re-factor every polynomial at every certificate prime with
python-flint if available, else sympy, and compare with the stored patterns.
usage: crosscheck_cluster.py b [b ...]"""
import sys, json

try:
    from flint import nmod_poly

    def degrees(P, p):
        c, fs = nmod_poly([x % p for x in P], p).factor()
        return sorted(g.degree() for g, e in fs for _ in range(e)), all(e == 1 for _, e in fs)
    ENGINE = 'python-flint'
except ImportError:
    from sympy import Poly, symbols
    _x = symbols('x')

    def degrees(P, p):
        c, fs = Poly(P[::-1], _x, modulus=p).factor_list()
        return sorted(g.degree() for g, e in fs for _ in range(e)), all(e == 1 for _, e in fs)
    ENGINE = 'sympy'

print('engine:', ENGINE, flush=True)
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
        got, sqfree = degrees(P, p)
        good = got == pat and sqfree
        ok &= good
        print('base', a, 'degree', len(P) - 1, 'p =', p, 'match:', good, flush=True)
    print('base', a, 'ALL MATCH' if ok else 'MISMATCH', flush=True)
