"""Check the claimed reduction for base b:
  - cycles of the first-element map on Comes elements;
  - the map (Comes elements -> atom counts) and the decay action on its kernel;
  - pairs of atoms equal up to final digit and the cycles of the last-atom map on them.
usage: reduction_check.py b [b ...]"""
import sys
from collections import Counter
from sympy import Matrix, symbols, factor_list, Poly
from bases import elements
import atoms as AT

x = symbols('x')


def cycles(nxt):
    seen, out = {}, []
    for s in range(len(nxt)):
        path, u = [], s
        while u not in seen:
            seen[u] = s
            path.append(u)
            u = nxt[u]
        if seen[u] == s and u in path:
            out.append(len(path) - path.index(u))
    return sorted(out)


def fac(expr):
    c, fs = factor_list(expr)
    return ' * '.join('(%s)^%d' % (f, e) if e > 1 else '(%s)' % f for f, e in fs if Poly(f, x).degree() < 40) \
        + ''.join('  [+ factor of degree %d]' % Poly(f, x).degree() for f, e in fs if Poly(f, x).degree() >= 40)


for a in sys.argv[1:]:
    b = int(a)
    order, decay = elements(b)
    n = len(order)
    print('base', b, 'elements', n)
    print('  first-element map: cycle lengths', cycles([r[0] for r in decay]))
    aorder, adecay = AT.main(b, set(range(1, b)))
    aidx = {s: i for i, s in enumerate(aorder)}
    steps = 6 * b + 20
    # each Comes element as a multiset of atoms
    cols = []
    missing = 0
    for e in order:
        parts = AT.atomize(e, b, steps, set(range(1, b)))
        col = [0] * len(aorder)
        for q in parts:
            if q in aidx:
                col[aidx[q]] += 1
            else:
                missing += 1
        cols.append(col)
    print('  atoms of Comes elements not in the atom closure:', missing)
    P = Matrix(cols).T  # atoms x elements
    D = Matrix.zeros(n, n)
    for j, row in enumerate(decay):
        for i in row:
            D[i, j] += 1
    DA = Matrix.zeros(len(aorder), len(aorder))
    for j, row in enumerate(adecay):
        for i in row:
            DA[i, j] += 1
    print('  equivariant (P D == DA P):', P * D == DA * P, ' rank P:', P.rank(), 'of', n)
    K = P.nullspace()
    if K:
        K = Matrix.hstack(*K)
        B = (K.T * K).inv() * K.T * (D * K)
        assert D * K == K * B
        print('  kernel dim', K.cols, ' charpoly on kernel:', fac(B.charpoly(x).as_expr()))
    # final-digit pairs among atoms
    body = {}
    for i, s in enumerate(aorder):
        body.setdefault(s[:-1], []).append(i)
    pairs = [v for v in body.values() if len(v) > 1]
    last = [r[-1] for r in adecay]
    print('  atom bodies with more than one final digit:', len(pairs),
          ' last-atom map cycle lengths (all atoms):', cycles(last))
