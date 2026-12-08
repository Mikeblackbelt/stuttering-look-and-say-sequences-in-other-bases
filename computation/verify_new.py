"""Independent (non-FLINT) verification of a result written by newbase.py (cluster job, numpy only).

For base b, reads new_base<b>.json and
1. rebuilds Comes's elements with bases.py (separate closure code), computes the characteristic
   polynomial of the decay matrix by the numpy multi-modular method of bases.py, and compares it
   with x^k * (cyclotomic factors) * (stored factor);
2. recomputes every factor pattern of the certificate with ddf.py (own distinct-degree code);
3. re-derives conditions (i)-(iv) of Proposition 5.1 from those patterns.
usage: verify_new.py b [b ...]"""
import sys, json, time
import numpy as np
import bases, ddf
from newbase_checks import block_possible, subset_sums, is_prime, divisors


def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def cyclotomic(m, _cache={}):
    """Phi_m as an ascending integer list: (x^m - 1) divided by Phi_d for proper divisors d."""
    if m not in _cache:
        f = [-1] + [0] * (m - 1) + [1]
        for d in range(1, m):
            if m % d == 0:
                f = bases.divide_exact(f, cyclotomic(d))
        _cache[m] = f
    return _cache[m]


def main(b):
    t0 = time.time()
    data = json.load(open('new_base%d.json' % b))
    P, cert = data['factor'], data['certificate']
    n = len(P) - 1
    order, decay = bases.elements(b)
    N = len(order)
    D = np.zeros((N, N), dtype=np.int64)
    for j, row in enumerate(decay):
        for i in row:
            D[i, j] += 1
    chi = bases.crt_charpoly(D)
    want = P
    for m in data['cyclotomic']:
        want = pmul(want, cyclotomic(m))
    want = [0] * data['x_power'] + want
    print('base', b, 'elements', N, '(stored %d)' % data['elements'],
          '| numpy multi-modular charpoly equals x^k * cyclotomic * stored factor:', chi == want,
          ' (%.0fs)' % (time.time() - t0), flush=True)
    pats = {}
    for p, pat in cert['irreducible']:
        pats[p] = pat
    for v in cert['blocks'].values():
        pats[v[0]] = v[1]
    pats[cert['jordan'][0]] = cert['jordan'][2]
    pats[cert['odd'][0]] = cert['odd'][1]
    same = all(ddf.pattern(P, p) == pat for p, pat in pats.items())
    common = set(range(1, n))
    for p, pat in cert['irreducible']:
        common &= subset_sums(pat)
    prim = all(not block_possible(pats[cert['blocks'][str(d)][0]], d) for d in divisors(n) if 1 < d < n)
    jp, l, jpat = cert['jordan']
    jord = is_prime(l) and l <= n - 3 and jpat.count(l) == 1 and sum(1 for c in jpat if c % l == 0) == 1
    odd = sum(1 for c in cert['odd'][1] if c % 2 == 0) % 2 == 1
    print('  patterns at', sorted(pats), 'recomputed with ddf.py agree:', same, '| (i)', not common, '(ii)', prim,
          '(iii)', jord, '(iv)', odd, '=> S_%d:' % n, same and not common and prim and jord and odd,
          ' (%.0fs)' % (time.time() - t0), flush=True)


if __name__ == '__main__':
    for a in sys.argv[1:]:
        main(int(a))
