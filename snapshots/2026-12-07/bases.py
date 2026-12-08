"""Stuttering look-and-say (Comes, arXiv:2206.11991) in base b: common elements, decay matrix,
exact characteristic polynomial (multi-modular + CRT), and the growth-rate factor.
usage: bases.py b [b ...]      writes base<b>.json  (matrix size, charpoly factor data)"""
import sys, json, itertools
import numpy as np
from dcheck_lib import charpoly_mod


def digits(n, b):
    out = []
    while n:
        out.append(n % b)
        n //= b
    return bytes(out[::-1])


def stutter(s, b):
    out = []
    for d, g in itertools.groupby(s):
        n = sum(1 for _ in g)
        out.append(digits(n, b) * n)
        out.append(bytes([d]))
    return b''.join(out)


def split(s):
    """split after every 0 that is followed by a nonzero digit"""
    parts, start = [], 0
    for i in range(len(s) - 1):
        if s[i] == 0 and s[i + 1] != 0:
            parts.append(s[start:i + 1])
            start = i + 1
    parts.append(s[start:])
    return parts


def elements(b):
    idx = {bytes([1, 0]): 0}
    order = [bytes([1, 0])]
    decay = []
    k = 0
    while k < len(order):
        parts = split(stutter(order[k], b))
        row = []
        for q in parts:
            if q not in idx:
                idx[q] = len(order)
                order.append(q)
            row.append(idx[q])
        decay.append(row)
        k += 1
    return order, decay


PRIMES = [1000003, 999983, 999979, 999961, 999959, 999953, 999931, 999917, 999907, 999883,
          999863, 999853, 999809, 999773, 999769, 999763, 999749, 999727, 999721, 999683,
          999671, 999667, 999653, 999631, 999623, 999613, 999611, 999599, 999563, 999553]


def crt_charpoly(D):
    n = D.shape[0]
    M, cur, stable = 1, [0] * (n + 1), 0
    for p in PRIMES:
        chi = [int(c) for c in charpoly_mod(D, p)]
        new = []
        inv = pow(M % p, p - 2, p)
        for c0, c1 in zip(cur, chi):
            t = ((c1 - c0) * inv) % p
            new.append(c0 + M * t)
        M *= p
        new = [c - M if c > M // 2 else c for c in new]
        stable = stable + 1 if new == cur else 0
        cur = new
        if stable >= 2:
            return cur
    raise SystemExit('CRT did not stabilise')


def divide_exact(a, d):
    """a / d over Z (ascending lists, d monic); None if not exact."""
    a = a[:]
    n = len(d) - 1
    q = [0] * (len(a) - n)
    for i in range(len(a) - 1, n - 1, -1):
        c = a[i]
        q[i - n] = c
        if c:
            for j in range(n + 1):
                a[i - n + j] -= c * d[j]
    return q if not any(a) else None


def cyclotomic(m):
    from sympy import cyclotomic_poly, Poly, symbols
    x = symbols('x')
    return [int(c) for c in Poly(cyclotomic_poly(m, x), x).all_coeffs()[::-1]]


def main(b):
    order, decay = elements(b)
    n = len(order)
    D = np.zeros((n, n), dtype=np.int64)
    for j, row in enumerate(decay):
        for i in row:
            D[i, j] += 1
    print('base', b, 'elements', n, 'longest', max(len(e) for e in order), 'max entry', int(D.max()),
          flush=True)
    chi = crt_charpoly(D)
    z = 0
    while chi[z] == 0:
        z += 1
    rest = chi[z:]
    cyc = []
    if len(rest) > 1:
        for m in range(1, 200):
            c = cyclotomic(m)
            while len(rest) > len(c) - 1:
                q = divide_exact(rest, c)
                if q is None:
                    break
                rest = q
                cyc.append(m)
    print('  charpoly = x^%d * cyclotomic%s * (degree %d)' % (z, cyc, len(rest) - 1), flush=True)
    json.dump({'base': b, 'elements': n, 'x_power': z, 'cyclotomic': cyc, 'factor': rest},
              open('base%d.json' % b, 'w'))


if __name__ == '__main__':
    for a in sys.argv[1:]:
        main(int(a))
