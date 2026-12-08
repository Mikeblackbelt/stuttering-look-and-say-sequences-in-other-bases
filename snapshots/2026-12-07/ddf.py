"""Degree pattern of a monic integer polynomial mod small primes (numpy, F_p arithmetic).
usage: ddf.py poly.json p1 p2 ...     prints, per prime, the list of irreducible-factor degrees
(or 'not squarefree')."""
import sys, json
import numpy as np


def trim(a):
    n = len(a)
    while n > 0 and a[n - 1] == 0:
        n -= 1
    return a[:n]


def pmod(a, f, p):
    """a mod f, f monic, ascending int64 arrays."""
    a = a.copy() % p
    n = len(f) - 1
    for i in range(len(a) - 1, n - 1, -1):
        c = a[i]
        if c:
            a[i - n:i + 1] = (a[i - n:i + 1] - c * f) % p
    return trim(a[:n])


def pgcd(a, b, p):
    a, b = trim(a % p), trim(b % p)
    while len(b):
        inv = pow(int(b[-1]), p - 2, p)
        b = (b * inv) % p
        a, b = b, pmod(a, b, p)
    if len(a):
        a = (a * pow(int(a[-1]), p - 2, p)) % p
    return a


def pdiv(a, b, p):
    """exact quotient a / b, b monic."""
    a = a.copy() % p
    n = len(b) - 1
    q = np.zeros(len(a) - n, dtype=np.int64)
    for i in range(len(a) - 1, n - 1, -1):
        c = a[i]
        q[i - n] = c
        if c:
            a[i - n:i + 1] = (a[i - n:i + 1] - c * b) % p
    assert not a.any()
    return q


def pattern(P, p):
    f = np.array([c % p for c in P], dtype=np.int64)
    n = len(f) - 1
    df = trim(np.array([(k * int(f[k])) % p for k in range(1, n + 1)], dtype=np.int64))
    if len(df) == 0 or len(pgcd(f, df, p)) != 1:
        return None
    # Frobenius matrix: column i = x^(p*i) mod f
    F = np.zeros((n, n), dtype=np.int64)
    cur = np.zeros(n, dtype=np.int64)
    cur[0] = 1
    for i in range(n):
        F[:, i] = cur
        # multiply by x^p mod f: shift p times
        for _ in range(p):
            top = cur[n - 1]
            cur = np.roll(cur, 1)
            cur[0] = 0
            if top:
                cur = (cur - top * f[:n]) % p
    degs = []
    g = f.copy()
    h = np.zeros(n, dtype=np.int64)
    h[1] = 1  # x
    d = 0
    while len(g) - 1 >= 2 * (d + 1):
        d += 1
        h = (F @ h) % p  # x^(p^d) mod f
        t = h.copy()
        t[1] = (t[1] - 1) % p
        m = len(g) - 1
        c = pgcd(g, pmod(t, g, p) if m < n else t, p)
        k = len(c) - 1
        if k > 0:
            assert k % d == 0
            degs += [d] * (k // d)
            g = pdiv(g, c, p)
    if len(g) - 1 > 0:
        degs.append(len(g) - 1)
    assert sum(degs) == n
    return sorted(degs)


if __name__ == '__main__':
    P = json.load(open(sys.argv[1]))
    for a in sys.argv[2:]:
        p = int(a)
        print(p, pattern(P, p), flush=True)
