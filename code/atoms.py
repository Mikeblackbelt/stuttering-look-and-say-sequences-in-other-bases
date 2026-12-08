"""Finer splitting for stuttering look-and-say.

Conway-style fact: S = L R splits (S_n = L_n R_n for all n) iff the last digit c of L (which never
changes) is never the first digit of R_n. Comes uses only c = 0. Here we also cut after a digit
c != 0 whenever the first digits of the descendants of R avoid c (found by simulation, then
PROVED per base by a finite closure check on adjacent pairs).

usage: atoms.py b [b ...]"""
import sys, json, itertools
import numpy as np
from bases import stutter, crt_charpoly, divide_exact, cyclotomic

CAP = 160
_memo = {}


def avoids(R, c, b, steps):
    """heuristic: first digit of R_n != c for n = 0..steps (prefix simulation)."""
    key = (c, R[:CAP])
    if key in _memo:
        return _memo[key]
    s, exact = R[:CAP], len(R) <= CAP
    ok = True
    for _ in range(steps):
        if not s or s[0] == c:
            ok = False
            break
        runs = [(d, sum(1 for _ in g)) for d, g in itertools.groupby(s)]
        if not exact:
            runs.pop()
        if not runs:
            ok = False
            break
        out = []
        for d, n in runs:
            dg = []
            m = n
            while m:
                dg.append(m % b)
                m //= b
            out.append(bytes(dg[::-1]) * n)
            out.append(bytes([d]))
        s = b''.join(out)
        if len(s) > CAP:
            s, exact = s[:CAP], False
    _memo[key] = ok
    return ok


def atomize(s, b, steps, digits):
    parts, start = [], 0
    for i in range(1, len(s)):
        c = s[i - 1]
        if s[i] == c:
            continue
        if c == 0:
            cut = True
        elif c in digits:
            cut = avoids(s[i:], c, b, steps)
        else:
            cut = False
        if cut:
            parts.append(s[start:i])
            start = i
    parts.append(s[start:])
    return parts


def main(b, digits):
    _memo.clear()
    steps = 6 * b + 20
    seed = bytes([1, 0])
    idx, order, decay = {seed: 0}, [seed], []
    k = 0
    while k < len(order):
        row = []
        for q in atomize(stutter(order[k], b), b, steps, digits):
            if q not in idx:
                idx[q] = len(order)
                order.append(q)
            row.append(idx[q])
        decay.append(row)
        k += 1
    n = len(order)
    # rigorous check: every adjacent pair that can ever occur has different junction digits
    pairs = set()
    for row in decay:
        pairs.update(zip(row, row[1:]))
    todo = list(pairs)
    while todo:
        x, y = todo.pop()
        nxt = (decay[x][-1], decay[y][0])
        if nxt not in pairs:
            pairs.add(nxt)
            todo.append(nxt)
    valid = all(order[x][-1] != order[y][0] for x, y in pairs)
    ends = sorted(set(a[-1] for a in order))
    print('base', b, 'atoms', n, 'longest', max(map(len, order)), 'final digits used', ends,
          'pairs', len(pairs), 'splitting PROVED valid:', valid, flush=True)
    D = np.zeros((n, n), dtype=np.int64)
    for j, row in enumerate(decay):
        for i in row:
            D[i, j] += 1
    chi = crt_charpoly(D)
    z = 0
    while chi[z] == 0:
        z += 1
    rest = chi[z:]
    cyc = []
    for m in range(1, 200):
        c = cyclotomic(m)
        while len(rest) > len(c) - 1:
            q = divide_exact(rest, c)
            if q is None:
                break
            rest = q
            cyc.append(m)
    try:
        same = rest == json.load(open('base%d.json' % b))['factor']
    except FileNotFoundError:
        same = None
    print('  charpoly = x^%d * cyclotomic%s * (degree %d);  big factor equals the Comes-system one: %s'
          % (z, cyc, len(rest) - 1, same), flush=True)
    return order, decay


if __name__ == '__main__':
    for a in sys.argv[1:]:
        b = int(a)
        main(b, set(range(1, b)))
