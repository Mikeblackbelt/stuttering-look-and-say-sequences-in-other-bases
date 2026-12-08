"""Second, independent derivation of the growth-rate polynomials (cluster job).

Differences from bases.py: uses the FINER splitting (cut after 0 and after 2), so a different
element set and matrix, and FLINT's exact characteristic polynomial instead of the numpy
multi-modular code. Compares the large factor with the one stored in base<b>.json.
Also: cycles of the first-element and last-element maps on Comes's elements.
usage: second_impl.py b [b ...]"""
import sys, os, json, itertools, time
from flint import fmpz_mat, fmpz_poly

CAP = 160
# CUTS=all in the environment tries cuts after every nonzero digit, not only after 2.
ALL_DIGITS = os.environ.get('CUTS') == 'all'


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


def split0(s):
    parts, start = [], 0
    i = s.find(0)
    while i != -1 and i < len(s) - 1:
        if s[i + 1] != 0:
            parts.append(s[start:i + 1])
            start = i + 1
        i = s.find(0, i + 1)
    parts.append(s[start:])
    return parts


_memo = {}


def avoids2(W, exact, b, steps, c=2):
    """W is the first CAP digits of the remainder R; exact says whether W is all of R.
    Only this window is passed in: copying the whole remainder for every candidate cut made
    the atom builder quadratic in the string length."""
    key = (c, W, exact)
    if key in _memo:
        return _memo[key]
    s, ok = W, True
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
        s = b''.join(digits(n, b) * n + bytes([d]) for d, n in runs)
        if len(s) > CAP:
            s, exact = s[:CAP], False
    _memo[key] = ok
    return ok


def atomize(s, b, steps):
    cuts = []
    for c in ((0,) + tuple(range(1, b)) if ALL_DIGITS else (0, 2)):
        i = s.find(c)
        while i != -1 and i < len(s) - 1:
            if s[i + 1] != c and (c == 0 or avoids2(s[i + 1:i + 1 + CAP], len(s) - i - 1 <= CAP, b, steps, c)):
                cuts.append(i + 1)
            i = s.find(c, i + 1)
    cuts.sort()
    parts, start = [], 0
    for i in cuts:
        parts.append(s[start:i])
        start = i
    parts.append(s[start:])
    return parts


def closure(b, cutter):
    seed = bytes([1, 0])
    idx, order, decay = {seed: 0}, [seed], []
    k = 0
    while k < len(order):
        row = []
        for q in cutter(stutter(order[k], b)):
            if q not in idx:
                idx[q] = len(order)
                order.append(q)
            row.append(idx[q])
        decay.append(row)
        k += 1
    return order, decay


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


def main(b):
    t0 = time.time()
    _memo.clear()
    steps = 6 * b + 20
    # Comes elements: cycles of the first/last maps
    order, decay = closure(b, split0)
    print('cuts after', 'every digit' if ALL_DIGITS else '0 and 2', flush=True)
    print('base', b, 'Comes elements', len(order), 'first-element cycles', cycles([r[0] for r in decay]),
          'last-element cycles', cycles([r[-1] for r in decay]), '(2(b-2) = %d)' % (2 * (b - 2)), flush=True)
    # hypothesis of Theorem 4.4: A and W(F_n) are common elements
    idx = {e: i for i, e in enumerate(order)}
    Ap = b''.join(bytes([d]) * (d + 1) for d in range(b - 1, 0, -1))
    F, i = [], 0
    for _ in range(max(2 * (b - 2), 1)):
        F.append(i)
        i = decay[i][0]
    print('  F returns to 10 after 2(b-2) steps:', i == 0, ' A common:', Ap + bytes([0]) in idx,
          ' W(F_n) common:', sum(Ap + bytes([2]) + order[j] in idx for j in F), 'of', len(F), flush=True)
    del order, decay, idx
    # atoms
    order, decay = closure(b, lambda s: atomize(s, b, steps))
    n = len(order)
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
    print('  atoms', n, 'longest', max(map(len, order)), 'final digits', sorted(set(a[-1] for a in order)), 'pairs', len(pairs),
          'splitting proved valid:', valid, ' (%.0fs)' % (time.time() - t0), flush=True)
    rows = [[0] * n for _ in range(n)]
    for j, row in enumerate(decay):
        for i in row:
            rows[i][j] += 1
    del order
    chi = fmpz_mat(rows).charpoly()
    co = [int(c) for c in chi.coeffs()]
    z = 0
    while co[z] == 0:
        z += 1
    rest = fmpz_poly(co[z:])
    cyc = []
    for m in range(1, 200):
        c = fmpz_poly.cyclotomic(m)
        while rest.degree() >= c.degree():
            q, r = divmod(rest, c)
            if r != 0:
                break
            rest = q
            cyc.append(m)
    stored = json.load(open('base%d.json' % b))['factor']
    same = [int(c) for c in rest.coeffs()] == stored
    print('  charpoly (FLINT) = x^%d * cyclotomic%s * (degree %d);  large factor equals stored one: %s  (%.0fs)'
          % (z, cyc, rest.degree(), same, time.time() - t0), flush=True)


if __name__ == '__main__':
    for a in sys.argv[1:]:
        main(int(a))
