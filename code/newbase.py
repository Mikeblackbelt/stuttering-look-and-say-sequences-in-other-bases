"""Full pipeline for one new base (cluster job), FLINT only.

1. Comes's common elements, decay matrix D_b, exact characteristic polynomial; strip x^k and
   cyclotomic factors; the rest is the candidate p_b.
2. Cycles of the first-element map; hypothesis of Theorem 4.4 (A and W(F_n) common).
3. Atom system (cuts after 0 and 2, validity proved by the pair closure), its characteristic
   polynomial; the large factor must equal the one from step 1.
4. Dedekind/Jordan certificate for S_n from factor patterns modulo primes below PMAX.
Writes new_base<b>.json (same layout as bases.py + galois.py).
usage: newbase.py b [b ...]"""
import sys, os, json, time
from flint import fmpz_mat, fmpz_poly, nmod_poly
import second_impl as S

PMAX = 400


def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def subset_sums(degs):
    s = {0}
    for d in degs:
        s |= {x + d for x in s}
    return s


def block_possible(cyc, d):
    """Could a permutation with cycle lengths `cyc` preserve a system of blocks of size d?"""
    cyc = sorted(cyc, reverse=True)

    def rec(rem):
        if not rem:
            return True
        L, rest = rem[0], rem[1:]
        for t in divisors(L):
            target = t * d - L
            if target < 0:
                continue
            cand = [i for i, c in enumerate(rest) if c % t == 0]

            def choose(k, need, used):
                if need == 0:
                    return rec([c for i, c in enumerate(rest) if i not in used])
                if k == len(cand):
                    return False
                c = rest[cand[k]]
                if c <= need and choose(k + 1, need - c, used | {cand[k]}):
                    return True
                return choose(k + 1, need, used)

            if choose(0, target, frozenset()):
                return True
        return False

    return rec(cyc)


def split_charpoly(decay, n):
    rows = [[0] * n for _ in range(n)]
    for j, row in enumerate(decay):
        for i in row:
            rows[i][j] += 1
    co = [int(c) for c in fmpz_mat(rows).charpoly().coeffs()]
    z = 0
    while co[z] == 0:
        z += 1
    rest = fmpz_poly(co[z:])
    cyc = []
    for m in range(1, 400):
        c = fmpz_poly.cyclotomic(m)
        while rest.degree() >= c.degree():
            q, r = divmod(rest, c)
            if r != 0:
                break
            rest = q
            cyc.append(m)
    return z, cyc, [int(c) for c in rest.coeffs()]


def certificate(P):
    n = len(P) - 1
    sums = set(range(n + 1))
    irr = []
    blocks = {d: None for d in divisors(n) if 1 < d < n}
    jordan = odd = None
    for p in range(2, PMAX):
        if not is_prime(p):
            continue
        c, fs = nmod_poly([x % p for x in P], p).factor()
        if any(e != 1 for _, e in fs):
            continue
        pat = sorted(g.degree() for g, _ in fs)
        s = subset_sums(pat)
        if not sums <= s:
            sums &= s
            irr.append((p, pat))
        for d in blocks:
            if blocks[d] is None and not block_possible(pat, d):
                blocks[d] = (p, pat)
        if jordan is None:
            for l in sorted(set(pat)):
                if is_prime(l) and l <= n - 3 and sum(1 for c in pat if c % l == 0) == 1:
                    jordan = (p, l, pat)
                    break
        if odd is None and sum(1 for c in pat if c % 2 == 0) % 2 == 1:
            odd = (p, pat)
        if sums == {0, n} and all(blocks.values()) and jordan and odd:
            break
    ok = bool(sums == {0, n} and all(blocks.values()) and jordan and odd)
    return {'S_n': ok, 'irreducible': irr, 'blocks': {str(k): v for k, v in blocks.items()},
            'jordan': jordan, 'odd': odd}


def main(b):
    t0 = time.time()
    S._memo.clear()
    steps = 6 * b + 20
    order, decay = S.closure(b, S.split0)
    n = len(order)
    idx = {e: i for i, e in enumerate(order)}
    Ap = b''.join(bytes([d]) * (d + 1) for d in range(b - 1, 0, -1))
    F, i = [], 0
    for _ in range(2 * (b - 2)):
        F.append(i)
        i = decay[i][0]
    hyp = i == 0 and Ap + bytes([0]) in idx and all(Ap + bytes([2]) + order[j] in idx for j in F)
    print('base', b, 'elements', n, 'first-element cycles', S.cycles([r[0] for r in decay]),
          'last-element cycles', S.cycles([r[-1] for r in decay]), 'Theorem 4.4 hypothesis:', hyp,
          ' (%.0fs)' % (time.time() - t0), flush=True)
    del idx
    z, cyc, P = split_charpoly(decay, n)
    exact = sorted(cyc) == divisors(2 * (b - 2))
    print('  charpoly = x^%d * cyclotomic%s * (degree %d), p(0) = %d; cyclotomic part is exactly x^%d - 1: %s  (%.0fs)'
          % (z, cyc, len(P) - 1, P[0], 2 * (b - 2), exact, time.time() - t0), flush=True)
    del order, decay
    aorder, adecay = S.closure(b, lambda s: S.atomize(s, b, steps))
    m = len(aorder)
    pairs = set()
    for row in adecay:
        pairs.update(zip(row, row[1:]))
    todo = list(pairs)
    while todo:
        x, y = todo.pop()
        nxt = (adecay[x][-1], adecay[y][0])
        if nxt not in pairs:
            pairs.add(nxt)
            todo.append(nxt)
    valid = all(aorder[x][-1] != aorder[y][0] for x, y in pairs)
    longest = max(map(len, aorder))
    ends = sorted(set(a[-1] for a in aorder))
    del aorder
    az, acyc, AP = split_charpoly(adecay, m)
    print('  atoms', m, 'pairs', len(pairs), 'longest', longest, 'final digits', ends, 'valid:', valid,
          '| atom charpoly = x^%d * cyclotomic%s * (degree %d); same large factor: %s  (%.0fs)'
          % (az, acyc, len(AP) - 1, AP == P, time.time() - t0), flush=True)
    cert = certificate(P)
    print('  certificate: S_n', cert['S_n'], '| irreducible via', [p for p, _ in cert['irreducible']],
          '| blocks via', sorted({v[0] for v in cert['blocks'].values() if v}),
          '| prime cycle', cert['jordan'][:2] if cert['jordan'] else None,
          '| odd at', cert['odd'][0] if cert['odd'] else None, ' (%.0fs)' % (time.time() - t0), flush=True)
    json.dump({'base': b, 'elements': n, 'x_power': z, 'cyclotomic': cyc, 'factor': P,
               'atoms': m, 'pairs': len(pairs), 'longest_atom': longest, 'atoms_valid': valid,
               'atom_x_power': az, 'atom_cyclotomic': acyc, 'atom_factor_equal': AP == P,
               'hypothesis_4_4': hyp, 'certificate': cert}, open('new_base%d.json' % b, 'w'))
    if os.path.exists('base%d.json' % b):          # known base: compare with the stored result
        old = json.load(open('base%d.json' % b))
        print('  agrees with stored base%d.json:' % b, old['factor'] == P and old['elements'] == n
              and old['x_power'] == z and sorted(old['cyclotomic']) == sorted(cyc), flush=True)


if __name__ == '__main__':
    for a in sys.argv[1:]:
        main(int(a))
