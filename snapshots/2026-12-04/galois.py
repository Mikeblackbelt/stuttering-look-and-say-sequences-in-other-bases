"""Dedekind-style certificate that a monic integer polynomial has Galois group S_n.
usage: galois.py base<b>.json [max prime]
Finds primes giving: irreducibility (subset sums), primitivity (no block system compatible
with some cycle type), a prime cycle of length <= n-3 (Jordan => contains A_n), and an odd
permutation."""
import sys, json
from math import gcd
from functools import reduce
from sympy import primerange, isprime, divisors
import ddf


def subset_sums(degs):
    s = {0}
    for d in degs:
        s |= {x + d for x in s}
    return s


def block_possible(cyc, d):
    """Could a permutation with cycle lengths `cyc` preserve a system of blocks of size d?
    Its cycles must group so that each group (one cycle of length t on blocks) has total t*d
    and all lengths divisible by t."""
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
                    left = [c for i, c in enumerate(rest) if i not in used]
                    return rec(left)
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


def main(path, pmax):
    data = json.load(open(path))
    P = data['factor']
    n = len(P) - 1
    assert P[-1] == 1
    print('base', data['base'], 'degree', n)
    sums = set(range(n + 1))
    irr = []
    blocks = {d: None for d in divisors(n) if 1 < d < n}
    jordan = odd = None
    for p in primerange(2, pmax):
        pat = ddf.pattern(P, p)
        if pat is None:
            continue
        s = subset_sums(pat)
        if not sums <= s:
            sums &= s
            irr.append((p, pat))
        for d in blocks:
            if blocks[d] is None and not block_possible(pat, d):
                blocks[d] = (p, pat)
        if jordan is None:
            for l in set(pat):
                if isprime(l) and l <= n - 3 and sum(1 for c in pat if c % l == 0) == 1:
                    jordan = (p, l, pat)
        if odd is None and sum(1 for c in pat if c % 2 == 0) % 2 == 1:
            odd = (p, pat)
        if sums == {0, n} and all(blocks.values()) and jordan and odd:
            break
    ok = sums == {0, n} and all(blocks.values()) and jordan and odd
    print('  irreducible:', sums == {0, n}, [q for q, _ in irr])
    for q, pat in irr:
        print('     ', q, pat)
    for d, w in blocks.items():
        print('  no blocks of size', d, ':', w)
    print('  prime cycle (p, length, pattern):', jordan)
    print('  odd permutation:', odd)
    print('  => Galois group S_%d' % n if ok else '  => NOT certified', flush=True)
    data['certificate'] = {'S_n': bool(ok), 'irreducible': irr, 'blocks': {str(k): v for k, v in blocks.items()},
                           'jordan': jordan, 'odd': odd}
    json.dump(data, open(path, 'w'))


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 300)
