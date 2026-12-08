"""Pure-Python helpers copied from newbase.py (no FLINT needed)."""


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
