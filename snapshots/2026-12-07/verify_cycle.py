"""Direct string check of the mechanism behind the factor x^(2(b-2)) - 1.
For base b:  A = (b-1)^b (b-2)^(b-1) ... 2^3 1^2 0,   W(T) = A-without-final-0 + '2' + T,
F_0 = '10', F_(n+1) = first element of the decay of F_n.
Checks: decay(A) = b*[10] + [A];  F has period exactly 2(b-2);  first digit of F_n is never 2;
decay(W(F_n)) = b*[10] + [W(F_(n+1))] + (decay(F_n) minus its first element).
usage: verify_cycle.py bmin bmax [show]"""
import sys, itertools
from collections import Counter
from bases import stutter, split

DIG = '0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ'


def runs(s, k):
    out = []
    for d, g in itertools.groupby(s):
        out.append((d, sum(1 for _ in g)))
        if len(out) == k:
            break
    return out


def check(b, show=False):
    ten = bytes([1, 0])
    A0 = b''.join(bytes([d]) * (d + 1) for d in range(b - 1, 0, -1))
    A = A0 + bytes([0])
    ok = Counter(split(stutter(A, b))) == Counter({ten: b, A: 1})
    W = lambda T: A0 + bytes([2]) + T
    F, n, period = ten, 0, None
    lead_ok = True
    while True:
        parts = split(stutter(F, b))
        if F[0] == 2:
            ok = False
        got = Counter(split(stutter(W(F), b)))
        want = Counter(parts[1:]) + Counter({ten: b, W(parts[0]): 1})
        if got != want:
            ok = False
        r = runs(F, 5)
        if show:
            print('   F_%d  len %d  %s' % (n, len(F), ' '.join('%s^%d' % (DIG[d], m) for d, m in r)))
        # leading-run law: F_(2k-4) starts k^k, F_(2k-3) starts k^(k+1), for 3 <= k <= b-1
        if n >= 2:
            k = (n + 4) // 2
            if r[0] != (k, k + (n % 2)):
                lead_ok = False
        F = parts[0]
        n += 1
        if F == ten:
            period = n
            break
        if n > 4 * b:
            break
    print('base %2d  A reproduces & W identity: %s   period %s (2(b-2) = %d)   leading-run law: %s'
          % (b, ok, period, 2 * (b - 2), lead_ok), flush=True)


if __name__ == '__main__':
    for b in range(int(sys.argv[1]), int(sys.argv[2]) + 1):
        check(b, len(sys.argv) > 3)
