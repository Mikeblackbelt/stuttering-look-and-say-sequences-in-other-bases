"""Is the finer splitting the finest? (Question 6.)

For every atom s and every interior position i, write s = L R with L = s[:i]. Let c be the last
digit of L. Find the first step n at which R_n begins with c. Up to step n the junction digits
differ, so (LR)_m = L_m R_m for m <= n. At step n the last run c^{n1} of L_n and the first run
c^{n2} of R_n merge, and
    (LR)_{n+1} = ... [n1+n2]^{n1+n2} c ...     while     L_{n+1} R_{n+1} = ... [n1]^{n1} c [n2]^{n2} c ...
with identical text before and after. If these two middle pieces differ as strings, LR does not
split, and the position is certified as a non-split. Positions where no such n is found, or where
the bounded simulation cannot decide, are counted separately.

Atoms are built with cuts tried after every nonzero digit (run with CUTS=all).
usage: CUTS=all finest.py b [b ...]"""
import sys, time, itertools
import second_impl as S

CAP = S.CAP
TAIL = 64
BIG = 30000
_hit, _tail = {}, {}


def first_hit(R, exact, c, b, steps, cap=CAP):
    """(n, n2): first n with R_n beginning with c and the length n2 of that first run;
    (None, 0) if no hit within `steps`; (-1, 0) if the bounded simulation cannot decide."""
    key = (c, R, exact, cap)
    if key in _hit:
        return _hit[key]
    s, res = R, (None, 0)
    for n in range(steps + 1):
        runs = [(d, sum(1 for _ in g)) for d, g in itertools.groupby(s)]
        if not exact:
            runs.pop()                      # the last run of a truncated prefix may be incomplete
        if not runs:
            res = (-1, 0)
            break
        if runs[0][0] == c:
            res = (n, runs[0][1])
            break
        s = b''.join(S.digits(k, b) * k + bytes([d]) for d, k in runs)
        if len(s) > cap:
            s, exact = s[:cap], False
    _hit[key] = res
    return res


def last_run(L, exact, n, b, tail=TAIL):
    """Length of the last run of L_n, or -1 if a bounded suffix cannot decide."""
    key = (L, exact, tail)
    seq = _tail.setdefault(key, {'s': L, 'exact': exact, 'runs': []})
    while len(seq['runs']) <= n:
        runs = [(d, sum(1 for _ in g)) for d, g in itertools.groupby(seq['s'])]
        if not seq['exact']:
            runs.pop(0)                     # the first run of a truncated suffix may be incomplete
        if not runs:
            seq['runs'].append(-1)
            continue
        seq['runs'].append(runs[-1][1] if (seq['exact'] or len(runs) > 1) else -1)
        s = b''.join(S.digits(k, b) * k + bytes([d]) for d, k in runs)
        if len(s) > tail:
            s, seq['exact'] = s[-tail:], False
        seq['s'] = s
    return seq['runs'][n]


def main(b):
    t0 = time.time()
    S._memo.clear(); _hit.clear(); _tail.clear()
    steps = 6 * b + 20
    order, decay = S.closure(b, lambda s: S.atomize(s, b, steps))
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
    print('base', b, 'cuts after every digit: atoms', len(order), 'pairs', len(pairs), 'longest', max(map(len, order)),
          'final digits', sorted(set(a[-1] for a in order)),
          'valid:', all(order[x][-1] != order[y][0] for x, y in pairs), ' (%.0fs)' % (time.time() - t0), flush=True)
    total = certified = no_hit = undecided = same = retried = 0
    worst = 0
    for s in order:
        for i in range(1, len(s)):
            total += 1
            c = s[i - 1]
            for cap, tail in ((CAP, TAIL), (BIG, BIG)):     # retry with a long window if undecided
                n, n2 = first_hit(s[i:i + cap], len(s) - i <= cap, c, b, steps, cap)
                n1 = last_run(s[max(0, i - tail):i], i <= tail, n, b, tail) if n is not None and n >= 0 else -1
                if n is None or (n >= 0 and n1 >= 0):
                    break
                retried += cap == CAP
                if cap == BIG:
                    _hit.pop((c, s[i:i + cap], len(s) - i <= cap, cap), None)   # keep the memo small
                    _tail.pop((s[max(0, i - tail):i], i <= tail, tail), None)
            if n is None:
                no_hit += 1
                continue
            if n < 0 or n1 < 0:
                undecided += 1
                continue
            merged = S.digits(n1 + n2, b) * (n1 + n2) + bytes([c])
            apart = S.digits(n1, b) * n1 + bytes([c]) + S.digits(n2, b) * n2 + bytes([c])
            if merged != apart:
                certified += 1
                worst = max(worst, n)
            else:
                same += 1
    print('base', b, 'atoms', len(order), 'interior positions', total, 'certified non-splits', certified,
          '(latest failure at step %d)' % worst, '| no hit within %d steps:' % steps, no_hit,
          '| needed the long window:', retried, '| undecided:', undecided, '| merged == apart:', same,
          '| finest:', total == certified, ' (%.0fs)' % (time.time() - t0), flush=True)


if __name__ == '__main__':
    assert S.ALL_DIGITS, 'run with CUTS=all'
    for a in sys.argv[1:]:
        main(int(a))
