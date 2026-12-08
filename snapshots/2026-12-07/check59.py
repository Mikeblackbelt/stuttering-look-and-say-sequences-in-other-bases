"""FLINT re-factorisation of p_10 at the four primes used in the paper's base-10 certificate."""
import json
import flint
from flint import nmod_poly

print('python-flint', flint.__version__, 'FLINT', getattr(flint, '__FLINT_VERSION__', '?'))
P = json.load(open('base10.json'))['factor']
want = {89: [1, 1, 413], 59: [10, 11, 12, 21, 38, 89, 234],
        2: [1, 7, 15, 19, 19, 95, 96, 163], 17: [2, 8, 187, 218]}
for p, pat in want.items():
    c, fs = nmod_poly([x % p for x in P], p).factor()
    got = sorted(g.degree() for g, e in fs for _ in range(e))
    print('p =', p, 'pattern', got, 'squarefree', all(e == 1 for _, e in fs), 'match', got == pat)
