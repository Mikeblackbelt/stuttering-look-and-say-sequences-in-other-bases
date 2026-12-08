"""Kernel computation of Remark 4.6 with exact FLINT linear algebra (cluster job).

For base b: P = (atoms x Comes elements) matrix sending an element to its multiset of atoms.
Checks P D = D_atoms P, computes ker P, the action B of the decay matrix D on it, and compares
the characteristic polynomial of B with  x^j * prod over cycles C of the first-element map of
(x^|C| - 1)/(x - 1).  Atoms use cuts after 0 and after 2 (as in second_impl.py).
usage: kernel_flint.py b [b ...]"""
import sys, time
from flint import fmpz_mat, fmpq_mat, fmpz_poly
import second_impl as S


def main(b):
    t0 = time.time()
    S._memo.clear()
    steps = 6 * b + 20
    order, decay = S.closure(b, S.split0)
    n = len(order)
    cyc = S.cycles([r[0] for r in decay])
    aorder, adecay = S.closure(b, lambda s: S.atomize(s, b, steps))
    m = len(aorder)
    aidx = {s: i for i, s in enumerate(aorder)}
    P = [[0] * n for _ in range(m)]
    missing = 0
    for j, e in enumerate(order):
        for q in S.atomize(e, b, steps):
            if q in aidx:
                P[aidx[q]][j] += 1
            else:
                missing += 1
    D = [[0] * n for _ in range(n)]
    for j, row in enumerate(decay):
        for i in row:
            D[i][j] += 1
    DA = [[0] * m for _ in range(m)]
    for j, row in enumerate(adecay):
        for i in row:
            DA[i][j] += 1
    P, D, DA = fmpz_mat(P), fmpz_mat(D), fmpz_mat(DA)
    X, k = P.nullspace()
    K = fmpz_mat([[int(X[i, j]) for j in range(k)] for i in range(n)]) if k else None
    print('base', b, 'elements', n, 'atoms', m, 'first-element cycles', cyc, 'atoms missing', missing,
          'equivariant', P * D == DA * P, 'rank P', n - k, 'kernel dim', k, flush=True)
    if not k:
        return
    Kq = fmpq_mat(K)
    Kt = Kq.transpose()
    B = (Kt * Kq).solve(Kt * fmpq_mat(D * K))
    assert fmpq_mat(D * K) == Kq * B, 'kernel not invariant'
    chi = B.charpoly()
    co = [c for c in chi.coeffs()]
    assert all(c.q == 1 for c in co), 'non-integer characteristic polynomial'
    co = [int(c.p) for c in co]
    z = 0
    while co[z] == 0:
        z += 1
    rest = fmpz_poly(co[z:])
    want = fmpz_poly([1])
    xm1 = fmpz_poly([-1, 1])
    for L in cyc:
        q, r = divmod(fmpz_poly([-1] + [0] * (L - 1) + [1]), xm1)
        want *= q
    print('  charpoly on kernel = x^%d * (degree %d);  equals product of (x^|C|-1)/(x-1): %s  (%.0fs)'
          % (z, rest.degree(), rest == want, time.time() - t0), flush=True)


if __name__ == '__main__':
    for a in sys.argv[1:]:
        main(int(a))
