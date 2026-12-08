import numpy as np


def pmul(a, b, p):
    return np.convolve(a, b) % p


def charpoly_mod(D, p):
    n = D.shape[0]
    A = D.copy() % p
    for k in range(1, n - 1):  # Hessenberg by similarity
        piv = None
        for i in range(k, n):
            if A[i, k - 1]:
                piv = i; break
        if piv is None:
            continue
        if piv != k:
            A[[k, piv], :] = A[[piv, k], :]
            A[:, [k, piv]] = A[:, [piv, k]]
        inv = pow(int(A[k, k - 1]), p - 2, p)
        col = (A[k + 1:, k - 1] * inv) % p
        nz = np.nonzero(col)[0]
        if len(nz):
            A[k + 1:, :] = (A[k + 1:, :] - np.outer(col, A[k, :])) % p
            A[:, k] = (A[:, k] + A[:, k + 1:] @ col) % p
    # charpoly of Hessenberg, ascending coefficient arrays
    polys = [np.array([1], dtype=np.int64)]
    for k in range(n):
        q = pmul(np.array([(-int(A[k, k])) % p, 1], dtype=np.int64), polys[k], p)
        t = 1
        for i in range(k - 1, -1, -1):
            t = (t * int(A[i + 1, i])) % p
            if t == 0:
                break
            c = (int(A[i, k]) * t) % p
            if c:
                q[:len(polys[i])] = (q[:len(polys[i])] - c * polys[i]) % p
        polys.append(q)
    return polys[n]


