"""Finite certificates for the one-charge calculation.

Use a modular rank lower bound and integer null vectors for the necessary
linear equations. Also normal-order charges in three colors, retaining Gauss.
"""

from collections import defaultdict
from itertools import combinations, combinations_with_replacement, permutations

import numpy as np
from _clifford import gamma


def permutation_sign(a, b, c):
    return 1 if (b - a) % 3 == 1 else -1


EPS = [(a, b, c, permutation_sign(a, b, c)) for a, b, c in permutations(range(3))]


def product_terms(A, B, real, imag):
    """Accumulate 2 A B. Move p to the right, ordering Majoranas by index."""
    for c, x, mom, u in A:
        for e, y, q, v in B:
            if u == v:
                theta, k = (), c * e  # theta^2 = 1/2
            elif u < v:
                theta, k = (u, v), 2 * c * e
            else:
                theta, k = (v, u), -2 * c * e
            real[tuple(sorted(x + y)), tuple(sorted(mom + q)), theta] += k
            if mom:
                for j, index in enumerate(y):
                    if mom[0] == index:
                        imag[y[:j] + y[j + 1 :], (), theta] -= k  # [p,x] = -i


def area_model():
    """The four-direction control with four extra spin modes."""
    d, s = 4, 10
    l = np.array([3 / 5, 0, 0, 0])
    a = np.eye(s)[:d]
    c = np.zeros((d, d, s - d))
    for k, (i, j) in enumerate(combinations(range(d), 2)):
        c[i, j, k] = 4 / 5 if i == 0 else 1
        c[j, i] = -c[i, j]
    h = np.zeros((d, d, s))
    A = np.zeros((d, s, s))
    for i in range(d):
        h[i] = np.outer(l, a[i]) - l[i] * a
        h[i, :, d:] = c[i]
        A[i] = a.T @ h[i] + h[i].T @ a + l[i] * np.eye(s)
    for x in np.random.default_rng(27182).normal(size=(11, d)):
        x = x / np.linalg.norm(x)
        eig = np.linalg.eigvalsh(np.einsum("i,iab->ab", x, A))
        expected = np.sort([-1, 1] * (d - 1) + [x @ l] * (s - 2 * d + 2))
        assert np.linalg.norm(eig - expected) < 1e-10
    return A, a, h, l


def exact_square(A, a, h, l, k):
    """Compare 2(kQ)^2 with 2k^2(H+X(l).G) in three colors."""
    d, s, _ = A.shape

    def integer(x):
        assert abs(x - round(x)) < 1e-7
        return round(x)

    def nz(B):
        for p in zip(*np.nonzero(B)):
            yield tuple(map(int, p)), integer(B[p])

    actual, aimag, ref, rimag = [defaultdict(int) for _ in range(4)]

    def put(D, x, p, m, z):
        D[tuple(sorted(x)), tuple(sorted(p)), tuple(m)] += integer(z)

    Q = []
    for (i, u), z in nz(k * a):
        for b in range(3):
            Q.append((z, (), (3 * i + b,), b * s + u))
    for i, j in combinations(range(d), 2):
        for (u,), z in nz(-k * h[i, j]):
            for b, c, e, sg in EPS:
                Q.append((z * sg, (3 * i + c, 3 * j + e), (), b * s + u))
    product_terms(Q, Q, actual, aimag)
    for i in range(3 * d):
        put(ref, (), (i, i), (), k * k)
    for i, j in combinations(range(d), 2):
        for b, c in combinations(range(3), 2):
            u = (3 * i + b, 3 * j + c)
            v = (3 * i + c, 3 * j + b)
            for m, z in ((u + u, 1), (v + v, 1), (u + v, -2)):
                put(ref, m, (), (), z * k * k)
    for b, c, e, sg in EPS:
        for i in range(d):
            x = 3 * i + b
            for j in range(d):
                put(ref, (x, 3 * j + c), (3 * j + e,), (), 2 * k * k * l[i] * sg)
            if c < e:
                for (u, v), z in nz(2 * k * k * A[i]):
                    put(rimag, (x,), (), (c * s + u, e * s + v), z * sg)
                for u in range(s):
                    put(rimag, (x,), (), (c * s + u, e * s + u), -2 * k * k * sg * l[i])
    count = 0
    for L, R in ((actual, ref), (aimag, rimag)):
        for ix in L.keys() | R.keys():
            assert L[ix] == R[ix], (ix, L[ix], R[ix])
            count += int(L[ix] != 0)
    return count


def rank(rows, p=1009):
    piv = {}
    for v in rows:
        v = v % p
        while np.any(v):
            j = int(np.flatnonzero(v)[0])
            if j not in piv:
                piv[j] = (v * pow(int(v[j]), -1, p)) % p
                break
            v = (v - v[j] * piv[j]) % p
    return len(piv)


def rows(M, scale):
    d, s, _ = M.shape
    I = np.eye((d + 1) * s, dtype=np.int64)
    a = I[: d * s].reshape(d, s, -1)
    lam = I[d * s :]
    for i in range(d):
        yield from M[i] @ a[i] - scale * lam
        for j in range(i):
            yield from M[i] @ a[j] + M[j] @ a[i]
    # coefficients of a symmetric trilinear form, cyclic sum
    for u, v, w in combinations_with_replacement(range(s), 3):
        row = np.zeros(len(I), dtype=np.int64)
        for x, y, z in ((u, v, w), (v, w, u), (w, u, v)):
            row += M[:, x, y] @ a[:, z, :]
            if x == y:
                row -= scale * lam[z]
        yield row
    for i in range(d):
        for j in range(d):
            if i != j:
                yield from M[i] @ (M[i] @ a[j]) - scale**2 * a[j]


def certificate(M, scale, cols):
    assert M.dtype == np.int64
    R = np.stack(list(rows(M, scale)))
    assert not np.any(R @ cols)
    n = rank(R)
    assert rank(cols.T) + n == R.shape[1]
    print(
        "pencil",
        M.shape,
        "scale",
        scale,
        "integer array",
        R.shape,
        "modular rank",
        n,
        "real nullity",
        R.shape[1] - n,
    )


def test():
    A, a, h, l = area_model()
    M = np.rint(A * 5).astype(np.int64)
    assert np.max(abs(M - 5 * A)) < 1e-12
    v = np.rint(5 * np.vstack((a, l @ a))).astype(np.int64).reshape(-1, 1)
    certificate(M, 5, v)
    print("normal-ordered nonzero terms", exact_square(A, a, h, l, 5))
    for d in [2, 3, 5, 9]:
        G = gamma(d)
        s = len(G[0])
        assert np.array_equal(G, G.transpose(0, 2, 1))
        for i in range(d):
            for j in range(d):
                assert np.array_equal(
                    G[i] @ G[j] + G[j] @ G[i], 2 * int(i == j) * np.eye(s)
                )
        certificate(G, 1, np.concatenate([*G, np.eye(s, dtype=np.int64)], axis=0))
        u = np.eye(s, dtype=int)[0]
        a = G @ u
        h = (G[:, None] @ a[None, :, :, None])[..., 0] - np.eye(d, dtype=int)[
            :, :, None
        ] * u
        print("normal-ordered nonzero terms", exact_square(G, a, h, a @ u, 1))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    test()
