"""Test the band tensor map, including relative phases across different null frames.

Only the universal positive-energy Clifford factor is simulated. The spectral
measure of the interacting singlet is left free.
"""

from itertools import combinations
from math import cos, sin, sqrt

import numpy as np
from _clifford import gamma

g = gamma(9)
e = np.eye(9)
rng = np.random.default_rng(97017)
axes = list(combinations(range(9), 2))
ab = list(combinations(range(2, 9), 2))
triples = np.array(list(combinations(range(9), 3)))
idx = np.arange(256)
signs = np.array(
    [[(-1) ** ((int(t) & ((1 << j) - 1)).bit_count()) for t in idx] for j in range(8)]
)


def close(x, y):
    np.testing.assert_allclose(x, y, atol=3e-10, rtol=3e-10)


def c(a, v):
    j = a // 2
    mask = 1 << j
    s = signs[j] if a % 2 == 0 else signs[j] * np.where(idx & mask, 1j, -1j)
    return v[..., idx ^ mask] * s


def C(G, v):
    return sum(
        (G[a, b] / 4) * c(a, c(b, v)) for a, b in zip(*np.nonzero(np.triu(G, 1)))
    )


def vacuum():
    J = g[0] @ g[1]
    v = rng.normal(size=256) + 1j * rng.normal(size=256)
    for a, b in zip(*np.nonzero(np.triu(J, 1))):
        v = (v - 1j * J[a, b] * c(a, c(b, v))) / 2
    v /= np.linalg.norm(v)
    close((g[0] + 1j * g[1]) @ np.array([c(a, v) for a in range(16)]), 0.0)
    close(C(J, v), 2j * v)
    return v


def spin_transform(data, i, j, angle):
    # exp(theta C) is the product of eight commuting two-fermion rotations.
    J = g[i] @ g[j]
    for a, b in zip(*np.nonzero(np.triu(J, 1))):
        data = cos(angle / 4) * data + J[a, b] * sin(angle / 4) * c(a, c(b, data))
    return data


def frame_tensor(R):
    u = R[:, 0] + 1j * R[:, 1]
    vec = [np.outer(u, u) / 2]
    vec.extend((np.outer(u, a) + np.outer(a, u)) / 2 for a in R.T[2:])
    tensor = np.zeros((1 + 7 + 21, 81 + 84), complex)
    tensor[:8, :81] = np.array(vec).reshape(8, 81)
    for m, (a, b) in enumerate(ab):
        U = np.array([u, R[:, a], R[:, b]]).T
        tensor[8 + m, 81:] = np.linalg.det(U[triples]) / sqrt(2)
    return u, tensor


def dot(x):
    return np.einsum("i,ijk->jk", x, g)


def gram():
    v = vacuum()
    base = np.array(
        [v]
        + [C(g[a] @ g[0], v) for a in range(2, 9)]
        + [C(g[0] @ g[a] @ g[b], v) for a, b in ab]
    )
    close(base.conj() @ base.T, np.eye(len(base)))
    fock, spatial, dirs = [], [], []
    for n in range(18):
        V, R = base.copy(), np.eye(9)
        if n:
            for h in rng.permutation(len(axes)):
                i, j = axes[h]
                angle = rng.uniform(-np.pi, np.pi)
                R[[i, j]] = (
                    np.array([[cos(angle), sin(angle)], [-sin(angle), cos(angle)]])
                    @ R[[i, j]]
                )
                V = spin_transform(V, i, j, angle)
        u, G = frame_tensor(R)
        close(dot(u) @ np.array([c(a, V[0]) for a in range(16)]), 0.0)
        # Recompute in the rotated gamma frame, independently of the lift.
        close(C(dot(R[:, 2]) @ dot(R[:, 0]), V[0]), V[1])
        close(C(dot(R[:, 0]) @ dot(R[:, 2]) @ dot(R[:, 3]), V[0]), V[8])
        fock.extend(V)
        spatial.extend(G)
        dirs.extend([u] * len(V))
    fock, spatial, dirs = map(np.asarray, (fock, spatial, dirs))
    A, B = (X.conj() @ X.T for X in (fock, spatial))
    close(A, B)
    assert np.linalg.matrix_rank(spatial[:, :81]) == 44
    assert np.linalg.matrix_rank(spatial[:, 81:]) == 84
    print(
        "18 null frames, 522 coherent sources, 44+84, max Gram error",
        np.max(abs(A - B)),
    )
    # Ordered slots at harmonic degree k give the k-th power of the dot product.
    dij = dirs.conj() @ dirs.T / 2
    for l in (2, 3, 4, 5, 8, 11, 23):
        E = 0.13 * l
        # Action on Tr(Y^l) vacuum, divided by ||u^l||. Compare to (6).
        coeff = np.tile(
            np.r_[
                0.5,
                np.full(7, 1j * E / (2 * l)),
                np.full(21, -1j * E / (2 * l * (l - 1))),
            ],
            18,
        )
        # Substitution into the tidal formula for the three types of source.
        predicted = np.tile(
            np.r_[l * (l - 1), np.full(7, 1j * E * (l - 1)), np.full(21, E)], 18
        ) / (2 * l * (l - 1))
        grams = []
        for H, z in ((A, coeff), (B, predicted)):
            grams.append(dij ** (l - 2) * (z.conj()[:, None] * H * z))
        close(*grams)
        assert np.linalg.norm(grams[0][::29, 1::29].imag) > 1.0e-6
        sign = np.tile(np.r_[1, -np.ones(7), np.ones(21)], 18)
        assert np.linalg.norm(grams[0] * (1 - sign[:, None] * sign)) > 1.0e-6
    print("Seven degrees passed all pairings. Flipping the shift phase fails.")


def tr(X):
    return np.trace(X, axis1=-2, axis2=-1)


def word_tests():
    # Test the radial primitive, both spin coefficients and the symmetric word.
    for i, j in axes:
        u = g[i] + 1j * g[j]
        a, b = [r for r in range(9) if r not in (i, j)][:2]
        for T, spin in ((g[a] @ g[i], u @ g[a]), (g[i] @ g[a] @ g[b], u @ g[a] @ g[b])):
            close(u @ T @ u, 2 * spin)
        close([np.sum(g[a] @ g[i] * (t @ u)) for t in g], 16 * e[a])
        close(
            [np.sum(g[i] @ g[a] @ g[b] * (g[r] @ g[s] @ u)) for r, s in axes],
            [16 * ((a, b) == (r, s)) for r, s in axes],
        )
    for n in (2, 3, 4, 7, 12):
        U = rng.normal(size=(6, n, n)) + 1j * rng.normal(size=(6, n, n))
        U = (U + U.conj().transpose(0, 2, 1)) / sqrt(4 * n)
        U -= np.eye(n) * tr(U)[:, None, None] / n
        x, y, X, Z, T, S = U
        Y = x + 1j * y

        def F(a, b):
            return (a @ b - b @ a) / 1j

        M = [np.linalg.matrix_power(Y, r) for r in range(11)]
        for k in range(9):

            def pair(A, B, M=M, k=k):
                return sum(tr(A @ M[j] @ B @ M[k - j]) for j in range(k + 1)) / (k + 1)

            raw = tr(M[k + 1] @ F(X, Z))
            B = 2 * (raw + pair(X, F(Z, Y)) + pair(Z, F(Y, X)))
            close(B / (2 * (k + 3)), raw / (k + 1))
            # Exact coefficient extraction by interpolation on roots of unity.
            phases = np.exp(2j * np.pi * np.arange(k + 3) / (k + 3))
            samples = np.array(
                [tr(T @ np.linalg.matrix_power(Y + t * S, k + 1)) for t in phases]
            )
            close(np.mean(samples / phases), (k + 1) * pair(T, S))
            if n == 2 and k % 2:
                close([raw, pair(T, S)], 0.0)
    print(
        "Spin sandwiches, magnetic primitive and spin insertion through l=10, five ranks passed"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    gram()
    word_tests()
