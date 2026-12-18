"""Checks of the variational identities in sphere.md.
Small real Clifford, one-particle and matrix calculations only.
"""

from math import log, sqrt

import numpy as np
from _clifford import gamma
from _color import close, hermitian_basis

from membranes import sphere


def coefficients(X, T):
    z = np.einsum("...ij,aji->...a", X, T)
    close(z.imag, 0.0)
    return z.real


G = gamma(9)
rng = np.random.default_rng(281827)


def power(H, p):
    d, v = np.linalg.eigh(H)
    assert min(d) > 0
    return (v * d**p) @ v.conj().T


def ad(x, T):
    return coefficients((x @ T - T @ x) / 1j, T).T


def check(n):
    j = (n - 1) / 2
    T = hermitian_basis(n)[1:]
    d = len(T)
    A = np.concatenate([sphere(n), np.zeros((6, n, n))])
    D = np.asarray([ad(a, T) for a in A])
    Dv = D.reshape(9 * d, d)
    L = Dv.T @ Dv
    B = power(L, 0.5)
    levels = np.arange(1, n)
    close(
        np.linalg.eigvalsh(B),
        np.repeat(np.sqrt(levels * (levels + 1)) / j, 2 * levels + 1),
    )
    close(D @ B, B @ D)
    close(sum(ad(x, T).T @ ad(x, T) for x in T), 2 * n * np.eye(d))
    h = 5.0
    C = power(B, -1) / (2 * h)
    basis = np.einsum("ab,aij->bij", power(C, 0.5), T)
    close((basis @ basis).sum(axis=0), np.trace(C) * np.eye(n) / n)
    Pi = Dv @ np.linalg.inv(L) @ Dv.T
    B9 = np.kron(np.eye(9), B)
    C9 = np.kron(np.eye(9), C)
    op = np.linalg.inv(L) @ Dv.T @ B9
    P0 = np.eye(9 * d) - Pi
    close(Pi @ Pi, Pi)
    close(Pi.T, Pi)
    close(op @ C9 @ op.T, C)
    close(0.5 * h * h * np.trace(P0 @ B9 @ C9 @ B9 @ P0), 2 * h * np.trace(B))
    V2 = 0
    for i in range(9):
        for k in range(i):
            V2 += 0.5 * h * h * np.trace(D[i] @ C @ D[i].T + D[k] @ C @ D[k].T)
    close(V2, 2 * h * np.trace(B))
    W = -sum(np.kron(D[i], G[i]) for i in range(3))
    S = np.kron(np.eye(d), G[3])
    J = np.kron(np.eye(d), G[6] @ G[7] @ G[8])
    close(J.T, -J)
    close(S @ J + J @ S, 0)
    close(S @ W + W @ S, 0)
    close(W @ J + J @ W, 0)
    close(J.T @ J, np.eye(16 * d))
    sig = np.sort(np.abs(np.linalg.eigvalsh(1j * W)))
    target = np.array(
        sorted(
            [
                x
                for l in range(1, n)
                for x in [l / j] * (8 * (2 * l + 2)) + [(l + 1) / j] * (8 * 2 * l)
            ]
        )
    )
    close(sig, target)
    remainder = 4 * np.trace(B) - np.sum(sig) / 4
    predicted = sum(
        4 * sqrt(l * (l + 1)) / (2 * l + 1 + 2 * sqrt(l * (l + 1))) / j
        for l in range(1, n)
    )
    close(remainder, predicted)
    # Direct check of the measured-orbit tangent, antithetic Gaussian average.
    Z = np.einsum("ik,kab->iab", rng.normal(size=(9, d)), basis)
    zv = coefficients(Z, T).reshape(-1)
    g = op @ zv
    LX = np.concatenate([ad(z, T) for z in Z])
    avg = 0.5 * sum(
        np.linalg.norm(s * h * B9 @ zv - (h * Dv + s * LX) @ (s * g)) ** 2
        for s in (-1, 1)
    )
    close(avg, h * h * np.linalg.norm(P0 @ B9 @ zv) ** 2 + np.linalg.norm(LX @ g) ** 2)
    # Full noisy fermion block, its gap and the Hellmann-Feynman derivative.
    Wn = h * W - sum(np.kron(ad(Z[i], T), G[i]) for i in range(3))
    m = sqrt(n * log(n + 2) / h)
    K = Wn + m * J
    R = Wn.T @ Wn + m * m * np.eye(16 * d)
    close(R, K.T @ K)
    sn = np.abs(np.linalg.eigvalsh(1j * Wn))
    sk = np.sqrt(sn**2 + m * m)
    physical = -0.25 * np.sum(sn**2 / sk)
    if n <= 4:
        eps = 1e-4

        def E(a):
            return -0.25 * np.sum(abs(np.linalg.eigvalsh(1j * (a * Wn + m * J))))

        close(physical, (E(1 + eps) - E(1 - eps)) / (2 * eps))
    assert physical <= -0.25 * np.sum(sn) + 0.25 * m * m * np.sum(1 / sk) + 1e-9
    print(
        "N",
        n,
        "bosonic coefficient %.9g" % (4 * np.trace(B)),
        "spin %.9g" % (-np.sum(sig) / 4),
        f"residual {remainder:.9g}",
    )


def derivative_test():
    # Check (7) on an actual 16-dimensional Fock space with four fermion modes.
    # Numerically choose parallel transport at a single point by spectral projection.
    g = gamma(9)[:8].astype(complex) / sqrt(2)

    # Real gamma are also a physical eight-Majorana representation.
    def h(A):
        return 0.5j * np.einsum("ab,ajk,bkl->jl", A, g, g)

    largest = 0
    for _ in range(80):
        A, D = rng.normal(size=(2, 8, 8))
        A = A - A.T
        D = D - D.T
        while np.linalg.svd(A, compute_uv=False)[-1] < 0.05:
            A += 0.01 * D
        e, V = np.linalg.eigh(h(A))
        close(e[0], -np.sum(np.linalg.svd(A, compute_uv=False)) / 4)
        deriv = (
            np.linalg.norm((V[:, 1:].conj().T @ h(D) @ V[:, 0]) / (e[1:] - e[0])) ** 2
        )
        bound = np.trace(np.linalg.solve(A.T @ A, D.T @ D))
        assert deriv <= bound
        largest = max(largest, deriv / bound)
    print(f"80 Fock tangent checks, largest derivative/bound {largest:.9g}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    for n in range(2, 7):
        check(n)
    derivative_test()
    for n in (10, 100, 1000, 10000):
        j = (n - 1) / 2
        cost = sum(
            4 * sqrt(l * (l + 1)) / (2 * l + 1 + 2 * sqrt(l * (l + 1))) / j
            for l in range(1, n)
        )
        print(
            "N",
            n,
            f"exact leading residual {cost:.9g}",
            "classical NV %.9g" % (n * n * (j + 1) / (2 * j**3)),
        )
