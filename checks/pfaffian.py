"""Verify the two residue maps, the color block product, and a Gaussian integer determinant."""

from fractions import Fraction
from math import log

import numpy as np
from _clifford import gamma

I = np.eye(48, dtype=np.int64)


def generators(g):
    assert np.array_equal(np.linalg.multi_dot(list(g)), -np.eye(16, dtype=np.int64))
    out = []
    for j, H in enumerate(g):
        J = np.zeros((3, 3), dtype=np.int64)
        J[(j + 1) % 3, (j + 2) % 3] = 1
        A = np.kron(J - J.T, H)
        assert np.array_equal(A.T, -A) and np.array_equal(A @ A @ A, -A)
        out.append(A)
    return out


def det_mod(B, p):
    D = 1
    for j in range(B.shape[0]):
        nz = np.flatnonzero(B[j:, j])
        if not len(nz):
            return 0
        k = j + nz[0]
        if k != j:
            B[[k, j]] = B[[j, k]]
            D = -D
        D = D * int(B[j, j]) % p
        B[j + 1 :] = (
            B[j + 1 :] - B[j + 1 :, j : j + 1] * B[j] * pow(int(B[j, j]), -1, p)
        ) % p
    return D


def finite(g, As, p, imag):
    assert (imag**2 + 1) % p == 0
    U = I
    for A in As:
        U = U @ (4 * I - A @ A - 3 * imag * A) * pow(4, -1, p) % p
    if p == 5:
        s = 1 if imag == 2 else -1
        P = np.linalg.multi_dot(list(g[::2]))
        Q = np.linalg.multi_dot(list(g[1::2]))
        Z = np.zeros_like(P)
        expected = np.block(
            [[Z, Z, Q], [Z, -s * np.eye(16, dtype=int), Z], [-s * P, Z, Z]]
        )
        assert np.array_equal(expected % 5, U) and np.array_equal(P @ Q, -np.eye(16))
    return det_mod((I + U) * pow(2, -1, p) % p, p)


def det_gaussian(M):
    """Fraction-free elimination on pairs of Python integers."""
    n = len(M)
    pr, pi = 1, 0
    sign = 1
    for j in range(n - 1):
        k = next(i for i in range(j, n) if M[i][j] != (0, 0))
        if j != k:
            M[j], M[k] = M[k], M[j]
            sign = -sign
        a, b = M[j][j]
        norm = pr * pr + pi * pi
        for i in range(j + 1, n):
            c, d = M[i][j]
            for k in range(j + 1, n):
                x, y = M[i][k]
                u, v = M[j][k]
                r, s = a * x - b * y - c * u + d * v, a * y + b * x - c * v - d * u
                R, h = divmod(r * pr + s * pi, norm)
                S, t = divmod(s * pr - r * pi, norm)
                assert h == t == 0
                M[i][k] = R, S
        pr, pi = a, b
    return tuple(sign * u for u in M[-1][-1])


def exact(As):
    # Maximum absolute row sum of each scaled complex factor is 8.
    assert 8 ** len(As) < 2**62
    X, Y = I, np.zeros_like(I)
    for A in As:
        R, S = 4 * I - A @ A, -3 * A
        assert max((abs(R) + abs(S)).sum(axis=1)) <= 8
        X, Y = X @ R - Y @ S, X @ S + Y @ R
    m = 4 ** len(As)
    X = X + m * I
    T = [
        list(zip(x, y, strict=True))
        for x, y in zip(X.tolist(), Y.tolist(), strict=True)
    ]
    return tuple(Fraction(x, (2 * m) ** len(I)) for x in det_gaussian(T))


def numerical(As):
    U = I.astype(complex)
    for A in As:
        val, vec = np.linalg.eigh(-1j * A)
        U = U @ (vec * np.exp(log(2) * val)) @ vec.T.conj()
    return np.linalg.det((U + I) / 2)


def doublet(g):
    # Norm F_25 / F_5 of det(I+U_f) by the regular representation of sqrt(2).
    I32 = np.eye(32, dtype=np.int64)
    norms = []
    for i in (2, 3):
        pauli = [
            np.array([[0, 1], [1, 0]]),
            np.array([[0, -i], [i, 0]]),
            np.diag([1, -1]),
        ]
        factors = [np.kron(pauli[j % 3], h) % 5 for j, h in enumerate(g)]
        X = I32
        for A in factors:
            X = X @ (3 * I32 + A) % 5
        Y = X * pow(16384, -1, 5) % 5  # U_f = sqrt(2) Y
        norms.append(det_mod(np.block([[I32, 2 * Y], [Y, I32]]) % 5, 5))
        omegas = [np.linalg.multi_dot(factors[c::3]) % 5 for c in range(3)]
        assert np.array_equal(np.linalg.multi_dot(omegas) % 5, i * I32)
        if i == 3:
            assert np.array_equal((4 * np.linalg.matrix_power(Y, 4)) % 5, 4 * I32)
    print("Doublet numerator determinant norms mod 5:", norms)
    assert norms == [0, 1]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    g = gamma(9)
    As = generators(g)
    doublet(g)
    R, S = exact(As)
    assert S != 0
    print("Gaussian dyadic determinant (rounded):", complex(R, S))
    np.testing.assert_allclose(complex(R, S), numerical(As), rtol=1.0e-10)
    np.testing.assert_allclose(complex(R, -S), numerical(As[::-1]), rtol=1.0e-10)
    for p, a in ((5, 2), (13, 5), (17, 4), (101, 10)):
        residues = [finite(g, As, p, i % p) for i in (a, -a)]
        assert residues == [
            (z.numerator * pow(z.denominator, -1, p)) % p
            for z in (R + a * S, R - a * S)
        ]
        assert residues[0] != residues[1]
        if p == 5:
            assert residues == [0, 1]
        print(f"mod {p}, i maps to ±{a}. Determinant maps to {residues}.")
