"""Shared color and Clifford conventions for the wave checks."""

from math import sqrt

import numpy as np
from _clifford import gamma

rng = np.random.default_rng(41216)
g = gamma(9)
normal = rng.standard_normal


def tr(u):
    return np.trace(u, axis1=-2, axis2=-1)


def dag(u):
    return u.conj().swapaxes(-2, -1)


def br(x, y):
    return (x @ y - y @ x) / 1j


def jordan(x, y):
    return (x @ y + y @ x) / 2


def norm2(x):
    return np.vdot(x, x).real


def close(a, b):
    np.testing.assert_allclose(a, b, atol=1.0e-8, rtol=1.0e-9)


def hermitian_basis(N):
    I = np.eye(N)
    T = [I / sqrt(N)]
    for j in range(1, N):
        T.append(np.diag([1] * j + [-j] + [0] * (N - 1 - j)) / sqrt(j * (j + 1)))
        for i in range(j):
            E = np.outer(I[i], I[j])
            T.extend([(E + E.T) / sqrt(2), 1j * (E - E.T) / sqrt(2)])
    T = np.array(T, dtype=complex)
    close(np.einsum("aij,bji->ab", T, T), np.eye(N * N))
    return T
