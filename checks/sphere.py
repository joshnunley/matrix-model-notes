"""Continuum normalization, partial waves and rank-cell approximation checks."""

from math import comb, gamma, pi

import numpy as np
from numpy.polynomial.legendre import leggauss as roots_legendre


def roots_jacobi(n, a, b):
    """Symmetric Jacobi weight, normalized to probability."""
    assert a == b and a >= 0
    j = np.arange(1, n, dtype=float)
    off = np.sqrt(j * (j + 2 * a) / ((2 * j + 2 * a) ** 2 - 1))
    t, Q = np.linalg.eigh(np.diag(off, 1) + np.diag(off, -1))
    return t, Q[0] ** 2


def eval_gegenbauer(n, alpha, x):
    prev = np.zeros_like(x)
    curr = np.ones_like(x)
    for j in range(n):
        prev, curr = (
            curr,
            (2 * (j + alpha) * x * curr - (j + 2 * alpha - 1) * prev) / (j + 1),
        )
    return curr


B = 35 * pi / 32768


def normalization():
    # Unordered physical angular block to ordered quadrature unit vectors.
    t = np.array([-0.92, -0.05, 0.31, 0.579])
    err = 0.0
    bad = np.inf
    cases = 0
    for N in [2, 3, 4, 5, 8, 11, 38, 53]:
        for a in range(1, 1 + N // 2):
            for c in range(a, 1 + N // 2):
                b = N - a
                d = N - c
                sc = 1 + (a == b)
                sd = 1 + (c == d)
                D1 = b * d + a * c + 2 * np.sqrt(a * b * c * d) * t
                D2 = N * N - D1
                amp = (
                    2
                    * pi**4
                    * np.sqrt(N)
                    * (a * b * c * d) ** 1.75
                    / np.sqrt(sc * sd)
                    / (D1 * D2)
                )
                area = 2 * pi**4.5 / gamma(4.5)
                phys = 2 * pi * area / (2 * pi) ** 9 * N**-4.5 * amp
                x, y = a / N, c / N
                m, n = x * (1 - x), y * (1 - y)
                z = (2 * x - 1) * (2 * y - 1) + 4 * np.sqrt(m * n) * t
                coeff = (m * n) ** 1.75 / (210 * N * (1 - z * z))
                chk = coeff * np.sqrt((2 / sc) * (2 / sd))
                err = max(err, np.max(np.abs(phys / chk - 1)))
                if sc * sd > 1:
                    bad = min(bad, np.max(np.abs(phys / (2 * coeff) - 1)))
                cases += 1
    print(
        "rank pairs",
        cases,
        "shell normalization max relative",
        err,
        "omit equal-rank factors min relative",
        bad,
    )
    assert err < 5.0e-14 and bad > 0.25


def spectrum():
    z, w = roots_jacobi(48, 2.5, 2.5)
    w /= np.dot(w, 1 - z * z)
    hs = 0.0
    err = 0.0
    for j in range(0, 44, 2):
        val = B / 210 * np.dot(w, eval_gegenbauer(j, 4, z)) / comb(j + 7, 7)
        target = pi / 172032 / comb(j + 7, 7)
        grav = 16 * pi**5 * gamma(3.5) / (2**10 * pi**4.5) * gamma(j + 1) / gamma(j + 8)
        err = max(err, abs(val / target - 1), abs(grav / target - 1))
    for j in range(0, 400, 2):
        hs += (comb(j + 9, 9) - comb(j + 7, 9)) * (8 / 7 / comb(j + 7, 7)) ** 2
    print(
        "sphere eigenvalues max relative",
        err,
        "HS square inside degree 400",
        hs,
        "full",
        48 / 35,
    )
    assert err < 5.0e-8 and abs(hs / (48 / 35) - 1) < 1.0e-8


def cells(N, p=4, r=42):
    # Integrate the *square of the true interpolation error* under dx dy dnu dnu.
    X = np.arange(N + 1) / N
    u, w = roots_legendre(p)
    a = X[:, None] - (X[:, None] > 0) * 0.5 / N
    b = X[:, None] + (X[:, None] < 1) * 0.5 / N
    x = ((a + b + (b - a) * u) / 2).ravel()
    weights = ((b - a) * w / 2).ravel()
    xx = np.repeat(X, p)

    def coeffs(y):
        v = 2 * y - 1
        m = y * (1 - y)
        return np.outer(m, m) ** 1.75, np.outer(v, v), 4 * np.sqrt(np.outer(m, m))

    t, W = roots_jacobi(r, 3, 3)
    W /= W.sum()
    raw = coeffs(x)
    grid = coeffs(xx)

    def value(t, h, s, c):
        z = s + t * c
        return np.divide(h, 1 - z * z, where=h > 0, out=np.zeros_like(s))

    val = sum(
        ww * np.dot(weights, (value(tt, *raw) - value(tt, *grid)) ** 2 @ weights)
        for tt, ww in zip(t, W)
    )
    pred = np.sqrt((56 / 5 + 128 / 189) / 6)
    return N * np.sqrt(val / (B**2 * 48 / 35)), pred


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    normalization()
    spectrum()
    for N in [8, 16, 32, 64, 96]:
        v, t = cells(N)
        print("rank", N, "N * relative HS", v, "asymptote", t)
    assert abs(v / t - 1) < 0.001
