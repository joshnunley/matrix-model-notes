"""Arithmetic R^4 checks. Independent heat-lattice and Fourier calculations."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import pairwise, product
from math import cos, erfc, exp, log, pi, sqrt

import mpmath as mp
import numpy as np

A = 2 * float(mp.zeta(3))
B = 4 * float(mp.zeta(2))


def incidence():
    for p, a in [(2, 1), (2, 5), (3, 3), (5, 2), (7, 1)]:
        q = p**a
        lines = [[(i, t * i % q) for i in range(q)] for t in range(q)]
        lines += [[(t * i % q, i) for i in range(q)] for t in range(0, q, p)]
        assert len({tuple(sorted(z)) for z in lines}) == q + q // p
        counts = np.zeros((q, q), int)
        for row in lines:
            for i, j in row:
                counts[i, j] += 1
        dec = np.ones_like(counts)
        for j in range(1, a + 1):
            dec[:: p**j, :: p**j] += p**j - p ** (j - 1)
        dec[0, 0] += q // p
        assert np.array_equal(counts, dec)
    print("Prime-power open lines and closed divisibility contractions passed")


def heat(z, cut=25):
    # Unit-covolume 2D lattice and its dual are isometric. Split the
    # Mellin integral at time one and invert the lower half.
    y = z.imag
    out = 2 - 2 / 3
    for a, b in product(range(-cut, cut + 1), repeat=2):
        if a == 0 and b == 0:
            continue
        t = pi * abs(a + b * z) ** 2 / y
        if t > 60:
            continue
        s = sqrt(t)
        c = sqrt(pi) * erfc(s)
        e = exp(-t)
        out += (s * e + c / 2) / (s * t) + 2 * s * (e / s - c)
    return 2 * pi * out


@lru_cache(None)
def fourier_coeff(n, y):
    return float(
        8
        * pi
        * sqrt(y)
        * n
        * mp.besselk(1, 2 * pi * n * y)
        * sum(F(1, d * d) for d in range(1, n + 1) if n % d == 0)
    )


def fourier(z):
    x, y = z.real, z.imag
    return (
        A * y**1.5
        + B / sqrt(y)
        + 2
        * sum(
            fourier_coeff(n, y) * cos(2 * pi * n * x) for n in range(1, int(6 / y) + 2)
        )
    )


def eigen():
    for z in [0.16 + 0.72j, 0.31 + 1.15j, -0.244 + 1.7j]:
        E = heat(z)
        assert abs(E - heat(-1 / z)) < 1e-11
        assert abs(E - fourier(z)) < 1e-10
        for p in [2, 3, 5]:
            H = heat(z * p) + sum(heat((z + j) / p) for j in range(p))
            assert abs(H / E - (p**1.5 + p ** (-0.5))) < 1e-10
        print(
            "Independent lattice and divisor series", z, E, "error", abs(E - fourier(z))
        )


def defect(p):
    # Perturb the coefficient B by one above a smooth transition in
    # the cusp. Only the zero Fourier coefficient of E contributes.
    h = 2 * p

    def perturb(y):
        t = max(0.0, min(1.0, y / h - 1))
        return (3 * t * t - 2 * t**3) / sqrt(y)

    def integrand(y):
        H = perturb(p * y) + p * perturb(y / p)
        diff = H - (p**1.5 + p ** (-0.5)) * perturb(y)
        return (A * y**1.5 + B / sqrt(y)) * diff / y**2

    roots, wt = np.polynomial.legendre.leggauss(36)
    nodes = sorted({h / p, 2 * h / p, h, 2 * h, p * h, 2 * p * h})
    total = 0.0
    for lo, hi in pairwise(nodes):
        total += sum(
            w * integrand((hi + lo + (hi - lo) * u) / 2) * (hi - lo) / 2
            for w, u in zip(wt, roots)
        )
    expected = -A * (p**1.5 - p ** (-0.5)) * log(p)
    assert abs(total / expected - 1) < 1e-11
    print(
        "p",
        p,
        "integrated defect",
        total,
        "reconstructed change in B",
        total / expected,
    )


def dimensions():
    # Using radius lattice measured in units of ell_11.
    mp.mp.dps = 30
    for d in [mp.mpf("1.5"), mp.mpf(4), 2 * mp.pi]:
        val = mp.quad(
            lambda t, d=d: t ** mp.mpf("-2.5") * mp.exp(-d * d / (4 * t)),
            [0, 1, mp.inf],
        )
        assert abs(val * d**3 - 4 * mp.sqrt(mp.pi)) < mp.mpf("1e-20")
    g8 = (2 * pi) ** 8 / 2
    c = 3 * g8 * 4 * sqrt(pi) / (6 * (4 * pi) ** 5.5 * (2 * pi) ** 3)
    assert abs(c - 1 / 64) < 1.0e-15
    for g, r in [(0.14, 0.45), (0.8, 7.1), (2.3, 3.6)]:
        ra = g * sqrt(r)
        R11 = ra ** (2 / 3)
        R10 = r / sqrt(R11)
        V = R11 * R10
        y = R10 / R11
        assert abs(V ** (6 / 7) - g ** (2 / 7) * r) < 1.0e-11
        assert abs(V ** (-9 / 14) / sqrt(y) - g ** (2 / 7) / r) < 1.0e-11
    assert abs(c * B - pi**2 / 96) < 1.0e-14
    print("Winding prefactor", c, "contact coefficient from the duality match", c * B)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    incidence()
    eigen()
    for p in (2, 3, 5):
        defect(p)
    dimensions()
