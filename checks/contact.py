"""Enclose the saved variational readings with standard-library rationals.

The angular projection, normalization and inequalities are tested here. Use
scattering/contact/reproduce.py to recompute the input rational pairs.
"""

from fractions import Fraction as Q
from math import factorial, isqrt, prod
from pathlib import Path


def atan_pair(m, count=96):
    """Successive partial sums for atan(1/m) bracket the value."""

    def term(k):
        return Q((-1) ** k, (2 * k + 1) * m ** (2 * k + 1))

    value = sum(term(k) for k in range(count))
    return sorted((value, value + term(count)))


def sqrt_pair(q, bits=320):
    q = Q(q)
    unit = 1 << bits
    root = isqrt(q.numerator * unit**2 // q.denominator)
    a, b = Q(root, unit), Q(root + 1, unit)
    assert a * a <= q < b * b
    return a, b


def readings(name, pi):
    rows = (
        (
            Path(__file__).resolve().parents[1]
            / "scattering"
            / "contact"
            / "witnesses"
            / name
        )
        .read_text()
        .splitlines()
    )
    result = []
    for row in rows:
        a, b = map(Q, row.split())
        result.append(sorted(a + b * p for p in pi))
    assert len(result) == 2
    return result


def packet_weights():
    """Harmonic projection in nine dimensions, then the second reflection."""
    d = 9
    a, b = -Q(1, d + 4), -Q(2, d + 4)
    c = -b / (d + 2)
    # Vanishing Laplacian of each tensor component and vanishing trace.
    assert 2 + 2 * (d + 4) * a == 4 + 2 * (d + 4) * b == 4 * b + 4 * (d + 2) * c == 0
    assert 1 + d * a + 2 * b == 0
    quartic = 1 + 4 * b + 4 * c
    average = 4 * (quartic * Q(2, d * (d + 2)) + (-b - 2 * c) * Q(2, d) + c)
    return average, 1 - average - quartic**2, quartic**2


def check():
    t, u = atan_pair(5), atan_pair(239)
    pi = 16 * t[0] - 4 * u[1], 16 * t[1] - 4 * u[0]
    assert Q(314159, 100000) < pi[0] < pi[1] < Q(314160, 100000)
    root = sqrt_pair(2)
    hardy = [(2 * x - 1) ** 2 / 2 for x in sqrt_pair(Q(91, 46))]
    assert 0 < hardy[0] < hardy[1]

    # All normalizations in the following identities use exact arithmetic.
    w = packet_weights()
    d0 = w[0]
    assert w == (Q(320, 1573), Q(1120, 1859), Q(3969, 20449))
    jet = Q(1, prod(range(9, 17, 2)))
    assert jet / d0 == Q(11, 43200)
    area_over_pi4 = Q(2**5, 105)
    factor = area_over_pi4 * d0 * (jet / d0) ** 2 / 256
    assert Q(1, 384) / factor == 165847500
    phase_over_sqrt2_inv_pi4 = area_over_pi4 * 2**7 / 2**9
    assert phase_over_sqrt2_inv_pi4 == Q(8, 105)
    assert phase_over_sqrt2_inv_pi4 / 384 == Q(1, 5040)

    scale = factor * pi[0] ** 4 / root[1], factor * pi[1] ** 4 / root[0]
    assert 0 < scale[0] < scale[1]
    # Angular probabilities and the input leading phase combination.
    print("Packet weights", *(str(x) for x in w))
    assert sum(w) == 1
    assert 4 * sum(
        u * Q(factorial(j), factorial(j + 6)) for u, j in zip(w, (0, 2, 4))
    ) == Q(323, 257400)
    assert hardy[0] > Q(25, 18)
    assert Q(46, 91) > Q(16, 23) ** 2
    (a, b), _ = readings("lower.value", pi)
    (e, f), (g, h) = readings("upper.value", pi)
    assert a <= b < 0 and 0 < g <= h and g > hardy[1] * f
    lower = -b * scale[0], -a * scale[1]
    upper = (g / hardy[1] - f) * scale[0], (h / hardy[0] - e) * scale[1]
    assert 0 < Q("0.0140555") < lower[0] <= lower[1]
    assert lower[1] < upper[0] <= upper[1] < Q("9.82724")
    for label, (lo, hi) in (("lower", lower), ("upper", upper)):
        places = 20
        power = 10**places
        q = lo * power // 1
        assert q == hi * power // 1
        print(f"{label} reading starts {q // power}.{q % power:0{places}d}")
    print("Conditional interval 0.0140555 < c < 9.82724")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    check()
