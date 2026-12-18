"""Small finite checks for the signed abelian relation bound. Data are explicit, not succinct."""

from itertools import pairwise, product
from math import atan2, cos, gcd, lcm, log2, pi, prod, sin


def split_digits(z, p, a):
    """Low digit first."""
    assert 0 <= z < p**a
    return tuple((z // p**i) % p for i in range(a))


def reverse_digits(z, p, a):
    return sum(d * p ** (a - i - 1) for i, d in enumerate(split_digits(z, p, a)))


def generate(moduli, generators):
    words = {tuple(0 for _ in moduli)}
    for gen in generators:
        order = lcm(*(d // gcd(v, d) for v, d in zip(gen, moduli, strict=True)))
        words = {
            tuple((x + k * y) % d for x, y, d in zip(w, gen, moduli, strict=True))
            for w in words
            for k in range(order)
        }
    return sorted(words)


def dual(moduli, code):
    m = lcm(*moduli)

    def orthogonal(v, w):
        return (
            sum(x * y * (m // d) for x, y, d in zip(v, w, moduli, strict=True)) % m == 0
        )

    chars = [
        v
        for v in product(*(range(d) for d in moduli))
        if all(orthogonal(v, w) for w in code)
    ]
    assert len(chars) * len(code) == prod(moduli)
    return chars


def prefix_sizes(code, order):
    """Successive projection quotients in original leg order."""
    dims = [0] * len(order)
    count = 1
    for k, j in enumerate(order):
        size = len({tuple(w[i] for i in order[: k + 1]) for w in code})
        assert size % count == 0
        dims[j] = size // count
        count = size
    return dims


def planar_price(points, projected_size):
    """Numerically integrate the exact chamber expression, with log2 cardinalities."""
    angles = {0.0, 2 * pi}
    for p in points:
        for q in points:
            if p != q:
                angles.add(atan2(p[0] - q[0], q[1] - p[1]) % (2 * pi))
    angles = sorted(angles)
    cost = 0.0
    for lo, hi in pairwise(angles):
        theta = (lo + hi) / 2
        order = sorted(
            range(len(points)),
            key=lambda i: -(cos(theta) * points[i][0] + sin(theta) * points[i][1]),
        )
        prev = 1
        for k, j in enumerate(order):
            size = projected_size(tuple(order[: k + 1]))
            x, y = points[j]
            cost += (
                0.5
                * log2(size / prev)
                * (x * (sin(hi) - sin(lo)) + y * (cos(lo) - cos(hi)))
            )
            prev = size
    return cost


def price_code(points, code):
    def projected_size(indices):
        return len({tuple(w[i] for i in indices) for w in code})

    return planar_price(points, projected_size)


def price_floor(w, diameter, width, total_bits, relative_error, bits, precision):
    """Lower bound on spectral supremum for the two-error model (roundoff applies)."""
    if bits < 0 or precision < 1 or relative_error < 0:
        raise ValueError("invalid error parameters")
    alpha, beta = log2(1 + 3 * relative_error), bits / (bits + precision)
    theta = 1 - alpha - beta
    if theta <= 0:
        raise ValueError("no bound in this regime")
    entropy = -sum(p * log2(p) for p in [alpha, beta, theta] if p)
    excess = max(0.0, diameter * total_bits - w)
    return max(0.0, w - ((alpha + beta) * excess + width * entropy) / theta)
