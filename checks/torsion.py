"""Rational 11-dimensional lens phases, periodic differences, and a bar cycle."""

from cmath import cos, exp, pi
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb


def fill(n, k):
    lam = F(6 + n * n, 2)
    shift = -lam / 2
    b = (15 + 6 * n * n - lam**2) / 48
    return (((k + shift) ** 3 - shift**3) / 6 - k * b) / n % 1


def third(q, i, j, k, t=0):
    return (
        q(t + i + j + k)
        - q(t + i + j)
        - q(t + j + k)
        - q(t + i + k)
        + q(t + i)
        + q(t + j)
        + q(t + k)
        - q(t)
    ) % 1


def phases():
    for n in range(2, 102, 2):
        table = [fill(n, t) for t in range(n)]
        for j in range(n):
            assert table[j] == fill(n, j + n)
            assert third(lambda x, table=table, n=n: table[x % n], 1, 1, 1, j) == F(
                1, n
            )
    assert fill(2, 1) == F(7, 8)
    table = [fill(6, t) for t in range(6)]
    assert table == [F(m, 72) for m in [0, 5, 40, 45, 32, 13]]
    for k in range(6):
        assert table[k] == F(2 * k**3 + 9 * k * k - 6 * k, 72) % 1
        assert table[k] == (F(5 * (k % 2), 8) + F(4 * (k % 3) ** 3, 9)) % 1
    for i, j, k, t in product(range(6), repeat=4):
        assert third(lambda z: table[z % 6], i, j, k, t) == F(i * j * k, 6) % 1
    total = sum(exp(2j * pi * a) for a in table)
    assert abs(total - (1 + exp(2j * pi * 5 / 8)) * (1 + 2 * cos(8 * pi / 9))) < 1e-12
    choices = []
    for a, c in product([F(i, 72) for i in range(72)], [F(i, 12) for i in range(12)]):

        def q(t, a=a, c=c):
            return (a * t + c * comb(t, 2) + F(comb(t, 3), 6)) % 1

        if all(q(t) == q(t + 6) for t in range(3)):
            assert a.denominator == 72
            choices.append((a, c))
    assert len(choices) == 36
    print("Six phases", table, "sum", total, "all 36 refinements force order 72")


def faces(w, n):
    yield w[1:], 1
    for i in range(1, len(w)):
        t = (w[i - 1] + w[i]) % n
        if t:  # normalized bar chains
            yield w[: i - 1] + (t,) + w[i + 1 :], (-1) ** i
    yield w[:-1], (-1) ** len(w)


def bar(n=5):
    # Reverse the natural bar orientation to agree with the positive disk Euler class.
    def carry(x, y):
        return (x + y) // n

    def up(w):
        a, b, c = w
        return a * carry(b, c)

    def bockstein(w):
        delta = sum(s * up(f) for f, s in faces(w, n))
        assert delta % n == 0
        return delta // n

    for w in product(range(1, n), repeat=4):
        assert bockstein(w) == carry(*w[:2]) * carry(*w[2:])
    halves = [Counter(), Counter()]
    cups = [0, 0]
    for u in product(range(1, n), repeat=5):
        w = (1,) + sum(((a, 1) for a in u), ())
        side = int(u[0] > n // 2)
        for f, s in faces(w, n):
            halves[side][f] -= s
        cups[side] -= up(w[:3]) * bockstein(w[3:7]) * bockstein(w[7:])
    assert halves[0] and halves[1]
    assert all(
        halves[0][k] + halves[1][k] == 0 for k in halves[0].keys() | halves[1].keys()
    )
    assert any(halves[0].values()) and sum(cups) == -1
    # Perturb the local phase by the coboundary of a 10-cochain.
    witness = next(k for k, v in halves[0].items() if v % n)
    inv = pow(6, -1, n)
    vals = []
    for r in range(n):
        parts = [(-inv * r**3 * cups[j] + r * halves[j][witness]) % n for j in [0, 1]]
        assert sum(parts) % n == inv * r**3 % n
        vals.append(sum(parts) % n)
    assert any(vals)
    for i, j, k in product(range(n), repeat=3):
        assert third(lambda t: F(vals[t % n], n), i, j, k) == F(i * j * k, n) % 1
    print(
        "Nonzero bar cut, opposite boundary variations, Bockstein and three differences passed"
    )


def counting():
    # Arbitrary finite cochain ranks over a prime field, including extra vertex symmetries.
    p = 5
    for b in product(range(3), repeat=3):
        for h in product(range(3), repeat=4):
            c = [h[j] + b[j] + (b[j - 1] if j else 0) for j in range(3)]
            raw = c[1] - c[0] - c[2] + b[2] + h[3]
            red = h[1] - h[0] - h[2] + h[3]
            assert raw == red
    # Split a fixed cocycle contraction along the common 10-face of two
    # oppositely oriented simplices. Use a genuine mod-5 three-cocycle from
    # a coboundary, and literal vertex/edge/triangle factors.
    from itertools import combinations
    from random import Random

    rng = Random(15)
    left = tuple(range(12))
    right = tuple(range(11)) + (12,)
    C = lambda v, j: set(combinations(v, j + 1))

    def log_weight(sets):
        return len(sets[1]) - len(sets[0]) - len(sets[2])

    L, R = ([C(v, j) for j in range(3)] for v in (left, right))
    boundary = [x & y for x, y in zip(L, R)]
    total = [x | y for x, y in zip(L, R)]
    assert log_weight(L) + log_weight(R) - log_weight(boundary) == log_weight(total)

    def delta(fn, v):
        return sum((-1) ** j * fn(v[:j] + v[j + 1 :]) for j in range(len(v)))

    phases_seen = set()
    for _ in range(18):
        c = {s: rng.randrange(p) for s in total[2]}

        def a(v, c=c):
            return delta(c.__getitem__, v) % p

        def b(v, a=a):
            t = delta(a, v)
            assert t % p == 0
            return t // p

        def action(v, a=a, b=b):
            return -pow(6, -1, p) * a(v[:4]) * b(v[3:8]) * b(v[7:12]) % p

        v = (action(left) - action(right)) % p
        phases_seen.add(v)
        assert (
            abs(
                exp(2j * pi * v / p)
                - exp(2j * pi * action(left) / p) * exp(-2j * pi * action(right) / p)
            )
            < 1e-12
        )
    assert len(phases_seen) > 1
    print(
        "Counting exponents, common cells and local cup phases passed",
        sorted(phases_seen),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    phases()
    bar()
    counting()
