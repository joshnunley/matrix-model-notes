"""Exercise the reductions for charged tables on explicit alphabets."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd

import numpy as np


def units(m):
    return [i for i in range(m) if gcd(i, m) == 1]


def cyclic_quotient_characters(n):
    """Adjoin one generator at a time, extending every character by all roots."""
    values = {1 % n: [Fraction(0)]}
    for a in units(n):
        if a in values:
            continue
        size, z = 1, a
        while z not in values:
            z = z * a % n
            size += 1
        values = {
            b * pow(a, j, n) % n: [
                (v + j * (w + k) / size) % 1
                for v, w in zip(row, values[z], strict=True)
                for k in range(size)
            ]
            for b, row in values.items()
            for j in range(size)
        }
    V = np.exp(2j * np.pi * np.array(list(values.values()), dtype=float))
    assert V.shape == (len(units(n)),) * 2
    assert np.max(np.abs(V @ V.conj().T - len(V) * np.eye(len(V)))) < 1.0e-9
    for i, j in product(values, repeat=2):
        assert all(
            (u + v - w) % 1 == 0
            for u, v, w in zip(values[i], values[j], values[i * j % n], strict=True)
        )


def block(m):
    classes = defaultdict(list)
    for x in range(m):
        classes[gcd(x, m)].append(x)
    cover = set()
    for d, e in product(classes, repeat=2):
        n = m // gcd(d * e, m)
        labels = units(n)
        for offset in (d, e):
            fibers = Counter(x // offset % n for x in classes[offset])
            assert sorted(fibers) == labels and len(set(fibers.values())) == 1
        out = {c: d * e * c % m for c in labels}
        assert len(set(out.values())) == len(labels)
        for x, y in product(classes[d], classes[e]):
            assert out[((x // d) * (y // e)) % n] == x * y % m
            cover.add((x, y))
    assert len(cover) == m * m
    return len(classes) ** 2


def triangle(r, A):
    assert len(set(A)) == len(A) and max(A) * 3 < r
    assert all(x == y == z for x, y, z in product(A, repeat=3) if x + y == 2 * z)
    twice = {2 * a for a in A}
    output = []
    for i, j, k in product(range(r), repeat=3):
        a, b, d = (j - i) % r, (k - j) % r, (k - i) % r
        if a in A and b in A and d in twice:
            x, y, z = (i, a), ((j - b) % r, b), (i, d // 2)
            assert x == y == z
            output.append(x)
    assert sorted(output) == sorted(product(range(r), A))
    return len(output)


def prime_coloring(m):
    primes = [p for p in range(2, m + 1) if not any(p % q == 0 for q in range(2, p))]
    omega = {x: {p for p in primes if x % p == 0} for x in range(1, m + 1)}
    h = max(map(len, omega.values()))
    expected = Counter()
    for bits in product([0, 1], repeat=len(primes)):
        sides = [
            {p for p, b in zip(primes, bits, strict=True) if b == s} for s in range(2)
        ]
        a, b = [[x for x, P in omega.items() if P <= side] for side in sides]
        assert len({x * y for x, y in product(a, b)}) == len(a) * len(b)
        for x, y in product(a, b):
            expected[x, y] += 2 ** (len(omega[x]) + len(omega[y]))
    scale = 2 ** (len(primes) + 2 * h)
    for x, y in product(omega, repeat=2):
        assert Fraction(expected[x, y], scale) == Fraction(
            int(gcd(x, y) == 1), 2 ** (2 * h)
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    tested = sum(block(n) for n in range(1, 129))
    print(f"{tested} divisor blocks at all moduli through 128.")
    for n in range(1, 33):
        cyclic_quotient_characters(n)
    print(
        "Character addition exact and complex orthogonality checked through modulus 32."
    )
    print(
        "Supplied diagonals:",
        [triangle(11, [0, 1, 3]), triangle(44, [0, 1, 3, 4, 9, 10, 12, 13])],
    )
    for n in range(1, 26):
        prime_coloring(n)
    print(
        "All coupled retention probabilities and the unique product property through size 25."
    )
