"""Exact degree-nine single-harmonic certificates, plus two independent regulators."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb, pi, prod

import numpy as np
from _clifford import gamma

POLES = {2: F(1), 4: F(1, 3), 6: F(2, 15), 8: F(17, 315)}


def sign(seq):
    return (-1) ** sum(x > y for i, x in enumerate(seq) for y in seq[i + 1 :])


def sum_half(hist):
    """Partial fractions of sum c / prod_{e in key} (r-e), then sum r half-integral."""
    out = Counter()
    for seq, c in hist.items():
        m = Counter(seq)
        for a, b in m.items():
            A = [F(c)] + [F(0)] * (b - 1)
            for r, t in m.items():
                if r == a:
                    continue
                # Taylor coefficients of (a-r+x)^(-t)
                h = [
                    F((-1) ** j * comb(j + t - 1, j), (a - r) ** (t + j))
                    for j in range(b)
                ]
                A = [sum(A[j - i] * h[i] for i in range(j + 1)) for j in range(b)]
            for j, v in enumerate(A):
                out[b - j] += v
    assert out[1] == 0
    return {j: out[j] * POLES[j] for j in POLES if out[j]}


def color_two():
    # Anchor the first constant, then enumerate the cyclic orders.
    # Each signed color factor J_a maps a row k to 3-a-k or zero.
    hist = Counter()
    finite = F(0)
    for perm in permutations(range(1, 9)):
        seq = (0,) + perm
        val = 0
        for k in (1, 2):
            p = k
            c = 1
            for i in seq:
                a = i // 3
                if p == a:
                    c = 0
                    break
                c *= 1 if p == (a + 1) % 3 else -1
                p = 3 - a - p
            if p == k:
                val += c
        if not val:
            continue
        val *= sign(seq)
        n = 0
        offsets = []
        for i in seq:
            offsets.append(n)
            n += (0, 1, -1)[i % 3]
        assert n == 0
        hist[tuple(sorted(offsets))] += val
    for seq, c in hist.items():
        for x in (F(-1, 2), F(1, 2)):
            if all(abs(x - y) == F(1, 2) for y in seq):
                finite += c / prod(x - y for y in seq)
    assert finite == -61440
    result = sum_half(hist)
    assert result == {2: F(-35035, 18), 4: F(-200, 3), 6: 16}
    print("N=2, exact two-mode truncation", finite, "continuum powers of pi", result)
    return sum(float(v) * pi**j for j, v in result.items())


def generators(n):
    # Upper 3 by 3 in n colors.
    H = []
    for a, b in combinations(range(3), 2):
        T = np.zeros((n, n), complex)
        T[a, b] = 1
        H.extend([T + T.T, 1j * (T - T.T)])
    for a in (1, 2):
        Z = np.zeros((n, n))
        Z[0, 0] = 1
        Z[a, a] = -1
        H.append(Z)
    return np.array([1j * (np.kron(z, np.eye(n)) - np.kron(np.eye(n), z.T)) for z in H])


def general(n):
    # All products are Gaussian integers. Track a bound for exact representability.
    J = generators(n)
    W = {0: np.eye(n * n)}
    for k in range(1, 128):
        W[k] = sum(
            (-1) ** ((k >> (j + 1)).bit_count()) * W[k ^ (1 << j)] @ J[j]
            for j in range(7)
            if k >> j & 1
        )
    T = np.zeros(8, complex)
    for a in range(128):
        sg = (-1) ** sum((a >> (j + 1)).bit_count() for j in range(7) if not a >> j & 1)
        T[a.bit_count()] += sg * np.trace(J[6] @ W[a] @ J[7] @ W[127 - a])
    # Row sum norm <=2 per generator. Even an absolute expansion costs
    # at most n^2 * 7! * 2^9 per T_j (integer components).
    assert n * n * 5040 * 512 < 2**50
    left = [2592, 2592, 144 * (12 - n), 144 * (12 + n)]
    assert np.array_equal(T, left + left[::-1])
    coeff = sum_half(
        {
            tuple([0] * (9 - j) + [1] * j): -4 * (-1) ** (j - 1) * int(T[j - 1].real)
            for j in range(1, 9)
        }
    )
    assert coeff == {
        2: 988416 + 16128 * (n - 3),
        4: 84096 - 384 * (n - 3),
        6: F(48384 - 768 * (n - 3), 5),
        8: F(39168, 35),
    }
    print(f"N={n} color coefficients", left, "continuum powers of pi", coeff)
    return sum(float(v) * pi**j for j, v in coeff.items())


def matsubara(A, B, C, n):
    # Direct trace of (D^-1 V)^9/18 with cos and sin multiplication.
    r = np.arange(2 * n) - n + 0.5
    K = np.kron(np.diag(1 / r), A).astype(complex)
    K += np.kron(np.diag(1 / r[1:], -1), (B - 1j * C) / 2)
    K += np.kron(np.diag(1 / r[:-1], 1), (B + 1j * C) / 2)
    y = np.trace(np.linalg.matrix_power(K, 9)) / 18
    assert abs(y.real) < 1e-5
    return y.imag


def numeric(c2, c3):
    G = gamma(9)
    J = np.zeros((3, 3, 3), int)
    for a in range(3):
        J[a, (a + 1) % 3, (a + 2) % 3] = 1
        J[a, (a + 2) % 3, (a + 1) % 3] = -1
    A, B, C = [sum(np.kron(J[a], G[3 * a + j]) for a in range(3)) for j in range(3)]
    vals = [matsubara(A, B, C, n) for n in [1, 2, 4, 6]]
    print("Direct two-color Matsubara", vals)
    assert vals[0] == -61440 and abs(vals[-1] - c2) < 3.0e-5
    # Rotating frame is periodic, with an added constant spin connection.
    S = np.kron(np.eye(3), sum(G[3 * a + 2] @ G[3 * a + 1] for a in range(3)) / 2)
    value = 0j
    for r in range(-18, 19):
        K = np.linalg.solve(S + 1j * r * np.eye(48), 1j * (A + B))
        value += np.trace(np.linalg.matrix_power(K, 9)) / 18
    print("Independent rotating-frame trace", value)
    assert abs(value - 1j * c2) < 1.0e-7
    J = generators(3)
    A = sum(np.kron(J[i], G[i + 2]) for i in range(7))
    B, C = np.kron(J[6], G[0]), np.kron(J[7], G[1])
    vals = [matsubara(A, B, C, n) for n in [2, 4]]
    print("Direct three-color Matsubara", vals, "continuum", c3)
    assert abs(vals[-1] - c3) < 1.0e-4 * abs(c3)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    c2 = color_two()
    c3 = general(3)
    general(4)
    general(5)
    numeric(c2, c3)
