"""Finite checks for the matrix index estimates and recovery functional.

Run with python checks/membranes.py. No files, network or data sets needed.
"""

from fractions import Fraction
from itertools import pairwise
from math import exp, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.testing import assert_allclose

PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def sphere(n):
    spin = (n - 1) / 2
    m = np.arange(n) - spin
    ladder = np.diag(np.sqrt((spin - m[:-1]) * (spin + m[:-1] + 1)), -1)
    return (
        np.array([(ladder + ladder.T) / 2, (ladder - ladder.T) / (2j), np.diag(m)])
        / spin
    )


def commutators(a):
    return np.array(
        [(a[i] @ a[j] - a[j] @ a[i]) / 1j for i, j in ((1, 2), (2, 0), (0, 1))]
    )


def lift(a):
    return sum(np.kron(p, x) for p, x in zip(PAULI, a))


def index(a, center):
    h = lift(a - np.asarray(center)[:, None, None] * np.eye(a.shape[1]))
    spectrum = np.linalg.eigvalsh(h)
    if min(abs(spectrum)) < 1e-10:
        raise ValueError("Probe too close to a zero eigenvalue.")
    return int(np.sign(spectrum).sum()) // 2


def current(a, k):
    eigenvalues, u = np.linalg.eigh(np.einsum("i,ijk->jk", k, a))
    wave = (u * np.exp(1j * eigenvalues)) @ u.conj().T
    return 2 * pi * np.einsum("ijk,kj->i", commutators(a), wave)


def finite_identities():
    rng = np.random.default_rng(481)
    peak = 0
    for n in (2, 3, 6, 9):
        g = rng.normal(size=(3, n, n)) + 1j * rng.normal(size=(3, n, n))
        a = sphere(n) + 0.07 * (g + g.conj().transpose(0, 2, 1))
        k = rng.normal(size=3)
        assert_allclose(np.cross(current(a, k), k), 0, atol=1e-11)
        assert_allclose(current(a.transpose(0, 2, 1), k), -current(a, k), atol=1e-11)
        for center in (np.zeros(3), 0.4 * k, 2 * k):
            x = a - center[:, None, None] * np.eye(n)
            h = lift(x)
            b = lift(commutators(x))
            r = np.kron(np.eye(2), (x @ x).sum(axis=0))
            assert_allclose(h @ h, r - b, atol=1e-12)
            for t in (0.03, 0.2, 0.8, 1.6):
                shift = t**2 * np.eye(2 * n)
                full = np.linalg.inv(h @ h + shift)
                bare = np.linalg.inv(r + shift)
                linear = np.trace(h @ bare @ b @ bare)
                remainder = np.trace(h @ full @ b @ bare @ b @ bare)
                err = abs(np.trace(h @ full) - linear - remainder)
                peak = max(peak, err)
                if abs(remainder) > np.linalg.norm(b @ bare) ** 2 / (2 * t) + 1e-9:
                    raise AssertionError("Resolvent remainder bound failed.")
                count = (abs(np.linalg.eigvalsh(h)) <= t).sum()
                bound = (np.linalg.eigvalsh(r) <= 4 * t**2).sum()
                bound += 25 / 9 * np.trace(b @ bare @ b @ bare).real
                if count > bound + 1e-10:
                    raise AssertionError("Low-mode count failed.")
    assert_allclose(peak, 0, atol=1e-9)
    print(f"48 resolvent tests, largest absolute trace discrepancy {peak:.2e}")


def partial_l1(n, order):
    # Formula (9) of index-estimate.md on the ball of radius 3, not all space.
    # For a spin sphere, Tr(F R^{-1/2}) points radially. Differentiate r^2 times
    # its radial component, then divide by 2 r^2. Split quadrature at the jump.
    spin = (n - 1) / 2
    z = np.linspace(-1, 1, n)
    nodes, weights = leggauss(order)
    total = 0
    for lo, hi, winding in ((0, 1, 1), (1, 3, 0)):
        radius = (lo + hi + nodes[:, None] * (hi - lo)) / 2
        r2 = radius**2 + 1 + 1 / spin - 2 * radius * z
        derivative = z * (2 * radius - radius**2 * (radius - z) / r2) / np.sqrt(r2)
        signed = winding * radius[:, 0] ** 2 - derivative.sum(axis=1) / (2 * spin)
        total += 2 * pi * (hi - lo) * (weights @ abs(signed))
    return total


def sphere_limits():
    # b(x)=x exp(-alpha |x|^2). After diagonalizing k·X and doing the radial
    # Fourier integral, the current test is the scalar sum below.
    alpha = 5 / 8
    boundary = 4 * pi * exp(-alpha)
    print("    N     energy   weak error   L1 on ball   sqrt(N) L1")
    for n in (4, 16, 64, 256, 1024):
        spin = (n - 1) / 2
        z = np.linspace(-1, 1, n)
        test = (
            2 * pi / spin * sum(z**2 * (3 - 2 * alpha * z**2) * np.exp(-alpha * z**2))
        )
        energy = n**2 * (spin + 1) / (2 * spin**3)
        l1 = partial_l1(n, 144)
        assert_allclose(l1, partial_l1(n, 80), rtol=2e-5)
        print(
            f"{n:5} {energy:10.5f} {abs(test - boundary):12.5f} {l1:12.6f} {l1 * sqrt(n):12.6f}"
        )
        if n <= 64:
            a = sphere(n)
            assert_allclose(n * np.linalg.norm(commutators(a)) ** 2 / 2, energy)
            for r in (0, 0.99, 1.01, 2):
                assert_allclose(index(a, [0, 0, r]), int(r < 1))
                assert_allclose(index(a.transpose(0, 2, 1), [0, 0, r]), -int(r < 1))
    assert_allclose([energy, test], [2, boundary], atol=0.015, rtol=0)


def blocks():
    a = sphere(9)
    zero = np.zeros_like(a)
    pair = np.concatenate(
        (
            np.concatenate((a, zero), axis=2),
            np.concatenate((zero, a.transpose(0, 2, 1)), axis=2),
        ),
        axis=1,
    )
    assert_allclose(current(pair, [0.3, -1, 0.5]), 0, atol=1e-11)
    assert_allclose(index(pair, [0.2, 0, 0]), 0)
    if np.linalg.norm(commutators(pair)) < 1:
        raise AssertionError("Cancellation control lost its matrix energy.")
    # Two spheres of radii 1 and 2. Optimize over the block fraction p.
    costs = [
        (2 / p + 32 / (1 - p), p) for p in (Fraction(j, 100) for j in range(1, 100))
    ]
    if min(costs) != (50, Fraction(1, 5)):
        raise AssertionError("Area allocation failed.")
    print("Opposite orientations cancel. Optimal fraction on 1% grid = 1/5, cost = 50.")


def torus_records(k, radii):
    """Classical trace and oriented area by two one-dimensional quadratures."""
    t = 2 * pi * np.arange(1024) / 1024
    circle = np.stack((np.cos(t), np.sin(t)))
    tangent = np.stack((-np.sin(t), np.cos(t)))
    phases, integrals = [], []
    for radius, wave in zip(radii, k.reshape(2, 2)):
        phase = np.exp(1j * radius * (wave @ circle))
        phases.append(phase.mean())
        integrals.append(2 * pi * radius * (tangent @ phase) / len(t))
    return phases[0] * phases[1], np.outer(*integrals)


def torus_limits():
    """Check projection, multiplicity and energy beyond three coordinates."""
    radii = 1.5, 0.75
    wave_vectors = np.random.default_rng(3024).normal(size=(4, 4))
    records = [torus_records(k, radii) for k in wave_vectors]

    for winding in (1, -1, 2, -2, 3):
        mass = 4 * pi**2 * radii[0] * radii[1] * abs(winding)
        target = mass**2 / (8 * pi**2)
        errors = []
        for n in (32, 64, 128, 256):
            # Clock times shift equals exp(-2 pi i winding/n) times shift times clock.
            clock = np.diag(np.exp(2j * pi * np.arange(n) / n))
            shift = np.roll(np.eye(n), -winding, axis=0)
            x = []
            for radius, u in zip(radii, (clock, shift)):
                x.extend(
                    (radius * (u + u.conj().T) / 2, radius * (u - u.conj().T) / (2j))
                )
            x = np.stack(x)
            # Within either circle the bracket vanishes. Only four components remain.
            c = (n / 1j) * (x[:2, None] @ x[2:] - x[2:] @ x[:2, None])
            energy = np.vdot(c, c).real / (2 * n)
            assert_allclose(energy / target, np.sinc(winding / n) ** 2, rtol=1e-11)
            discrepancy = np.zeros(2)
            for k, (density, current_ref) in zip(wave_vectors, records):
                lam, basis = np.linalg.eigh(np.einsum("i,iab->ab", k, x))
                wave = (basis * np.exp(1j * lam)) @ basis.conj().T
                current_n = 2 * pi * np.einsum("abij,ji->ab", c, wave) / n
                discrepancy = np.maximum(
                    discrepancy,
                    [
                        abs(np.trace(wave) / n - density),
                        np.linalg.norm(current_n - winding * current_ref) / mass,
                    ],
                )
            errors.append(discrepancy)
            # Project to ((x0 + x2)/sqrt(2), x1, x3). The two lobes have
            # opposite orientations. The central point is outside both.
            projection = np.stack(((x[0] + x[2]) / sqrt(2), x[1], x[3]))
            signs = [
                index(projection, [sign * radii[0] / sqrt(2), 0, 0])
                for sign in (-1, 0, 1)
            ]
            assert signs == [-winding, 0, winding]
        assert all(np.all(b < a / 3) for a, b in pairwise(errors))
        print(
            f"4D torus, winding {winding:+d}, N={n}, projected indices {signs}, "
            f"energy/limit {energy / target:.7f}, trace and area errors {errors[-1]}"
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    finite_identities()
    sphere_limits()
    blocks()
    torus_limits()
