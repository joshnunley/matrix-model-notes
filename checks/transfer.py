"""Test the spin numerator and the two spectator terms in the channel kernel.

The calculation compares free Clifford states with tree-level gravity.
It takes the proposed pole residues as inputs. It does not simulate an
interacting trajectory or determine an absolute gravitational coupling.
"""

from itertools import combinations
from math import cos, pi, sin, sqrt

import numpy as np
from _clifford import gamma

g = gamma(9)
axes = list(combinations(range(9), 2))
E = np.eye(9)


def close(x, y):
    np.testing.assert_allclose(x, y, atol=3e-10, rtol=3e-10)


def gamma_vec(x):
    return np.einsum("i,ijk->jk", x, g)


states = np.arange(256)
weight = np.array([q.bit_count() for q in range(256)])

vac = np.zeros(256, complex)
vac[0] = 1
pair = {}
J = g[0] @ g[1]
for a in range(16):
    if a not in pair:
        b = np.flatnonzero(J[a])[0]
        j = len(pair) // 2
        pair[a] = (j, 0)
        pair[b] = (j, J[a, b])


def cliff(a):
    j, s = pair[a]
    m = 1 << j
    f = np.array([(-1) ** (p & (m - 1)).bit_count() for p in range(256)])
    if s:
        f = f * np.where(states & m, 1j * s, -1j * s)
    return states ^ m, f


flip = [cliff(a) for a in range(16)]


def c(a, x):
    idx, sgn = flip[a]
    return x[..., idx] * sgn


def rot(x, i, j, angle):
    G = g[i] @ g[j]
    for a, b in zip(*np.nonzero(np.triu(G, 1))):
        x = cos(angle / 4) * x + sin(angle / 4) * G[a, b] * c(a, c(b, x))
    return x


# Real orthogonal re-pairing of the two Majorana lists in the exterior algebra.
# Terms with both modes occupied pick up the determinant, mixed terms the
# parity across the open interval between the two creation operators.
def beam(s, alpha):
    x, y = sqrt(alpha), sqrt(1 - alpha)
    v = s.reshape(-1).copy()
    m = np.arange(65536)
    for j in range(8):
        a, b = 1 << (8 + j), 1 << j
        v[((m & a) > 0) & ((m & b) > 0)] *= -1
        l = m[((m & a) > 0) & ((m & b) == 0)]
        r = l ^ a ^ b
        # First particle creators precede the second, even though the first
        # index occupies the high byte of the flattened array.
        q = 1 - 2 * ((weight[l >> (9 + j)] + weight[l & (b - 1)]) % 2)
        v[l], v[r] = x * v[l] + y * q * v[r], y * q * v[l] - x * v[r]
    return v.reshape(256, 256)


def tensor_map():
    """Intertwiner from STF^2 to the 44 in the one-letter Clifford space."""
    tensors, cols = [], []
    for i, j in axes:
        for sign in (1, -1):
            u = (E[i] + 1j * sign * E[j]) / sqrt(2)
            v = vac.copy()
            # Send e0 + i e1 to ei + i sign ej by signed permutations.
            if j != 1:
                v = rot(v, 1, j, -sign * pi / 2)
            elif sign < 0:
                v = rot(v, 1, 8, pi)
            if i:
                v = rot(v, 0, i, -pi / 2)
            close(gamma_vec(u) @ np.array([c(a, v) for a in range(16)]), 0.0)
            tensors.append(np.outer(u, u).reshape(-1))
            cols.append(v)
    T, X = np.array(tensors).T, np.array(cols).T
    close(T.conj().T @ T, X.conj().T @ X)
    F = X @ np.linalg.pinv(T, rcond=1.0e-11)
    close(F @ T, X)
    close(F @ E.flatten(), 0)
    return F


def square(F, u):
    return F @ np.outer(u, u).reshape(-1)


def fermion_pairs():
    I = np.arange(65536)
    for j in range(8):
        a, b = 1 << (8 + j), 1 << j
        l = I[((I & a) > 0) & ((I & b) == 0)]
        r = l ^ a ^ b
        sign = 1 - 2 * ((weight[l >> (9 + j)] + weight[l & (b - 1)]) % 2)
        yield l, r, sign


pairs = list(fermion_pairs())


def frame(A, a, b):
    """Spin lift for p'=a p + b q, q'=-b p + a q."""
    x = A.reshape(-1).copy()
    for l, r, sign in pairs:
        x[l], x[r] = a * x[l] - b * sign * x[r], b * sign * x[l] + a * x[r]
    return x.reshape(A.shape)


eta = np.eye(11)
eta[:2, :2] = [[0, -1], [-1, 0]]
polarization_rng = np.random.default_rng(271456)


def dot(p, q):
    return p @ eta @ q


def covariant_momentum(m, p):
    return np.r_[-(p @ p) / (2 * m), -m, p]


def polarization(k, e):
    # Component with upper + is zero.
    eps = np.r_[(e @ k[2:]) / k[1], 0.0, e]
    assert abs(dot(k, eps)) < 1.0e-10
    return eps


def parts(mask):
    t = mask
    while t:
        yield t, mask ^ t
        t = (t - 1) & mask


def derivative(k, H):
    v = 1j * np.einsum("a,bc->abc", k, H)
    return 0.5 * (v.transpose(2, 0, 1) + v.transpose(2, 1, 0) - v)


def einstein(k, eps):
    """Solve each intermediate field in linear harmonic gauge at its order."""
    order = len(k) - 1
    mom = {
        m: sum(k[j] for j in range(order) if m & (1 << j)) for m in range(1, 1 << order)
    }
    H, Gamma, inv = {}, {}, {0: eta}
    max_gauge = 0.0

    def christoffel(m):
        result = np.zeros((11, 11, 11), complex)
        for i, j in parts(m):
            if i in H:
                result += np.einsum("ad,dbc->abc", inv[j], derivative(mom[i], H[i]))
        return result

    def ricci(m, C):
        p = 1j * mom[m]
        R = np.einsum("a,abc->bc", p, C) - np.einsum("c,aba->bc", p, C)
        for i, j in parts(m):
            if j:
                A, B = Gamma[i], Gamma[j]
                R += np.einsum("aad,dbc->bc", A, B) - np.einsum("acd,dba->bc", A, B)
        return R

    for j in range(order):
        m = 1 << j
        H[m] = np.outer(eps[j], eps[j])
        Gamma[m] = christoffel(m)
        inv[m] = -eta @ H[m] @ eta
        assert np.max(abs(ricci(m, Gamma[m]))) < 2.0e-11
    for depth in range(2, order):
        for legs in combinations(range(order), depth):
            m = sum(1 << a for a in legs)
            R = ricci(m, christoffel(m))
            p = mom[m]
            if abs(dot(p, p)) < 1.0e-11:
                raise ValueError("factorization pole")
            H[m] = -2 * R / dot(p, p)
            defect = H[m] @ eta @ p - 0.5 * np.trace(H[m] @ eta) * p
            max_gauge = max(max_gauge, np.linalg.norm(defect))
            inv[m] = -sum(eta @ H[i] @ inv[j] for i, j in parts(m))
            Gamma[m] = christoffel(m)
            assert np.max(abs(ricci(m, Gamma[m]))) < 1.0e-10 * max(1, np.max(abs(R)))
    m = (1 << order) - 1
    R = ricci(m, christoffel(m))
    pol = eta @ eps[-1]
    result = -(2**order) * (pol @ R @ pol)
    assert max_gauge < 1.0e-9
    return result


def t8(k, e):
    A, B, C, D = [eta @ (np.outer(p, u) - np.outer(u, p)) for p, u in zip(k, e)]
    t = np.trace
    return 8 * t(A @ B @ C @ D + A @ C @ B @ D + A @ C @ D @ B) - 2 * (
        t(A @ B) * t(C @ D) + t(A @ C) * t(B @ D) + t(A @ D) * t(B @ C)
    )


def circ():
    a, b = np.linalg.qr(polarization_rng.normal(size=(9, 2)))[0].T
    return (a + 1j * b) / sqrt(2)


rng = np.random.default_rng(5315)


def spincol(odd=None):
    a = rng.normal(size=256) + 1j * rng.normal(size=256)
    if odd is not None:
        a[weight % 2 != int(odd)] = 0
    return a / np.linalg.norm(a)


def invariants(F, x, y, L, S):
    # The three independent component tensors of a planar quadratic.
    t0, t1 = [square(F, e) for e in E[:2]]
    t2 = square(F, E[0] + E[1]) - t0 - t1
    basis = [t0, t1, t2]
    a = np.array([np.outer(t, x).flatten() for t in basis])
    b = np.array([frame(np.outer(t, y), L, S).flatten() for t in basis])
    return b.conjugate() @ a.T


def polynomial(v):
    x, y = v[..., 0], v[..., 1]
    return np.stack((x * x, y * y, x * y), axis=-1)


def tensor_check(F):
    angles = np.arange(32) * pi / 16
    b, a = np.meshgrid(angles, angles)
    phi = b - a
    n = np.stack((np.cos(a), np.sin(a)), axis=-1)
    n1 = np.stack((np.cos(b), np.sin(b)), axis=-1)
    high = abs(np.fft.fftfreq(len(angles)) * len(angles)) > 3.5
    mask = high[None, :] | high[:, None]
    errors, failures = [], []
    for L in (-0.5, 0.33, -0.8, 0.69):
        S = sqrt(1 - L * L)
        for x, y in [
            (vac, vac),
            (spincol(True), spincol(True)),
            (spincol(False), spincol(False)),
            (spincol(), spincol()),
        ]:
            M = invariants(F, x, y, L, S)
            z = np.array([1 + L * L, 1j * S * S]) / (2 * L)
            n0 = np.array([1.0, 0.0])
            p = polynomial((L * n0 - z) / S)
            p1 = polynomial((n0 - L * z) / S)
            atpole = p1 @ M @ p
            exact = S**4 * L**2 / 4 * np.vdot(y, x * L ** (weight - 4))
            first = abs(atpole - exact) / max(abs(exact), 0.001)
            # Differentiate by high circular modes in each angular argument.
            p = polynomial((L * n - n1) / S)
            p1 = polynomial((n - L * n1) / S)
            raw = np.einsum("ija,ab,ijb->ij", p1, M, p)
            U = np.bincount(
                weight, weights=(y.conj() * x).real, minlength=9
            ) + 1j * np.bincount(weight, weights=(y.conj() * x).imag, minlength=9)
            transport = np.sum(
                U * np.exp(1j * phi[..., None] * np.arange(-4, 5)), axis=-1
            )
            goal = S**4 * L**2 / 4 * transport
            d = 1 + L**2 - 2 * L * np.cos(phi)

            def err(r, denominator=d):
                return np.linalg.norm(np.fft.fft2(r / denominator)[mask])

            second = err(raw - goal) / max(err(goal), 1.0e-7)
            errors.append([first, second])
            failures.append(err(raw - 0.99 * goal) / max(err(goal), 1.0e-7))
    print(
        "graded contact cases",
        len(errors),
        "pole and real high-mode errors",
        np.max(errors, axis=0),
    )
    print("1% change, smallest relative discrepancy", min(failures))
    assert np.max(errors) < 1.0e-8 and min(failures) > 0.009


def transition(F, ranks, angle, p, boost, gauge):
    a, b, c, d = ranks
    N = a + b
    assert c + d == N and a <= c <= d <= b
    ma, mc = a * b / N, c * d / N
    n = E[0]
    m = np.cos(angle) * n + np.sin(angle) * E[1]
    A = p * sqrt(ma) * n
    B = p * sqrt(mc) * m
    k = [
        sgn * covariant_momentum(r, sgn2 * u + boost * r)
        for r, sgn, sgn2, u in zip(ranks, [1, 1, -1, -1], [1, -1, 1, -1], [A, A, B, B])
    ]
    assert np.max(abs(sum(k))) < 1.0e-12
    pol = [circ() for _ in range(4)]
    eps = [
        polarization(q, v if i < 2 else v.conj())
        for i, (q, v) in enumerate(zip(k, pol))
    ]
    if gauge:
        eps = [e + (0.05 + 0.01j) * rng.normal() * q for q, e in zip(k, eps)]
    assert max(abs(dot(e, e)) for e in eps) < 1.0e-10
    EH = einstein(k, eps)
    s, t, u = [-2 * dot(k[0], w) for w in k[1:]]
    K = (t8(k, eps) / 4) ** 2 / (s * t * u)
    initial = beam(np.outer(*(square(F, e) for e in pol[:2])), a / N)
    final = beam(np.outer(*(square(F, e) for e in pol[2:])), c / N)
    spin = np.vdot(final, rot(initial, 0, 1, -2 * angle))
    # Labeled amplitude before equal-species division. Include longitudinal
    # circle and the two Jacobians, Einstein coupling squared 16*pi^5.
    conversion = (ma * mc) ** 2.25 * 2 * pi**4 / sqrt(a * b * c * d)
    direct = EH * conversion

    def piece(i, j, r, sgn):
        # incoming spectator i, outgoing spectator j, exchanged particle r
        A2 = i * j / ((i + r) * (j + r))
        S = sqrt(1 - A2)
        proj = 1 + A2 - 2 * sgn * sqrt(A2) * np.cos(angle)

        def coupling(b):
            return 2 * pi**2 * (b + r) ** 0.25 * (b * r) ** 0.75

        return coupling(i) * coupling(j) * A2 * p * p / (2 * S**3 * proj)

    assert a < c
    v = piece(a, c, b - c, -1)
    w = piece(a, d, b - d, 1)
    amp = (v + w) * spin
    crossed = (
        2
        * pi**4
        * sqrt(N)
        * float(a * b * c * d) ** 1.75
        * p
        * p
        * spin
        / ((t * u) * (N / (p * p)) ** 2)
    )
    return [
        abs(direct - T) / max(abs(amp), 1.0e-7) for T in (amp, crossed, K * conversion)
    ], min(v, w) / (v + w)


def main():
    F = tensor_map()
    tensor_check(F)
    tests = []
    for ranks in (
        (1, 3, 2, 2),
        (1, 4, 2, 3),
        (2, 5, 3, 4),
        (2, 7, 4, 5),
        (1, 12, 3, 10),
        (11, 16, 13, 14),
    ):
        for theta in (0.4, 1.1, 1.57, 2.7):
            for boost in (0.0, 0.07):
                tests.append(
                    transition(
                        F,
                        ranks,
                        theta,
                        0.86 + rng.random(),
                        rng.normal(size=9) * boost,
                        boost > 0,
                    )
                )
    err, neg = zip(*tests)
    print(
        "Einstein cases",
        len(err),
        "relative errors (rank sum, compact, t8)",
        np.max(err, axis=0),
    )
    print("missing exchange relative error range", min(neg), max(neg))
    assert np.max(err) < 1.0e-7 and min(neg) > 0.03


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    main()
