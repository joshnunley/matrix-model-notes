"""Test the spin prediction on the full 256 x 256 outgoing space.

The only dynamical input used here is the normalized charge transport in a
two-particle channel. This code does not compute the probability of entering it.
"""

from fractions import Fraction as F
from math import acos, comb, cos, pi, sin, sqrt

import numpy as np
from tidal import axes, close, dot, g, rng

states = np.arange(256)
weight = np.array([q.bit_count() for q in range(256)])
odd = weight % 2 == 1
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


def transport(x, t):
    # n = sqrt(t)e1 + sqrt(1-t)e9. O_n = 2nn^T-I.
    ang = acos(sqrt(1 - t))
    x = rot(x, 0, 8, -ang)
    for i in range(0, 8, 2):
        x = rot(x, i, i + 1, pi)
    return rot(x, 0, 8, ang)


def polarizations():
    # Recover the graviton projector from the full orbit of oscillator
    # vacua. The complementary even space is the three-form.
    cols = []
    for i, j in axes:
        for G in (g[i] @ g[j], g[j] @ g[i]):
            v = rng.normal(size=256) + 1j * rng.normal(size=256)
            for a, b in zip(*np.nonzero(np.triu(G, 1))):
                v = (v - 1j * G[a, b] * c(a, c(b, v))) / 2
            cols.append(v / np.linalg.norm(v))
    A, d, _ = np.linalg.svd(np.array(cols).T, full_matrices=False)
    assert (d > 1.0e-8).sum() == 44
    H = A[:, :44] @ A[:, :44].conj().T
    close(H @ vac, vac)
    close(H[odd], 0)
    P = np.diag(odd.astype(float))
    C = np.eye(256) - H - P
    close(np.trace(C), 84)
    return [H, C, P]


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


def first(a, U):
    return c(a, U.T).T


def second(a, U):
    return (1 - 2 * odd[:, None]) * c(a, U)


def charge_check():
    s = rng.normal(size=(256, 256)) + 1j * rng.normal(size=(256, 256))
    alpha = 0.37
    W = beam(s, alpha)
    close(beam(W, alpha), s)
    for j in (0, 3, 7, 11, 15):
        A, B = first(j, W), second(j, W)
        close(beam(first(j, s), alpha), sqrt(alpha) * A + sqrt(1 - alpha) * B)
        close(beam(second(j, s), alpha), sqrt(1 - alpha) * A - sqrt(alpha) * B)
    print("Graded beam intertwines center and relative charges on general states")


def classify(P, wave, alpha):
    amp = beam(np.outer(vac, wave), alpha)
    law = np.abs(amp) ** 2
    hist = np.eye(9)[weight].T @ law @ np.eye(9)[weight]
    M = np.array([[np.vdot(amp, p @ amp @ q.T).real for q in P] for p in P])
    rho = amp @ amp.conj().T
    return hist, M, np.linalg.eigvalsh(rho)


def expected(t, alpha):
    p = np.zeros((9, 9))
    for r in range(5):
        prob = comb(4, r) * t**r * (1 - t) ** (4 - r)
        for j in range(2 * r + 1):
            p[j, 2 * r - j] = (
                prob * comb(2 * r, j) * (1 - alpha) ** j * alpha ** (2 * r - j)
            )
    return p


def check_projectors(P, t):
    y = transport(vac, t)
    close(P[0] @ y, y)
    close(y[0], (1 - t) ** 2)
    data = np.array([c(a, vac) for a in range(16)])
    a = transport(data, t)
    b = dot(np.array([sqrt(t)] + [0] * 7 + [sqrt(1 - t)])) @ np.array(
        [c(q, y) for q in range(16)]
    )
    # Both signs of the lift of the vector rotation yield the same even tensor.
    assert min(np.max(abs(a - b)), np.max(abs(a + b))) < 1.0e-10
    for j in range(0, 9, 2):
        f = y * (weight == j)
        close(P[0] @ f, f)
    return y


def run():
    charge_check()
    P = polarizations()
    records = []
    for t in [0, 0.03, 0.25, 0.5, 0.76, 0.91, 1]:
        y = check_projectors(P, t)
        for alpha in [0.01, 0.125, 1 / 3, 0.5, 0.62, 0.97]:
            hist, M, spec = classify(P, y, alpha)
            x = 4 * alpha * (1 - alpha) * t
            p = (1 - sqrt(max(0.0, 1 - x))) / 2
            close(spec, np.sort(p**weight * (1 - p) ** (8 - weight)))
            close(M[1, 1], 21 / 64 * (1 - (1 - x) ** 2) ** 2)
            close(M - np.diag(np.diag(M)), 0)
            close(hist, expected(t, alpha))
            close(M.sum(), 1)
            close(M[2, 2], (1 - (1 - 4 * alpha * (1 - alpha) * t) ** 4) / 2)
            close(hist[0, 0], (1 - t) ** 4)
            records.append((t, alpha, M))
            if alpha == 0.5:
                print(
                    "t",
                    t,
                    "equal split species [gg,gC,Cg,CC,psi psi]",
                    M[[0, 0, 1, 1, 2], [0, 1, 0, 1, 2]],
                )
    # Uniform n on S^8. E[t^j]=j!/(9/2)_j by beta integration.
    moments = [F(1)]
    for j in range(1, 5):
        moments.append(moments[-1] * F(2 * j, 7 + 2 * j))
    gsame = sum((-1) ** j * comb(4, j) * moments[j] for j in range(5))
    assert gsame == F(7, 15) and (1 - gsame) / 2 == F(4, 15)
    assert F(21, 64) * (1 - 2 * F(7, 11) + F(7, 15)) == F(7, 110)
    assert 1 - F(7, 110) - F(4, 15) == F(221, 330)
    print(
        "All occupation, species and Schmidt laws passed for 42 full 65536-state amplitudes"
    )
    print("Same circular gravitons, equal-rank gravitinos", gsame, (1 - gsame) / 2)
    return records


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    run()
