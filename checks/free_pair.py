"""Test the optimized static energy by explicit fermion and oscillator states.

Full 3s Majoranas, including the unobserved slow polarization.  Work at
rho=1.  The vacuum derivative has zero and two oscillator quanta.  H1
accesses precisely the one-quantum sector.  Use the neutral inverse only.
No flight coefficient or Clifford trace contraction in the Fock calculation.
"""

from itertools import combinations
from math import sqrt

import numpy as np
from _clifford import gamma
from numpy.linalg import eigh


def make(G, rho):
    eig, V = eigh(rho)
    F = (V * np.sqrt(eig)) @ V.T
    a = G @ F
    W = (G[:, None] @ G - G @ G[:, None]) @ F / 2
    ell = np.einsum("iab,ab->i", G, rho)
    E = np.eye(len(a))
    target = np.einsum("ij,k->ijk", E, ell) - np.einsum("ik,j->ijk", E, ell)
    assert np.linalg.norm(np.einsum("iab,jkab->ijk", a, W) - target) < 1.0e-10
    L = np.einsum("jab,ijcb->iac", a, W)
    return ell, L + L.swapaxes(1, 2)


def static(G, rho):
    n, s = len(G) - 1, len(G[0])
    ell, B = make(G, rho)
    C = B + ell[:, None, None] * np.eye(s)
    M = G[0] @ C[0]
    H = np.eye(s) + M
    assert min(np.linalg.eigvalsh(H)) > 1.0e-9
    N = (C[1:] @ C[1:]).sum(axis=0)
    T = np.trace(np.linalg.solve(H, N))
    return (n * (n - 4) / 2 + s + n * s / 4 - T) / 4


rng = np.random.default_rng(5846329)
g = sqrt(2)


def dagger(A):
    return A.conj().T


def fermions(s):
    # First s complex occupation numbers pair rows 1 and 2.
    m = 3 * s // 2
    ix = np.arange(1 << m)
    masks = []
    for j in range(m):
        signs = np.array([(-1) ** (int(x) & ((1 << j) - 1)).bit_count() for x in ix])
        q = np.zeros((2**m, 2**m), complex)
        q[ix ^ (1 << j), ix] = signs
        masks.extend((q / sqrt(2), q * (1j * (1 - 2 * (ix >> j & 1))) / sqrt(2)))
    A = np.array(masks)
    number = np.array([(int(x) & ((1 << s) - 1)).bit_count() - s // 2 for x in ix])
    return (A[0 : 2 * s : 2], A[1 : 2 * s : 2], A[2 * s :]), number


def bilinear(A, B, M):
    z = sum(
        A[i] @ (M[i] @ B.reshape(len(B), -1)).reshape(B.shape[1:])
        for i in range(len(A))
    )
    assert np.linalg.norm(z + dagger(z)) < 1e-11
    return z


def sub(H, idx):
    return H[np.ix_(idx, idx)]


def explicit(B, ops):
    n, s = len(B) - 1, len(B[0])
    (a, b, c), N = ops
    Y = 1j * g * bilinear(a, b, B[0])
    D = len(N)
    I = np.eye(D)
    S = 2 ** (s // 2)
    ix = np.flatnonzero(N == 0)
    H = g * n * I + Y
    h, V = eigh(sub(H, ix))
    assert max(abs(h[:S])) < 1e-10 and h[S] > 1e-7
    P = np.zeros((D, S), complex)
    P[ix] = V[:, :S]
    # Cartesian tilts, with no spin trace or spin averaging.
    U = np.eye(S, dtype=complex) * (-n / 2)
    for v in (a, b):
        t = bilinear(v, c, np.eye(s)) @ P
        U += dagger(t) @ t / 2
    # z_i^2|0> = (|0> + sqrt(2)|2_i>)/2.
    # The diagonal part of the radial derivative cancels the spin energy.
    radial = (g * n * I + Y) @ P
    assert np.linalg.norm(radial) < 1e-10
    for i in range(2 * n):
        der = (g / sqrt(2)) * P / (2 * g)
        U += dagger(der) @ der / 2
    # Orthogonal two-quantum states in each antisymmetric wedge.
    for i, j in combinations(range(n), 2):
        for sign in (-1, 1):
            t = sign * P / 2
            U += dagger(t) @ t / 2
    for M in B[1:]:
        # Actual change of the occupied state from the neutral resolvent.
        W = 1j * g * bilinear(a, b, M) @ P
        assert np.linalg.norm(dagger(P) @ W) < 1e-10
        der = (dagger(V[:, S:]) @ W[ix]) / h[S:, None]
        U += dagger(der) @ der / 2
        # Two real oscillator rows into circular quanta carrying charge ±1.
        f = 1j * sqrt(g / 2) * bilinear(b, c, M) @ P
        k = 1j * sqrt(g / 2) * bilinear(c, a, M) @ P
        for q in (-1, 1):
            src = (f - 1j * q * k) / sqrt(2)
            assert np.linalg.norm(src[N != q]) < 1e-10
            j = np.flatnonzero(N == q)
            K = sub(H + g * I, j)
            assert np.linalg.eigvalsh(K)[0] > 1e-7
            U -= dagger(src[j]) @ np.linalg.solve(K, src[j])
    return U


def main():
    peak = 0.0
    for d, s in [(2, 2), (3, 4), (2, 4), (2, 6)]:
        G = np.stack([np.kron(np.eye(s // len(M)), M) for M in gamma(d)])
        ops = fermions(s)
        N = 2 ** (s // 2)
        I = np.eye(s)
        _, E = eigh(G[0])
        u = E[:, -1]
        T = rng.normal(size=(s, s))
        T = T @ T.T + 0.1 * I
        for label, rho in [
            ("uniform", I / s),
            ("generic", T / np.trace(T)),
            ("tilted", 0.97 * np.outer(u, u) + 0.03 * I / s),
        ]:
            ell, Bx = make(G, rho)
            B = Bx + ell[:, None, None] * I
            leading = d - 1 - abs(np.linalg.eigvalsh(Bx[0])).sum() / 2
            assert abs(leading) < 1e-10
            U = explicit(B, ops)
            ref = static(G, rho)
            err = np.linalg.norm(U - ref * np.eye(N))
            peak = max(peak, err)
            mass = min(np.linalg.eigvalsh(G[0] @ B[0]))
            low = min(np.linalg.eigvalsh(U))
            assert err < 1e-9 and low >= (s - 2 * d + 2) / 16 - 1e-10
            if s == 2 * d - 2:
                assert abs(low) < 1e-10
            if s > 2 * d - 2 and label == "tilted":
                assert mass < -0.8
            print(
                f"d={d} s={s} {label:7s} leading={leading:+.2e} min_mass={mass:+.5f} "
                f"min_U={low:.8f} floor={(s - 2 * d + 2) / 16:.6f} residual={err:.2e}"
            )
    print(f"max full slow-spin matrix error {peak:.3e}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    main()
