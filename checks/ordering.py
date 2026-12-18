"""Simultaneous charge squares. Uses a real pair with common n=-e9.
Complex combinations are computed before splitting into real charges.
"""

from itertools import combinations

import numpy as np
from _color import br, close, hermitian_basis, jordan, norm2, normal

from waves import G2, g, pairs

E = np.zeros((2, 16))
E[0, [2, 3, 8, 9]] = [1, -1, 1, 1]
E[1, [0, 1, 10, 11]] = [1, 1, -1, 1]
E /= 2
lam = E[0] + 1j * E[1]
U = (np.eye(9)[:8:2] + 1j * np.eye(9)[1:8:2]) / np.sqrt(2)
beta = np.array([[0, 1, -4, 3], [-1, 0, 2, -1], [4, -2, 0, -2], [-3, 1, 2, 0]])
ab = list(combinations(range(4), 2))
a, b = np.array(ab).T
L = np.fliplr(np.diag([1, -1, 1, 1, -1, 1]))
h = -2 * (g[2 * a] @ g[2 * b]) @ lam
A = g @ lam
D = -G2 @ lam
i, j = np.array(pairs).T
c = np.pad(beta, ((0, 1), (0, 1)))[i // 2, j // 2]
be = beta[a, b]
phase = (h @ h.T)[0, -1] / 8


def identities():
    close(E @ E.T, np.eye(2))
    close((g[:8:2] @ g[1:8:2]) @ lam, np.tile(1j * lam, (4, 1)))
    close(g[8] @ lam, -lam)
    close(U @ A, 0)
    close(A @ h.T, 0)
    close(abs(phase), 1)
    close(h @ h.T, 8 * phase * L)
    close(h @ h.conj().T, 8 * np.eye(6))
    # Projection to W for the different real charges
    close((g @ E[0]) @ h.T, 0)
    close((g @ E[1]) @ h.T, 0)
    close(h @ lam, 0)
    close(h @ lam.conj(), 0)
    # Project the full 36 pairs onto holomorphic pairs by the wedge.
    T = U[a][:, i] * U[b][:, j] - U[a][:, j] * U[b][:, i]
    close(h @ D.T, 8 * phase * L @ T)
    close(beta.sum(1), 0)
    print(
        f"Two real charges with common axis and Clifford bilinear phase {phase.real:+.0f}"
    )


def z(X):
    return np.einsum("ai,i...->a...", U, X)


def rotate(X):
    r = np.zeros_like(X)
    r[:8:2] = -X[1:8:2]
    r[1:8:2] = X[:8:2]
    return r


def potential_components(X):
    Z = z(X)
    F = br(X[i], X[j])
    W = br(Z[a], Z[b])
    H = be[:, None, None] * jordan(Z[a], Z[b])
    R = rotate(X)
    K = -c[:, None, None] * jordan(R[i], R[j])
    B = -(c[:, None, None] ** 2) * F / 8
    return F, W, H, K, B


def components(v, T):
    return np.einsum("ks,k...->s...", v, T)


def trace_wedge(F, H):
    return np.einsum("ab,aij,bji", L, F, H)


def charges(X, strength, diagnostics=False):
    F, W, H, K, B = potential_components(X)
    cos = np.cos(strength * c[:, None, None] / 2)
    sin = np.sin(strength * c[:, None, None] / 2)
    G = cos * F + 2 * sin * (K / np.where(c == 0, 1, c)[:, None, None])
    d = strength * be[:, None, None] / 2
    Wg = np.cos(d) * W + 2 * np.sin(d) * (H / be[:, None, None])
    close(components(D, K), components(h, H))
    close(components(D, G - F), components(h, Wg - W))
    close(trace_wedge(W, W), 0)
    close(trace_wedge(W, H), 0)
    close(trace_wedge(Wg, Wg), 0)
    close(norm2(G) / 2, norm2(F) / 2 + 2 * (norm2(Wg) - norm2(W)))
    Uc = components(D.real, G)
    Vc = components(D.imag, G)
    close(norm2(Uc), norm2(G))
    close(norm2(Vc), norm2(G))
    close(np.vdot(Uc, Vc), 0)
    if diagnostics:
        J = []
        for V in [D.real, D.imag]:
            ctr = norm2(components(V, K)) / 2
            corr = np.vdot(components(V, F), components(V, B)).real
            J.append((ctr, corr))
            close(ctr + corr, norm2(K) / 2 + np.vdot(F, B).real)
        return np.array(J), trace_wedge(H, H)
    return Uc, Vc


def pauli():
    p = np.array([[0, 1], [1, 0]])
    q = np.diag([1, -1])
    X = np.zeros((9, 2, 2))
    X[:8:2] = [p, p, q, q]
    coeff, err = charges(X, 0.38, True)
    close(coeff, [[1, -26], [9, -34]])
    assert abs(err) > 0.01
    print(
        f"Trace obstruction {err.real:+.3f}{err.imag:+.3f}i, contacts and corrections {coeff.tolist()}, totals {coeff.sum(1).tolist()}"
    )


def derivative_test(X, strength):
    # Differentiate exactly up to floating point by symmetric differences of quadratics.
    n = len(X[0])
    T = hermitian_basis(n)
    d = []
    for k in range(9):
        dd = []
        for v in T:
            Y = np.zeros_like(X)
            Y[k] = v
            h1 = np.array(charges(X + Y, strength)) - np.array(charges(X - Y, strength))
            h0 = np.array(charges(X + Y, 0)) - np.array(charges(X - Y, 0))
            dd.append(np.einsum("asij,bji->asb", (h1 - h0) / 2, T))
        d.append(dd)
    d = np.array(d)
    d = d[:, :, 0] + 1j * d[:, :, 1]
    close(np.einsum("is,icsb->cb", A, d), 0)
    close(np.einsum("is,ictb->scbt", A, d), 0)
    close(
        np.einsum("is,ictb->scbt", A.real, d.real),
        np.einsum("is,ictb->scbt", A.imag, d.imag),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    identities()
    pauli()
    for n in (1, 2, 3, 5):
        T = hermitian_basis(n)
        X = np.einsum("ia,ajk->ijk", normal((9, n * n)), T)
        if n <= 2:
            derivative_test(X, 0.781)
        for strength in (-2.1, 0.001, 1.3):
            vals, obs = charges(X, strength, True)
            if n == 1:
                close(obs, 0)
            else:
                assert abs(obs) > 1.0e-5
    print(
        "Full phase, pair contraction, kinetic and spin cross terms checked, plus commuting control"
    )
