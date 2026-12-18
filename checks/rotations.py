"""Test quantum preparation with noncommuting color and spin rotations.
Use a graph f(y)=M y+v y_1^2 so the two-endpoint graph matrix depends on
one symmetric operator. This makes its Weyl evaluation particularly simple.
"""

import numpy as np
from numpy.polynomial.legendre import leggauss
from trial_sphere import G, ad, close, hermitian_basis, power, sphere

rng = np.random.default_rng(20458)
M = rng.normal(size=(4, 5)) * 0.23
v = rng.normal(size=4) * 0.35


def embed(Y):
    return np.concatenate(
        (Y, np.einsum("ij,jab->iab", M, Y) + v[:, None, None] * (Y[0] @ Y[0]))
    )


def skew_exp(S):
    w, U = np.linalg.eigh(1j * S)
    E = (U * np.exp(-1j * w)) @ U.conj().T
    close(E.imag, 0)
    return E.real


def graph_coeffs(p):
    C = np.broadcast_to(M, p.shape + M.shape).copy()
    C[..., 0] += p[..., None] * v
    P, R = np.linalg.eigh(np.swapaxes(C, -1, -2) @ C)
    a = np.sqrt(1 + P)
    b = np.sqrt(np.maximum(P, 0))
    angle = np.arctan(b)
    k = np.ones_like(b)
    np.divide(angle, b, where=b > 1e-8, out=k)
    return (R * a[..., None, :]) @ np.swapaxes(R, -1, -2), (
        (C @ R) * k[..., None, :]
    ) @ np.swapaxes(R, -1, -2)


def solve(Y, T, quad=12):
    # Hermitian and anti-Hermitian lifts and the conjugate transpose involution.
    n = len(Y[0])
    d = n * n
    u = Y[0] @ T + T @ Y[0]
    s = np.einsum("aij,bji->ab", T, u).real
    x, O = np.linalg.eigh(s)
    _, K = graph_coeffs(x)
    S = np.zeros((16 * d, 16 * d))
    for a in range(4):
        for b in range(5):
            S += 0.5 * np.kron((O * K[:, a, b]) @ O.T, G[5 + a] @ G[b])
    U = skew_exp(S)
    # Integral of the linear insertion between the two powers of s.
    points, weights = leggauss(quad)
    avg = np.zeros((d, d, 5, 5))
    for t, w in zip((points + 1) / 2, weights / 2):
        avg += w * graph_coeffs(t * x[:, None] + (1 - t) * x[None, :])[0]
    first = O.T @ np.array([-ad(a, T) for a in Y]) @ O
    B = np.einsum("uvij,juv->iuv", avg, first)
    Wp = sum(np.kron(O @ a @ O.T, g) for a, g in zip(B, G))
    J = np.kron(np.eye(d), G[6] @ G[7] @ G[8])
    q = np.kron(np.eye(d), G[5])
    close(S + S.T, 0)
    close(U @ U.T, np.eye(16 * d))
    close(Wp + Wp.T, 0)
    close(J @ Wp + Wp @ J, 0)
    close(q @ Wp + Wp @ q, 0)
    close(J @ q + q @ J, 0)
    return U, Wp, J


def check(n):
    T = hermitian_basis(n)
    d = n * n
    x, y, z = sphere(n)
    Y = np.array([z, x, y, (x @ y + y @ x) * 0.2, (y @ y - z @ z) * 0.2])
    X = embed(Y)
    D = np.array([ad(a, T) for a in X])
    L = D.reshape(-1, d).T @ D.reshape(-1, d)
    h = 1 / n
    B = power(L + 2 * h * np.eye(d), 0.5)
    Bi = np.linalg.inv(B)
    # Trace gain for noncommuting L and D. The sign is important.
    W1 = sum(A.T @ B @ A for A in D)
    gap = np.trace(Bi @ Bi @ W1) - np.trace(Bi @ L)
    assert gap > 1e-8
    W2 = sum(A.T @ B @ B @ A for A in D)
    assert np.linalg.eigvalsh(Bi @ W2 @ Bi - (Bi @ W1 @ Bi) @ (Bi @ W1 @ Bi))[0] > -1e-8
    # Partial trace of covariance from arbitrary Hermitian basis.
    Ls = power(B, -0.5)
    H = np.einsum("ab,aij->bij", Ls, T)
    vec = T.reshape(d, d).T
    partial = np.einsum("ijkj->ik", (vec @ Bi @ vec.conj().T).reshape(n, n, n, n))
    close((H @ H).sum(axis=0), partial)
    W = -sum(np.kron(a, g) for a, g in zip(D, G))
    U, Wp, J = solve(Y, T)
    err = U @ Wp @ U.T - W
    K = U @ (Wp + np.sqrt(h) * J) @ U.T
    absinv = power(K.T @ K, -0.5)
    P = K @ absinv
    # Direct matrix check of the weighted variational inequality (13).
    loss = sum(np.abs(np.linalg.eigvalsh(1j * W))) - np.sum(P * W)
    bound = np.trace((W - K).T @ (W - K) @ absinv) / 2
    assert -0.00001 < loss < bound + 0.00001
    # Commuting tuples give the exact spin lift even with coincident points.
    A = np.array([np.diag(row) for row in rng.normal(size=(5, n))])
    X0 = embed(A)
    U0, W0, _ = solve(A, T, 24)
    target = -sum(np.kron(ad(a, T), g) for a, g in zip(X0, G))
    close(U0 @ W0 @ U0.T, target)
    if n == 3:
        # Color change of basis at a noncommuting tuple.
        R = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))[0]
        F = np.einsum("aij,bji->ab", T, R @ T @ R.conj().T).real
        rot = np.kron(F, np.eye(16))
        U2, W2, _ = solve(R @ Y @ R.conj().T, T)
        close(rot @ Wp @ rot.T, W2)
        close(rot @ U @ rot.T, U2)
    print(
        "rank",
        n,
        f"trace gain {gap:.6g}",
        "pair rotation error rms %.6g" % (np.linalg.norm(err) / (4 * n)),
        "loss/bound %.6g" % (loss / bound),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    for n in range(2, 6):
        check(n)
    print("all tests passed including conjugation covariance at rank three")
