"""Test the overlap identity and lower bound from tensors/static-cost.md."""

import numpy as np
from _clifford import gamma

rng = np.random.default_rng(278115)


def static(G, rho):
    # Spin formula in a frame with axis 0. Avoid the large tensor W here.
    n, s = len(G) - 1, len(G[0])
    ell = np.einsum("iab,ab->i", G, rho)
    terms = G @ rho @ G
    P = terms.sum(axis=0) - terms
    B = P @ G + G @ P + ell[:, None, None] * np.eye(s)
    M = G[0] @ B[0]
    np.testing.assert_allclose(M, M.T, atol=1.0e-10, rtol=0)
    assert abs(np.trace(M) - 2 * n) < 1.0e-9
    H = np.eye(s) + M
    eig = np.linalg.eigvalsh(H)
    assert min(eig) > 1.0e-9 and max(eig) < 2 + 1.0e-10
    term = np.trace(np.linalg.solve(H, (B[1:] @ B[1:]).sum(axis=0)))
    return (n * (n - 4) / 2 + s + n * s / 4 - term) / 4


def extra(d):
    if d <= 9:
        return gamma(d).astype(float)
    # Tensor with eight positive Clifford generators, grading on first factor.
    h = gamma(9)
    g = gamma(d - 8)
    return np.array(
        [np.kron(a, np.eye(len(g[0]))) for a in h[:8]] + [np.kron(h[8], b) for b in g],
        float,
    )


def orth(n):
    Q, R = np.linalg.qr(rng.standard_normal((n, n)))
    return Q * np.sign(R.diagonal())


def unit(n):
    x = rng.standard_normal(n)
    return x / np.linalg.norm(x)


def planes(L, a, b):
    n, m, _ = L.shape
    t = m - n
    V = (L @ b).T
    assert np.linalg.norm(V.T @ V - np.eye(n)) < 1.0e-10
    r = np.linalg.norm(a @ V) ** 2
    P = np.linalg.qr(V, mode="complete")[0][:, n:]
    Z = []
    for X in L:
        W = (L @ (X.T @ a)).T
        assert np.linalg.norm(W.T @ W - np.eye(n)) < 1.0e-9
        Q = np.linalg.qr(W, mode="complete")[0][:, n:]
        Z.append(np.linalg.norm(P.T @ Q) ** 2)
    if r > 1.0e-8 and t:
        u = (a @ V) / np.sqrt(r)
        c = np.einsum("i,iab->ba", u, L) @ a
        B = (L @ c).T
        Q = np.linalg.qr(B, mode="complete")[0][:, n:]
        assert np.linalg.norm(V.T @ B + B.T @ V - 2 * np.sqrt(r) * np.eye(n)) < 1.0e-9
        z = np.linalg.svd(P.T @ Q, compute_uv=False)
        assert min(z) ** 2 + 1.0e-9 >= r
    assert sum(Z) + 1.0e-9 >= t * r
    return (2 * t * (1 - r) + sum(Z) / 2) / 4, r, sum(Z)


def main():
    count = 0
    for d, k, it in [
        (2, 1, 6),
        (2, 2, 16),
        (2, 5, 16),
        (3, 1, 6),
        (3, 3, 12),
        (4, 1, 14),
        (5, 1, 8),
        (5, 2, 8),
        (6, 1, 12),
        (7, 1, 12),
        (8, 1, 12),
        (9, 1, 8),
        (9, 2, 7),
        (10, 1, 7),
        (11, 1, 4),
        (12, 1, 3),
    ]:
        base = extra(d)
        n = d - 1
        g = np.array([np.kron(np.eye(k), A) for A in base])
        if k > 1:  # allow opposite volume signs
            g[-1, : len(base[0]), : len(base[0])] *= -1
        s = len(g[0])
        m = s // 2
        t = m - n
        err = []
        margin = []
        sat = []
        mix = []
        for rep in range(it):
            G = np.einsum("ij,jab->iab", orth(d), g)
            E, W = np.linalg.eigh(G[0])
            assert max(abs(abs(E) - 1)) < 1.0e-11
            U = W[:, m:] @ orth(m)
            V = W[:, :m] @ orth(m)
            L = U.T @ G[1:] @ V
            b = unit(m)
            a = unit(m) if rep % 2 else np.einsum("i,iab->ab", unit(n), L) @ b
            p = rng.uniform(0.05, 0.95)
            u = np.sqrt(p) * U @ a + np.sqrt(1 - p) * V @ b
            v, r, _ = planes(L, a, b)
            S = static(G, np.outer(u, u))
            err.append(abs(v - S))
            margin.append(v - t * (1 - 0.75 * r) / 2)
            if not rep % 2:
                sat.append(v - t / 8)
            rho = 0.97 * np.outer(u, u) + 0.03 * np.eye(s) / s
            mix.append(static(G, rho) - t / 8)
            count += 1
        print(
            "d,s",
            d,
            s,
            "samples",
            it,
            "max error",
            max(err),
            "min improved margin",
            min(margin),
            "min r=1 gap",
            min(sat),
            "min full gap",
            min(mix),
            flush=True,
        )
        assert max(err) < 1.0e-8 and min(margin) > -1.0e-8 and min(mix) > -1.0e-8
        if n == 1:
            assert max(np.abs(sat)) < 1.0e-8
    print("total", count)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    main()
