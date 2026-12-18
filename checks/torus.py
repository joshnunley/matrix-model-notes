"""Torus control independent of the round sphere frequency formula.
This checks the gap-weighted bounds and computes the infinitesimal lift mean.
"""

import numpy as np
from rotations import embed, solve
from trial_sphere import G, ad, close, hermitian_basis, power

rng = np.random.default_rng(8385)


def graph(n):
    k = np.arange(n)
    u = np.diag(np.exp(2j * np.pi * k / n))
    v = np.roll(np.eye(n), 1, axis=0)

    def cs(A):
        return [(A + A.conj().T) / 2, (A - A.conj().T) / (2j)]

    base = np.array(cs(u) + cs(v))
    fifth = (base[0] @ base[2] + base[2] @ base[0]) * 0.18
    return np.concatenate([base, fifth[None]])


def check(n):
    T = hermitian_basis(n)
    Y = graph(n)
    X = embed(Y)
    d = n * n
    D = np.array([ad(x, T) for x in X])
    h = 1 / n
    A = sum(a.T @ a for a in D[:4])
    L = sum(a.T @ a for a in D)
    pred = 4 * np.sin(np.pi * np.arange(n) / n) ** 2
    freq = (pred[:, None] + pred[None, :]).ravel()
    close(np.linalg.eigvalsh(A), np.sort(freq))
    B = power(L + h * np.eye(d), 0.5)
    Bi = power(L + h * np.eye(d), -0.5)
    vec = T.reshape(d, d).T
    part = lambda a: np.einsum("ijkj->ik", (vec @ a @ vec.conj().T).reshape(n, n, n, n))
    exact = np.sum((freq + h) ** (-0.5)) / n
    close(part(power(A + h * np.eye(d), -0.5)), exact * np.eye(n))
    assert np.linalg.norm(part(Bi), 2) <= exact + 1.0e-8
    assert np.linalg.eigvalsh(power(A + h * np.eye(d), -0.5) - Bi)[0] > -1.0e-8
    print(
        "torus rank",
        n,
        f"max partial inverse/N {np.linalg.norm(part(Bi), 2) / n:.6f} flat bound {exact / n:.6f}",
    )
    if n > 5:
        return
    Z = np.einsum("ik,kab->iab", rng.normal(size=(5, d)), T)
    Z = Z / np.linalg.norm(Z)
    e = 1.0e-5
    U, W, J = solve(Y, T, 18)
    up = solve(Y + e * Z, T, 18)[0]
    um = solve(Y - e * Z, T, 18)[0]
    omega = U.T @ (up - um) / (2 * e)
    np.testing.assert_allclose(omega + omega.T, 0.0, atol=2.0e-8)
    K = W + np.sqrt(h) * J
    inv = power(K.T @ K, -0.5)
    polar = K @ inv
    full = -sum(np.kron(a, g) for a, g in zip(D, G))
    phase = np.sum(omega * polar) / 4
    assert abs(phase) <= np.sqrt(16 * d) * np.linalg.norm(omega) / 4 + 1.0e-8
    defect = U.T @ full @ U - K
    # Evaluate the effective defect and the two weighted factors separately.
    Bf = np.kron(B, np.eye(16))
    Bfi = np.kron(Bi, np.eye(16))
    H = defect.T @ defect
    bound1 = np.trace(Bf @ inv @ inv)
    bound2 = np.trace(Bfi @ H @ H)
    assert np.trace(H @ inv) ** 2 <= bound1 * bound2 + 1.0e-7
    print(
        f"  phase direction {phase:.6g} inverse/N² {bound1 / d:.6g} fourth defect {bound2:.6g}"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    for n in (3, 4, 5, 7, 10, 14):
        check(n)
    for n in (32, 128, 512, 2048):
        eig = 4 * np.sin(np.pi * np.arange(n) / n) ** 2
        y = eig[:, None] + eig[None, :] + 1 / n
        print(
            "flat spectral control",
            n,
            f"mean inverse {np.mean(y ** (-0.5)):.6f} mean inverse square {np.mean(y ** (-1)):.6f}",
        )
