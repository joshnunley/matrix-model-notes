"""Integer Clifford calculation for transverse, time-independent fluxes.
No nonlinear equations are solved numerically. Small matrices use SymPy over Q.
"""

from itertools import combinations

import numpy as np
import sympy as sp
from _color import br, close, g, hermitian_basis, jordan, norm2, normal

I = np.eye(16, dtype=np.int64)
ep = I[0]
A = g @ ep
axis = 1  # gamma_2 ep=ep
T = [i for i in range(9) if i != axis]
W = I[1:8]
pairs = list(combinations(range(9), 2))
triples = list(combinations(range(9), 3))
G2 = np.stack([g[i] @ g[j] for i, j in pairs])
G3 = np.stack([g[i] @ g[j] @ g[k] for i, j, k in triples])
D = -G2 @ ep


def exact(a, b):
    assert np.all(a == b), np.max(abs(a - b))


def basic():
    exact(A @ A.T, np.eye(9))
    exact(A[axis], ep)
    exact(g[axis] @ W.T, W.T)
    exact(g[axis] @ A[T].T, -A[T].T)
    exact(A @ W.T, 0)
    sk = np.concatenate([G2, G3]).reshape(120, -1)
    exact(sk @ sk.T, 16 * np.eye(120))
    # The spin generators with both indices transverse span so(8) on S+.
    Gtr = G2[[axis not in p for p in pairs]]
    pos = I[:8]
    x = (pos @ Gtr @ pos.T).reshape(28, -1)
    exact(x @ x.T, 8 * np.eye(28))
    print(
        "Symmetric Clifford generators, skew basis 36+84, transverse rank 28 verified"
    )


def kernel():
    xyz = [(i, j, b) for i in T for j in T if j >= i for b in range(7)]
    free = np.zeros((len(xyz), 9, 9, 16), dtype=np.int64)
    for a, (i, j, b) in enumerate(xyz):
        free[a, i, j] = free[a, j, i] = W[b]
    M = np.einsum("ist,bijt->bjs", g, free)[:, T, 8:].reshape(len(xyz), -1)
    sols = sp.Matrix(M.T).nullspace()
    assert len(sols) == 189, len(sols)
    S = np.stack([np.array([int(v) for v in col], dtype=np.int64) for col in sols])
    exact(S @ M, 0)
    assert np.linalg.matrix_rank(S) == len(S)
    r = (S @ free.reshape(len(xyz), -1)).reshape(len(S), 9, 9, 16)
    print(
        "Monogenic constraints",
        M.T.shape,
        "rank",
        len(xyz) - len(r),
        "integral kernel",
        len(r),
    )
    return r


def tensors(r):
    exact(r, r.swapaxes(-2, -3))
    exact(r @ A.T, 0)
    exact(r[..., axis, :, :], 0)
    exact(np.einsum("ist,...ijt->...js", g, r), 0)
    exact(np.einsum("...iis->...s", r), 0)
    U = np.einsum("is,...ijt->...jst", A, r)
    theta = 4 * (U - U.swapaxes(-1, -2))
    exact(theta @ ep, 0)
    exact(theta @ A.T, -4 * r.swapaxes(-1, -2))
    K = r @ D.T
    coeff = np.zeros(r.shape[:-1] + (9, 9), dtype=np.int64)
    i, j = np.array(pairs).T
    coeff[..., i, j] = K
    coeff[..., j, i] = -K
    B = (
        coeff
        + np.einsum("...abcd->...adbc", coeff)
        + np.einsum("...abcd->...acdb", coeff)
    )
    i, j, k = np.array(triples).T
    V = B[..., i, j, k]
    exact(np.einsum("...ja,ast->...jst", V, G3), theta)
    exact(np.einsum("...iijk->...jk", B), 0)
    exact(
        B
        - np.einsum("...ijkl->...jikl", B)
        + np.einsum("...ijkl->...jkil", B)
        - np.einsum("...ijkl->...jkli", B),
        0,
    )
    exact(V @ V.swapaxes(-1, -2), 2 * np.einsum("...iks,...jks->...ij", r, r))
    return theta, B, K


def example():
    # One-based entries, symmetric in i,j. Entries not listed are zero.
    entries = [
        (1, 3, 6, -1),
        (1, 4, 4, -1),
        (1, 5, 2, -1),
        (1, 6, 5, 1),
        (1, 7, 6, 1),
        (1, 8, 4, -1),
        (1, 8, 6, -1),
        (1, 9, 7, -1),
        (3, 5, 2, -1),
        (4, 7, 7, 1),
        (5, 8, 8, 1),
        (5, 9, 3, 1),
        (6, 8, 3, 1),
    ]
    r = np.zeros((9, 9, 16), dtype=np.int64)
    for i, j, a, z in entries:
        r[i - 1, j - 1, a - 1] = r[j - 1, i - 1, a - 1] = z
    theta, B, K = tensors(r)
    assert sp.Matrix(theta.reshape(-1, 16)).rank() == 15
    assert sp.Matrix(theta.reshape(9, -1)).rank() == 8
    print(
        "13-entry example has 8 independent derivatives and a one-dimensional common spinor kernel"
    )
    return r, theta, B, K


def full_covariant(r, theta, B, x):
    # gamma_+ = 2 E12, gamma_- = E21. The related lower component is -R/2.
    small = np.eye(2, dtype=np.int64)
    up = 2 * np.kron(np.outer(small[0], small[1]), I)
    dn = up.T // 2
    exact(up @ dn + dn @ up, 2 * np.eye(32))
    gam = np.stack([np.kron(np.diag([1, -1]), a) for a in g])
    gi, gj, gk = np.array(triples).T
    matrix3 = gam[gi] @ gam[gj] @ gam[gk]
    i, j = np.array(pairs).T
    matrix2 = gam[i] @ gam[j]
    form = x @ B.reshape(9, -1)
    form = form.reshape(9, 9, 9)
    th = np.einsum("a,aij->ij", form[gi, gj, gk], matrix3)
    slash = dn @ th
    dR = np.einsum("ijs,j->is", r, x)
    R = x @ dR // 2
    exact(2 * R, x @ dR)
    dP = 2 * (dR @ R)
    spin = np.r_[2 * ep, -R]
    # Twelve times the flux part of the spinor equation, applied to twice the spinor.
    plus = up @ slash - 3 * th
    exact(plus @ spin, -3 * dn @ np.einsum("i,ijk->jk", dP, gam) @ spin)
    exact(dn @ slash, 0)
    for a in range(9):
        omega = gam[a] @ slash + 3 * dn @ np.einsum("b,bij->ij", form[a, i, j], matrix2)
        exact(omega @ spin, -12 * np.r_[0 * ep, dR[a]])
    # Failure if one instead uses a lower block 1/12.
    alt = plus.copy()
    alt[16:, 16:] //= 3
    assert np.any(alt @ spin != plus @ spin)


def matrix_test(r, theta, B, K):
    for n in (1, 2, 3, 5):
        colors = hermitian_basis(n)
        X = np.einsum("ia,ajk->ijk", normal((9, n * n)), colors)
        i, j = np.array(pairs).T
        z = jordan(X[:, None], X[None, :])
        R = np.einsum("ijs,ijkl->skl", r, z) / 2
        Y = br(X[:, None], X[None, :])
        L = np.einsum("ks,sij,kji", D, R, Y[i, j])
        H = np.einsum("abcd,abij,cdji", B, z, Y, optimize=True) / 8
        close(L, H)
        # Recover the spin term by analytic differentiation in the color variables.
        dR = np.einsum("ijs,jkab->iksab", r, jordan(X[:, None], colors[None, :]))
        dR = np.einsum("iksab,lba->ikls", dR, colors)
        M = np.einsum("it,ikls->klts", A, dR)
        J = np.einsum("jab,kbr,lra,jts->klts", X, colors, colors, theta, optimize=True)
        # Tr X T_k T_l symmetrized in k,l
        close(4 * (M - M.transpose(1, 0, 3, 2)), (J + J.swapaxes(0, 1)) / 2)
        close(norm2(R), np.einsum("ijs,kls,ijab,klba", r, r, z, z, optimize=True) / 4)
    print(
        "Single trace, radial three-form gauge, color derivative and square agree through N=5"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    basic()
    allr = kernel()
    tensors(allr)
    print(
        "All 189 basis tensors pass the flux, closure, divergence and metric equations"
    )
    q = example()
    rand = np.random.default_rng(7891)
    for i in range(3):
        r = rand.integers(-1, 2, size=189) @ allr.reshape(189, -1)
        r = r.reshape(9, 9, 16)
        test = (r, *tensors(r))
        for j in range(5):
            full_covariant(*test[:3], 2 * rand.integers(-2, 3, size=9))
    full_covariant(*q[:3], 2 * np.arange(9))
    print(
        "Full 32 components of the Killing equation passed, replacing 1/4 by 1/12 fails"
    )
    matrix_test(*q)
