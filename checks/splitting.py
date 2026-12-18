"""Rank splitting of the soft angular kernel. Requires python-flint and numpy.

Arb balls for pole projection, Rayleigh deviations and residuals. Numpy
eigenvalues are just diagnostics of which isolated branch is being tested.
"""

import argparse
from math import comb, factorial

import numpy as np
from flint import arb, ctx

ctx.prec = 184
B = arb.pi() * 35 / 32768
c0 = B * 8 / 7
Cdiag = arb(720) * arb(7).zeta() / (2 * arb.pi()) ** 6 * 35 / 4096


def pole_sequence(a, b, dx, k):
    A = a / b
    W = 2 * A**5 - 16 * A**3 / 3 + 22 * A / 5
    if dx:
        W += (1 - A * A) ** 3 * (2 * ((a + b) / (2 * abs(dx))).log())
    K = W * 35 / (32 * b)
    yield K
    old = arb(0)
    for l in range(k):
        new = ((2 * l + 7) * (A * K - (1 / b if l == 0 else 0)) - l * old) / (l + 7)
        yield new
        K, old = new, K


def poly(n, alpha):
    g0, g1 = [arb(1)], [arb(0), arb(2 * alpha)]
    if n == 0:
        return g0
    for k in range(1, n):
        g0, g1 = (
            g1,
            [
                (2 * (k + alpha) * b - (k + 2 * alpha - 1) * a) / (k + 1)
                for b, a in zip([arb(0)] + g1, g0 + [arb(0)] * 2)
            ],
        )
    return g1


def constants(j, l):
    d = j - l
    alpha = 4 + l
    f = poly(d, alpha)
    I = (
        arb.pi()
        * factorial(d + 2 * alpha - 1)
        / (
            2 ** (2 * alpha + 7)
            * factorial(d)
            * (d + alpha)
            * factorial(alpha - 1) ** 2
        )
    )
    Iplain = sum(
        a
        * b
        * sum(arb((-1) ** s * comb(l, s)) / (r + t + 2 * s + 1) for s in range(l + 1))
        for r, a in enumerate(f)
        for t, b in enumerate(f)
        if (r + t) % 2 == 0
    )
    aj = c0 / comb(j + 7, 7)
    edge = 2 * arb(-3.5 - l).zeta() * 4**l * sum(f) ** 2 / I
    diag = Cdiag * Iplain / (I * aj)
    return f, aj, edge, diag, I


def test(N, modes):
    X = [arb(i) / N for i in range(1, N)]
    T = [2 * x - 1 for x in X]
    M = [(x * (1 - x)).sqrt() for x in X]
    weights = [v**7 / N for v in M]
    fields = {}
    for j, l in modes:
        f, aj, edge, diag, I = constants(j, l)
        F = [
            (2 * m) ** l * sum(c * t**r for r, c in enumerate(f) if c != 0)
            for t, m in zip(T, M)
        ]
        fields[l] = (
            F,
            [w * u for w, u in zip(weights, F)],
            [arb(0) for x in X],
            aj,
            edge,
            diag,
            j,
            I,
        )
    matrices = {l: np.zeros((N - 1, N - 1)) for l in fields}
    sqw = np.sqrt(np.array(list(map(float, weights))))
    # Full angular pole 1/(1-z) on exchange-even inputs. Use symmetry
    # about the diagonal. No Gegenbauer series in the S^9 degree is used.
    for i, x in enumerate(X):
        for k in range(i + 1):
            seq = pole_sequence(
                1 - T[i] * T[k], 4 * M[i] * M[k], x - X[k] if i != k else 0, max(fields)
            )
            for l, K in enumerate(seq):
                if l not in fields:
                    continue
                F, coeff, res, *_ = fields[l]
                res[i] += K * coeff[k]
                if i != k:
                    res[k] += K * coeff[i]
                matrices[l][i, k] = matrices[l][k, i] = float(K) * sqw[i] * sqw[k]
    results = {}
    for l, (F, coeff, res, aj, edge, diag, j, I) in fields.items():
        C = sum(v * w for v, w in zip(F, coeff))
        rq = sum(a * b for a, b in zip(coeff, res)) / C
        R2 = sum(w * (r - rq * v) ** 2 for v, r, w in zip(F, res, weights)) / C
        e = rq / aj - 1
        exp = min(4.5 + l, 7)
        main = edge if l < 3 else diag
        ratio = e * arb(N) ** exp / main
        assert ratio.rel_accuracy_bits() > 30
        # Remove the separate rank-grid error in the norm of the trial mode.
        cross = (e * (C / I) - (C / I - 1)) * N**7 / diag
        assert cross.rel_accuracy_bits() > 25
        j0 = (j - l) // 2
        # Exchange projector: rank reversal parity (-1)^l.
        mat = matrices[l]
        H = (mat + (-1) ** l * mat[:, ::-1]) / 2
        vals = np.linalg.eigvalsh(H)[::-1]
        assert np.min(vals) > -1.0e-13 * float(c0)
        gap = min(np.abs(np.delete(vals, j0) - float(rq)))
        assert gap > 0.15 * float(aj)
        assert abs(vals[j0] - float(rq)) < 3 * float(R2) / gap + 1.0e-13 * float(c0)
        print(
            f"N {N:4} (j,l) {j} {l}  rel {float(e): .8e}   N^{exp:g} coeff {float(main): .8g}   ratio {float(ratio): .9f}   diag ratio {float(cross): .8f}   rel var/error {float(R2 / (aj**2 * abs(e))):.3g}"
        )
        results[l] = (float(ratio), float(cross))
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    parser = argparse.ArgumentParser()
    parser.add_argument("N", nargs="*", type=int, default=[32, 64, 127, 128, 255, 256])
    opts = parser.parse_args()
    print("S^9 scalar mean, diagonal constant", float(c0), float(Cdiag), flush=True)
    for size in opts.N:
        out = test(size, [(0, 0), (2, 1), (2, 2), (4, 3), (4, 4)])
        if size >= 128:
            for ratio, cross in out.values():
                assert abs(cross - 1) < 0.003
        if size >= 255:
            assert abs(out[2][0] - 1) < 0.4
            assert all(abs(c - 1) < 0.001 for _, c in out.values())
    print("j=2, l=0 singlet control")
    test(max(opts.N), [(2, 0)])
