"""Independent application of H on the physical largest-axis slice.

Inputs are the reconstructed spin Gram table and one dyadic trial.
The subtractions and normalization in calculation() are analytical inputs.
"""

import time
from collections import defaultdict
from fractions import Fraction as Rat
from functools import lru_cache
from math import comb, factorial, lcm

from flint import arb, ctx, fmpq, fmpz_mpoly_ctx

C = fmpz_mpoly_ctx.get(("t", "x", "y"))
T, X, Y = C.gens()  # tau^2, x^2 and y^2
S = X + Y
VX, VY = 2 * T * X, 2 * T * Y
V = VX + VY
DX, DY = 1 - VX, 1 - VY
D = DX * DY
zero = C.constant(0)
one = C.constant(1)
stamp = time.perf_counter()


def log(*msg):
    print(round(time.perf_counter() - stamp, 3), *msg, flush=True)


def divide(a, b):
    z, r = divmod(a, b)
    assert not r
    return z


def L2(b, j, d, alpha=4):
    return (
        (2 * alpha + 6 - 3 * j + d - S) * b
        - 6 * T * b.derivative(0)
        + 2 * X * b.derivative(1)
        + 2 * Y * b.derivative(2)
    )


def residual(j, d, u, alpha=4):
    # Input u is the radial and invariant polynomial multiplying a single
    # homogeneous transverse form of order j and degree d. This uses the
    # original radial volume r^10 Delta, with r^(alpha-1) * g_w factored out.
    b = D**2 * u
    bx = b.derivative(1)
    by = b.derivative(2)
    lb = L2(b, j, d, alpha)
    z = divide(X * bx - Y * by, X - Y)
    a = 8 * (X * bx + Y * by) - 4 * (
        2 * X * bx.derivative(1) + 2 * Y * by.derivative(2) + 7 * (bx + by) + 2 * z
    )
    a += T * (4 * X * Y * b - L2(lb, j, d, alpha) - 18 * lb)
    r = {1: 2 * b, 2: 4 * b, 3: -2 * T * b}
    for k, (x, v, den, h) in enumerate(((X, VX, DX, bx), (Y, VY, DY, by))):
        a += T * divide(
            8 * x * (2 * h - b) - 4 * v * lb, den
        )  # x_i d_{x_i} = 2 X_i d_{X_i}
        r[4 + k] = -4 * T * (1 + v) * divide(b, den**2)
        a -= r[4 + k]  # stored operator is V_i + 1
        r[6 + k] = -16 * T * divide(b, den**2)
        r[8 + k] = -8 * h + 8 * T * divide(b, den)
    r[0] = a
    return b, r


def spin_components(tag, jd):
    j, d, k, t = tag
    a = d - k
    if t == 10:
        return [((-1, 0), 1, j, a, k)]
    p = jd[j, d + 2 * (t == 2)]
    if t == 0:
        return [((p, i), c, j, a, k) for i, c in [(0, 1), (8, a), (9, k)] if c]
    op = [None, 1, 1, 2, 2, 3, 4, 5, 6, 7][t]
    ct = 2 if t == 1 else -1 if t == 2 else 1
    xx = int(t in (3, 8))
    yy = int(t in (4, 9))
    return [((p, op), ct, j + xx + yy, a + xx, k + yy)]


def read(full, src, mixed=False):
    labels = set()
    raw = {}
    den = 1
    with src.open() as f:
        for line in f:
            if line[0] == "C":
                _, p, i, *tag = line.split()
                t = tuple(map(int, tag))
                raw[p, i] = t
                if t[3] == 0:
                    labels.add(t[:2])
            else:
                den = lcm(den, Rat(line.split()[-1]).denominator)
    ids = sorted(labels)
    jd = {t: i for i, t in enumerate(ids)}

    def components(v):
        if mixed and v[3] == 10:
            j, d, k, _ = v
            return [((jd[j, d], 10), 1, j, d - k, k)]
        return spin_components(v, jd)

    info = {k: components(v) for k, v in raw.items()}
    keys = defaultdict(lambda: defaultdict(int))
    with src.open() as f:
        for line in f:
            if line[0] != "G":
                continue
            _, p, i, j, h = line.split()
            if not full and raw[p, i][3] not in (0, 10) and raw[p, j][3] not in (0, 10):
                continue
            x = Rat(h)
            num = x.numerator * (den // x.denominator)
            for l, a, m, k, s in info[p, i]:
                for r, b, n, w, z in info[p, j]:
                    if i == j and r < l:
                        continue
                    if not full and l[1] and r[1]:
                        continue
                    assert (m + n) % 2 == (k + w) % 2 == (s + z) % 2 == 0
                    term = (m + n) // 2, (k + w) // 2, (s + z) // 2
                    keys[min(l, r), max(l, r)][term] += (
                        a * b * num * (2 if l == r and i != j else 1)
                    )
    data = defaultdict(dict)
    for (l, r), g in keys.items():
        if not full and l[1] and r[1]:
            continue
        h = C.from_dict(dict(g))
        data[l][r] = data[r][l] = h
    log("primitive Gram scale", den, "groups", len(keys))
    return den, ids, data


def profiles(ids, path):
    terms = []
    if path:
        for line in path.read_text().splitlines():
            out, j, m, n, *powers, x = line.split()
            assert len(powers) <= 1
            k = int(powers[0]) if powers else 0
            terms.append((int(out), int(j), int(m), int(n), k, Rat(x)))
    den = lcm(*(x.denominator for *_, x in terms))
    data = [[zero for _ in ids] for _ in range(2)]
    for i in range(len(ids)):
        data[0][i] = den * (1 - V**4) ** 2
    for out, i, m, n, k, z in terms:
        assert out in (0, 1) and 0 <= i < len(ids)
        j, d = ids[i]
        a = m + n + 2 * k
        assert n >= 0 and k >= 0 and a >= 0 and j + 2 * a >= 8 and j + 2 * m - d <= 10
        term = (
            (z.numerator * (den // z.denominator))
            * T**a
            * (2 * S) ** n
            * (4 * X * Y) ** k
        )
        if out:
            data[0][i] += term
            data[1][i] += term
        else:
            data[0][i] += term * (1 - V) ** 2
    log("trial size", len(terms), "coefficient scale bits", den.bit_length())
    return den, data


def apply(g, ids, profiles, weighted, shape_weight=False):
    A = {}
    R = {}
    for k, (j, d) in enumerate(ids):
        b, r = residual(j, d, profiles[k])
        A[k, 0] = b
        for p, c in r.items():
            R[k, p] = c
    log("H applied, support", sum(len(x) for x in R.values()))

    def dot(l):
        return sum((p * R[k] for k, p in g[l].items() if k in R), zero)

    J = {k: dot(k) for k in A}
    W = D * sum((a * J[k] for k, a in A.items()), zero)
    log("energy shape terms", len(W))
    derivative = dot((-1, 0))
    mean = sum((a * g[(0, 0)].get(k, zero) for k, a in A.items()), zero)
    if weighted:
        N = zero
        for k, x in R.items():
            N += x * (J[k] if k in J else dot(k))
        N = ((13 + 7 * V) if shape_weight else (1 + V)) * D * N
        log("residual square terms", len(N))
    else:
        N = zero
    return W, derivative, mean, N


Q = fmpq


@lru_cache(None)
def average(a, b):
    # Power sums of roots with r1+r2=1, r1*r2=shape/4.
    m = min(a, b)
    k = abs(a - b)
    if k == 0:
        return Q(7, 4**m * (7 + 2 * m))
    return sum(
        Q(
            7 * (-1) ** i * k * comb(k - i, i),
            2 * (k - i) * 4 ** (m + i) * (7 + 2 * (m + i)),
        )
        for i in range(k // 2 + 1)
    )


@lru_cache(None)
def angle(c, e):
    # Integral sin^(2c) cos^(2e) on [0,pi/4], as pair for 1 and pi.
    if c == 0:
        if e == 0:
            return Q(0), Q(1, 4)
        if e < 0:
            return sum(Q(comb(-1 - e, i), 2 * i + 1) for i in range(-e)), Q(0)
        a, b = angle(0, e - 1)
        return ((2 * e - 1) * a + Q(1, 2**e)) / (2 * e), (2 * e - 1) * b / (2 * e)
    if e == -c:
        a, b = angle(c - 1, 1 - c)
        return Q(1, 2 * c - 1) - a, -b
    a, b = angle(c - 1, e)
    return ((2 * c - 1) * a - Q(2) ** (-c - e)) / (2 * (c + e)), (2 * c - 1) * b / (
        2 * (c + e)
    )


@lru_cache(None)
def tail(a, b, t):
    x = y = Q(0)
    for i, j in [(a, b), (b, a)]:
        u, v = angle(i + 3, j + 4 - t)
        z, w = angle(i + 4, j + 3 - t)
        x += 448 * (u - z)
        y += 448 * (v - w)
    if not t:
        assert x == average(a, b) and y == 0
    return x - average(a, b), y


@lru_cache(None)
def gam(n):
    assert n >= -7
    return Q(factorial(7 + n), factorial(7))


@lru_cache(None)
def harm(n):
    return sum(Q(1, j) for j in range(1, n + 8))


def terms(p):
    data = p.to_dict()
    for (l, a, b), v in data.items():
        if a > b:
            continue
        if a != b:
            assert data[l, b, a] == v
            v = 2 * v
        yield int(l), int(a), int(b), v


def integrate(poly, outer, n):
    # n=6 for H pairing and 7 for rho-weighted H^2.
    a = b = residue = Q(0)
    for j, u, v, x in terms(poly):
        t = j - n
        d = u + v - t
        y = gam(d) * x * Q(2) ** (-t)
        if n == 7:
            assert t > 0
        if outer:
            # Variations on this side start at m=8; quadratic minimum m=16.
            assert t > 0
            z, w = tail(u, v, t)
            a += y * z / t
            b += y * w / t
        elif t == 0:
            residue += y * average(u, v)
            a -= y * average(u, v) * harm(d)
        else:
            a += y * average(u, v) / t
    assert residue == 0, residue
    return (a, b)


def sqrtmean(p, r):
    # Extract coefficient at tau^(2r) in sqrt(Delta)*p.
    g = defaultdict(int)
    for (k, a, b), x in p.to_dict().items():
        if k <= r:
            g[k, a, b] = x
    z = Q(0)
    c = [Q(1)]
    for i in range(1, r + 1):
        c.append(c[-1] * (2 * i - 3) / i)
    for (k, a, b), x in g.items():
        for i in range(r - k + 1):
            j = r - k - i
            z += c[i] * c[j] * average(a + i, b + j) * gam(a + b + i + j) * x
    return z


def scalar(a, b):
    return arb(a) + arb.pi() * b


def calculation(gram, trial, output, shape_weight):
    """Return exact rational pairs for energy and residual, logging Arb diagnostics."""
    weighted = True
    ctx.prec = 400
    for i in range(32):
        for j in range(i + 1):
            tail(i, j, 0)
    den, ids, g = read(weighted, gram)
    q, P = profiles(ids, trial)
    fp = [Q(0), Q(0)]
    norm = [Q(0), Q(0)]
    for part, polys in enumerate(P):
        if not any(polys):
            continue
        W, A, U, N = apply(g, ids, polys, weighted, shape_weight)
        w = integrate(W, part, 6)
        for i in range(2):
            fp[i] += w[i] / (3 * 4 * den * q * q)
        if weighted:
            z = integrate(N, part, 7)
            for i in range(2):
                norm[i] += z[i] / (6 * 16 * den * q * q * (13 if shape_weight else 1))
        if not part:
            beta = sqrtmean(A, 6) / (4 * den * q)
            m = [sqrtmean(U, j) / (den * q) for j in range(6)]
            assert m[:4] == [1, -15, -Q(53, 26), -Q(73159, 26)]
            dh = m[5] - Q(25165600027, 832) + 3 * (m[4] + Q(2800560715, 2288))
            shift = -beta - 15 * dh
            log("derivative", arb(beta).str(24), "central", arb(dh).str(24))
    fp[0] += shift
    scale = (
        32
        * arb.pi() ** 4
        / 105
        * 320
        / 1573
        / 256
        / arb(2).sqrt()
        * (arb(11) / 43200) ** 2
    )
    b = scalar(*fp)
    log("local form", b.str(65))
    log("physical lower", (-scale * b).str(40))
    if weighted:
        r = scalar(*norm)
        c = (2 * (arb(91) / 46).sqrt() - 1) ** 2 / 2
        log(
            "shape-weighted square" if shape_weight else "rho-weighted square",
            r.str(40),
            "upper",
            (scale * (r / c - b)).str(40),
        )
    if not trial:
        assert fp == [
            Q(367692783984002954883473392172274592993, 766759155791738644746731520000),
            0,
        ]
        if weighted and not shape_weight:
            assert norm == [
                Q(
                    64415619961133376763428834024269714105722009,
                    600372418984931358836690780160000,
                ),
                0,
            ]
    if output:
        with output.open("w") as f:
            print(*fp, file=f)
            if weighted:
                print(*norm, file=f)
    return fp, norm
