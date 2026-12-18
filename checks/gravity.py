"""Finite integer tests of rank-two scattering and ordered factors.
Charges label the first n-1 ends. The last end is minus their sum.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
from math import gcd, prod
from random import Random
from time import monotonic


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def mul(s, a):
    return s * a[0], s * a[1]


def sub(a, b):
    return a[0] - b[0], a[1] - b[1]


def neg(a):
    return -a[0], -a[1]


def primitive(a):
    return gcd(*a) == 1


def bits(s):
    while s:
        a = s & -s
        yield a
        s -= a


def cuts(s):
    # Unordered nontrivial cuts.
    a = (s - 1) & s
    while a and a > s - a:
        yield a, s - a
        a = (a - 1) & s


@lru_cache(None)
def partitions(s):
    if not s:
        return ((),)
    a = s & -s
    out = []
    for pi in partitions(s - a):
        out.append((a,) + pi)
        for i, b in enumerate(pi):
            out.append(pi[:i] + (b + a,) + pi[i + 1 :])
    return tuple(out)


def sums(q, plus=add, zero=(0, 0)):
    r = [zero]
    for a in q:
        r += [plus(x, a) for x in r]
    return r


def generic(q):
    Q = sums(q)
    return all(a != (0, 0) for a in Q[1:]) and all(
        det(Q[a], Q[b]) for s in range(1, len(Q)) for a, b in cuts(s)
    )


class Wall(ValueError):
    pass


def intersection(a, b, u, v):
    # [a,x]=u, [b,x]=v.
    d = det(a, b)
    if not d:
        raise Wall("parallel slopes")
    return tuple(Fraction(c, d) for c in sub(mul(u, b), mul(v, a)))


def web(q, moments, terminal=None, detail=False, multiplicity=abs):
    """Weighted count of trivalent trees by intersecting prescribed lines.
    Optional terminal = n calibrated endpoints including the root.
    Positions and moments in the same frame, exact integer/rational arithmetic.
    """
    Q = sums(q)
    B = sums(moments, lambda a, b: a + b, 0)
    last = len(Q) - 1
    pos = [Counter() for _ in Q]
    for i in range(len(q)):
        pos[1 << i][terminal[i] if terminal else None] = 1

    def above(a, x):
        c = 0
        for y, weight in pos[a].items():
            if y is not None:
                t = dot(sub(y, x), Q[a])
                if not t:
                    raise Wall("zero edge")
                if t < 0:
                    continue
            c += weight
        return c

    for s in range(1, last + 1):
        for a, b in cuts(s):
            if not pos[a] or not pos[b]:
                continue
            x = intersection(Q[a], Q[b], B[a], B[b])
            if s == last and terminal:
                t = dot(sub(x, terminal[-1]), Q[s])
                if not t:
                    raise Wall("root wall")
                if t < 0:
                    continue
            weight = multiplicity(det(Q[a], Q[b])) * above(a, x) * above(b, x)
            if weight:
                pos[s][x] += weight
    return pos[last] if detail else sum(pos[last].values())


@lru_cache(None)
def cayley(m):
    """All labeled Cayley trees with one oriented cut per edge (Pruefer)."""
    out = []
    for code in product(range(m), repeat=m - 2):
        degree = [1] * m
        for a in code:
            degree[a] += 1
        edges = []
        for a in code:
            b = degree.index(1)
            edges.append((a, b))
            degree[a] -= 1
            degree[b] -= 1
        edges.append(tuple(i for i, d in enumerate(degree) if d))
        marked = []
        for u, v in edges:
            side = 1 << u
            for _ in range(m - 2):
                for a, b in edges:
                    if (a, b) == (u, v):
                        continue
                    pair = (1 << a) + (1 << b)
                    if side & pair:
                        side |= pair
            marked.append((u, v, side))
        out.append(tuple(marked))
    return tuple(out)


def vertex(q):
    """(Advanced, retarded) per 2603.04330 (B7)."""
    Q = sums(q)
    data = {
        (u, v): det(a, b) for u, a in enumerate(q) for v, b in enumerate(q) if u != v
    }
    flow = [det(a, Q[-1]) for a in Q]
    adv = ret = 0
    for tree in cayley(len(q)):
        sign = 0
        w = 1
        for u, v, a in tree:
            d = data[u, v]
            t = flow[a] * d
            if not t:
                raise Wall("zero bracket")
            if t * sign < 0:
                break
            sign = t
            w *= abs(d)
        else:
            if sign > 0:
                adv += w
            else:
                ret += w
    return adv, ret


def gravity(q, detail=False):
    """Direct unordered partition recursion of (B7)-(B11)."""
    Q = sums(q)
    top = len(Q) - 1
    f = {1 << i: 1 for i in range(len(q))}
    contributions = Counter()
    for s in range(1, top + 1):
        if s in f:
            continue
        f[s] = 0
        for pi in partitions(s):
            if len(pi) == 1:
                continue
            p = prod(f[a] for a in pi)
            if p:
                adv, ret = vertex(tuple(Q[a] for a in pi))
                f[s] -= ret * p
                if s == top:
                    contributions[len(pi)] += (adv - ret) * p
    return contributions if detail else sum(contributions.values())


def window(q, aux=(0, 1), detail=False):
    """Singleton form of the ordered recurrence, positive degrees.
    Slot 1 has highest slope. W is the inverse factor. Aux is a probe weight.
    """
    if min(a for a, b in q) <= 0:
        raise ValueError("need positive horizontal degrees")
    q = sorted(q, key=lambda x: Fraction(x[1], x[0]), reverse=True)
    Q = sums(q)
    last = len(Q) - 1
    pivot = det(Q[last], aux)
    if not pivot:
        raise ValueError("probe is parallel to output")
    f = [Counter() for _ in Q]
    for i, x in enumerate(q):
        f[1 << i][i] = -det(x, aux)
    for s in range(1, last):
        d = det(Q[s], Q[last])
        if not d:
            raise Wall("slope tie")
        for a in bits(last - s):
            j = a.bit_length() - 1
            coeff = sum(w for i, w in f[s].items() if (i > j) == (d > 0))
            if coeff:
                f[s + a][j] += (-1 if d > 0 else 1) * coeff * det(q[j], add(aux, Q[s]))
    result, rest = divmod(-sum(f[last].values()), pivot)
    assert not rest
    if detail:
        return result, sum(len(c) for c in f), sum(map(abs, f[last].values()))
    return result


def direction(v):
    # Exact angular sorting on [0,2 pi).
    x, y = v
    if y > 0:
        return (1, Fraction(-x, y))
    if y < 0:
        return (3, Fraction(-x, y))
    if x == 0:
        raise Wall("zero vector")
    return (0 if x > 0 else 2, 0)


def circle(q, aux=None, detail=False, check=True):
    """Labelled scattering in a full circle by ordered subset paths.
    Assumes generic disjoint sums. Uses right action e_p M_a=[p,q_a] e_{p+q_a}.
    """
    from bisect import bisect_left

    Q = sums(q)
    if not aux:
        # [aux,Q_s] must be nonzero for every nonempty s.
        aux = (1, 1 + sum(abs(y) for _, y in q))
    G = [det(aux, a) for a in Q]
    if not all(G[1:]):
        raise ValueError("probe parallel to an output")
    theta = [direction(neg(a)) if i else None for i, a in enumerate(Q)]
    theta_in = {a: direction(Q[a]) for a in bits(len(Q) - 1)}
    rank = {
        v: i for i, v in enumerate(sorted(set(theta[1:] + list(theta_in.values()))))
    }
    theta = [None] + [rank[t] for t in theta[1:]]
    theta_in = {a: rank[t] for a, t in theta_in.items()}
    D = [None] * len(Q)
    events = [None] * len(Q)

    def before(a, t):
        if not a:
            return 1
        ts, cum = events[a]
        return cum[bisect_left(ts, t)]

    counter = 0
    for s in range(1, len(Q)):
        moves = []
        a = s
        while a:
            b = s - a
            x = G[a] + det(Q[b], Q[a])
            if a == a & -a:
                t = theta_in[a]
                moves.append((t, x * before(b, t)))
            if b:
                t = theta[a]
                moves.append((t, -D[a] * x * before(b, t)))
                if check and det(Q[b], Q[a]) == 0:
                    raise Wall("nongeneric split")
            a = (a - 1) & s
        d, rem = divmod(sum(w for t, w in moves), G[s])
        if rem or d < 0:
            raise ArithmeticError((s, d, rem))
        D[s] = d
        moves.append((theta[s], -d * G[s]))
        times = []
        cumulative = [0]
        for t, w in sorted(moves):
            if w:
                times.append(t)
                cumulative.append(cumulative[-1] + w)
        assert cumulative[-1] == 0
        events[s] = (times, cumulative)
        counter += len(moves)
    return (D, counter) if detail else D[-1]


# Independent straight-path transport of the leading rational coefficient.


def extended(q):
    return tuple(q) + (neg(sums(q)[-1]),)


def sign(q):
    return (-1) ** sum(1 for a, b in q if a % 2 == b % 2 == 0)


def central(q, p):
    return (sum(map(dot, q, p)), sum(map(det, p, q)))


def calibrate(q, p):
    # p -> p * Z to make Z real.
    a, b = central(q, p)
    if a == b == 0:
        raise Wall("zero total central charge")
    return tuple((a * x - b * y, a * y + b * x) for x, y in p)


def normpos(points):
    g = gcd(*(x for p in points for x in p))
    return tuple((x // g, y // g) for x, y in points)


def collinear(q, salt):
    rng = Random(salt)
    d = [rng.randrange(-10000003, 10000003) for _ in q]
    return calibrate(q, [(i, 0) for i in d])


def perturb(q, salt, radial=True, k=10**16):
    rng = Random(salt)
    return calibrate(
        q,
        [
            add(
                mul(k if radial else 0, a),
                (rng.randrange(-100003, 100003), rng.randrange(-100003, 100003)),
            )
            for a in q
        ],
    )


def subcharge(q, j, indices):
    return extended([q[i] for i in indices]), indices + [j]


def transport(q, p, salt=3, stats=None):
    if stats is None:
        stats = Counter()
    n = len(q)
    stats["calls"] += 1
    mass, im = central(q, p)
    assert mass > 0 and im == 0
    if n == 2:
        return 1
    start = collinear(q, salt)
    total = 0
    times = set()
    for j in range(n):
        nonj = ((1 << n) - 1) ^ (1 << j)
        for a, b in cuts(nonj):
            alpha, ia = subcharge(q, j, [i.bit_length() - 1 for i in bits(a)])
            beta, ib = subcharge(q, j, [i.bit_length() - 1 for i in bits(b)])
            pairing = -det(alpha[-1], beta[-1])
            assert pairing
            before = central(alpha, [start[i] for i in ia])[1]
            after = central(alpha, [p[i] for i in ia])[1]
            if before == 0 or after == 0:
                raise Wall("alignment at endpoint")
            if (before > 0) == (after > 0):
                continue
            t = Fraction(before, before - after)
            assert 0 < t < 1
            if t in times:
                raise Wall("coincident alignments")
            times.add(t)
            hit = normpos(
                [add(mul(abs(after), x), mul(abs(before), y)) for x, y in zip(start, p)]
            )
            pa = [hit[i] for i in ia]
            pb = [hit[i] for i in ib]
            za, zb = central(alpha, pa), central(beta, pb)
            assert za[1] == zb[1] == 0
            if min(za[0], zb[0]) <= 0:
                stats["opposite"] += 1
                continue
            direction = 1 if pairing * after > 0 else -1
            stats["onto" if direction == 1 else "off"] += 1
            la = transport(alpha, pa, salt + 1, stats)
            lb = transport(beta, pb, salt + 2, stats)
            delta = (-1) ** (abs(pairing) + 1) * abs(pairing) * la * lb
            if delta and direction < 0:
                stats["nonzero_off"] += 1
            total += direction * delta
    return total


def clipped(q, p):
    return web(q[:-1], [det(a, b) for a, b in zip(q[:-1], p[:-1])], p)


# Exact regression tests.
R = Random(20261216)

small = ((-3, -2), (-1, 0), (1, -2), (1, 1), (2, 3))
larger = ((-4, -3), (-7, 6), (-1, 7), (1, -1), (-1, -2), (12, -7))
seven = ((-5, -2), (3, -1), (8, 7), (-3, 7), (7, 2), (1, 6), (-11, -19))


def charge_list(r, positive=False, prim=False):
    while True:
        q = tuple(
            (R.randint(1 if positive else -500, 500), R.randint(-500, 500))
            for _ in range(r)
        )
        f = extended(q)
        if prim and not all(primitive(x) and x[0] for x in f):
            continue
        if not positive and r >= 3 and sum(x[0] > 0 for x in f) not in range(2, r):
            continue
        if generic(q):
            return f


def check_transport(f, g, salt, stats, radial):
    p = perturb(f, salt, radial)
    t = transport(f, p, salt + 12, stats)
    c = clipped(f, p)
    assert t == sign(f) * c, (f, salt, t, c)
    if radial:
        assert g == c, (f, salt, g, c)
    return c


def fixtures():
    stats = Counter()
    for f, g in ((small, 68), (larger, 1178760), (seven, 4905287266)):
        assert all(primitive(x) for x in f) and generic(f[:-1])
        q = f[:-1]
        parts = gravity(q, detail=True)
        assert sum(parts.values()) == g and min(parts.values()) < 0
        w = web(q, [1009**j for j in range(len(q))], detail=True)
        assert sum(w.values()) == circle(q) == g
        for salt in range(998, 1000):
            check_transport(f, g, salt, stats, True)
        print(
            "n",
            len(f),
            "gravity by root valency",
            dict(parts),
            "=",
            g,
            "tropical weights by root position",
            sorted(w.values()),
        )
    print("independent KS paths", dict(stats))
    assert stats["nonzero_off"] > 0 and stats["opposite"] > 0
    assert sorted(web(small[:-1], [1, 2, 4, 8], detail=True).values()) == [15, 21, 32]
    # All cyclic and non-cyclic assignments of the negative helicity / root.
    for p in permutations(small):
        assert gravity(p[:-1]) == circle(p[:-1]) == 68
    print("120 permutations of five labels: ok")
    # Sen example 3. Third leg is nonprimitive, but total charge is primitive.
    f = extended(((2, 0), (3, 15)))
    assert transport(f, perturb(f, 33)) == -30
    assert gravity(f[:-1]) == 30 and sign(f) == -1
    print("Sen Fig. 15 leading signed index: -30")
    for k in (1, 2, 3, 4, 6):
        f = extended(((k, 0), (0, k)))
        assert transport(f, perturb(f, 55)) == (-1) ** (k * k + 1) * k * k
    print("rational multiples of a three-string junction: ok")


def random_tests():
    splits = Counter()
    stats = Counter()
    cases = Counter()
    for positive in (False, True):
        for r in range(2, 9):
            for i in range(12 if r < 7 else 4):
                f = charge_list(r, positive, i < 2)
                q = f[:-1]
                g = circle(q)
                cases["circle"] += 1
                # reversal, shear, and change of root change the scan.
                h = f[1:] + f[:1]
                assert circle([(y, x + 3 * y) for x, y in h[:-1]]) == g
                for _ in range(2):
                    m = [R.randrange(-(10**20), 10**20) for _ in q]
                    assert web(q, m) == g
                    cases["web"] += 1
                if r <= 6:
                    assert gravity(q) == g
                    cases["gravity"] += 1
                if r <= 5:
                    for radial in (True, False):
                        salt = R.randrange(10**8)
                        c = check_transport(f, g, salt, stats, radial)
                        cases["transport"] += 1
                        if not radial:
                            splits[
                                "zero" if c == 0 else "full" if c == g else "partial"
                            ] += 1
                if positive:
                    assert window(q) == g
                    probe = (1019, 1013)
                    assert window(q, probe) == g
                    cases["window"] += 1
    print("random comparisons", dict(cases))
    print("nonradial tests", dict(splits), "path diagnostics", dict(stats))
    assert min(splits["partial"], splits["zero"]) > 0


def comb(r):
    # Controlled hierarchy guarantees no parallel disjoint subset sums.
    # All but one slope are below the total slope, GLMS (5.9).
    q = [(1, (r + 3) ** i) for i in range(r)]
    value = prod(sum(det(a, b) for b in q[i + 1 :]) for i, a in enumerate(q[:-1]))
    return q, value


def decay():
    for r in range(2, 13):
        q, value = comb(r)
        assert window(q) == value
        assert circle(q) == value
        if r <= 6:
            assert gravity(q) == value
    print("GLMS (5.12), 3 through 13 legs: ordered window = circle = product")
    # A generic non-comb chamber with two inputs above the mean.
    q = [(1, 0), (1, 2), (1, 7), (1, 10)]
    assert generic(q)
    actual = window(q)
    naive = prod(sum(det(a, b) for b in q[i + 1 :]) for i, a in enumerate(q[:-1]))
    assert actual == gravity(q) and actual != naive
    print("outside decay chamber: actual", actual, "naive continuation", naive)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    start = monotonic()
    fixtures()
    random_tests()
    decay()
    print("all checks passed in %.3f s" % (monotonic() - start))
