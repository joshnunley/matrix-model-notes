"""Finite verification of dual-check wiring, including mixed prime powers."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations, product
from math import log2, prod, sqrt
from random import Random

from _codes import (
    dual,
    generate,
    prefix_sizes,
    price_code,
    price_floor,
    reverse_digits,
    split_digits,
)

rng = Random(65537)


def fibers(code, ordering, k):
    ans = defaultdict(set)
    for v in code:
        ans[tuple(v[j] for j in ordering[:k])].add(v[ordering[k]])
    return set(map(frozenset, ans.values()))


def audit_connectors(ports, code, checks):
    tested = 0
    for order in permutations(range(len(ports))):
        tile_dims = prefix_sizes(code, order)
        check_dims = prefix_sizes(checks, order[::-1])
        for k, j in enumerate(order):
            p, a = ports[j]
            d = p**a
            assert tile_dims[j] * check_dims[j] == d
            for left, right, u in product(
                fibers(code, order, k),
                fibers(checks, order[::-1], len(order) - k - 1),
                range(d),
            ):
                assert (
                    sum((reverse_digits(x, p, a) + u) % d in left for x in right) == 1
                )
                tested += 1
    return tested


def network(centers):
    r = len(centers[0])
    edges = [
        (tuple(c[i] + (i == j) for i in range(r)), j) for c in centers for j in range(r)
    ]
    checks = sorted({v for v, j in edges})
    internal = [(checks.index(v), j) for v, j in edges]
    external = [
        (k, j) for k in range(len(checks)) for j in range(r) if (k, j) not in internal
    ]
    return internal, external, len(checks)


def boundary(net, ports, checks, tensors, shifts, signs):
    """Sum internal letters directly via all check words. No directional decoder."""
    edges, external, m = net
    r = len(ports)
    assert len(tensors) * r == len(edges)
    connectors = []
    for h, (k, j) in enumerate(edges):
        p, a = ports[j]
        connectors.append(
            [(reverse_digits(z, p, a) + shifts[h]) % p**a for z in range(p**a)]
        )
    out = Counter()
    for words in product(checks, repeat=m):
        weight = 1
        state = []
        for h, (k, j) in enumerate(edges):
            z = words[k][j]
            weight *= signs[h][z]
            state.append(connectors[h][z])
            if j == r - 1:
                weight *= tensors[h // r].get(tuple(state), 0)
                state.clear()
                if weight == 0:
                    break
        if weight:
            out[tuple(words[k][j] for k, j in external)] += weight
    return {x: y for x, y in out.items() if y}


def audit_boundary(ports, code, checks):
    r = len(ports)
    centers = [(1,) + (0,) * (r - 1)]
    if len(checks) ** (2 * r - 1) < 50000:
        centers.append((0, 1) + (0,) * (r - 2))
    net = network(centers)
    edges, external, m = net
    shifts = [rng.randrange(ports[j][0] ** ports[j][1]) for k, j in edges]
    signs = [
        [rng.choice((-1, 1)) for z in range(ports[j][0] ** ports[j][1])]
        for k, j in edges
    ]
    Y = {w: rng.choice((-1, 1)) for w in code}
    table = boundary(net, ports, checks, [Y] * len(centers), shifts, signs)
    assert len(table) == len(checks) ** (m - len(centers))
    assert all(abs(s) == 1 for s in table.values())
    for order in permutations(range(r)):
        dims = prefix_sizes(code, order)
        skip = [
            next(b for b in range(a + 1) if p**b == dims[j])
            for j, (p, a) in enumerate(ports)
        ]

        def incoming(word, skip=skip):
            return tuple(
                split_digits(z, *ports[j])[skip[j] :]
                for z, (k, j) in zip(word, external, strict=True)
            )

        assert len({incoming(word) for word in table}) == len(table)
        assert prod(ports[j][0] ** ports[j][1] // dims[j] for k, j in external) == len(
            table
        )
    return m, len(table)


def audit_second_moment(ports, gens, centers):
    mods = [p**a for p, a in ports]
    code = generate(mods, gens)
    checks = dual(mods, code)
    net = network(centers)
    edges, _, m = net
    sizes = [mods[j] for k, j in edges]
    tiles = [
        {w: rng.randrange(-4, 5) for w in product(*(range(d) for d in mods))}
        for _ in centers
    ]
    rhs = Fraction(len(checks) ** m) * prod(
        Fraction(sum(v * v for v in t.values()), prod(mods)) for t in tiles
    )
    total = samples = 0
    # The first sign at each edge can be fixed since global signs cancel in a square.
    for shifts in product(*(range(d) for d in sizes)):
        for bits in product(*(product([-1, 1], repeat=d - 1) for d in sizes)):
            signs = [(1,) + b for b in bits]
            out = boundary(net, ports, checks, tiles, shifts, signs)
            samples += 1
            total += sum(v * v for v in out.values())
    assert Fraction(total, samples) == rhs
    print(
        f"Exact second moment {rhs} across {samples} settings with {len(centers)} tile(s)."
    )


def audit_geometry():
    sites = [(0, 0), (1, 0), (0.5, sqrt(3) / 2)]
    for p in range(2, 10):
        eq = generate([p] * 3, [(1, 1, 1)])
        add = generate([p] * 3, [(1, 0, 1), (0, 1, 1)])
        assert abs(price_code(sites, eq) - 1.5 * log2(p)) < 1.0e-10
        assert abs(price_code(sites, add) - price_code(sites, eq)) < 1.0e-10
        assert (
            abs(
                price_code(
                    [sites[0], sites[1], sites[2], sites[2]],
                    generate([p] * 4, [(1, 0, 1, 0), (0, 1, 0, 1)]),
                )
                - 2 * log2(p)
            )
            < 1.0e-10
        )
    # A nontrivial [4,2] MDS code. Every ordering reads two independent symbols.
    code = generate([3] * 4, [(1, 0, 1, 1), (0, 1, 1, 2)])
    x = [(0, 0), (1, 0), (1, 1), (0, 1)]
    assert abs(price_code(x, code) - 2 * sqrt(2) * log2(3)) < 1.0e-10
    assert price_floor(12, 1, 1.5, 24, 0, 0, 1) == 12
    print("Planar prices agree for shared, additive, double-wire and [4,2] tables.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    data = [
        ([(2, 2)] * 3, [(1, 1, 2), (0, 2, 2)]),
        ([(2, 1), (2, 3), (3, 1)], [(1, 2, 0), (0, 0, 1)]),
        ([(3, 1)] * 4, [(1, 0, 1, 1), (0, 1, 1, 2)]),
        ([(2, 2), (2, 1), (2, 1)], [(1, 1, 0), (2, 0, 1)]),
    ]
    for ports, gens in data:
        mods = [p**a for p, a in ports]
        code = generate(mods, gens)
        checks = dual(mods, code)
        count = audit_connectors(ports, code, checks)
        m, b = audit_boundary(ports, code, checks)
        print(
            f"Ports {mods}, |C|={len(code)}, {count} fiber tests, {m} checks, {b} boundary entries."
        )
    audit_second_moment([(2, 2)] * 2, [(2, 0), (0, 2)], [(0, 0)])
    audit_second_moment([(2, 1)] * 2, [(1, 1)], [(1, 0), (0, 1)])
    audit_geometry()
