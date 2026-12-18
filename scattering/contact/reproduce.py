"""Rebuild the spin table, evaluate both supplied trials and compare exact pairs.

The prime-by-prime reconstruction uses two further agreement checks. It
does not have a proved height bound. All scratch files are temporary.
"""

import hashlib
import math
import os
import shlex
import subprocess
import sys
import tempfile
import time
from fractions import Fraction as R
from pathlib import Path

import evaluate

base = Path(__file__).resolve().parent
data = base / "witnesses"
PRIMES = (
    1073741789,
    1073741783,
    1073741741,
    1073741723,
    1073741719,
    1073741717,
    1073741689,
)
EXPECTED_GRAM = "c82669064363a126fe12aa7ff35bbf530c950779d0b681a79f0196d32148f701"


def compile_cpp(exe):
    compiler = shlex.split(os.environ.get("CXX", "c++"))
    if sys.platform == "darwin":
        compiler += ["-fno-modules"]
    flags = ["-O3", "-std=c++17", "-Wall", "-Wextra", "-pedantic"]
    subprocess.run(
        compiler + flags + [str(base / "spin" / "contact_gram.cpp"), "-o", str(exe)],
        check=True,
    )


def rational(x, m):
    a, b = m, x
    u, v = 0, 1
    while 2 * b * b > m:
        d = a // b
        a, b = b, a - d * b
        u, v = v, u - d * v
    if v == 0 or 2 * v * v > m or math.gcd(v, b) != 1:
        return None
    return R(b, v)


def parse(stream):
    tags = []
    x = {}
    for line in stream:
        label, *t = line.split()
        if label == "C":
            p, i, *vals = map(int, t)
            if i == 0:
                assert p == len(tags)
                tags.append([])
            assert i == len(tags[p])
            tags[p].append(tuple(vals))
        else:
            assert label == "G"
            p, i, j, v = map(int, t)
            assert 0 <= i <= j < len(tags[p]) <= 1000
            key = p * 1000000 + i * 1000 + j
            assert key not in x
            x[key] = v
    assert len(tags) == 4
    return tags, x


def generate(exe):
    tags = prev = None
    m = 1
    x = {}
    agree = 0
    for p in PRIMES:
        assert all(p % k for k in range(2, math.isqrt(p) + 1))
        start = time.perf_counter()
        with tempfile.TemporaryFile(mode="w+", dir=exe.parent) as f:
            proc = subprocess.run(
                [str(exe), str(p)],
                cwd=exe.parent,
                stdout=f,
                stderr=subprocess.PIPE,
                check=False,
                text=True,
            )
            if proc.returncode:
                print(proc.stderr)
                proc.check_returncode()
            f.seek(0)
            new, y = parse(f)
        if tags is None:
            tags = new
            print("columns", list(map(len, tags)), flush=True)
        assert new == tags
        t = pow(m, -1, p)
        for k, a in y.items():
            old = x.get(k, 0)
            x[k] = old + m * ((a - old) * t % p)
        for k, a in x.items():
            if k not in y:
                x[k] = a + m * (-a * t % p)
        del y
        m *= p
        z = {k: rational(v, m) for k, v in x.items()}
        n = sum(v is None for v in z.values())
        ok = z == prev and n == 0
        print(
            "prime",
            p,
            "bits",
            m.bit_length(),
            "missing",
            n,
            "of",
            len(z),
            "stable",
            ok,
            "seconds",
            round(time.perf_counter() - start, 3),
            flush=True,
        )
        if ok:
            agree += 1
            if agree >= 2:
                return tags, z
        else:
            agree = 0
        prev = z
    raise RuntimeError("rational reconstruction failed")


def save(tags, x, path):
    print("largest numerator", max(abs(v.numerator) for v in x.values()))
    print("common denominator", math.lcm(*(v.denominator for v in x.values())))
    with path.open("w", newline="\n") as f:
        for p, g in enumerate(tags):
            for i, vals in enumerate(g):
                print("C", p, i, *vals, file=f)
            for i in range(len(g)):
                for j in range(i, len(g)):
                    v = x.get(1000000 * p + 1000 * i + j)
                    if v:
                        print("G", p, i, j, v, file=f)


def main():
    if not __debug__:
        raise SystemExit("Run without -O. Several consistency checks use assertions.")
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        exe = work / "contact_gram"
        compile_cpp(exe)
        gram = work / "gram.txt"
        save(*generate(exe), gram)
        if hashlib.sha256(gram.read_bytes()).hexdigest() != EXPECTED_GRAM:
            raise AssertionError("Spin Gram table differs from reference.")
        for target in ("lower", "upper"):
            path = work / (target + ".value")
            evaluate.calculation(
                gram, data / (target + ".txt"), path, target == "upper"
            )
            expected = data / path.name
            if path.read_text().split() != expected.read_text().split():
                raise AssertionError(f"{target} integral differs from reference.")
            print(f"Matched {target} rational pairs.", flush=True)
    subprocess.run(
        [sys.executable, str(base.parents[1] / "checks" / "contact.py")], check=True
    )


if __name__ == "__main__":
    main()
