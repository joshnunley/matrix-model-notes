"""Run the short checks in separate processes. Exit on the first failure."""

import os
import subprocess
import sys
import time
from pathlib import Path


def main():
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    folder = Path(__file__).resolve().parent
    env = os.environ.copy()
    for key in (
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "OMP_NUM_THREADS",
        "BLIS_NUM_THREADS",
    ):
        env[key] = "1"
    checks = [
        "membranes",
        "contact",
        "charges",
        "sphere",
        "transfer",
        "free_pair",
        "overlaps",
        "pfaffian",
        "harmonic",
        "flux",
        "torsion",
        "covers",
        "tidal",
        "breakup",
        "gravity",
        "waves",
        "ordering",
        "relations",
        "trial_sphere",
        "rotations",
        "torus",
    ]
    start = time.perf_counter()
    for name in checks:
        print(f"\n--- {name} ---", flush=True)
        subprocess.run(
            [sys.executable, "-B", str(folder / f"{name}.py")],
            cwd=folder.parent,
            env=env,
            check=True,
        )
    print(
        f"\n{len(checks)} checks passed in {time.perf_counter() - start:.1f} seconds."
    )


if __name__ == "__main__":
    main()
