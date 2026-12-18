"""Real signed-permutation generators, ordered consistently across checks."""

import numpy as np


def gamma(d):
    """Use the first d directions of the smallest listed system with D >= d."""
    words = {
        2: [],
        3: ["J"],
        5: ["IJ", "JX", "JZ"],
        9: ["IIJ", "IJX", "JIZ", "JXX", "JZX", "XJZ", "ZJZ"],
    }
    D = min(r for r in words if r >= d)
    n = (D - 1).bit_length() - 1
    symbols = {
        "I": [[1, 0], [0, 1]],
        "X": [[0, 1], [1, 0]],
        "Z": [[1, 0], [0, -1]],
        "J": [[0, 1], [-1, 0]],
    }

    def matrix(w):
        m = np.eye(1, dtype=np.int64)
        for x in w:
            m = np.kron(m, symbols[x])
        return m

    return np.stack(
        [
            matrix(w)
            for w in (["X" + "I" * n, "Z" + "I" * n] + ["J" + s for s in words[D]])[:d]
        ]
    )
