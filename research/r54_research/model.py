"""Independent local 11-bit educational fixtures. Polynomial z^11+z^2+1."""

import json
from pathlib import Path

import numpy as np

F = json.loads(Path("fixture.json").read_text())
X = np.arange(2048, dtype=np.int64)
D = (3, 5, 9, 17, 33, 65, 129)
SEEDS = (5201, 5302, 5303, 5304, 5305)
ARMS = ("carry", "mirror")
RATES = (0.0, 0.0005, 0.001, 0.002)
OUT = Path("out")
OUT.mkdir(exist_ok=True)


def write(name, data, folder=OUT):
    (folder / name).write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")


def field_product(x, y):
    z = np.zeros_like(x)
    for _ in range(11):
        z ^= x * (y & 1)
        y = y >> 1
        x = (x << 1) ^ ((x >> 10) * 2053)
    return z


def table(d):
    y = X
    for _ in range(d.bit_length() - 1):
        y = field_product(y, y)
    p = field_product(y, X)
    assert np.array_equal(np.sort(p), X)
    assert len(np.unique(p[:1024] ^ p[1024:])) == 1024
    return p


def keys(fresh=False):
    excluded = F["old_first"] + [877]
    if fresh:
        excluded += [a for a, b in keys(False)]
    rng = np.random.default_rng(54004 if fresh else 54001)
    a = rng.choice(np.setdiff1d(np.arange(1, 1024), excluded), 64, replace=False)
    return list(zip(a.tolist(), rng.integers(0, 1024, 64).tolist()))


def bits(v):
    return [i for i in range(11) if (v >> i) & 1]


def row(v, i, mask):
    return v ^ mask if (v >> i) & 1 else v


def synth(p, arm):
    # R53 Carry ties use term order then lowest pivot. Mirror breaks ties by
    # minimizing the sum of all remaining column weights after this step.
    todo = []
    for i in range(11):
        for j in range(i, 11):
            u, v = 1 << i, 1 << j
            m = int(p[u] if i == j else p[u] ^ p[v] ^ p[u ^ v])
            assert m
            todo.append((i, j, m))
    seq = []
    undo = []
    while todo:
        w = min(v.bit_count() for _, _, v in todo)
        choices = []
        for n, (_, _, v) in enumerate(todo):
            if v.bit_count() != w:
                continue
            for pivot in bits(v):
                mask = v ^ (1 << pivot)
                choices.append(
                    (sum(row(x, pivot, mask).bit_count() for _, _, x in todo), n, pivot)
                )
        _, n, t = choices[0] if arm == "carry" else min(choices)
        i, j, v = todo.pop(n)
        mask = v ^ (1 << t)
        for k in bits(mask):
            op = (11 + t, 11 + t, 11 + k)
            seq.append(op)
            undo.append(op)
        seq.append((i, j, 11 + t))
        todo = [(a, b, row(x, t, mask)) for a, b, x in todo]
    if arm == "carry":
        s = seq + undo[::-1]
        return s, s, X
    B = X.copy()
    for i, _, j in undo:
        B ^= ((B >> (i - 11)) & 1) << (j - 11)
    assert np.array_equal(np.sort(B), X)
    return seq[::-1], seq, B


def apply(seq, x, w):
    z = x | (w << 11)
    for i, j, k in seq:
        z ^= (((z >> i) & (z >> j)) & 1) << k
    return z >> 11


def check(p, pair):
    left, right, B = pair
    inv = np.argsort(B)
    for w in [0] + [1 << i for i in range(11)]:
        t = apply(left, X, w)
        assert np.array_equal(t, p ^ inv[w])
        assert np.array_equal(apply(right, X, w), B[p ^ w])
        assert np.array_equal(
            apply(right, X ^ 877, t) ^ B[868], w ^ B[p ^ p[X ^ 877] ^ 868]
        )
