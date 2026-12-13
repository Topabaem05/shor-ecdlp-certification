"""Run from the R54 root with python -m novelty.compare. Never alters R54 outputs."""

import json
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from qiskit import transpile
from qiskit.transpiler import CouplingMap

from model import ARMS, RATES, SEEDS, D, F, X, apply, keys, synth, table
from phase import path
from route import make

DEST = Path("novelty")
SCHEDULES = ("separate", "forward_inverse", "inverse_forward")


def schedules(p, policy):
    ref = synth(p, policy)
    seq = ref[1]
    # Strip the final output-only cleanup on Carry. Rebuild the same
    # network from elementary basis updates for both order policies.
    A = seq[: 1 + max(j for j, (i, _, _) in enumerate(seq) if i < 11)]
    U = [op for op in A if op[0] >= 11]
    B = apply(U, X, X)
    assert np.array_equal(np.sort(B), X)
    full = A + U[::-1]
    pairs = [(full, full, X), (A, A[::-1], X), (A[::-1], A, B)]
    l, r, b = pairs[0 if policy == "carry" else 2]
    assert l == ref[0] and r == ref[1] and np.array_equal(b, ref[2])
    for w in [0] + [1 << i for i in range(11)]:
        assert np.array_equal(apply(A, X, w), B[w ^ p])
        assert np.array_equal(apply(A[::-1], X, w), np.argsort(B)[w] ^ p)
        for first, second, label in pairs:
            v = apply(second, X ^ 877, apply(first, X, w)) ^ label[868]
            assert np.array_equal(v, w ^ label[p ^ p[X ^ 877] ^ 868])
    return pairs, B


def sample(tmp, fresh, vs):
    folder = tmp / ("out/fresh" if fresh else "out")
    folder.mkdir(parents=True, exist_ok=True)
    with (folder / "model.txt").open("w") as f:
        for ch in F["channels"].values():
            print(*np.ravel(ch), file=f)
        for di, d in enumerate(D):
            p = table(d)
            print(*p[:1024], file=f)
            for ki, (a, b) in enumerate(keys(fresh)):
                print(d, ki, a, b, p[a] ^ b, file=f)
                for arm in range(2):
                    print(*vs[di, arm, ki], file=f)
    subprocess.run(["./paired"] + (["--fresh"] if fresh else []), cwd=tmp, check=True)
    return np.loadtxt(folder / "paired.csv", delimiter=",", skiprows=1, dtype=int)[
        :, 6
    ].reshape(7, 64, 4, 2, 4, 2)


def run():
    if not __debug__:
        raise RuntimeError("Assertions required")
    cm = CouplingMap([tuple(e) for e in F["edges"]])
    costs = np.zeros((7, 2, 3, 5, 2), int)
    v = np.zeros((2, 7, 2, 3, 64, 4))
    h = np.zeros(v.shape[:-1])
    origin = json.loads(Path("out/routing.json").read_text())
    for di, d in enumerate(D):
        p = table(d)
        for ai, arm in enumerate(ARMS):
            pairs, B = schedules(p, arm)
            for si, pair in enumerate(pairs):
                q = make(pair, 877, 868)
                for sj, seed in enumerate(SEEDS):
                    t = transpile(
                        q,
                        basis_gates=["rz", "sx", "x", "cz"],
                        coupling_map=cm,
                        optimization_level=1,
                        seed_transpiler=seed,
                    )
                    assert t.num_qubits == 156
                    costs[di, ai, si, sj] = [t.count_ops()["cz"], t.depth()]
                if si == 2 * ai:
                    assert np.array_equal(
                        costs[di, ai, si],
                        np.array(origin[di * 2 + ai]["per_level"]["1"])[:, 1:],
                    )
                for f in (0, 1):
                    # Forward/inverse has first output Bp and second output
                    # p xor p'. Pass Bp and its inverse encoding to the
                    # endpoint assertions of the phase tracer, not to make().
                    arg = (pair[0], pair[1], np.argsort(B)) if si == 1 else pair
                    c, z = path(arg, B[p] if si == 1 else p, keys(bool(f)))
                    v[f, di, ai, si] = np.array(
                        [np.power(1 - 2 * r, z + c[:, None]).mean(1) for r in RATES]
                    ).T
                    h[f, di, ai, si] = z.mean(1)
            print(d, arm, flush=True)
    hits = np.zeros((2, 7, 64, 4, 2, 3), int)
    with tempfile.TemporaryDirectory() as root:
        tmp = Path(root)
        subprocess.run(
            [
                os.getenv("CXX", "c++"),
                "-std=c++17",
                "-O3",
                "paired.cpp",
                "-o",
                tmp / "paired",
            ],
            check=True,
        )
        for f in (0, 1):
            base = Path("out/fresh" if f else "out")
            expected = np.loadtxt(
                base / "paired.csv", delimiter=",", skiprows=1, dtype=int
            )[:, 6].reshape(7, 64, 4, 2, 4, 2)
            for si in range(3):
                scores = sample(tmp, bool(f), v[f, :, :, si])
                hits[f, :, :, :, :, si] = scores[:, :, :, :, 2, 1]
                if si != 1:
                    ai = si // 2
                    assert np.array_equal(scores[:, :, :, ai], expected[:, :, :, ai])
    np.savez_compressed(
        DEST / "cells.npz", costs=costs, h=h, v=v[:, :, :, :, :, 2], hits=hits
    )
    report()


def report():
    a = np.load(DEST / "cells.npz")
    costs, h, v, hits = (a[k] for k in ("costs", "h", "v", "hits"))
    results = []
    for group, s in [("main", slice(5)), ("related", slice(5, 7))]:
        for ai, arm in enumerate(ARMS):
            for si, mode in enumerate(SCHEDULES):
                m = costs[s, ai, si]
                scores = hits[:, s, :, :, ai, si]
                r = dict(
                    group=group,
                    policy=arm,
                    schedule=mode,
                    cz=float(np.median(m[:, :, 0])),
                    depth=float(np.median(m[:, :, 1])),
                    h=h[:, s, ai, si].mean((1, 2)).tolist(),
                    visibility=v[:, s, ai, si].mean((1, 2)).tolist(),
                    correct=scores.sum((1, 2, 3)).tolist(),
                    denom=scores[0].size * 64,
                )
                results.append(r)
                print(
                    group,
                    arm,
                    mode,
                    r["cz"],
                    r["depth"],
                    np.round(r["h"], 2),
                    np.round(r["visibility"], 4),
                    np.round(np.array(r["correct"]) / r["denom"] * 100, 3),
                )
    (DEST / "results.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    run()
