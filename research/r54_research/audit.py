"""Cross-check the logical data independently of phase.py and the C++ ranker."""

import contextlib
import io
import json

import numpy as np

from analyze import collect
from model import ARMS, OUT, D, F, X, apply, check, keys, synth, table


def read(p):
    return json.loads(p.read_text())


def fault_check(pair, a, b, vis, seed):
    # Packed integer path implementation, then explicit Bernoulli faults on
    # the gate-event history instead of draws from the visibility mixture.
    left, right, B = pair
    z = X.copy()
    events = []
    for turn, seq in enumerate((left, right)):
        if turn:
            z ^= a
        for i, j, k in seq:
            z ^= (((z >> i) & (z >> j)) & 1) << k
            for s in [i, k] if i == j else [i, j, k]:
                events.append(((z >> s) & 1).astype(np.uint8))
    state = np.array(events)
    rel = state ^ state[:, X ^ a]
    n = rel.sum(0)
    assert np.isclose(np.mean(0.998**n), vis, atol=1e-13, rtol=0)
    rng = np.random.default_rng(seed)
    signs = np.zeros((4096, 2048), dtype=np.uint8)
    for trial in range(0, 4096, 128):
        ids, locs = np.where(rng.random((128, len(events))) < 0.001)
        np.bitwise_xor.at(signs, trial + ids, rel[locs])
    observed = 1 - 2 * signs.mean()
    assert abs(observed - vis) < 0.065
    return float(abs(observed - vis))


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert (
        len(
            set(
                F["old_first"]
                + [877]
                + [a for fresh in [False, True] for a, b in keys(fresh)]
            )
        )
        == 161
    )
    rng = np.random.default_rng(54009)
    tables = [table(d) for d in D]
    for p in tables:
        for arm in ARMS:
            pair = synth(p, arm)
            check(p, pair)
            left, right, B = pair
            for fresh in [False, True]:
                for a, b in keys(fresh)[::17]:
                    w = rng.integers(0, 2048, len(X))
                    actual = apply(right, X ^ a, apply(left, X, w)) ^ B[b]
                    assert np.array_equal(actual, w ^ B[p ^ p[X ^ a] ^ b])
        for a, b in keys() + keys(True):
            e = p[X ^ a] ^ b
            candidate = np.flatnonzero((p[:1024] ^ p[1024:]) == (e[0] ^ e[1024]))
            assert candidate.tolist() == [a] and e[0] ^ p[a] == b
    for x, y in [(65, 33), (129, 17)]:
        from model import field_product

        z = table(y)
        for _ in range(x.bit_length() - 1):
            z = field_product(z, z)
        assert np.array_equal(z, table(x))
    assert (
        len(read(OUT / "state.json")) == 7
        and max(y for d, y in read(OUT / "state.json")) < 1e-12
    )
    fs = read(OUT / "faults.json")
    assert len(fs) == 9 and max(z["error"] for z in fs) < 1e-12
    assert len(read(OUT / "relative.json")) == 14
    assert len(read(OUT / "portfolio.json")) == 7
    for x in read(OUT / "portfolio.json"):
        assert len(x["costs"]) == 16 and x["selected"] == min(
            x["costs"], key=lambda z: z[1:]
        )
    signs = np.array([(-1) ** int(x).bit_count() for x in X])
    cand = np.arange(1, 1024)
    biases = []
    for e0, e1 in np.array(list(F["channels"].values())):
        biases.append(
            np.prod(
                np.where((cand[:, None] >> np.arange(10)) & 1, e1[:10] - e0[:10], 1.0),
                axis=1,
            )
        )
    residual = []
    for fresh, folder in [(False, OUT), (True, OUT / "fresh")]:
        K = keys(fresh)
        assert read(folder / "keys.json") == list(map(list, K))
        for col, name in [(6, "summary.json"), (7, "width.json")]:
            with contextlib.redirect_stdout(io.StringIO()):
                data = collect(col, folder)
            assert data == read(folder / name)
        replays = np.loadtxt(folder / "replay.txt", dtype=int)
        assert replays.shape == (896, 69)
        for case, epoch, arm, pred, filtered, *samples in replays:
            p = tables[case // 64]
            a, b = K[case % 64]
            score = signs[cand[:, None] & samples].mean(1) - biases[epoch]
            assert pred == 1 + score.argmax()
            score[(p[cand] ^ p[a] ^ b) >= 1024] = -np.inf
            assert filtered == 1 + score.argmax()
        phases = read(folder / "phase.json")
        for di in (0, 4, 6):
            for j, arm in enumerate(ARMS):
                ki = (di * 7 + j + int(fresh)) % 64
                ph = phases[di * 128 + j * 64 + ki]
                assert ph["d"] == D[di] and ph["arm"] == arm and ph["key"] == ki
                residual.append(
                    fault_check(
                        synth(tables[di], arm),
                        *K[ki],
                        ph["V"][2],
                        54010 + len(residual),
                    )
                )
    print(
        "PASS: two sets, 896 classical checks, 1792 replay rows x 2 scorers, 12 independent fault tests. Max MC gap",
        max(residual),
    )


if __name__ == "__main__":
    verify()
