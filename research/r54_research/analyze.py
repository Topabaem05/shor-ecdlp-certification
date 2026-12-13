import itertools
import json

import numpy as np

from model import OUT, RATES, D, write


def collect(column=6, folder=OUT):
    r = json.loads((OUT / "routing.json").read_text())
    p = json.loads((folder / "phase.json").read_text())
    assert len(r) == 14 and len(p) == 896
    raw = np.loadtxt(folder / "paired.csv", delimiter=",", skiprows=1, dtype=int)
    assert np.array_equal(
        raw[:, :6],
        list(itertools.product(D, range(64), range(4), range(2), range(4), [64, 256])),
    )
    assert raw[:, 6].min() >= 0 and raw[:, 6].max() <= 64
    assert np.all((raw[:, 7] >= raw[:, 6]) & (raw[:, 7] <= 64))
    hits = raw[:, column].reshape(7, 64, 4, 2, 4, 2)
    assert np.array_equal(hits[:, :, :, 0, 0], hits[:, :, :, 1, 0])
    acc = np.array([z["acc"] for z in p]).reshape(7, 2, 64)
    boot = np.random.default_rng(54003).integers(0, 64, (20000, 64))
    results = {}
    for label, s in [("primary", slice(5)), ("extra", slice(5, 7))]:
        print(label)
        acc0, acc1 = acc[s].transpose(1, 0, 2)
        group = dict(
            powers=list(D[s]),
            acc=[float(acc0.mean()), float(acc1.mean())],
            worse=int((acc1 > acc0).sum()),
            route={},
            cells=[],
        )
        print(group)
        for lvl in ["1", "3"]:
            costs = np.array([q["per_level"][lvl] for q in r]).reshape(7, 2, 5, 3)[
                s, :, :, 1:
            ]
            cheaps = np.median(costs, axis=(0, 2))
            change = 1 - costs[:, 1] / costs[:, 0]
            group["route"][lvl] = dict(
                medians=cheaps.tolist(),
                median_reduction=np.median(change, axis=(0, 1)).tolist(),
            )
            print(lvl, group["route"][lvl])
        for j, rate in enumerate(RATES):
            for i, n in enumerate((64, 256)):
                data = hits[s, :, :, :, j, i]
                k = data.mean((0, 2)) / 64
                delta = k[:, 1] - k[:, 0]
                ci = lambda vals: np.quantile(
                    vals[boot].mean(1), [0.025, 0.975]
                ).tolist()
                z = dict(
                    n=n,
                    r=rate,
                    denom=int(data.size * 32),
                    correct=data.sum((0, 1, 2)).tolist(),
                    means=k.mean(0).tolist(),
                    delta=float(delta.mean()),
                    interval=ci(delta),
                    mirror_interval=ci(k[:, 1]),
                    worse=int((delta < 0).sum()),
                    dates=(data.mean((0, 1)) / 64).tolist(),
                    powers=(data.mean((1, 2)) / 64).tolist(),
                )
                print(n, rate, np.round(z["means"], 6), z["worse"])
                if j == 2 and i == 1:
                    print(z)
                group["cells"].append(z)
        results[label] = group
    return results


if __name__ == "__main__":
    write("summary.json", collect())
    write("width.json", collect(7))
    for col, name in [(6, "summary.json"), (7, "width.json")]:
        write(name, collect(col, OUT / "fresh"), OUT / "fresh")
