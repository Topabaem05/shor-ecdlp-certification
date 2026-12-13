"""Cluster resampling, fixed circuits, mask split refit and paired contrasts."""

import json
from pathlib import Path

import numpy as np


def run():
    f = np.genfromtxt(
        "out/forecasts.csv", delimiter=",", names=True, dtype=None, encoding="utf8"
    )
    r = np.genfromtxt("out/reference.csv", delimiter=",", names=True, dtype=int)
    # A common vector of multiplicities for all circuits/profiles in each split.
    rng = np.random.default_rng(55003)
    cal, test = rng.multinomial(24, np.ones(24) / 24, size=(2, 10000)) / 24

    def collapse(x, w):
        return w @ x.reshape(-1, 24, 3).transpose(1, 0, 2).reshape(24, -1)

    ref = r["hits"] / 256
    y = collapse(ref[1296:], test)
    yfit = collapse(ref[:1296], cal)
    p = collapse(f["point"][f["split"] == "prior"], cal)
    scores = {"path": np.abs(p - y).mean(1)}
    for k in ("depth", "cz"):
        x = f[k][f["split"] != "prior"].reshape(-1, 24, 3)[:, 0].ravel()
        fitmat = np.column_stack([np.ones(len(x)), x])
        pred = np.clip(yfit @ np.linalg.pinv(fitmat[:54]).T @ fitmat[54:].T, 0, 1)
        scores[k] = np.abs(pred - y).mean(1)
        scores["path_minus_" + k] = scores["path"] - scores[k]
    intervals = {k: np.quantile(v, [0.025, 0.975]).tolist() for k, v in scores.items()}
    print(intervals)
    Path("out/intervals.json").write_text(json.dumps(intervals, indent=2) + "\n")


if __name__ == "__main__":
    run()
