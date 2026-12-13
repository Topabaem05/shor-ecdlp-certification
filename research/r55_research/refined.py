"""Post hoc tightened finite-sample envelope. Original forecasts are immutable."""

import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.stats import binom

from predict import curves, pairs


@lru_cache(None)
def refine(d, n, a):
    lo, point, hi, _ = curves(d, n, a)
    c = np.arange(1, 2**d)
    c = c[c < (c ^ a)]
    w = np.bincount((c > a).astype(int) + ((c ^ a) > a).astype(int), minlength=3)
    q = pairs(n)
    total = q @ w
    biggest = q[:, w > 0].max(1)
    # Star-tree union bound and de Caen's per-event bound.
    lower = np.maximum(lo, 1 - total + biggest * (total - biggest))
    upper = np.minimum(hi, 1 - (q / (1 + total[:, None] - q)) @ w)
    k = int(a).bit_length() - 1
    cap = float(np.prod([1 - 2.0 ** (j - n) for j in range(k)])) if n >= k else 0.0
    upper = np.minimum(upper, cap)
    lower[-1] = upper[-1] = cap
    assert np.all(lower <= upper + 1e-11)
    return lower.clip(0, 1), np.clip(point, lower, upper).clip(0, 1), upper.clip(0, 1)


def run():
    f = np.genfromtxt(
        "out/forecasts.csv", delimiter=",", names=True, dtype=None, encoding="utf8"
    )
    rows = f[f["split"] == "test"]
    vals = []
    for z in rows:
        a = int(z["mask"])
        mass = binom.pmf(np.arange(129), 128, (1 + z["signal"]) / 2)
        low, mid, high = np.array(refine(10, 128, a)) @ mass
        assert low >= z["low"] - 1e-11 and high <= z["high"] + 1e-11
        vals.append([z["high"] - z["low"], high - low, abs(mid - z["point"])])
    out = dict(
        mean=np.mean(vals, axis=0).tolist(),
        maximum=np.max(vals, axis=0).tolist(),
        columns=["original_width", "refined_width", "abs_point_change"],
    )
    Path("out/refined.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    run()
