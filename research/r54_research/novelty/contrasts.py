"""Retrospective paired contrasts, percentage points, within each R54 sample."""

import json
from pathlib import Path
import numpy as np

folder = Path(__file__).resolve().parent
arrays = np.load(folder / "cells.npz")
hits = arrays["hits"]
costs = arrays["costs"]
assert hits.shape == (2, 7, 64, 4, 2, 3) and costs.shape == (7, 2, 3, 5, 2)
assert hits.min() >= 0 and hits.max() <= 64
assert arrays["v"].shape == (2, 7, 2, 3, 64)
grid = json.loads((folder / "results.json").read_text())
out = []
for name, s in [("main", slice(5)), ("related", slice(5, 7))]:
    for z in [r for r in grid if r["group"] == name]:
        a = ["carry", "mirror"].index(z["policy"])
        i = ["separate", "forward_inverse", "inverse_forward"].index(z["schedule"])
        assert z["correct"] == hits[:, s, :, :, a, i].sum((1, 2, 3)).tolist()
        assert [z["cz"], z["depth"]] == np.median(costs[s, a, i], axis=(0, 1)).tolist()
    for tag, (a, i), (b, j) in [
        ("mirror_minus_forward", (1, 2), (1, 1)),
        ("forward_minus_separate", (1, 1), (1, 0)),
        ("ordering_at_separate", (1, 0), (0, 0)),
        ("ordering_at_forward", (1, 1), (0, 1)),
        ("ordering_at_inverse", (1, 2), (0, 2)),
        ("forward_original_minus_original", (0, 1), (0, 0)),
        ("r54_minus_original", (1, 2), (0, 0)),
    ]:
        diff = hits[:, s, :, :, a, i] - hits[:, s, :, :, b, j]
        delta = 100 * diff.mean((1, 3)) / 64
        route = costs[s, a, i] - costs[s, b, j]
        r = dict(
            group=name,
            contrast=tag,
            median_paired_cost=np.median(route, axis=(0, 1)).tolist(),
            lower_cost=(route < 0).sum((0, 1)).tolist(),
            total_routes=route.shape[0] * route.shape[1],
            samples=[],
        )
        for f in [0, 1]:
            rng = np.random.default_rng(54101 + f)
            boot = rng.choice(delta[f], size=(20000, 64)).mean(1)
            r["samples"].append(
                dict(
                    difference=float(delta[f].mean()),
                    interval=np.quantile(boot, [0.025, 0.975]).tolist(),
                    by_power=(100 * diff[f].mean((1, 2)) / 64).tolist(),
                    by_date=(100 * diff[f].mean((0, 1)) / 64).tolist(),
                )
            )
        out.append(r)
        if name == "main":
            print(
                tag,
                r["median_paired_cost"],
                r["lower_cost"],
                np.round([[u["difference"], *u["interval"]] for u in r["samples"]], 4),
            )
(folder / "contrasts.json").write_text(json.dumps(out, indent=2) + "\n")
