"""Optional rebuild of the compact public experiment input from the R54 tree."""

import json
import os
import sys
from pathlib import Path
import numpy as np

dst = Path(__file__).resolve().parent
os.chdir(dst.parent / "r54_research")
sys.path.insert(0, os.getcwd())
from model import X, F, ARMS, keys, D, table
from novelty.compare import schedules, SCHEDULES

cost = np.load("novelty/cells.npz")["costs"]
excluded = F["old_first"] + [877] + [a for f in (False, True) for a, _ in keys(f)]
rng = np.random.default_rng(55001)
masks = rng.choice(np.setdiff1d(np.arange(1, 1024), excluded), 48, replace=False)
data = dict(excluded=excluded, masks=masks.tolist(), cases=[])
for di, d in enumerate(D[:5]):
    p = table(d)
    for ai, arm in enumerate(ARMS):
        pairs, B = schedules(p, arm)
        for si, (u, v, label) in enumerate(pairs):
            row = dict(
                d=d,
                rule=arm,
                order=SCHEDULES[si],
                first=u,
                second=v,
                encoded=label[p].tolist(),
                cost=cost[di, ai, si].tolist(),
            )
            data["cases"].append(row)
(dst / "fixture.json").write_text(json.dumps(data, separators=(",", ":")) + "\n")
