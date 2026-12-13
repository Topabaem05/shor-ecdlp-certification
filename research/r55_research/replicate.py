import json
import subprocess
from pathlib import Path
import numpy as np
import hashlib


def run():
    data = json.loads(Path("fixture.json").read_text())
    eligible = np.setdiff1d(np.arange(1, 1024), data["masks"] + data["excluded"])
    assert len(eligible) == 814
    masks = np.random.default_rng(55004).choice(eligible, 144, replace=False)
    original = json.loads(Path("out/results.json").read_text())["estimates"]
    added = json.loads(Path("out/population.json").read_text())["scores"]
    forecasts = {**original, **{"pop_" + k: v["estimates"] for k, v in added.items()}}
    with open("tmp/replica.txt", "w") as f:
        for i, row in enumerate(data["cases"][18:], 18):
            for a in masks:
                print(i, a, file=f)
                for seq in [row["first"], row["second"]]:
                    print(len(seq), file=f)
                    for g in seq:
                        print(*g, file=f)
    subprocess.run(["tmp/sim", "--replicate"], check=True)
    vals = np.genfromtxt("out/replica.csv", delimiter=",", names=True, dtype=int)
    assert np.all(vals["mask"].reshape(12, 144, 3) == masks[None, :, None])
    observed = vals["hits"].reshape(12, 6, 24, 3).mean(2).transpose(1, 0, 2) / 256
    detail = {}
    errors = {k: abs(observed - p).mean((1, 2)) for k, p in forecasts.items()}
    for k, v in errors.items():
        detail[k] = dict(
            batch=v.tolist(),
            average=float(v.mean()),
            pooled=float(abs(observed.mean(0) - forecasts[k]).mean()),
            wins=int(sum(v < errors["depth"])),
        )
        print(
            k,
            round(100 * v.mean(), 3),
            round(100 * detail[k]["pooled"], 3),
            detail[k]["wins"],
        )
    hashes = {
        name: hashlib.sha256(Path("out/" + name).read_bytes()).hexdigest()
        for name in ["results.json", "population.json"]
    }
    Path("out/replication.json").write_text(
        json.dumps(dict(forecasts=hashes, metrics=detail), indent=2) + "\n"
    )


if __name__ == "__main__":
    run()
