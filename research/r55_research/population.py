"""Post hoc population prediction with reusable path signatures."""

import json
from pathlib import Path

import numpy as np
from scipy.stats import binom

from predict import curves


def signature(row):
    # For this restricted two-pass network only. Both trajectories
    # receive the same input translation. No input/accumulator mixed products.
    state = np.arange(2048)
    input_count = np.zeros(11, dtype=int)
    out = []
    for seq in (row["first"], row["second"]):
        for i, j, k in seq:
            assert k >= 11 and (i == j or max(i, j) < 11)
            state ^= (((state >> i) & (state >> j)) & 1) << k
            if i >= 11:
                out.append((state >> i) & 1)
            else:
                input_count[list({i, j})] += 1
            out.append((state >> k) & 1)
    bits = np.stack(out, axis=1).astype(np.uint8)
    padded = np.pad(bits, ((0, 0), (0, (-len(out)) % 64)))
    return input_count, len(out), np.packbits(padded, axis=1).view(np.uint64)


def predictions(data):
    masks = np.setdiff1d(np.arange(1, 1024), data["excluded"] + data["masks"][:24])
    assert len(masks) == 838
    support = (masks[:, None] >> np.arange(11)) & 1
    atten = 0.98 ** support.sum(1)
    curves_all = np.stack([curves(10, 128, int(a)) for a in masks])
    x = np.arange(2048)
    vals = []
    for row in data["cases"][18:]:
        uses, no, sig = signature(row)
        ni = int(uses.sum())
        controls = support @ uses
        h = np.empty((len(masks), 2048), np.uint16)
        for j in range(0, len(masks), 16):
            a = masks[j : j + 16]
            h[j : j + len(a)] = np.bitwise_count(
                sig[None, :, :] ^ sig[a[:, None] ^ x]
            ).sum(2)
        block = []
        for w in (ni / (ni + no), 0.8, 0.2):
            bi = 1 - 2 * 0.001 * (ni + no) * w / ni
            bo = 1 - 2 * 0.001 * (ni + no) * (1 - w) / no
            gain = atten * bi**controls
            s = gain * (bo ** np.arange(no + 1))[h].mean(1)
            sm = gain * bo ** h.mean(1)

            def curve(v):
                return np.einsum(
                    "ajk,ak->aj",
                    curves_all,
                    binom.pmf(np.arange(129), 128, (1 + v[:, None]) / 2),
                )

            block.append(np.column_stack((s, curve(s), curve(sm)[:, 1])))
        vals.append(block)
    return masks, np.array(vals)


def run():
    data = json.loads(Path("fixture.json").read_text())
    masks, vals = predictions(data)
    # Compare to the translated two-pass implementation after completing forecasts.
    f = np.genfromtxt(
        "out/forecasts.csv", delimiter=",", names=True, dtype=None, encoding="utf8"
    )
    for z in f[f["split"] == "test"]:
        a = np.searchsorted(masks, z["mask"])
        assert masks[a] == z["mask"]
        assert np.allclose(
            vals[z["case"] - 18, z["profile"], a],
            [z[k] for k in ["signal", "low", "point", "high", "single", "mean"]],
            rtol=0,
            atol=1e-11,
        )
    y = np.array(json.loads(Path("out/results.json").read_text())["target"])
    output = dict(
        eligible=len(masks), weight=float(np.bitwise_count(masks).mean()), scores={}
    )
    for col, key in [(2, "point"), (4, "single"), (5, "mean")]:
        p = vals[:, :, :, col].mean(2)
        err = abs(y - p)
        output["scores"][key] = dict(
            mae=float(err.mean()), by_profile=err.mean(0).tolist(), estimates=p.tolist()
        )
        print(key, err.mean(), err.mean(0))
    print("population weight", output["weight"])
    Path("out/population.json").write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    run()
