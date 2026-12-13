"""Score precomputed forecasts. Baseline fits exclude all test cases and test masks."""

import json
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr


def run():
    f = np.genfromtxt(
        "out/forecasts.csv", delimiter=",", names=True, dtype=None, encoding="utf8"
    )
    r = np.genfromtxt("out/reference.csv", delimiter=",", names=True, dtype=int)
    fit = f[f["split"] == "fit"]
    test = f[f["split"] == "test"]
    prior = f[f["split"] == "prior"]
    full = np.concatenate([fit, test])
    assert len(fit) == 1296 and len(test) == len(prior) == 864
    for k in ("case", "mask", "profile", "ni", "no"):
        assert np.array_equal(full[k], r[k])
    assert np.array_equal(prior["case"], test["case"])
    assert not set(prior["mask"]) & set(test["mask"])
    assert np.all((r["hits"] >= 0) & (r["hits"] <= 256))
    y = r["hits"] / 256

    def avg(x):
        return x.reshape(-1, 24, 3).mean(1)

    target = avg(y[len(fit) :])
    estimates = {k: avg(prior[k]) for k in ["point", "mean", "homogeneous", "single"]}
    train = avg(y[: len(fit)])
    estimates["intercept"] = np.full_like(target, train.mean())
    features = dict(cz=full["cz"], depth=full["depth"], events=full["ni"] + full["no"])
    for k, val in list(features.items()):
        x = avg(val).ravel()
        z = np.polyfit(x[: train.size], train.ravel(), 1)
        estimates[k] = np.clip(
            np.polyval(z, x[train.size :]).reshape(target.shape), 0, 1
        )
    # A stronger comparator can see the profile and aggregate circuit counts.
    xp = np.stack([avg(t).ravel() for t in features.values()], axis=1)
    output = []
    for j in range(3):
        xx = xp[j::3]
        mat = np.column_stack((np.ones(len(xx)), xx))
        fitcoef = np.linalg.lstsq(mat[:18], train[:, j], rcond=None)[0]
        output.append(np.clip(mat[18:] @ fitcoef, 0, 1))
    estimates["joint_by_profile"] = np.stack(output, axis=1)
    scores = {}
    for k, p in estimates.items():
        err = p - target
        scores[k] = dict(
            mae=float(np.abs(err).mean()),
            rmse=float(np.mean(err * err) ** 0.5),
            by_profile=np.abs(err).mean(0).tolist(),
            bias=float(err.mean()),
            rho=None
            if np.ptp(p) == 0
            else float(spearmanr(p.ravel(), target.ravel()).statistic),
        )

    # Tie-aware winner of profile I vs O. Here CZ and depth always tie.
    def direction(a):
        return np.sign(a[:, 1] - a[:, 2])

    for k, p in estimates.items():
        scores[k]["direction_correct"] = int(np.sum(direction(p) == direction(target)))
    signal = r["parity_sign_sum"] / (256 * 128)
    obs = y[len(fit) :]
    conditional = {
        k: float(np.abs(test[k] - obs).mean())
        for k in ["point", "mean", "homogeneous", "single"]
    }

    def stats(v):
        return dict(
            mean=float(np.mean(v)), maximum=float(np.max(v)), minimum=float(np.min(v))
        )

    intervals = stats(test["high"] - test["low"])
    expected = avg(test["point"])
    details = dict(
        scores=scores,
        signal_abs_error=stats(abs(signal[len(fit) :] - test["signal"])),
        conditional_mae=conditional,
        conditional_group_mae=float(np.abs(expected - target).mean()),
        bound_width=intervals,
        target=target.tolist(),
        estimates={k: p.tolist() for k, p in estimates.items()},
        profile_means=target.mean(0).tolist(),
        prior_means=estimates["point"].mean(0).tolist(),
        conditional_means=expected.mean(0).tolist(),
        mean_mask_weights=[
            float(np.mean([int(a).bit_count() for a in np.unique(z["mask"])]))
            for z in [fit, test]
        ],
    )
    Path("out/results.json").write_text(
        json.dumps(details, indent=2, allow_nan=False) + "\n"
    )
    for k, row in scores.items():
        print(
            k,
            round(100 * row["mae"], 4),
            np.round(np.array(row["by_profile"]) * 100, 4),
            row["direction_correct"],
        )
    print(conditional, intervals, details["conditional_group_mae"])
    print(
        details["profile_means"],
        details["prior_means"],
        details["conditional_means"],
        details["mean_mask_weights"],
    )


if __name__ == "__main__":
    run()
