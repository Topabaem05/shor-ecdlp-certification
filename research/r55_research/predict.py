"""Analytic forecasts. No reference outcomes are loaded in this module."""

import csv
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.stats import binom


@lru_cache(None)
def pairs(n):
    # Three possible tie classes. The mixed class is symmetric by W -> n-t-W.
    result = []
    for t in range(n + 1):
        u = np.arange(t + 1)[:, None]
        w = np.arange(n - t + 1)[None, :]
        mass = binom.pmf(u, t, 0.5) * binom.pmf(w, n - t, 0.5)
        row = []
        for i, j in [(0, 0), (0, 1), (1, 1)]:
            event = (u + w >= t + i) | (u + n - t - w >= t + j)
            row.append(np.clip(mass[event].sum(), 0.0, 1.0))
        result.append(row)
    return np.array(result)


@lru_cache(None)
def curves(d, n, a):
    assert d >= 2 and 0 < a < 2**d
    c = np.arange(1, 2**d)
    c = c[c < (c ^ a)]
    assert len(c) == 2 ** (d - 1) - 1
    counts = np.bincount((c > a).astype(int) + ((c ^ a) > a).astype(int), minlength=3)
    q = pairs(n)
    s = q @ counts
    j = np.maximum(0, (s * s - (q * q) @ counts) / 2)
    lower = np.maximum(0.0, 1 - s)
    ratio = np.divide(s * s, s + 2 * j, out=np.zeros_like(s), where=s > 0)
    upper = 1 - np.maximum.reduce([q[:, counts > 0].max(1), s - j, ratio])
    point = np.prod((1 - q) ** counts, axis=1)
    # Independent single competitors, ignoring even their within-pair dependence.
    t = np.arange(n + 1)
    single = binom.cdf(t - 1, n, 0.5) ** (a - 1) * binom.cdf(t, n, 0.5) ** (
        2**d - 1 - a
    )
    assert np.all(lower <= upper + 1e-12)
    return np.clip(np.array([lower, point, upper, single]), 0, 1)


def forecast(s, a, d=10, n=128):
    weights = binom.pmf(np.arange(n + 1), n, (1 + s) / 2)
    assert abs(weights.sum() - 1) < 1e-11
    return curves(d, n, a) @ weights


def path_counts(row, masks):
    # Track all paired path differences in parallel. CX and CCX input
    # controls remain constant up to a common translation in pass two.
    x = np.arange(2048)
    a = np.asarray(masks)
    xp = x[None, :] ^ a[:, None]
    left = np.zeros((11, len(a), 2048), np.uint8)
    xb = ((x[None, :] >> np.arange(11)[:, None]) & 1).astype(np.uint8)
    control = np.zeros(len(a), int)
    acc = np.zeros(xp.shape, np.int32)
    ni = no = 0
    for turn, seq in enumerate([row["first"], row["second"]]):
        src = xb[:, xp] if turn else xb[:, None, :]
        for i, j, k in seq:
            if i < 11:
                for b in set([i, j]):
                    control += (a >> b) & 1
                    ni += 1
                left[k - 11] ^= src[i] & src[j]
            else:
                assert i == j
                v = left[i - 11]
                acc += v ^ np.take_along_axis(v, xp, axis=1)
                no += 1
                left[k - 11] ^= v
            v = left[k - 11]
            acc += v ^ np.take_along_axis(v, xp, axis=1)
            no += 1
    p = np.array(row["encoded"])
    assert np.all(np.einsum("ijk,i->jk", left, 1 << np.arange(11)) == p[x] ^ p[xp])
    assert np.all(np.take_along_axis(acc, xp, axis=1) == acc)
    return ni, no, control, acc


def run():
    data = json.loads(Path("fixture.json").read_text())
    masks = data["masks"]
    assert len(set(masks)) == 48 and set(masks).isdisjoint(data["excluded"])
    rows = []
    for cid, case in enumerate(data["cases"]):
        limit = 24 if cid < 18 else 48
        ni, no, c, h = path_counts(case, masks[:limit])
        for k, a in enumerate(masks[:limit]):
            attenuation = 0.98 ** a.bit_count()
            homogeneous = attenuation * np.power(0.998, c[k] + h[k]).mean()
            for profile, share in enumerate([ni / (ni + no), 0.8, 0.2]):
                ri = 0.001 * (ni + no) * share / ni
                ro = 0.001 * (ni + no) * (1 - share) / no
                assert (
                    max(ri, ro) < 0.5
                    and abs(ni * ri + no * ro - 0.001 * (ni + no)) < 1e-12
                )
                e = attenuation * (1 - 2 * ri) ** c[k]
                s = e * np.power(1 - 2 * ro, h[k]).mean()
                mean = e * (1 - 2 * ro) ** h[k].mean()
                low, point, high, individual = forecast(s, a)
                cz, depth = np.median(case["cost"], axis=0)
                rows.append(
                    dict(
                        case=cid,
                        mask=a,
                        profile=profile,
                        split="fit" if cid < 18 else ("prior" if k < 24 else "test"),
                        cz=cz,
                        depth=depth,
                        ni=ni,
                        no=no,
                        ri=ri,
                        ro=ro,
                        control=c[k],
                        acc=h[k].mean(),
                        signal=s,
                        low=low,
                        point=point,
                        high=high,
                        single=individual,
                        homogeneous=forecast(homogeneous, a)[1],
                        mean=forecast(mean, a)[1],
                    )
                )
    with open("out/forecasts.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    run()
