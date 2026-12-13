"""Exact paired phase visibility before independent assignment."""

import numpy as np

from model import ARMS, OUT, RATES, D, F, X, keys, synth, table, write


def path(pair, p, K):
    left, right, B = pair
    A = np.array([a for a, b in K])
    perm = X[None, :] ^ A[:, None]
    # The second call has translated inputs. Compare its two partner paths
    # at identical a and swapped original x. Input differences remain a.
    H = np.zeros_like(perm, dtype=np.int32)
    controls = np.zeros(len(A), dtype=np.int32)
    z = np.zeros((11, len(A), len(X)), dtype=np.uint8)
    xb = ((X[None, :] >> np.arange(11)[:, None]) & 1).astype(np.uint8)
    for turn, seq in enumerate([left, right]):
        inputs = xb[:, perm] if turn else xb[:, None, :]
        for i, j, k in seq:
            if i < 11:
                controls += (A >> i) & 1
                if i != j:
                    controls += (A >> j) & 1
                z[k - 11] ^= inputs[i] & inputs[j]
            else:
                assert i == j
                u = z[i - 11]
                H += u ^ np.take_along_axis(u, perm, axis=1)
                z[k - 11] ^= u
            v = z[k - 11]
            H += v ^ np.take_along_axis(v, perm, axis=1)
        actual = np.einsum("ijk,i->jk", z, 1 << np.arange(11))
        assert np.all(actual == (B[p ^ p[perm]] if turn else p))
    assert np.array_equal(H, np.take_along_axis(H, perm, axis=1))
    return controls, H


def run(fresh=False):
    folder = OUT / "fresh" if fresh else OUT
    folder.mkdir(exist_ok=True)
    K = keys(fresh)
    write("keys.json", K, folder)
    results = []
    with (folder / "model.txt").open("w") as f:
        for ch in F["channels"].values():
            print(*np.ravel(ch), file=f)
        for d in D:
            p = table(d)
            print(*p[:1024], file=f)
            vis = []
            for arm in ARMS:
                c, h = path(synth(p, arm), p, K)
                v = np.array(
                    [np.power(1 - 2 * r, h + c[:, None]).mean(1) for r in RATES]
                ).T
                vis.append(v)
                for n, (a, b) in enumerate(K):
                    results.append(
                        dict(
                            d=d,
                            arm=arm,
                            key=n,
                            control=int(c[n]),
                            acc=float(h[n].mean()),
                            min=int(h[n].min()),
                            max=int(h[n].max()),
                            V=v[n].tolist(),
                        )
                    )
                print(d, arm, h.mean(), v[:, 2].mean(), flush=True)
            for n, (a, b) in enumerate(K):
                print(d, n, a, b, int(p[a]) ^ b, file=f)
                for v in vis:
                    print(*v[n], file=f)
    write("phase.json", results, folder)


if __name__ == "__main__":
    run()
    run(True)
