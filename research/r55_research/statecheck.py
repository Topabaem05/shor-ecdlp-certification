"""Full 22-qubit statevectors for fixed fault realizations on actual test circuits."""

import json
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator


def run():
    data = json.loads(Path("fixture.json").read_text())
    count = 0
    x = np.arange(2048)
    for row in data["cases"]:
        p = np.array(row["encoded"])
        assert len(np.unique(p)) == 2048
        for a in data["masks"]:
            out = p ^ p[x ^ a]
            assert np.array_equal(out, out[x ^ a])
            assert np.all(np.unique(out, return_counts=True)[1] == 2)
            count += 1
    sim = AerSimulator(method="statevector", max_parallel_threads=4)
    records = []
    rng = np.random.default_rng(55100)
    for j, ci in enumerate([18, 19, 20, 27, 28, 29, 23, 24]):
        a = data["masks"][24 + j]
        row = data["cases"][ci]
        q = QuantumCircuit(22)
        q.h(range(11))
        path = x.copy()
        phase = np.zeros(len(x), int)
        events = []
        for t, ops in enumerate((row["first"], row["second"])):
            if t:
                for i in range(11):
                    if (a >> i) & 1:
                        q.x(i)
                path ^= a
            for l, (u, v, w) in enumerate(ops):
                if u == v:
                    q.cx(u, w)
                else:
                    q.ccx(u, v, w)
                path ^= (((path >> u) & (path >> v)) & 1) << w
                sites = [u, w] if u == v else [u, v, w]
                for site in sites:
                    if j > 0 and rng.random() < 0.003:
                        events.append((t, l, site))
                        phase ^= (path >> site) & 1
                        q.z(site)
        p = np.array(row["encoded"])
        assert np.array_equal(path >> 11, p ^ p[x ^ a])
        for i in range(11):
            if (a >> i) & 1:
                q.x(i)
        q.h(range(11))
        q.save_probabilities(list(range(11)))
        observed = np.asarray(sim.run(q, shots=1).result().data(0)["probabilities"])
        sign = 1 - 2 * (phase ^ phase[x ^ a])
        expected = (
            1 + sign.mean() * (1 - 2 * (np.bitwise_count(x & a).astype(int) % 2))
        ) / 2048
        error = float(abs(observed - expected).max())
        assert error < 1e-12
        records.append(
            dict(
                case=ci,
                mask=a,
                faults=events,
                visibility=float(sign.mean()),
                max_error=error,
            )
        )
        print(ci, len(events), sign.mean(), error, flush=True)
    Path("out/statecheck.json").write_text(
        json.dumps(dict(pair_checks=count, tests=records), indent=2) + "\n"
    )


if __name__ == "__main__":
    run()
