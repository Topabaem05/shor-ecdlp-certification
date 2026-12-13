import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.transpiler import CouplingMap
from qiskit_aer import AerSimulator

from model import ARMS, SEEDS, D, F, X, bits, check, synth, table, write


def make(pair, a, b):
    l, r, B = pair
    q = QuantumCircuit(22)
    q.h(range(11))
    q.barrier()
    for t, seq in enumerate([l, r]):
        if t:
            q.barrier()
            q.x(bits(a))
        for i, j, k in seq:
            if i == j:
                q.cx(i, k)
            else:
                q.ccx(i, j, k)
    q.x([i + 11 for i in bits(int(B[b]))])
    q.x(bits(a))
    q.barrier()
    q.h(range(11))
    return q


def run():
    cm = CouplingMap([tuple(e) for e in F["edges"]])
    assert cm.size() == 156
    result = []
    for d in D:
        for arm in ARMS:
            p = table(d)
            pair = synth(p, arm)
            check(p, pair)
            q = make(pair, 877, 868)
            result.append(
                dict(
                    d=d,
                    arm=arm,
                    logical=dict(q.count_ops()),
                    basis=pair[2][1 << np.arange(11)].tolist(),
                    per_level={},
                )
            )
    for level in (1, 3):
        for row in result:
            d, arm = row["d"], row["arm"]
            q = make(synth(table(d), arm), 877, 868)
            costs = []
            for seed in SEEDS:
                t = transpile(
                    q,
                    basis_gates=["rz", "sx", "x", "cz"],
                    coupling_map=cm,
                    optimization_level=level,
                    seed_transpiler=seed,
                )
                assert t.num_qubits == 156
                costs.append([seed, int(t.count_ops()["cz"]), t.depth()])
            if level == 1 and arm == "carry" and d in D[:5]:
                assert costs == F["standard_costs"][D.index(d)]
            row["per_level"][str(level)] = costs
            print(level, d, arm, np.median(costs, axis=0), flush=True)
    write("routing.json", result)


def state():
    sim = AerSimulator(method="statevector", max_parallel_threads=4)
    result = []
    for d in D:
        q = make(synth(table(d), "mirror"), 877, 868)
        q.save_probabilities(list(range(11)))
        f = np.asarray(sim.run(q, shots=1).result().data(0)["probabilities"])
        ideal = np.array([int((int(y) & 877).bit_count() % 2 == 0) / 1024 for y in X])
        err = float(np.max(abs(f - ideal)))
        print(d, err, flush=True)
        assert err < 1e-12
        result.append([d, err])
    write("state.json", result)


if __name__ == "__main__":
    run()
    state()
