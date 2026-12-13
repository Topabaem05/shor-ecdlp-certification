"""Post-primary ablation. Preserve pair interference, not full unitaries."""

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import Operator
from qiskit.transpiler import CouplingMap
from qiskit_aer import AerSimulator

from model import SEEDS, D, F, X, keys, synth, table, write
from route import make


def block(q, a, b, c):
    q.h(c)
    q.t(c)
    q.cx(a, c)
    q.tdg(c)
    q.cx(b, c)
    q.t(c)
    q.cx(a, c)
    q.tdg(c)
    q.cx(b, c)
    q.h(c)


def modified(pair, a, b, relative=True, faults=()):
    src = make(pair, a, b)
    q = QuantumCircuit(22)
    path = X.copy()
    phase = np.zeros_like(X)
    loc = 0
    for op in src.data:
        ix = [src.find_bit(v).index for v in op.qubits]
        name = op.operation.name
        if name == "ccx" and relative:
            block(q, *ix)
        else:
            q.append(op.operation, ix)
        if name == "x":
            path ^= 1 << ix[0]
        if name in ["ccx", "cx"]:
            path ^= (((path >> ix[0]) & (path >> ix[-2])) & 1) << ix[-1]
            for j in ix:
                if loc in faults:
                    q.z(j)
                    phase ^= (path >> j) & 1
                loc += 1
    assert all(0 <= i < loc for i in faults)
    return q, float((1 - 2 * (phase ^ phase[X ^ a])).mean())


def run():
    c = QuantumCircuit(3)
    block(c, 0, 1, 2)
    base = QuantumCircuit(3)
    base.ccx(0, 1, 2)
    assert np.allclose(
        Operator(c).data,
        Operator(base).data @ np.diag([-1j if x & 3 == 3 else 1 for x in range(8)]),
        atol=1e-12,
        rtol=0,
    )
    cm = CouplingMap([tuple(e) for e in F["edges"]])
    rows = []
    for d in D:
        pair = synth(table(d), "mirror")
        q, _ = modified(pair, 877, 868)
        for level in [1, 3]:
            costs = []
            for seed in SEEDS:
                t = transpile(
                    q,
                    basis_gates=["rz", "sx", "x", "cz"],
                    coupling_map=cm,
                    optimization_level=level,
                    seed_transpiler=seed,
                )
                costs.append([seed, int(t.count_ops()["cz"]), t.depth()])
            rows.append(dict(d=d, level=level, costs=costs))
            print(d, level, np.median(costs, axis=0), flush=True)
    write("relative.json", rows)


def tests():
    sim = AerSimulator(method="statevector", max_parallel_threads=4)
    result = []
    for d, index in [(3, 0), (33, 31), (129, 63)]:
        a, b = keys()[index]
        pair = synth(table(d), "mirror")
        for rel, faults in [
            (True, ()),
            (False, (2, 31, 94, 212, 410)),
            (True, (2, 31, 94, 212, 410)),
        ]:
            q, v = modified(pair, a, b, rel, faults)
            q.save_probabilities(list(range(11)))
            p = np.asarray(sim.run(q, shots=1).result().data(0)["probabilities"])
            ideal = np.array(
                [(1 + v * (-1) ** int(y & a).bit_count()) / 2048 for y in X]
            )
            err = float(np.max(abs(p - ideal)))
            assert err < 1e-12
            result.append(
                dict(d=d, key=index, relative=rel, faults=list(faults), V=v, error=err)
            )
            print(result[-1], flush=True)
    write("faults.json", result)


if __name__ == "__main__":
    run()
    tests()
