"""Exploratory selection under a fixed 16-compile budget per power."""

from qiskit import transpile
from qiskit.transpiler import CouplingMap

from explore import modified
from model import D, F, synth, table, write


def run():
    cm = CouplingMap([tuple(e) for e in F["edges"]])
    rows = []
    for d in D:
        q, _ = modified(synth(table(d), "mirror"), 877, 868)
        costs = []
        for seed in range(54020, 54036):
            t = transpile(
                q,
                basis_gates=["rz", "sx", "x", "cz"],
                coupling_map=cm,
                optimization_level=3,
                seed_transpiler=seed,
            )
            costs.append([seed, int(t.count_ops()["cz"]), t.depth()])
        best = min(costs, key=lambda x: x[1:])
        print(d, best, flush=True)
        rows.append(dict(d=d, costs=costs, selected=best))
    write("portfolio.json", rows)


if __name__ == "__main__":
    run()
