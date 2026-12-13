"""Only experimental settings and reversible gate lists go to the simulator."""

import json
from pathlib import Path

data = json.loads(Path("fixture.json").read_text())
Path("tmp").mkdir(exist_ok=True)
Path("out").mkdir(exist_ok=True)
with open("tmp/jobs.txt", "w") as f:
    for i, case in enumerate(data["cases"]):
        part = int(case["d"] >= 17)
        for a in data["masks"][24 * part : 24 * (part + 1)]:
            print(i, a, file=f)
            for seq in (case["first"], case["second"]):
                print(len(seq), file=f)
                for gate in seq:
                    print(*gate, file=f)
