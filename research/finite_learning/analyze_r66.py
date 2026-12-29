"""Check the R66 grid, replay R65 endpoints and summarize fresh seeds."""
import csv
from pathlib import Path
from itertools import product

results = Path(__file__).parent / "results"
fresh = range(6601, 6613)
widths = (512, 768)
levels = range(2, 9)
rows = {}
with (results / "r66.csv").open() as stream:
    for row in csv.DictReader(stream):
        seed, n, level, blocks, calls, cert = map(int, (
            row[k] for k in ("seed", "n", "levels", "blocks", "discovery", "certificate")))
        key = seed, n, level
        assert key not in rows and blocks == n >> level
        assert 3*(n+1) <= calls <= 24*(n+1)
        status = row["status"]
        assert (status == "certified" and cert == 3*n-2 or
                status == "missing" and cert == 0 or
                status == "rejected" and 0 < cert <= 3*n-2)
        rows[key] = calls, cert, status
assert set(rows) == set(product([*range(6501, 6507), *fresh], widths, levels))
replayed = set()
with (results / "r65.csv").open() as stream:
    for row in csv.DictReader(stream):
        if row["shape"] == "pairs":
            continue
        key = int(row["seed"]), int(row["n"]), 2 if row["shape"] == "quartets" else 8
        assert rows[key] == (int(row["discovery"]), int(row["certificate"]),
                             "missing" if int(row["fallback"]) else "certified")
        replayed.add(key)
assert len(replayed) == 24
for n in widths:
    outcomes = [[rows[s, n, l][2] for l in levels] for s in fresh]
    print(n, "fresh")
    for l, group in zip(levels, zip(*outcomes)):
        print(n >> l, group.count("certified"), group.count("missing"), group.count("rejected"))
    print("seeds with a later failure", [s for s, group in zip(fresh, outcomes)
          if any(a == "certified" and b != a for a, b in zip(group, group[1:]))])
