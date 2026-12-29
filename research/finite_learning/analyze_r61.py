"""Check the R61 archive and report paired gate order and evaluator changes."""
import csv
from collections import defaultdict
from statistics import median

groups = defaultdict(list)
with open("results/r61.csv", newline="") as source:
    for row in csv.DictReader(source):
        key = tuple(int(row[x]) for x in ("n", "eighths", "seed"))
        assert float(row["compile_seconds"]) == float(row["batch_compile"]) == 0
        groups[key].append(row)

assert len(groups) == 24
for rows in groups.values():
    assert len(rows) == 16
    for field in ("calls", "full", "attempts"):
        assert len({r[field] for r in rows}) == 1


def changes(rows, field):
    times = []
    for order in ("0", "1"):
        for version in ("58", "59"):
            sample = [r for r in rows if r["reordered"] == order and r["version"] == version]
            for column in ("position", "rep"):
                assert sorted(int(r[column]) for r in sample) == [1, 2, 3, 4]
            times.append(median(float(r[field]) for r in sample))
    a, b, c, d = times
    return [100 * (ratio - 1) for ratio in (c/a, d/b, b/a, d/c)]


for field in ("batch_seconds", "seconds"):
    for n in (256, 512):
        for k in (4, 8):
            data = [changes(groups[n, k, seed], field) for seed in range(6001, 6007)]
            print(field, n, k, *(f"{median(x):+.2f} ({sum(v < 0 for v in x)})"
                                 for x in zip(*data)))
