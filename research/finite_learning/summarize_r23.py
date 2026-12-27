import csv
from collections import defaultdict
from statistics import median
from pathlib import Path

groups = defaultdict(list)
with (Path(__file__).parent / "results/r23.csv").open() as f:
    for row in csv.DictReader(f):
        groups[int(row["seed"]) < 2300, int(row["n"]), int(row["rank"]), row["method"]].append(row)

print("replay n rank method count recovered median_us")
for key, rows in sorted(groups.items()):
    times = [float(r["seconds"]) * 1e6 for r in rows if r["seconds"] != "NA"]
    print(*key, len(rows), sum(r["recovered"] == "true" for r in rows),
          round(median(times), 3) if times else "-")
