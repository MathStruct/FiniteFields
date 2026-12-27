import csv
from statistics import median

with open("results/r25.csv") as f:
    data = list(csv.DictReader(f))
assert len(data) == 700
print("rows known unresolved topology function median_us")
for n in (15, 16, 17, 18, 20, 24, 32):
    rows = [r for r in data if int(r["n"]) == n]
    assert {int(r["seed"]) for r in rows} == set(range(2501, 2601))
    print(n, sum(r["known_recovered"] == "true" for r in rows),
          sum(int(r["unresolved"]) > 0 for r in rows),
          sum(r["topology_recovered"] == "true" for r in rows),
          sum(r["function_recovered"] == "true" for r in rows),
          round(median(float(r["seconds"]) for r in rows)*1e6, 1))
