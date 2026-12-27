import csv
from statistics import median

with open("results/r24.csv") as f:
    rows = list(csv.DictReader(f))
assert len(rows) == 800
print("n | min–max trees | unique | lifted | constrained µs | lifted µs")
for n in (6, 7, 8, 9, 12, 15, 16, 24):
    sample = [r for r in rows if int(r["n"]) == n]
    assert sorted(int(r["seed"]) for r in sample) == list(range(2401, 2501))
    counts = [int(r["trees"]) for r in sample]
    lifted = sum(r["lift_recovered"] == "true" for r in sample)
    times = [median(float(r[k]) for r in sample) * 1e6
             for k in ("constrained_seconds", "lift_seconds")]
    print(f"| {n} | {min(counts)}–{max(counts)} | {counts.count(1)} | "
          f"{lifted} | {times[0]:.1f} | {times[1]:.2f} |")
