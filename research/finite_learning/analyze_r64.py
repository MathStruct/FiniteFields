"""Validate R64 against R63 and summarize paired ratios."""
import csv
from itertools import product
from pathlib import Path
from statistics import median
from math import isfinite


def read(version):
    path = Path(__file__).parent / "results" / f"r{version}.csv"
    with path.open() as stream:
        return [{k: (float if k in ("seconds", "gc", "compile") else int)(v)
                 for k, v in row.items()} for row in csv.DictReader(stream)]


def index(rows, columns):
    data = {tuple(row[c] for c in columns): row for row in rows}
    assert len(data) == len(rows)
    return data


def analyze():
    key = ["seed", "n", "k"]
    ref = index(read(63), key)
    runs = index(read(64), key + ["rep", "version"])
    grid = list(product(range(6301, 6307), (128, 256, 512), (0, 4, 8)))
    assert set(ref) == set(grid) and len(runs) == 8 * len(grid)
    ratios = {}
    for case in grid:
        base = ref[case]
        assert bool(base["old"]) == bool(base["new"])
        for rep, v in product(range(1, 5), (37, 63)):
            r = runs[case + (rep, v)]
            assert r["pos"] == 1 + ((case[0] + rep + (v == 63)) % 2)
            for field in ("discovery", "certificate"):
                assert r[field] == base[field]
            assert r["fallback"] == base["old" if v == 37 else "new"]
            assert r["calls"] == base["base" if v == 37 else "calls"]
            assert r["bytes"] > 0 and isfinite(r["seconds"]) and r["seconds"] > 0
            assert 0 <= r["gc"] <= r["seconds"] and r["compile"] == 0
        ratios[case] = [median(runs[case + (rep, 63)][metric] /
                               runs[case + (rep, 37)][metric] for rep in range(1, 5))
                        for metric in ("seconds", "bytes")]

    print("Paired changes R63/R37 - 1. Negative favors R63.")
    for v in (37, 63):
        rows = [r for r in runs.values() if r["version"] == v]
        print(v, "totals across", len(rows), "runs")
        for field in ("seconds", "bytes", "gc", "compile"):
            print("cumulative allocated bytes" if field == "bytes" else field,
                  sum(r[field] for r in rows))

    def report(label, cases):
        print(label, len(cases), "teachers")
        for metric, values in zip(("time", "bytes"), zip(*(ratios[c] for c in cases))):
            print(metric, f"{median(values)-1:+.2%}", "wins", sum(v < 1 for v in values),
                  "ties", values.count(1), "range", f"{min(values)-1:+.2%}", f"{max(values)-1:+.2%}")

    for n, k in product((128, 256, 512), (0, 4, 8)):
        report((n, k), [c for c in grid if c[1:] == (n, k)])
    for fallback in (False, True):
        report(f"fallback={fallback}", [c for c in grid if bool(ref[c]["old"]) == fallback])


if __name__ == "__main__":
    analyze()
