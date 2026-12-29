"""Validate the full R65 archive and report one comparison per teacher."""
import csv
from itertools import product
from math import isfinite
from pathlib import Path
from statistics import median


def analyze(rows):
    runs = {}
    for row in rows:
        key = tuple(row[k] for k in ("seed", "n", "shape", "rep", "version"))
        assert key not in runs
        runs[key] = row
    cells = list(product((512, 768), ("pairs", "quartets", "balanced")))
    assert len(runs) == len(cells)*6*4
    results = {}
    for seed, cell in product(range(6501, 6507), cells):
        case = (seed, *cell)
        baseline = runs[case + (1, 37)]
        for rep, v in product((1, 2), (37, 63)):
            r = runs[case + (rep, v)]
            assert r["pos"] == 1 + (seed + rep + (v == 63)) % 2
            assert all(r[k] >= 0 for k in ("discovery", "certificate", "fallback"))
            assert r["calls"] == r["discovery"] + r["certificate"] + r["fallback"]
            assert r["calls"] == runs[case + (1, v)]["calls"]
            assert all(r[k] == baseline[k] for k in ("discovery", "certificate"))
            assert bool(r["fallback"]) == bool(baseline["fallback"])
            assert r["bytes"] > 0 and isfinite(r["seconds"]) and r["seconds"] > 0
            assert 0 <= r["gc"] <= r["seconds"] and r["compile"] == 0

        def typical(v, field):
            return median(runs[case + (rep, v)][field] for rep in (1, 2))

        results[case] = (bool(baseline["fallback"]), baseline["calls"],
                         runs[case + (1, 63)]["calls"],
                         *(typical(63, k)/typical(37, k) for k in ("seconds", "bytes")))
    for cell in [*cells, None]:
        subset = [r for case, r in results.items() if not cell or case[1:] == cell]
        fallback, old, new, time, allocated = zip(*subset)
        print(cell, "fallback", sum(fallback), "calls", sum(old), sum(new),
              f"{sum(new)/sum(old)-1:+.2%}", "wins", sum(a>b for a,b in zip(old,new)))
        for name, ratios in (("time", time), ("bytes", allocated)):
            print(name, f"{median(ratios)-1:+.2%}", "wins", sum(r<1 for r in ratios),
                  "range", f"{min(ratios)-1:+.2%}", f"{max(ratios)-1:+.2%}")


if __name__ == "__main__":
    with (Path(__file__).parent / "results/r65.csv").open() as stream:
        analyze([{k: (str if k == "shape" else float if k in ("seconds", "gc", "compile")
                      else int)(v) for k, v in row.items()} for row in csv.DictReader(stream)])
