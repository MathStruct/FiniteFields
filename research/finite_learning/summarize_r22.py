"""Run next to results/r22.csv with Python and NumPy."""
import csv
from collections import defaultdict
import numpy as np

rows = list(csv.DictReader(open("results/r22.csv")))
assert len(rows) == 1520
cells = defaultdict(dict)
for r in rows:
    key = tuple(r[k] for k in "seed q width depth tied n degree".split())
    assert r["method"] not in cells[key] and float(r["compile"]) == 0
    cells[key][r["method"]] = r
for group in cells.values():
    assert len({group[m]["model"] for m in ("direct","cached","tables") if m in group}) == 1

def metrics(r):
    return np.array([100*int(r["train"])/int(r["n"]),100*int(r["test"])/int(r["ntest"]),
                     100*(r["recovered"]=="true"),100*(r["train"]=="0"),
                     100*(r["ok"]=="true"),int(r["evals"]),float(r["seconds"])*1e6,
                     int(r["rss_kib"])/1024,float(r["per_sec"])/1e6])

with open("results/r22_cells.csv","w") as out:
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow("q width depth tied n degree method train_pct test_pct recovery_pct zero_train_pct ok_pct evals us peak_MiB Mrows_s".split())
    for key in sorted({k[1:] for k in cells}):
        groups = [cells[(str(i),*key)] for i in range(2201,2221)]
        for m in sorted(groups[0]):
            values = np.array([metrics(g[m]) for g in groups])
            avg = values.mean(axis=0)
            avg[7] = values[:,7].max()
            writer.writerow([*key,m,*avg.round(4)])

idx = np.random.default_rng(22).integers(20,size=(10000,20))
for method,others in dict(tables=["direct","cached"],exact=["direct","cached","bp"],
                          bp=["direct","cached","exact"],progressive=["direct","cached","nested"]).items():
    panel = [g for g in cells.values() if method in g]
    a = np.array([metrics(g[method]) for g in panel])
    print(method,len(panel),a.mean(axis=0).round(3))
    for other in others:
        b = np.array([metrics(g[other]) for g in panel])
        diff = np.stack([b[:,1]-a[:,1],np.log(b[:,6]/a[:,6])],axis=1)
        paired = np.array([diff[[g[method]["seed"]==str(i) for g in panel]].mean(axis=0)
                           for i in range(2201,2221)])
        bounds = np.quantile(paired[idx].mean(axis=1),[.025,.975],axis=0)
        stats = np.vstack([paired.mean(axis=0),bounds]).T
        stats[1] = np.exp(stats[1])
        print(other,stats.round(4).tolist())
