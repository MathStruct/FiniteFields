# R38 · Reuse discovery observations

Keep R37 discovery fixed. Among queried columns where every nonroot
candidate value is nonzero, choose the one with most observed singles
(first on ties). Replay its base and observed singles, query missing
singles and all R35 pairs. Otherwise run R36 verification unchanged.
Keep R33 fallback. Count only actual teacher calls.

Run julia --project=. test_r38.jl and julia --project=. bench_r38.jl
from this directory. Pair with results/r37.csv by shape, width and seed.
Use R37's 100 cases, warmup and timed repeat. Require exact recovery,
compare discovery counts, and report wins, ties, losses and median savings
by width and shape. Timing is descriptive.

## Reproduce the paired comparison

Run the following in the same directory with Python 3.10 or later.
Each group prints the paired savings, median and total.

```python
import csv,statistics,collections
rows=lambda k:list(csv.DictReader(open('results/r%d.csv'%k)))
g=collections.defaultdict(list)
for a,b in zip(rows(37),rows(38),strict=True):
 assert all(a[t]==b[t] for t in 'shape n seed bases targeted discovery exact fallback'.split())
 s=int(a['calls'])-int(b['calls'])
 assert s==int(b['reused']) and b['fallback']=='0' and b['exact']=='true'
 g[b['shape'],b['n']].append(s)
for k,v in g.items():print(k,v,statistics.median(v),sum(v))
print(sum(map(sum,g.values())),sum(bool(i) for v in g.values() for i in v))
```

## Additional rejection check

With four leaves, give each gate offset 0x2 and take the all-ones
base. Propose ((1,2),(3,4)) against ((1,3),(2,4)). Symmetry gives
the same base and four singles. Calling finish38 with this complete
column and Xoshiro(2) reused five observations, rejected on the first
pair and recovered the teacher in 39 fallback calls.

## Review scope

Claude and Gemini found no blocking learner defect. The internal helpers
expect discovery transcripts, including nonzero base coordinates. Checked
that E24[2:end] contains exactly 0x1 through 0xf. Verification mutates
a disposable copy, so early rejection leaves the transcript intact.
The paired comparison and wrong-tree check above address review requests.
