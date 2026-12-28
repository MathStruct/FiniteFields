# R41 · First merge errors

Run julia --project=. test_r41.jl and julia --project=. bench_r41.jl
from research/finite_learning. Pair R39 (two rows) and R37 (three)
on the R39 archive. Stop each after its initial proposal. Check
R39 calls, third-column coverage and completion against r39_first.csv.
After sampling, map each correct prefix to teacher nodes. Record first
non-sibling pair, otherwise first wrong child offset, classifying by
number of internal children. Check the root separately. Record stalls
even without a merge error. Report step (one-based), accepted count
and completion separately. No retries, certification or timing claims.

In results/r41.csv, internal counts internal children of the first
incorrect merge, or -1 when inapplicable. Step 0 denotes success,
n denotes a root issue, and a clean stall uses the next merge index.
For paired comparisons, restrict to pairs with two structural errors
and compare step within each (shape,n,seed). Equal indices need not
identify the same children.

## Review

Claude Opus and Gemini Neon High found no defects in static review.
Local checks covered the archive assertions and byte-identical replay.
