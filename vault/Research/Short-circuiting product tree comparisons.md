#algorithm #characteristic-2

> R49 stops comparing two records at the first difference. Only the last
> unequal endpoint can require the missing derivatives.

> Julia: [shared search](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r33_experiment.jl), [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r49_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r49.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r49_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r49.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r49.csv).

## Why the same tree is recovered

In [[Benchmarking exact product tree recovery]], a record contains the
output followed by the derivatives at the active leaves in order. R49
still computes the full reference record. On a random trial or a
bisection step it first compares outputs, then derivatives one at a time.
A truncated record includes a mismatch, so equality gives exactly the
same answer as in R33. For a fixed random stream and a deterministic
teacher, the same trials and prefix lengths follow.

Keep the unequal input together with its record prefix, even when the
equal endpoint moves. If the final outputs differ, the new leaf is
already live. Otherwise recovery needs every derivative that changed.
A prefix of length $L$ includes $L-1$ derivatives, so resume at active
index $L$ using the saved output and input. This gives the same set for
retargeting as R33. Each comparison probes at most the original record
once, including any deferred suffix. The mixed derivative queries for
reconstruction are unchanged.

## Paired replay

Take the 82 exact fallbacks from [[Growing the sample budget for product trees]].
Each arm starts after the same initial 24 columns. The later extensions
use a separate random stream. The benchmark checks the archived R33
query count, both canonical trees against the teacher, equal retarget
and pair counts and the next random word.

| Leaves | Cases | R33 calls | R49 calls | Reduction |
|---:|---:|---:|---:|---:|
| 128 | 13 | 1,313,964 | 828,918 | 36.9% |
| 256 | 29 | 17,579,734 | 13,023,983 | 25.9% |
| 512 | 40 | 148,100,504 | 121,303,077 | 18.1% |
| All | 82 | 166,994,202 | 135,155,978 | 19.1% |

Both arms recovered every teacher. R49 saved calls on all 82. Substituting
these counts into the 300 archived R46 rows projects a drop from
169,450,782 to 137,612,558 calls (18.8%). This calculation holds discovery,
certification and the other 218 rows fixed. It measures query cost only.

Mixed derivative pairs account for 112,506,228 of the remaining fallback
queries (83.2%). A next experiment could test how many of these pairs
are needed to reconstruct the restriction during retargeting. The final
reconstruction would remain unchanged.
