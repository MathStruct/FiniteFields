#algorithm #characteristic-2

> First differences at 24 points recovered every tested function through 128 inputs.
> At that width the single-point method exhausted its retries on 70 of 100 trees.

> Julia: [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r27_protocol.md), [solver](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r27_experiment.jl), [results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r27.csv), [baseline](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r27_baseline.csv).

## R27 · Recognizing siblings across inputs

[[Finding product tree siblings with chosen inputs]] needs one point where
every leaf affects the output. Here each pair can use evidence from different
points. Keep the same balanced product tree over $\mathbb F_{16}$ and the
same noiseless access to chosen inputs.

At one point let two siblings have values $a+u$ and $b+v$, where $a,b$
are the products already reconstructed below them and $u,v$ are their
unknown offsets. Let $A,B$ be the derivatives of the output with respect
to those values. If the derivative at their parent is $S$, the product
rule gives $A=S(b+v)$ and $B=S(a+u)$. Hence $A(a+u)=B(b+v)$, or

$$
Au+Bv=Aa+Bb.
$$

Across points this is a linear system in two fixed offsets. At leaves
the offsets are known to be zero and the derivatives are exact unit
differences by multiaffinity. At later levels require two independent
rows and consistency on every available row. Take the first matching
unused partner, form the product, and pass up $S$ by dividing either
available derivative by its opposite child value when nonzero. If neither
division works, mark that derivative missing for this point. A measured
zero derivative still contributes to the equations.

Abstain if pairing stalls or if the output minus the final product varies
across points. Otherwise that constant is the root offset. A finite batch
can admit accidental matches. The learner never sees the teacher structure
used for scoring.

## Same 100 teachers per width for both methods

| Inputs | R26 recovered | R26 median calls | R27 recovered | R27 calls | R27 layouts | R27 median µs |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 100 | 661 | 100 | 792 | 98 | 205 |
| 64 | 100 | 4,128.5 | 100 | 1,560 | 92 | 476 |
| 128 | 30 | 132,096 | 100 | 3,096 | 85 | 1,386 |

R26 medians include exhausted retries. R27 always spends $24(n+1)$ calls.
Pair comparisons can still take quadratic work. Function scoring compares
the root offset and all nonzero offset subtrees by leaf set. Zero-offset
products can be regrouped without changing the function, explaining why
25 recovered layouts differ.

On the same 128-input teachers, 12 points also recovered all 100 functions
and eight recovered 85 with 15 abstentions. Fresh teachers are needed to
check how reliably a smaller batch works.

The protocol also gives a four-input counterexample with only two points.
The learner returned a tree giving $\mathtt{0xe}$ at $(1,0,1,0)$ where
the teacher gives $\mathtt{0x5}$. Passing the root check alone cannot
certify recovery.
