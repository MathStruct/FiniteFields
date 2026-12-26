# R13 • Paired recovery on GF(16)

Each row pools 30 targets. Counts give exact R9 predictions at each budget.
Means give labels to first exact prediction and first singleton version space.
Time is median total online milliseconds over ten queries. See [protocol](../r13_protocol.md).

| Family | Known | Policy | Exact counts at 1 … 10 | First exact | Singleton | ms |
|---|---|---|---|---:|---:|---:|
| mobius | true | random | 7 14 19 29 30 30 30 30 30 30 | 2.7 | 2.47 | 0.048 |
| mobius | true | fresh | 13 20 20 29 30 30 30 30 30 30 | 2.27 | 2.1 | 0.12 |
| mobius | true | adaptive | 13 20 20 29 30 30 30 30 30 30 | 2.27 | 2.07 | 0.123 |
| mobius | true | control | 13 13 20 29 30 30 30 30 30 30 | 2.5 | 2.37 | 0.113 |
| mobius | false | random | 7 14 19 29 30 30 30 30 30 30 | 2.7 | 3.43 | 0.053 |
| mobius | false | fresh | 13 20 20 29 30 30 30 30 30 30 | 2.27 | 3.27 | 0.156 |
| mobius | false | adaptive | 13 20 20 29 30 30 30 30 30 30 | 2.27 | 3.2 | 0.194 |
| mobius | false | control | 13 13 20 30 30 30 30 30 30 30 | 2.47 | 3.37 | 0.156 |
| quadratic | true | random | 0 3 7 16 18 20 27 30 30 30 | 4.97 | 3.57 | 0.054 |
| quadratic | true | fresh | 0 10 13 19 20 20 27 30 30 30 | 4.37 | 3.1 | 0.122 |
| quadratic | true | adaptive | 0 10 13 19 20 20 27 30 30 30 | 4.37 | 3.07 | 0.133 |
| quadratic | true | control | 0 0 0 0 13 13 26 29 30 30 | 6.3 | 3.8 | 0.119 |
| quadratic | false | random | 0 3 7 16 18 20 27 30 30 30 | 4.97 | 5.53 | 0.843 |
| quadratic | false | fresh | 0 10 13 19 20 20 26 30 30 30 | 4.4 | 5.57 | 0.948 |
| quadratic | false | adaptive | 0 10 13 19 19 20 26 30 30 30 | 4.43 | 5.23 | 9.27 |
| quadratic | false | control | 0 0 0 0 13 13 25 29 30 30 | 6.33 | 5.2 | 0.989 |
