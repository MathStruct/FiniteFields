# R40 · Selective backtracking

Run julia --project=. test_r40.jl and julia --project=. bench_r40.jl
in research/finite_learning. Pair with R39 start=2 and R37 by shape,
width and seed. Require canonical recovery and count all calls.
After a stalled two-row proposal, audit accepted merges in order
at target three. Strengthen only the first inconsistent step for
replay, retaining the probe cache. Allow four repairs before global
retries at targets 3 through 8. Report local completions separately
from certificate success, paired differences and fallback frequency.

## Review

Claude and Gemini distinguished local construction from certification.
Require a certified repair in the tests. Gemini also identified missing
coverage of both global retry paths, now exercised by archived seeds.
Retain cached replay for simplicity. Its CPU cost is included in seconds.
