# Problems

Record each discovered defect with an identifier, a minimal
reproduction, expected and actual behavior, and links to the affected specification and code.

Do not use this log as a substitute for feature planning; planned work belongs in
[[Backlog|the backlog]].

## FF-P1 — `CLMul` at GF(2^64) loses its speed in the element wrapper (open, 2026-11-19)

- **Where:** `julia/FiniteFieldArithmetic.jl/src/nimber_fast.jl`, `nim_mul_bits(::CLMul, …, Val(6))`
  and `mul(CLMul(), a::GF2_64, b::GF2_64)`; measurements in `src/nimber_fast.md`.
- **Reproduction:** broadcast over 4096 random pairs, in one process. On `UInt64` bit patterns,
  `nim_mul_bits(CLMul(), x, y, Val(6))` takes 10.4–11.7 ns per product against 18–20 ns for
  `MulTable`. Wrapped as `GF2_64` (`mul(CLMul(), a, b)` or
  `unsafe_frombits(GF2_64, nim_mul_bits(…))`) it takes 17–19 ns. The native code of both
  functions is nearly identical (168 vs 179 instructions, the same single out-of-line call).
- **Expected:** the wrapper (an `isbits` struct around the `UInt64`) costs nothing.
- **Actual:** about 7 ns per product in some runs. The VM's run-to-run noise (up to about 40%)
  makes it unclear how much is real: one run of the bare variant also took 18 ns.
- **Consequence:** GF(2^64) keeps `MulTable` as default. Investigate on a quiet machine
  (`code_llvm` of the whole broadcast loop, `perf`), then reconsider the default.

## FF-P2 — `CLMulMatMul` is slow for matrix × vector (resolved, 2026-11-20)

- **Where:** `julia/FiniteFieldArithmetic.jl/src/bulk.jl`, `matmul_add!(::CLMulMatMul, …)`, the
  default for `A * x` above GF(256) (below the bitsliced threshold, which a vector never reaches).
- **Reproduction:** `bench/matmul_threshold.jl`, rows `… × 1`: $1024 \times 1024$ times a vector
  takes 9.0 ns per multiply-add at GF(2^32), 17.5 at GF(2^64), 70 at GF(2^128), against 0.3, 0.6
  and 3 per multiply-add for square products.
- **Expected:** about the cost of a square product per multiply-add.
- **Actual:** the conversion of all of $A$ to the polynomial basis (and $A$ transposed) is paid
  for one column; for a vector it costs more than the products. (An explanation from the code,
  not profiled.)
- **Consequence:** none for correctness. Options: a matrix × vector path without converting $A$
  (scalar `CLMul` products, or `MulBy`-style tables of the vector entries), chosen by $q$.
- **Resolution (2026-11-20):** a column-wise path without the transpose (`clmul_columns_add!`),
  chosen by `clmul_by_columns(F, m, p, q)`: a vector with $A \ge$ 512 KiB, two columns with
  $A \ge$ 4 MiB and $m, p \ge 256$. The measurement showed the crossover depends on the size of
  $A$, not only on $q$: for small $A$ the transposed path is as fast or faster even for a vector.
  $1024 \times 1024$ times a vector now 1.05 / 2.94 / 14.9 ns per multiply-add at GF(2^32) /
  GF(2^64) / GF(2^128). Details and `bench/matvec.jl` in `src/bulk.md`, "Matrix × vector".

## FF-P3 — CI job "Julia min" fails before testing (resolved in the merge, 2026-12-15)

- **Where:** `.github/workflows/julia.yml`, step `julia-actions/setup-julia@v2` with
  `version: min`.
- **Reproduction:** every Julia run since 2026-11-19, on `main` (run of 2026-11-21, job
  136963842278) and on PR #10: the log ends with
  `##[error]Unable to locate project file with project input: .`
- **Expected:** `min` resolves to the oldest Julia in the package's `[compat]` (1.10) and the
  tests run on it.
- **Actual:** `setup-julia` looks for `Project.toml` at the repository root, where there is none,
  and the job fails before Julia is installed. The "Julia 1" job is unaffected.
- **Consequence:** the package has never been tested on Julia 1.10 in CI. Likely fix (not tried):
  pass `project: ${{ matrix.package }}` to `setup-julia`. Whether the package then passes on
  1.10 is unknown.
- **Resolution:** exactly that fix was already on `dev-danielb` (commit `acc0d36`, 2026-11-21);
  this entry was written on `main` without it and came in when `main` was merged into
  `dev-danielb`. Not verified: a CI run with the fix, and whether the tests pass on Julia 1.10.

## FF-P4 — CI job "Julia min": Julia 1.10.0 does not start on the runner (resolved, 2026-12-15)

- **Where:** `.github/workflows/julia.yml`, matrix entry `julia: "min"`, step
  `julia-actions/setup-julia@v2`.
- **Reproduction:** Full CI run 49635524409 on `cf14f6a` (the merge of `main` into `dev-danielb`),
  job "julia/FiniteFieldArithmetic.jl · Julia min". With FF-P3 fixed, `min` resolves to exactly
  1.10.0 (the floor of `julia = "1.10"` in `[compat]`); `julia --version` then fails:
  `Unable to load dependent library …/lib/julia/libopenlibm.so … cannot enable executable stack as
  shared object requires: Invalid argument`.
- **Expected:** the package tested on the oldest supported Julia.
- **Actual:** the binary of 1.10.0 cannot load its own `libopenlibm` on the current runner image,
  so the job fails before testing. The other jobs of that run pass (Lean, Julia 1, Quartz).
- **Consequence:** Julia 1.10 is still untested in CI. Possible fixes, **none tried**: test
  `"lts"` or `"1.10"` (the latest 1.10.x) instead of `"min"`; *expectation, not verified*: a later
  1.10.x patch release ships an `openlibm` without the executable-stack requirement. Or raise the
  `[compat]` floor. Which version "min" should mean is the maintainer's decision.
- **Resolution (2026-12-15, maintainer: "Just choose a Julia version that works"):** the latest
  1.10.x (1.10.14) starts, but its tests stall (FF-P5). On 1.11 and 1.12 all functional tests
  pass; the Aqua (1.11) and JET (1.12) findings they showed are fixed (commit `fcb7f1d`). The
  package's floor is now **Julia 1.11** (`[compat]`), and CI tests `"1"` and `"1.11"` (latest
  patch, not `"min"`). Full CI run 49673349184 on `fcb7f1d`: all jobs pass.

## FF-P5 — On Julia 1.10 the test suite stalls in `nimber_large.jl` (open, 2026-12-15)

- **Where:** `julia/FiniteFieldArithmetic.jl/test/nimber_large.jl` (fields GF(2^16) … GF(2^128)),
  Julia 1.10.14 on the GitHub runner.
- **Reproduction:** Full CI run 49665642543 (commit `724f64b`, which prints each file's time):
  `nimber.jl` 3.8 s, then `nimber_large.jl` had not finished after 16 minutes (cancelled). An
  earlier run (49656419227) ran 38 minutes without finishing the suite.
- **Expected / elsewhere:** 26 s on Julia 1.13 (local), 110–122 s on the CI runners for 1.11/1.12.
- **Cause:** not investigated; Julia 1.10 could not be run in this container (no binary
  available). *Conjecture:* compile time of the unrolled/`@generated` large-level code on 1.10.
- **Consequence:** the package requires Julia 1.11 (FF-P4's resolution). Supporting 1.10 again
  would need this investigated first.


## FF-P6 — `vault/templates/` does not exist (open, 2026-12-17)

- **Where:** `AGENTS.md` ("The repository" table: "`vault/templates/` — note templates; start every
  new note from one"; "Vault conventions").
- **Reproduction:** `ls vault/templates` → no such directory (commit `7b7c0a8`).
- **Expected:** the templates the instructions refer to, or no reference to them.
- **Actual:** new notes (e.g. `src/traceform.md`, J12) follow the shape of the existing notes
  (tag line, summary, sources block) instead.
- **Fix:** the maintainer's call: add templates, or drop the reference from `AGENTS.md`.

## FF-P7 — JET runtime dispatch below subfield SRM (open, 2026-12-27)

In `research/finite_learning/test_r14.jl`, remove the `target_modules` argument
from the SRM optimization test and run with Julia 1.13.1. The check for a
fully inferred call reports runtime dispatch in `DynNim` conversion through
`nim_field(::Int)` (`src/dynnim.jl:112` and `src/nimfield.jl:70`) and in
a bitsliced multiplication simulator. The R5-style solver module check passes.
No measured slowdown or incorrect result established.
