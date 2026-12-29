# R47 evidence at the first divergence

Select every positive fallback in results/r46.csv. Require zero certificate
calls, no proposal at any budget and identical discovery counts. Replay
through 96 columns with the R44 selector. Inspect the final target (eight).
Map accepted merges to teacher nodes until the first wrong pair or offset.
For a stall with a correct prefix inspect the lexicographically first
available pair of true siblings by proposal ID. Fail on other outcomes.

Hold that prefix and pair fixed. Count rows with two usable local scales
and at least one nonzero normalized difference in columns 1–24, 25–48,
49–96 and a hypothetical 97–192 from the same extension stream. Count
violations of the accepted equation for errors. Replay fit37 on 192
columns at target eight to test whether that pair would still pass.
These offline probes do not enter discovery. Report by width, with no
claim of end-to-end recovery. Run julia --project=. test_r47.jl and
julia --project=. bench_r47.jl > results/r47.csv here.

The input is the frozen R46 archive (82 positive fallbacks, integer
counts). The internal evidence47 helper expects exactly 192 columns.
CSV suffixes are block endpoints, not cumulative counts. For a stall,
bad checks the teacher offsets as a sanity check. passes192 records
whether the fitter accepts any solution. It can stop before it sees a
later contradiction. Use bad192 for evidence across the entire new block.
