# R54 partial partner rows

Replay all 82 archived R52 cap-16 cases with identical partner order and
grid priority. Filter moves after each active leaf in order, stopping
when none survive. Reuse partial rows across attempts and full recovery.
Check canonical teachers, external counts, tries and hits by rank, full
rebuilds, retargets and unchanged non-pair calls. Report early stops
(with at least one unqueried pair left), net calls and wins/ties/losses.
Run julia --project=. test_r54.jl and julia --project=. bench_r54.jl
(optional seed shards 4601:4610 sorted by eighths, width, seed).

For the combined CSV check that the ordered triples (eighths,n,seed)
equal the 82 distinct triples in results/r52.csv filtered to cap 16.
An unmatched shard argument produces just a header. Sum base minus calls
for savings. Compare those two columns per row for wins, ties and losses.
