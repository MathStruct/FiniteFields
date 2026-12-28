# R46 growing the sample budget

Replay every archived R45 row against its R44 total. After a missing or
uncertified tree double 24 columns to 48 then 96. Retain cached probes,
restart targets 3 through 8 at each size and keep R44's initial selector.
Use a separate extension stream to preserve the original fallback draws.
Count every probe, certificate attempt and fallback query. Require canonical
equality on every row. Report fallback rescues, wins/ties/losses and summed
calls on the 200 intermediate cases and both controls separately. No tuning.
Run julia --project=. test_r46.jl and julia --project=. -t 8 bench_r46.jl
from this directory. Redirect benchmark stdout to results/r46.csv.
