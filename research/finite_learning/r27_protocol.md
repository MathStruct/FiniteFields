# R27 · First differences at several inputs

Run in research/finite_learning with Julia 1.13.1

```sh
julia --project=. --check-bounds=yes test_r27.jl
julia --project=. bench_r27.jl > results/r27.csv
julia --project=. -e 'include("r26_experiment.jl")
println("n,seed,queries,function_ok")
for n in (32,64,128), s in 2701:2800
 a=teacher26(Xoshiro(s),n)
 b,k=learn26(x->eval26(a,x),n,Xoshiro(s+10000))
 @assert isnothing(b)||canonical26(a)==canonical26(b)
 println(join((n,s,k,!isnothing(b)),","))
end' > results/r27_baseline.csv
```

Use the balanced GF(16) trees, offsets, noiseless oracle, scoring and timing
conventions of r26_protocol.md. Both learners receive identical teachers at
each width and seed, with separate Xoshiro streams seeded at seed + 10000.
R27 draws 24 columns of independent nonzero coordinates. Each costs one
base query and one unit perturbation per leaf. No retries. An abstention or
canonical mismatch fails the R27 benchmark. R26 retains its 1024 attempt cap.
Its median includes all calls spent on abstentions, recorded as false.

For each width sum the Boolean columns and take medians of queries and seconds.
R27 seconds are per-teacher medians of five warmed runs including the oracle.
Only call counts and recovery were compared with R26. Replaying R27 reproduced
all 300 rows excluding elapsed time. See “Matching product tree derivatives”
in the vault for the algorithm and limitations.

## Exploratory batch size and local profile

At 128 inputs the counts below are [abstained, matched, different] on the
same teachers. This is a sensitivity check on reused seeds.

```julia
using Profile
include("r27_experiment.jl")
for m in (4,6,8,12,16,24)
    counts=zeros(Int,3)
    for s in 2701:2800
        a=teacher26(Xoshiro(s),128)
        b,k=learn27(x->eval26(a,x),128,Xoshiro(s+10000);samples=m)
        counts[isnothing(b) ? 1 : canonical26(a)==canonical26(b) ? 2 : 3]+=1
    end
    println(m," ",counts)
end
function run()
    a=teacher26(Xoshiro(2701),128)
    trial()=learn27(x->eval26(a,x),128,Xoshiro(12701))
    trial()
    println(@allocated trial())
    @profile for _ in 1:600
        trial()
    end
    Profile.print(format=:flat,mincount=30,C=false)
end
run()
```

| Points | Abstained | Matched | Different |
| ---: | ---: | ---: | ---: |
| 4 | 100 | 0 | 0 |
| 6 | 77 | 23 | 0 |
| 8 | 15 | 85 | 0 |
| 12 | 0 | 100 | 0 |
| 16 | 0 | 100 | 0 |
| 24 | 0 | 100 | 0 |

The warmed call allocated 3,530,296 bytes. Of 877 samples in learn27,
554 included construction of the initial leaf groups (line 35), which
includes the single-coordinate oracle calls.

## Review checks

Claude raised a possible obstruction when a zero-offset product can be
regrouped across the original halves. The proposed example still admits
the new pairing because the nonzero offset stays with its original pair.
The following check passed for 1,000 seeds. E24 enumerates 0x0 through 0xf.
The benchmark intentionally asserts every function match before printing
true, so a failed benchmark run cannot be used to estimate a success rate.

```julia
a=([1,3,5,6,2,4,7,8], E24[[1,2,1,1,1,1,3]])
for s in 1:1000
    b,k=learn27(x->eval26(a,x),8,Xoshiro(s))
    @assert canonical26(a)==canonical26(b)
end
```

A separate two-point test shows that even a returned tree can be wrong.

```julia
a=teacher26(Xoshiro(86),4)
b,k=learn27(x->eval26(a,x),4,Xoshiro(10086);samples=2)
x=E24[[2,1,2,1]]
@show eval26(a,x) eval26(b,x) # 0x5 versus 0xe
```

Independent evaluation on 100 fresh full-field inputs per R27 benchmark
teacher also passed all 30,000 comparisons.

```julia
for line in readlines("results/r27.csv")[2:end]
    n,s=parse.(Int,split(line,",")[1:2])
    a=teacher26(Xoshiro(s),n)
    b,k=learn27(x->eval26(a,x),n,Xoshiro(s+10000))
    rng=Xoshiro(s+20000)
    for i in 1:100
        x=rand(rng,E24,n)
        @assert eval26(a,x)==eval26(b,x)
    end
end
```

Gemini also noted that the learner does not check the root derivative
against one. The experiment assumes in-family teachers and measures
recovery externally. A returned candidate is not a consistency certificate
for all perturbations. Both reviewers noted the fail-fast benchmark design.
