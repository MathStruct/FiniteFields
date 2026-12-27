repeat_score(kind,p,batch) = sum(errors(kind,p,batch) for _ in 1:100)
include("r16_experiment.jl")

function bench(F, kind)
    s = trial(F,kind,1)
    repeat_score(kind,s.initial,s.train)
    setup = @timed trial(F,kind,1)
    score = @timed repeat_score(kind,s.initial,s.train)
    println((; F,kind,setup_seconds=setup.time,setup_bytes=setup.bytes,
             score_seconds=score.time/100,score_bytes=score.bytes/100,checksum=score.value))
end

for F in (GF2,GF4,GF16), kind in KINDS
    bench(F,kind)
end
