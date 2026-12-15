# ADR-0007: distribution of the tower degree D over the degrees a mixed-degree type would meet.
# Run: python3 research/dynamic_degree/stats.py
from towerdeg import D, smooth
from math import lcm
import collections
def bucket(d):
    for b in [10**3, 10**4, 10**5, 10**6, 10**7, 10**8, 10**9]:
        if d <= b: return b
    return 10**99
print("n<=128 max D:", max(D(n)[0] for n in range(1,129)))
L = sorted({lcm(a,b) for a in range(1,129) for b in range(1,129)} - set(range(1,129)))
print("pairwise lcms >128:", len(L), "max", max(L))
c = collections.Counter(bucket(D(n)[0]) for n in L); print(" D buckets:", sorted(c.items()))
bad = [n for n in L if D(n)[0] > 10**6]; print(" D>1e6:", len(bad), "examples", bad[:8])
good = [n for n in L if D(n)[0] <= 10**6]; print(" D<=1e6:", len(good), "max n with D<=1e6", max(good))
for lim in [256, 512, 1024]:
    S = [n for n in range(129, lim+1) if smooth(n) and (n & -n) <= 128]
    c = collections.Counter(bucket(D(n)[0]) for n in S)
    print(f"127-smooth n in 129..{lim} (2-part<=128):", len(S), sorted(c.items()))
for n in [130,135,150,192,210,240,252,255,256,330,384,1155,141,214,321,5029,127*128,127*126]:
    print(n, D(n))
# prime factors with big closures
from towerdeg import closure, rel
import math
for p in [47,53,59,61,67,71,79,83,89,101,103,107]:
    print(p, math.prod(rel(r)[0] for r in closure([p])), sorted(closure([p])))
