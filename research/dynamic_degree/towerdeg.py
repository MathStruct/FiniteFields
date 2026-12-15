# ADR-0006: the degree D(n) of the R1 tower (research/nimber_closure/rank_encoding.jl, build_tower
# and base_for) for any n whose odd prime factors are <= 127; prime powers above 128 use
# chi_{u^k}^u = chi_{u^(k-1)} (DiMuro, Theorem 3.1). Reproduces R1 for n <= 128.
import os, re, math, sys
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'nimber_closure', 'data', 'relations.jl')).read()
REL = {int(r): (int(u), [int(x) for x in re.findall(r'\d+', deps)], int(c))
       for r, u, deps, c in re.findall(r'(\d+) => \((\d+), (?:Int64)?\[([\d, ]*)\], (\d+)\)', src)}
def ppow(r):
    u = next(p for p in range(2, r + 1) if r % p == 0); return u
def rel(r):
    if r in REL: return REL[r]
    u = ppow(r); return (u, [r // u], 0)
def parts(n):
    a = n & -n; m = n // a; odd = []; p = 3
    while m > 1:
        if m % p == 0:
            r = 1
            while m % p == 0: m //= p; r *= p
            odd.append(r)
        p += 2
    return a, odd
def closure(rs):
    todo, seen = list(rs), set()
    while todo:
        r = todo.pop()
        if r in seen: continue
        seen.add(r); todo += rel(r)[1]
    return seen
def D(n):
    a, odd = parts(n)
    cl = closure(odd)
    need = max(a, 1)
    for r in cl:
        c = rel(r)[2]
        if c: need = max(need, c.bit_length())
    base = 1
    while base < need: base *= 2
    return base * math.prod(rel(r)[0] for r in cl), base, sorted(cl)
def smooth(n, B=127):
    for p in range(2, B + 1):
        while n % p == 0: n //= p
    return n == 1
if __name__ == '__main__':
    # check against R1 DEGREES (tower degree for prime n == d(chi_u) * something?) print some
    for n in [3,7,47,59,94,107,118,127,128]:
        print(n, D(n))
