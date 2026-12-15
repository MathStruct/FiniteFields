# Computational checks for the notes "Subfield-guided learning", "Backprop over finite fields"
# and "Learning as decoding" (vault/Research/). Pure Python, no dependencies; runs in seconds:
#   python3 research/finite_learning/checks.py
# Every check asserts; the script prints what it verified.
import random
from collections import Counter
from itertools import product

# --- GF(2^n) in a polynomial basis (any irreducible modulus; the checked statements are
# --- basis-independent: degrees, F2-spans, function sets)
MODULI = {2: 0b111, 3: 0b1011, 4: 0b10011, 6: 0b1011011, 8: 0b100011011}

def field(n):
    mod = MODULI[n]
    def mul(a, b):
        r = 0
        while b:
            if b & 1: r ^= a
            b >>= 1; a <<= 1
            if a >> n & 1: a ^= mod
        return r
    def pw(a, e):
        r = 1
        while e:
            if e & 1: r = mul(r, a)
            a = mul(a, a); e >>= 1
        return r
    return mul, pw

def f2_rank(vectors):
    basis = []
    for v in vectors:
        for b in basis: v = min(v, v ^ b)
        if v: basis.append(v)
    return len(basis)

# 1. Span rank dim_F2 span{1, x, x^2, x^4, ...} is not the degree [F2(x):F2].
def check_span_rank(n):
    mul, _ = field(n)
    def degree(x):
        y, d = mul(x, x), 1
        while y != x: y, d = mul(y, y), d + 1
        return d
    def span_rank(x):
        vs, y = [1, x], x
        for _ in range(n): y = mul(y, y); vs.append(y)
        return f2_rank(vs)
    return Counter((degree(x), span_rank(x)) for x in range(1, 2 ** n))

table6 = check_span_rank(6)
assert table6[(6, 4)] == 6 and table6[(6, 5)] == 24 and table6[(6, 6)] == 24
print("1. GF(2^6), (degree, span rank) -> count:", sorted(table6.items()))

# 1b. At n = 107: t^107 - 1 = (t - 1) * Phi_107 with Phi_107 irreducible over F2 iff ord_107(2) = 106,
#     so the F2[Frobenius]-module spanned by a degree-107 element has dimension 106 or 107.
def mult_order(a, m):
    k, x = 1, a % m
    while x != 1: x, k = x * a % m, k + 1
    return k
assert mult_order(2, 107) == 106
print("1b. ord_107(2) = 106: span rank of a degree-107 element is 106 or 107")

# 2. sigma = inv o reduce is inversion: the inverse in a subfield is the inverse in the field.
#    (Trivial algebra; checked for every subfield of GF(2^6) via the defining property.)
mul6, pw6 = field(6)
for x in range(1, 64):
    assert mul6(x, pw6(x, 62)) == 1
print("2. x * x^(2^6 - 2) = 1 for every x != 0 in GF(2^6)")

# 3. Additive polynomials are the linearized ones, not F2[x^2]: x^6 is not additive on GF(2^3).
mul3, pw3 = field(3)
bad = [(u, v) for u in range(8) for v in range(8) if pw3(u ^ v, 6) != pw3(u, 6) ^ pw3(v, 6)]
assert bad
print(f"3. x^6 is not additive on GF(8): {len(bad)} of 64 pairs fail, e.g. {bad[0]}")

# 4. The difference D(x^2)(x; y) = y^2 IS additive in y; x^3 gives a non-additive difference.
def diff(f, x, y): return f(x ^ y) ^ f(x)
sq = lambda x: mul3(x, x); cube = lambda x: pw3(x, 3)
assert all(diff(sq, x, y ^ z) == diff(sq, x, y) ^ diff(sq, x, z)
           for x in range(8) for y in range(8) for z in range(8))
assert any(diff(cube, x, y ^ z) != diff(cube, x, y) ^ diff(cube, x, z)
           for x in range(8) for y in range(8) for z in range(8))
print("4. GF(8): the difference of x^2 is additive in y, the difference of x^3 is not")

# 5. Inversion as a polynomial function: x^(q-2); its formal derivative (q-2) x^(q-3) is 0 in
#    characteristic 2 (q - 2 even), while the rational-function derivative -x^(-2) = x^(-2) is not.
for n in (2, 3, 4, 6, 8):
    assert (2 ** n - 2) % 2 == 0
print("5. q - 2 is even, so d/dx x^(q-2) = 0 formally, for every q = 2^n")

# 6. Galois descent for functions: a function GF(2^n) -> GF(2^n) commutes with Frob^d iff its
#    reduced interpolation polynomial has coefficients in GF(2^d). Counting check (both sets have
#    (2^d)^(2^n) elements) plus the inclusion "coefficients in GF(2^d) => commutes" by sampling.
def frob_orbits(n, d):
    mul, _ = field(n)
    def frob_d(x):
        for _ in range(d): x = mul(x, x)
        return x
    seen, sizes = set(), []
    for x in range(2 ** n):
        if x in seen: continue
        orb, y = [], x
        while y not in orb: orb.append(y); y = frob_d(y)
        seen.update(orb); sizes.append(len(orb))
    return sizes
from math import gcd
for n, d in ((4, 2), (6, 2), (6, 3), (8, 4)):
    commuting = 1
    for s in frob_orbits(n, d):
        commuting *= 2 ** gcd(n, d * s)   # f(x) must lie in the fixed field of Frob^(d s)
    assert commuting == (2 ** d) ** (2 ** n), (n, d)
mul4, pw4 = field(4)
sub4 = [x for x in range(16) if mul4(mul4(x, x), mul4(x, x)) == x]          # GF(4) in GF(16)
rng = random.Random(1)
for _ in range(200):
    coeffs = [rng.choice(sub4) for _ in range(16)]
    def f(x):
        r = 0
        for e, c in enumerate(coeffs): r ^= mul4(c, pw4(x, e)) if c else 0
        return r
    fr2 = lambda x: mul4(mul4(x, x), mul4(x, x))
    assert all(f(fr2(x)) == fr2(f(x)) for x in range(16))
print("6. functions commuting with Frob^d = polynomials over GF(2^d): counts agree for "
      "(n, d) = (4,2), (6,2), (6,3), (8,4); inclusion sampled at (4,2)")

# 7. Reed-Solomon: two distinct polynomials of degree < r agree on at most r - 1 points, so m
#    distinct sample points determine a degree-<r hypothesis uniquely iff m >= r, and up to
#    floor((m - r)/2) wrong labels can be corrected. Exhaustive at GF(8), r = 3.
pts = list(range(8))
polys = list(product(range(8), repeat=3))
def ev(c, x): return c[0] ^ mul3(c[1], x) ^ mul3(c[2], mul3(x, x))
for a in polys:
    for b in polys:
        if a != b:
            assert sum(ev(a, x) == ev(b, x) for x in pts) <= 2
print("7. GF(8), degree < 3: distinct polynomials agree on at most 2 of 8 points")
print("all checks passed")
