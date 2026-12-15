# Tests for the R4 experiment code (nimfield.py, learners.py), written before the implementation.
# Run: python3 research/finite_learning/test_r4.py
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from nimfield import NimField, nim_mul
from learners import (monomials, field_features, field_solve, field_ransac,
                      to_bits, from_bits, bit_monomials, bit_features, bit_solve, bit_ransac,
                      rda_fit, rda_step, mlp_fit, random_poly, eval_poly, accuracy)

rng = np.random.default_rng(0)

# --- nimber arithmetic (facts from julia/FiniteFieldArithmetic.jl/src/nimber.md)
assert nim_mul(2, 2) == 3 and nim_mul(4, 4) == 6 and nim_mul(16, 16) == 24
assert nim_mul(256, 256) == 384                      # F (x) F = F xor F/2 for F = 2^8
assert nim_mul(16, 7) == 112                         # F (x) x = F x for x < F
for n in (8, 16):
    F = NimField(n)
    q = 2 ** n
    a, b, c = (rng.integers(0, q, 500) for _ in range(3))
    ab = F.mul(a, b)
    assert all(int(ab[i]) == nim_mul(int(a[i]), int(b[i])) for i in range(500))   # tables = recursion
    assert np.array_equal(ab, F.mul(b, a))
    assert np.array_equal(F.mul(ab, c), F.mul(a, F.mul(b, c)))
    assert np.array_equal(F.mul(a, b ^ c), ab ^ F.mul(a, c))
    nz = a[a != 0]
    assert np.all(F.mul(nz, F.inv(nz)) == 1)
    assert np.all(F.pow(a, 1) == a) and np.all(F.pow(a[a != 0], q - 1) == 1)
F8 = NimField(8)
sub = np.arange(16)                                   # GF(16) = nimbers below 16 is a subfield
assert np.all(F8.mul(sub[:, None], sub[None, :]) < 16)

# --- monomials and field features
assert len(monomials(1, 2)) == 3 and len(monomials(2, 2)) == 6 and len(monomials(4, 2)) == 15
assert len(monomials(4, 1)) == 5
X = rng.integers(0, 256, (7, 2))
V = field_features(F8, X, monomials(2, 2))
assert V.shape == (7, 6)
e = monomials(2, 2).index((1, 1))
assert np.array_equal(V[:, e], F8.mul(X[:, 0], X[:, 1]))

# --- field Gaussian elimination recovers a random quadratic exactly
for k in (1, 2, 4):
    mons = monomials(k, 2)
    coeffs = random_poly(F8, mons, rng)
    X = rng.integers(0, 256, (len(mons) + 5, k))
    y = eval_poly(F8, coeffs, mons, X)
    c, rank = field_solve(F8, field_features(F8, X, mons), y)
    assert rank == len(mons) and np.array_equal(c, coeffs)
    y2 = y.copy(); y2[0] ^= 1                         # inconsistent with a degree-2 polynomial
    c2, _ = field_solve(F8, field_features(F8, X, mons), y2)
    assert c2 is None or not np.array_equal(eval_poly(F8, c2, mons, X), y)

# --- RANSAC over the field recovers a target from 20 % corrupted labels
mons = monomials(2, 1)
coeffs = random_poly(F8, mons, rng)
X = rng.integers(0, 256, (60, 2)); y = eval_poly(F8, coeffs, mons, X)
bad = rng.random(60) < 0.2; y[bad] ^= rng.integers(1, 256, bad.sum())
c, _ = field_ransac(F8, field_features(F8, X, mons), y, trials=200, rng=rng)
assert np.array_equal(c, coeffs)

# --- bit encoding
X = rng.integers(0, 2 ** 16, (5, 3))
B = to_bits(X, 16)
assert B.shape == (5, 48) and np.array_equal(from_bits(B, 16).reshape(5, 3), X)

# --- F2 monomials of degree <= R in N bits; features
assert len(bit_monomials(16, 2)) == 1 + 16 + 120 and len(bit_monomials(16, 1)) == 17

# --- the bit learner recovers a field quadratic (its F2-degree is <= 2) exactly
mons = monomials(2, 2)
coeffs = random_poly(F8, mons, rng)
bm = bit_monomials(16, 2)
X = rng.integers(0, 256, (len(bm) + 40, 2))
y = eval_poly(F8, coeffs, mons, X)
Theta, rank = bit_solve(bit_features(to_bits(X, 8), bm), to_bits(y[:, None], 8))
assert rank == len(bm)
Xt = rng.integers(0, 256, (300, 2))
pred = from_bits(bit_features(to_bits(Xt, 8), bm).astype(np.uint8) @ Theta % 2, 8)
assert np.array_equal(pred, eval_poly(F8, coeffs, mons, Xt))

# --- bit RANSAC on an affine target with 10 % noise
mons = monomials(1, 1); coeffs = random_poly(F8, mons, rng); bm = bit_monomials(8, 1)
X = rng.integers(0, 256, (80, 1)); y = eval_poly(F8, coeffs, mons, X)
bad = rng.random(80) < 0.1; y[bad] ^= rng.integers(1, 256, bad.sum())
Theta, _ = bit_ransac(bit_features(to_bits(X, 8), bm), to_bits(y[:, None], 8), trials=500, rng=rng)
Xt = rng.integers(0, 256, (200, 1))
pred = from_bits(bit_features(to_bits(Xt, 8), bm).astype(np.uint8) @ Theta % 2, 8)
assert np.array_equal(pred, eval_poly(F8, coeffs, mons, Xt))

# --- reverse derivative ascent: theta' = theta + phi(x) (outer) (f(theta, x) + y)
phi = np.array([1, 0, 1], dtype=np.uint8); theta = np.zeros((3, 2), dtype=np.uint8)
theta2 = rda_step(theta, phi, np.array([1, 0], dtype=np.uint8))
assert np.array_equal(theta2, np.array([[1, 0], [0, 0], [1, 0]], dtype=np.uint8))
# phi has even weight, so the step flips the prediction twice: still wrong (RDA can oscillate)
assert np.array_equal(phi @ theta2 % 2, np.array([0, 0]))
phi1 = np.array([1, 1, 1], dtype=np.uint8)                          # odd weight: one step fixes it
theta3 = rda_step(theta, phi1, np.array([1, 0], dtype=np.uint8))
assert np.array_equal(phi1 @ theta3 % 2, np.array([1, 0]))
assert np.array_equal(rda_step(theta3, phi1, np.array([1, 0], dtype=np.uint8)), theta3)
Phi = rng.integers(0, 2, (50, 6)).astype(np.uint8); Phi[:, 0] = 1
true = rng.integers(0, 2, (6, 3)).astype(np.uint8)
th = rda_fit(Phi, Phi @ true % 2, epochs=1, rng=rng, init=true)        # stays at the truth
assert np.array_equal(th, true)

# --- the MLP learns the identity on 8 bits
Xb = to_bits(np.arange(256)[:, None], 8)
model = mlp_fit(Xb, Xb, hidden=64, epochs=400, rng=rng)
assert accuracy(from_bits(model(Xb), 8), np.arange(256)) == 1.0

print("all R4 tests passed")
