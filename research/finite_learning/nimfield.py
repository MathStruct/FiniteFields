# Nimber fields GF(2^8), GF(2^16) for the R4 experiment: the repository's default representation
# (ADR-0004), reimplemented in Python because the cloud container has no Julia. The recursion is
# the one of julia/FiniteFieldArithmetic.jl/src/nimber.md; vectorized products use exp/log tables.
import numpy as np
from functools import lru_cache


@lru_cache(maxsize=None)
def nim_mul(a, b, level=None):
    """Nim-product of nonnegative integers a, b < 2^(2^level)."""
    if level is None:
        level = 0
        while max(a, b) >= 2 ** (2 ** level):
            level += 1
    if a < 2 or b < 2 or level == 0:
        return a * b
    h = 2 ** (level - 1)               # half width in bits
    F = 1 << h                         # Fermat 2-power of this level
    a1, a0 = a >> h, a & (F - 1)
    b1, b0 = b >> h, b & (F - 1)
    c = nim_mul(a1, b1, level - 1)
    d = nim_mul(a0, b0, level - 1)
    e = nim_mul(a0 ^ a1, b0 ^ b1, level - 1)
    return ((e ^ d) << h) | (d ^ nim_mul(c, F >> 1, level - 1))


class NimField:
    """GF(2^n) as the nimbers below 2^n, n a power of two; elements are numpy integer arrays."""

    def __init__(self, n):
        assert n in (2, 4, 8, 16)
        self.n, self.q = n, 2 ** n
        q = self.q
        level = n.bit_length() - 1
        g = self._primitive(level)
        exp = np.zeros(2 * q, dtype=np.int64)
        x = 1
        for i in range(q - 1):
            exp[i] = x
            x = nim_mul(x, g, level)
        assert x == 1
        exp[q - 1:2 * (q - 1)] = exp[:q - 1]
        log = np.zeros(q, dtype=np.int64)
        log[exp[:q - 1]] = np.arange(q - 1)
        assert len(set(exp[:q - 1].tolist())) == q - 1
        self.exp, self.log, self.g = exp, log, g

    def _primitive(self, level):
        q = self.q
        primes = [p for p in range(2, q) if (q - 1) % p == 0 and all(p % r for r in range(2, p))]
        def pw(x, e):
            r = 1
            while e:
                if e & 1: r = nim_mul(r, x, level)
                x = nim_mul(x, x, level); e >>= 1
            return r
        for g in range(2, q):
            if all(pw(g, (q - 1) // p) != 1 for p in primes):
                return g
        raise AssertionError

    def mul(self, a, b):
        a, b = np.asarray(a, dtype=np.int64), np.asarray(b, dtype=np.int64)
        r = self.exp[self.log[a] + self.log[b]]
        return np.where((a == 0) | (b == 0), 0, r)

    def inv(self, a):
        a = np.asarray(a, dtype=np.int64)
        assert np.all(a != 0)
        return self.exp[(self.q - 1 - self.log[a]) % (self.q - 1)]

    def pow(self, a, e):
        a = np.asarray(a, dtype=np.int64)
        if e == 0:
            return np.ones_like(a)
        r = self.exp[(self.log[a] * e) % (self.q - 1)]
        return np.where(a == 0, 0, r)
