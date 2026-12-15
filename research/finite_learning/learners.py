# Learners for the R4 experiment ("Learning as decoding"):
#   field_solve / field_ransac  algebraic learner over GF(2^n): Gaussian elimination on monomials
#   bit_solve / bit_ransac      the same learner over GF(2) on the bit encoding
#   rda_fit                     reverse derivative ascent (Wilson-Zanasi, Def. 23-24) for a model
#                               linear in its parameters
#   mlp_fit                     a small ReLU network trained with Adam on binary cross-entropy
import time
from itertools import combinations, product
import numpy as np

# ----------------------------------------------------------------------------- targets, features

def monomials(k, r):
    """Exponent tuples alpha in N^k with |alpha| <= r, by degree (r < q, so all are reduced)."""
    out = [a for a in product(range(r + 1), repeat=k) if sum(a) <= r]
    return sorted(out, key=lambda a: (sum(a), [-x for x in a]))


def field_features(F, X, mons):
    X = np.asarray(X, dtype=np.int64)
    V = np.ones((X.shape[0], len(mons)), dtype=np.int64)
    for j, alpha in enumerate(mons):
        for i, e in enumerate(alpha):
            if e:
                V[:, j] = F.mul(V[:, j], F.pow(X[:, i], e))
    return V


def random_poly(F, mons, rng):
    return rng.integers(0, F.q, len(mons)).astype(np.int64)


def eval_coeffs(F, V, c):
    y = np.zeros(V.shape[0], dtype=np.int64)
    for j in range(V.shape[1]):
        if c[j]:
            y ^= F.mul(V[:, j], c[j])
    return y


def eval_poly(F, coeffs, mons, X):
    return eval_coeffs(F, field_features(F, X, mons), coeffs)


def accuracy(pred, true):
    """Fraction of inputs on which the predicted field element (or tuple) is exactly right."""
    pred, true = np.asarray(pred), np.asarray(true)
    eq = pred == true
    return float(np.mean(eq if eq.ndim == 1 else eq.all(axis=1)))

# ----------------------------------------------------------------------------- over GF(2^n)

def field_solve(F, V, y):
    """Solve V c = y over F. Returns (c, rank); free variables are 0; c is None if inconsistent."""
    A = np.concatenate([np.asarray(V, dtype=np.int64), np.asarray(y, dtype=np.int64)[:, None]], 1)
    m, N = V.shape
    row, pivots = 0, []
    for j in range(N):
        nz = np.nonzero(A[row:, j])[0]
        if len(nz) == 0:
            continue
        p = row + nz[0]
        A[[row, p]] = A[[p, row]]
        A[row] = F.mul(A[row], F.inv(A[row, j]))
        f = A[:, j].copy(); f[row] = 0
        A ^= F.mul(f[:, None], A[row][None, :])
        pivots.append(j); row += 1
        if row == m:
            break
    if np.any(A[row:, N] != 0):
        return None, row
    c = np.zeros(N, dtype=np.int64)
    for r, j in enumerate(pivots):
        c[j] = A[r, N]
    return c, row


def field_ransac(F, V, y, trials, rng, time_budget=None):
    """Best-agreement hypothesis from solves on random minimal subsets. Returns (c, agreement)."""
    m, N = V.shape
    best, best_agree, t0 = np.zeros(N, dtype=np.int64), -1, time.time()
    for _ in range(trials):
        idx = rng.choice(m, size=min(N, m), replace=False)
        c, rank = field_solve(F, V[idx], y[idx])
        if c is None or rank < N:
            continue
        agree = int(np.sum(eval_coeffs(F, V, c) == y))
        if agree > best_agree:
            best, best_agree = c, agree
        if best_agree == m or (time_budget and time.time() - t0 > time_budget):
            break
    return best, best_agree

# ----------------------------------------------------------------------------- over GF(2)

def to_bits(X, n):
    X = np.asarray(X, dtype=np.int64)
    if X.ndim == 1:
        X = X[:, None]
    m, k = X.shape
    return ((X[:, :, None] >> np.arange(n)) & 1).reshape(m, k * n).astype(np.uint8)


def from_bits(B, n):
    B = np.asarray(B, dtype=np.int64)
    m = B.shape[0]
    X = (B.reshape(m, -1, n) << np.arange(n)).sum(axis=2)
    return X[:, 0] if X.shape[1] == 1 else X


def bit_monomials(N, R):
    return [s for d in range(R + 1) for s in combinations(range(N), d)]


def bit_features(B, mons):
    Phi = np.ones((B.shape[0], len(mons)), dtype=np.uint8)
    for j, s in enumerate(mons):
        for i in s:
            Phi[:, j] &= B[:, i]
    return Phi


def _pack(M):
    """Rows of a 0/1 matrix as uint64 words (bit j of the row = column j)."""
    m, N = M.shape
    W = (N + 63) // 64
    P = np.zeros((m, W * 64), dtype=np.uint8); P[:, :N] = M
    assert np.little_endian
    return np.ascontiguousarray(np.packbits(P, axis=1, bitorder="little")).view(np.uint64)


def bit_solve(Phi, Y):
    """Solve Phi Theta = Y over GF(2) (all output bits at once). Returns (Theta, rank); free
    variables are 0; on inconsistent data the pivot rows are used anyway (rank is still exact)."""
    m, N = Phi.shape
    n = Y.shape[1]
    A = _pack(np.concatenate([Phi, Y], axis=1).astype(np.uint8))
    row, pivots = 0, []
    for j in range(N):
        w, b = divmod(j, 64)
        col = (A[row:, w] >> np.uint64(b)) & np.uint64(1)
        nz = np.nonzero(col)[0]
        if len(nz) == 0:
            continue
        p = row + nz[0]
        if p != row:
            A[[row, p]] = A[[p, row]]
        hit = ((A[:, w] >> np.uint64(b)) & np.uint64(1)).astype(bool); hit[row] = False
        A[hit] ^= A[row]
        pivots.append(j); row += 1
        if row == m:
            break
    Theta = np.zeros((N, n), dtype=np.uint8)
    for r, j in enumerate(pivots):
        for o in range(n):
            w, b = divmod(N + o, 64)
            Theta[j, o] = (int(A[r, w]) >> b) & 1
    return Theta, row


def bit_predict(Phi, Theta):
    return (Phi.astype(np.int64) @ Theta) % 2


def bit_ransac(Phi, Y, trials, rng, time_budget=None):
    m, N = Phi.shape
    best, best_agree, t0 = np.zeros((N, Y.shape[1]), dtype=np.uint8), -1, time.time()
    for _ in range(trials):
        idx = rng.choice(m, size=min(N, m), replace=False)
        Theta, rank = bit_solve(Phi[idx], Y[idx])
        if rank < N:
            continue
        agree = int(np.sum((bit_predict(Phi, Theta) == Y).all(axis=1)))
        if agree > best_agree:
            best, best_agree = Theta, agree
        if best_agree == m or (time_budget and time.time() - t0 > time_budget):
            break
    return best, best_agree

# ----------------------------------------------------------------------------- RDA

def rda_step(theta, phi, y):
    """One step of reverse derivative ascent for f(theta, x) = phi(x) theta over GF(2): the model
    error is delta = f(theta, x) + y, the reverse derivative in the parameters is
    phi(x) (outer) delta, and theta' = theta + that (Wilson-Zanasi, Definition 23)."""
    delta = (phi.astype(np.int64) @ theta + y) % 2
    return theta ^ np.outer(phi, delta).astype(np.uint8)


def rda_fit(Phi, Y, epochs, rng, init=None, time_budget=None):
    """rda (Definition 24) over shuffled epochs; returns the parameters with the best training
    accuracy seen at an epoch boundary."""
    m, N = Phi.shape
    theta = np.zeros((N, Y.shape[1]), dtype=np.uint8) if init is None else init.copy()
    best, best_acc, t0 = theta.copy(), accuracy(bit_predict(Phi, theta), Y), time.time()
    for _ in range(epochs):
        for i in rng.permutation(m):
            theta = rda_step(theta, Phi[i], Y[i])
        acc = accuracy(bit_predict(Phi, theta), Y)
        if acc > best_acc:
            best, best_acc = theta.copy(), acc
        if best_acc == 1.0 or (time_budget and time.time() - t0 > time_budget):
            break
    return best

# ----------------------------------------------------------------------------- MLP

def mlp_fit(X, Y, hidden, epochs, rng, lr=1e-3, batch=64, layers=2, time_budget=None):
    """ReLU network on +-1 inputs, sigmoid outputs, binary cross-entropy, Adam. Returns a
    predictor X -> bits. Stops early at 100 % training accuracy."""
    X = 2.0 * X - 1.0
    Y = Y.astype(np.float64)
    sizes = [X.shape[1]] + [hidden] * layers + [Y.shape[1]]
    Ws = [rng.normal(0, np.sqrt(2.0 / a), (a, b)) for a, b in zip(sizes[:-1], sizes[1:])]
    bs = [np.zeros(b) for b in sizes[1:]]
    params = Ws + bs
    mom = [np.zeros_like(p) for p in params]; vel = [np.zeros_like(p) for p in params]
    t, t0 = 0, time.time()

    def forward(Xin):
        hs = [Xin]
        for W, b in zip(Ws[:-1], bs[:-1]):
            hs.append(np.maximum(hs[-1] @ W + b, 0.0))
        return hs, hs[-1] @ Ws[-1] + bs[-1]

    def predict(Xin):
        return (forward(2.0 * Xin - 1.0)[1] > 0).astype(np.uint8)

    for _ in range(epochs):
        perm = rng.permutation(X.shape[0])
        for s in range(0, X.shape[0], batch):
            idx = perm[s:s + batch]
            hs, z = forward(X[idx])
            g = (1.0 / (1.0 + np.exp(-z)) - Y[idx]) / len(idx)
            gW, gb = [None] * len(Ws), [None] * len(bs)
            for l in range(len(Ws) - 1, -1, -1):
                gW[l] = hs[l].T @ g; gb[l] = g.sum(axis=0)
                if l:
                    g = (g @ Ws[l].T) * (hs[l] > 0)
            t += 1
            for i, (p, gp) in enumerate(zip(params, gW + gb)):
                mom[i] = 0.9 * mom[i] + 0.1 * gp
                vel[i] = 0.999 * vel[i] + 0.001 * gp * gp
                p -= lr * (mom[i] / (1 - 0.9 ** t)) / (np.sqrt(vel[i] / (1 - 0.999 ** t)) + 1e-8)
        if np.all((forward(X)[1] > 0) == (Y > 0.5)) or \
           (time_budget and time.time() - t0 > time_budget):
            break
    return predict
