# R4: the large-field experiment (Backlog R4; note vault/Research/Learning as decoding.md).
# Targets f : GF(2^n)^k -> GF(2^n) that are affine (r = 1) or quadratic (r = 2) over GF(2^n),
# random coefficients, in the nimber field. Data: m uniform inputs, labels f(x), a fraction eta
# of them replaced by a different random element. Learners:
#   field  Gaussian elimination over GF(2^n) on the C(k + r, r) monomials (RANSAC if eta > 0)
#   bits   Gaussian elimination over GF(2) on the F2-monomials of degree <= r in the n k input
#          bits, all n output bits at once (RANSAC if eta > 0); the same class, seen as bits
#   rda    reverse derivative ascent on the same F2-monomial features
#   mlp    ReLU network 2 x 256 on the n k input bits, n sigmoid outputs
# Metric: exact accuracy (output element right) on 1000 fresh inputs against the clean target.
# Run:  python3 research/finite_learning/r4_experiment.py [--quick]
import argparse, csv, os, sys, time
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from nimfield import NimField
import learners as L

HERE = os.path.dirname(os.path.abspath(__file__))


def corrupt(F, y, eta, rng):
    y = y.copy()
    bad = rng.random(len(y)) < eta
    y[bad] ^= rng.integers(1, F.q, bad.sum())
    return y


def run(args):
    rng0 = np.random.default_rng(args.seed)
    rows = []
    out_dir = os.path.join(HERE, "results"); os.makedirs(out_dir, exist_ok=True)
    raw_path = os.path.join(out_dir, "r4_raw_quick.csv" if args.quick else "r4_raw.csv")
    fields = {n: NimField(n) for n in args.ns}
    t_start = time.time()
    for n in args.ns:
        F = fields[n]
        for k in args.ks:
            for r, cls in ((1, "affine"), (2, "quadratic")):
                mons = L.monomials(k, r)
                bmons = L.bit_monomials(n * k, r)
                N, N2 = len(mons), len(bmons)
                for eta in args.etas:
                    for seed in range(args.seeds):
                        rng = np.random.default_rng(rng0.integers(2 ** 63))
                        coeffs = L.random_poly(F, mons, rng)
                        Xall = rng.integers(0, F.q, (max(args.ms), k))
                        yall = corrupt(F, L.eval_poly(F, coeffs, mons, Xall), eta, rng)
                        Xt = rng.integers(0, F.q, (1000, k))
                        yt = L.eval_poly(F, coeffs, mons, Xt)
                        Bt = L.to_bits(Xt, n)
                        Phit = L.bit_features(Bt, bmons) if N2 <= args.max_bit_features else None
                        for m in args.ms:
                            X, y = Xall[:m], yall[:m]
                            B, Yb = L.to_bits(X, n), L.to_bits(y, n)
                            base = dict(n=n, k=k, cls=cls, eta=eta, seed=seed, m=m, N=N, N2=N2)
                            # field
                            t = time.time()
                            V = L.field_features(F, X, mons)
                            if eta == 0:
                                c, _ = L.field_solve(F, V, y)
                                c = np.zeros(N, dtype=np.int64) if c is None else c
                            else:
                                c, _ = (L.field_ransac(F, V, y, args.trials, rng, args.budget)
                                        if m >= N else (np.zeros(N, dtype=np.int64), 0))
                            acc = L.accuracy(L.eval_poly(F, c, mons, Xt), yt)
                            rows.append(dict(base, learner="field", acc=acc, time=time.time() - t))
                            if Phit is None:
                                continue
                            Phi = L.bit_features(B, bmons)
                            # bits
                            t = time.time()
                            if eta == 0:
                                Th, _ = L.bit_solve(Phi, Yb)
                            else:
                                Th, _ = (L.bit_ransac(Phi, Yb, args.trials, rng, args.budget)
                                         if m >= N2 else (np.zeros((N2, n), dtype=np.uint8), 0))
                            acc = L.accuracy(L.from_bits(L.bit_predict(Phit, Th), n), yt)
                            rows.append(dict(base, learner="bits", acc=acc, time=time.time() - t))
                            if m not in args.slow_ms or seed >= args.slow_seeds:
                                continue
                            # rda
                            t = time.time()
                            Th = L.rda_fit(Phi, Yb, args.rda_epochs, rng, time_budget=args.budget)
                            acc = L.accuracy(L.from_bits(L.bit_predict(Phit, Th), n), yt)
                            rows.append(dict(base, learner="rda", acc=acc, time=time.time() - t))
                            # mlp
                            t = time.time()
                            model = L.mlp_fit(B, Yb, hidden=256, epochs=args.mlp_epochs, rng=rng,
                                              time_budget=args.mlp_budget)
                            acc = L.accuracy(L.from_bits(model(Bt), n), yt)
                            rows.append(dict(base, learner="mlp", acc=acc, time=time.time() - t))
                        print(f"[{time.time() - t_start:7.1f}s] n={n} k={k} {cls} eta={eta} "
                              f"seed={seed} done", flush=True)
                        with open(raw_path, "w", newline="") as fh:
                            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
                            w.writeheader(); w.writerows(rows)
    return rows, raw_path


def summarize(rows, path):
    """Per configuration and learner: m* = least m with accuracy 1.0 for every seed run, and the
    mean accuracy at the largest m."""
    from collections import defaultdict
    g = defaultdict(lambda: defaultdict(list))
    meta = {}
    for r in rows:
        key = (r["n"], r["k"], r["cls"], r["eta"], r["learner"])
        g[key][r["m"]].append((r["acc"], r["time"]))
        meta[key[:4]] = (r["N"], r["N2"])
    lines = ["| n | k | target | eta | N (field) | N2 (bits) | learner | m* (exact on all seeds) "
             "| accuracy at largest m | mean time at largest m (s) |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    order = {"field": 0, "bits": 1, "rda": 2, "mlp": 3}
    for key in sorted(g, key=lambda k: (k[0], k[1], k[2], k[3], order[k[4]])):
        ms = sorted(g[key])
        mstar = next((m for m in ms if all(a == 1.0 for a, _ in g[key][m])), None)
        mx = ms[-1]
        acc = np.mean([a for a, _ in g[key][mx]]); tm = np.mean([t for _, t in g[key][mx]])
        N, N2 = meta[key[:4]]
        lines.append(f"| {key[0]} | {key[1]} | {key[2]} | {key[3]} | {N} | {N2} | {key[4]} | "
                     f"{mstar if mstar else '> ' + str(mx)} | {acc:.3f} (m={mx}) | {tm:.3g} |")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return "\n".join(lines)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--seed", type=int, default=2026)
    a = ap.parse_args()
    if a.quick:
        a.ns, a.ks, a.etas, a.seeds = [8], [1, 2], [0.0, 0.1], 2
        a.ms, a.slow_ms, a.slow_seeds = [4, 16, 64, 256], [64, 256], 1
        a.trials, a.budget, a.rda_epochs, a.mlp_epochs, a.mlp_budget = 300, 2.0, 10, 100, 5.0
    else:
        a.ns, a.ks, a.etas, a.seeds = [8, 16], [1, 2, 4], [0.0, 0.1], 3
        a.ms = [2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096]
        a.slow_ms, a.slow_seeds = [64, 256, 1024, 4096], 2
        a.trials, a.budget, a.rda_epochs, a.mlp_epochs, a.mlp_budget = 2000, 5.0, 20, 300, 10.0
    a.max_bit_features = 2200
    rows, raw = run(a)
    summ = os.path.join(os.path.dirname(raw), "r4_summary_quick.md" if a.quick else "r4_summary.md")
    print(summarize(rows, summ))
