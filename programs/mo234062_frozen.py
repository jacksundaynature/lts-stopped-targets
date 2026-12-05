"""mo-234062: numerical tests of Conjecture FC (frozen-weight covariance) on the page mo-234062.md.

Usage:  python3 mo234062_frozen.py N MODE SAMPLES SEED      (needs numpy)
  MODE = cov   : weights G_d(rho_j); prints the histogram of the number of projective solutions found per rho
                 (expected (N-1)!) and  max over solutions of  mean((rho - mean rho) * A) / std(rho),
                 A = |a|^2 / mean |a|^2.  FC predicts a value <= 0.
  MODE = topk  : weights h_d(rho_j) = 1 + sum_k c_k rho^(k+1) with random c_k >= 0 (h_{N-1} = 1), or the true
                 G_d with MODE = topkG; prints max over solutions and k of
                 (share of sum|a_j|^2 carried by the k largest rho_j) - k/N.  Positive values refute the
                 "top-k" strengthening.
Examples: python3 mo234062_frozen.py 4 cov 2000 13   (about 10 min)
          python3 mo234062_frozen.py 5 topk 30 4      (a few min)
rho_j are drawn as exp(U(-3, 2.5)). Solutions of sum_j g_{d,j} a_j^d = 0 (d = 1..N-1) are found by Newton's
method with a_N = 1 from 60*(N-1)! random starts and deduplicated.
"""
import numpy as np, sys
from math import comb, factorial
N = int(sys.argv[1]); mode = sys.argv[2]; T = int(sys.argv[3]); m = N - 1
rng = np.random.default_rng(int(sys.argv[4]))
def G(d, r): return sum(comb(m, k) * comb(m, k + d) * r ** k for k in range(m - d + 1))
def solve(g, starts):
    found = []
    for s in range(starts):
        x = rng.normal(size=m) + 1j * rng.normal(size=m)
        for it in range(80):
            a = np.append(x, 1.0)
            F = np.array([np.sum(g[d - 1] * a ** d) for d in range(1, m + 1)])
            J = np.array([[d * g[d - 1][j] * a[j] ** (d - 1) for j in range(m)] for d in range(1, m + 1)])
            try: dx = np.linalg.solve(J, -F)
            except Exception: break
            x = x + dx
            if not np.all(np.isfinite(x)) or np.linalg.norm(x) > 1e8: break
            if np.linalg.norm(dx) < 1e-14 * (1 + np.linalg.norm(x)): break
        a = np.append(x, 1.0)
        if not np.all(np.isfinite(a)): continue
        F = np.array([np.sum(g[d - 1] * a ** d) for d in range(1, m + 1)])
        scale = np.array([np.sum(g[d - 1] * np.abs(a) ** d) for d in range(1, m + 1)])
        if np.max(np.abs(F) / scale) < 1e-10 and not any(np.linalg.norm(a - b) < 1e-6 * np.linalg.norm(a) for b in found):
            found.append(a)
    return found
worst = -1e9; hist = {}
for t in range(T):
    rho = np.exp(rng.uniform(-3, 2.5, size=N))
    if mode in ("cov", "topkG"):
        g = np.array([[G(d, r) for r in rho] for d in range(1, m + 1)])
    else:
        rows = []
        for d in range(1, m + 1):
            if d == m: rows.append(np.ones(N)); continue
            c = rng.exponential(size=m - d + 1)
            rows.append(np.array([1 + sum(c[k] * r ** (k + 1) for k in range(m - d)) for r in rho]))
        g = np.array(rows)
    S = solve(g, 60 * factorial(m)); hist[len(S)] = hist.get(len(S), 0) + 1
    order = np.argsort(-rho)
    for a in S:
        A = np.abs(a) ** 2
        if mode == "cov":
            A = A / A.mean(); worst = max(worst, np.mean((rho - rho.mean()) * A) / np.std(rho))
        else:
            cs = np.cumsum((A / A.sum())[order]); v = max(cs[k - 1] - k / N for k in range(1, N))
            if v > worst: worst = v; ex = (rho, a)
print(N, mode, "solutions-per-rho histogram", hist, "expected", factorial(m), "max statistic", worst)
if mode != "cov" and worst > 0:
    np.set_printoptions(precision=12)
    print("worst example: rho =", ex[0]); print("a =", ex[1]); print("|a|^2 =", np.abs(ex[1]) ** 2)
    if mode == "topkG":
        print("residuals:", [abs(np.sum(np.array([G(d, r) for r in ex[0]]) * ex[1] ** d)) for d in range(1, m + 1)])
