"""mo-234062: independent numerical self-check of the N <= 3 proof on the page mo-234062.md.

Usage:  python3 mo234062_n3_check.py        (needs numpy; about 1 minute)

Checks, each step of the proof separately:
 1. For N = 3 the literal Lean moments equal 2*sum (1+|a_j|^2) a_j  (k=1) and sum a_j^2 (k=2), random a,
    including repeated points, zeros and equal moduli.
 2. Lemma A1 (frame identity) on random x, y, p with the hypotheses, p of any sign and size.
 3. Monotonicity: t + c(1+t)^2 is strictly increasing on t >= 0 (grid test, a sanity check only).
 4. The theorem: minimise a scale-invariant residual of the moment equations over special families
    (two equal points; one point 0; all moduli equal but angles not 120 degrees apart) and over general
    starts. Prints how many runs ended at a regular triangle (e1 = e2 = 0) and the smallest residual among
    the runs that did not ('inf' if all did). Residuals bounded away from 0 are what the proof predicts.
"""
import numpy as np
from math import comb
rng = np.random.default_rng(20261205)

def lean_moment(a, k):
    N = len(a); r = np.abs(a) ** 2
    sub = lambda x, y: x - y if x >= y else 0          # natural-number subtraction
    return sum(comb(sub(N, 1), q) * comb(sub(N, 1), k + q) * r[j] ** sub(sub(sub(N, 1), k), q) * a[j] ** k
               for j in range(N) for q in range(sub(N, k)))

def rand_a():
    a = (rng.normal(size=3) + 1j * rng.normal(size=3)) * rng.choice([0.01, 1, 100])
    kind = rng.integers(4)
    if kind == 1: a[1] = a[0]                       # repeated point
    if kind == 2: a[rng.integers(3)] = 0            # a zero
    if kind == 3: a = np.abs(a[0]) * np.exp(1j * rng.uniform(0, 2 * np.pi, 3))   # equal moduli
    return a

# 1
err = 0
for _ in range(5000):
    a = rand_a(); s = 1 + np.max(np.abs(a)) ** 4
    err = max(err, abs(lean_moment(a, 1) - 2 * np.sum((1 + np.abs(a) ** 2) * a)) / s,
              abs(lean_moment(a, 2) - np.sum(a ** 2)) / s)
print("1. moment formulas, max relative error:", err)

# 2
err = 0
for _ in range(20000):
    p = rng.normal(size=3) * rng.choice([1e-2, 1, 1e2])
    Q, _ = np.linalg.qr(np.column_stack([p, rng.normal(size=3), rng.normal(size=3)]))
    th = rng.uniform(0, 2 * np.pi); sc = rng.choice([1e-3, 1, 1e3])
    x = sc * (np.cos(th) * Q[:, 1] + np.sin(th) * Q[:, 2])        # x, y orthogonal, equal norm, both ⟂ p
    y = sc * rng.choice([1, -1]) * (-np.sin(th) * Q[:, 1] + np.cos(th) * Q[:, 2])
    S = x @ x
    lhs = x ** 2 + y ** 2; rhs = S * (1 - p ** 2 / (p @ p))
    err = max(err, np.max(np.abs(lhs - rhs)) / S)
print("2. Lemma A1, max relative error:", err)

# 3
t = np.linspace(0, 50, 200001)
ok = all(np.all(np.diff(t + c * (1 + t) ** 2) > 0) for c in [0, 1e-6, 1e-2, 1, 1e3])
print("3. t + c(1+t)^2 increasing on grid:", ok)

# 4
def resid(a):
    sc = max(np.max(np.abs(a)), 1e-300)
    return np.sqrt(abs(lean_moment(a, 1)) ** 2 / (sc ** 2 * (1 + sc ** 2) ** 2) + abs(lean_moment(a, 2)) ** 2 / sc ** 4)

def regular_dist(a):     # distance (scale-invariant) to the set {e1 = e2 = 0}
    sc = max(np.max(np.abs(a)), 1e-300)
    return max(abs(np.sum(a)) / sc, abs(a[0] * a[1] + a[0] * a[2] + a[1] * a[2]) / sc ** 2)

def minimise(param, dim, starts):
    best = np.inf; nreg = 0
    for _ in range(starts):
        v = rng.normal(size=dim) * rng.choice([0.1, 1, 10])
        f = resid(param(v)); step = 1.0
        for it in range(3000):                         # simple adaptive random search, no gradients
            w = v + step * rng.normal(size=dim)
            g = resid(param(w))
            if g < f: v, f = w, g; step *= 1.3
            else: step *= 0.9
            if step < 1e-12: break
        if regular_dist(param(v)) > 1e-3: best = min(best, f)
        else: nreg += 1
    return nreg, best

fam = {
 "two equal points": (lambda v: np.array([v[0] + 1j * v[1]] * 2 + [v[2] + 1j * v[3]]), 4),
 "one point zero":   (lambda v: np.array([v[0] + 1j * v[1], v[2] + 1j * v[3], 0]), 4),
 "equal moduli":     (lambda v: abs(v[0]) * np.exp(1j * np.array([0, v[1], v[2]])), 3),
 "general":          (lambda v: v[:3] + 1j * v[3:], 6),
}
for name, (param, dim) in fam.items():
    nreg, best = minimise(param, dim, 40)
    print(f"4. {name}: 40 runs, {nreg} ended at a regular triangle; smallest residual among the others:", best)
