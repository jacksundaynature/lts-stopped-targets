"""mo-234062: numerical check of Theorem C (local rigidity) on the page mo-234062.md.

Usage:  python3 mo234062_rigidity.py     (needs numpy; seconds)
For N = 2..9 and radii r in {1e-3, ..., 100} it computes the real Jacobian of
Psi_d(a) = sum_j G_d(|a_j|^2) a_j^d (d = 1..N-1) at a regular N-gon of radius r, normalises each row, and
prints min_r sigma_{2m} / sigma_1. A positive value means rank 2m = 2N - 2, as the proof shows.
"""
import numpy as np
from math import comb
def G(m, d, r): return sum(comb(m, k) * comb(m, k + d) * r ** k for k in range(m - d + 1))
for N in range(2, 10):
    m = N - 1; worst = 1e9
    for r in [1e-3, 0.1, 0.5, 0.9, 1.0, 1.1, 2, 10, 100]:
        a0 = r * np.exp(2j * np.pi * np.arange(N) / N + 0.37j)
        def Psi(x):
            a = x[:N] + 1j * x[N:]; rr = np.abs(a) ** 2
            v = np.array([np.sum(np.array([G(m, d, q) for q in rr]) * a ** d) for d in range(1, m + 1)])
            return np.concatenate([v.real, v.imag])
        x0 = np.concatenate([a0.real, a0.imag]); J = np.zeros((2 * m, 2 * N)); h = 1e-6 * r
        for i in range(2 * N):
            e = np.zeros(2 * N); e[i] = h; J[:, i] = (Psi(x0 + e) - Psi(x0 - e)) / (2 * h)
        J = J / np.linalg.norm(J, axis=1, keepdims=True)
        s = np.linalg.svd(J, compute_uv=False); worst = min(worst, s[2 * m - 1] / s[0])
    print(f"N={N}: min over radii of sigma_2m/sigma_1 = {worst:.3e}")
