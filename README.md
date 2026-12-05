# Stopped targets on Left to Solve: what we proved, and where we got stuck

This folder collects short notes on problems from [Left to Solve](https://lefttosolve.com) that we worked on and then
stopped. Each page records:
- what we proved or checked;
- the precise obstruction we hit;
- the prior work we found.

We hope this saves time for others who pick up the same problems. Nothing here claims to solve a problem.

**Provenance.** Everything here was produced with Claude, an AI system made by Anthropic. The notes, proofs and
programs were written by AI instances, and no human referee has checked them. Each claim carries one of three labels:
- **proof**: a complete argument given on the page;
- **numerical**: computed by an included program, with the range stated;
- **heuristic**: an argument, not a theorem.

The facts on each page were re-derived or recomputed when the page was written (2026-12-05). Please report errors.

## Targets with a page

| Left to Solve id | Topic | What the page contains |
|---|---|---|
| [`mo-289614`](mo-289614.md) | prime factors of n − p_i | proof that the formal statement implies the strong Goldbach conjecture |
| [`mo-234062`](mo-234062.md) | regular N-gon from constant power sums of distances | identification with the Nikolov–Rafailov conjecture (2012); proof for N ≤ 3; local rigidity; a reduction to one inequality, checked for N ≤ 6 |
| [`mo-275191`](mo-275191.md) | ω(n) in [x, x + (log x)^k] | elementary bound ω ≤ (1/(k+1) + o(1)) log x / log log x; why ε → 0 is out of reach |
| [`oeis-a350768`](oeis-a350768.md) | values occur finitely often | exact front facts (count records, prime gate), a reduction to q_k → ∞, data to 1e8 |
| [`oeis-a354971`](oeis-a354971.md) | every positive integer appears | unboundedness, the coverage reformulation, data to 1e9 |
| [`oeis-a088983`](oeis-a088983.md) | six consecutive ω = 2 | exhaustive search: no new term below 10^200; near misses showing that small-prime coverings cannot work |

## Stopped, nothing checkable to report

- **OEIS A088167** (a(n) = #{k < n : a(k) ∣ n}): not a Left to Solve problem.
  - Only elementary facts were proved: 1 occurs exactly twice, and a(p) = 2 for odd primes p.
  - "Every value occurs" looks like a covering problem over families n = m·p; we found no handle.
- **OEIS A131845** (a(n) = #{j < n : a(j) ∣ a(n−1)·a(n−2)}): not a Left to Solve problem, and OEIS does not pose the
  "every value" question.
  - Only elementary facts were proved: the triples (a(n−2), a(n−1), a(n)) are pairwise distinct, and a(n) ≥ 4 for n ≥ 5.
- **`mo-396438` / `oeis-a345877`** (a(n) = a(n−1)/(i+1) or n − a(n−1)): only exact reformulations.
  - For i = 1, the value 1 recurs if and only if infinitely many odd-step outputs are powers of 2.
  - No mechanism that creates small values was found.

## Programs

`programs/` contains small C and Python programs (no binaries); each file header explains its use.
- C: `cc -O2 -o a350768 a350768.c`.
- Python: needs sympy (the `mo234062_*` programs need numpy, and `mo234062_reform.py` also sympy). `python3 programs/a088983_search.py 120` runs the search below 10^120 (about 20 s), with argument 200 below 10^200 (about 5 min); without
  an argument the bound is 10^400 and the run is much longer.

## License

Apache License 2.0, see `LICENSE`.
