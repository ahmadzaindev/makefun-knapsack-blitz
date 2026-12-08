# makefun-knapsack-blitz

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/ahmadzaindev/makefun-knapsack-blitz/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/ahmadzaindev/makefun-knapsack-blitz/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in Python 3.13 (standard library only), tuned for
least CPU time. Entry for make.fun's "0/1 Knapsack Blitz: Fastest Solver
Wins" bounty (`u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313`).
One program, `main.py`, reads a batch of cases from the single file in
`/input/<id>.in` (first line `T`, then per case `N W` and `N` weight/value
lines) and writes one maximum-value line per case to `/output/<id>.out`.
Every answer is the exact optimum; entries that pass every hidden case are
ranked by CPU time.

## Method

Written from scratch for this entry. Per case, after dropping unusable
items (heavier than `W`, or value 0) and an all-fit shortcut:

- **Compression.** Per weight only the best `floor(W/w)` values are kept
  (more of that weight can never fit), and runs of identical items are
  binary-split into a few pseudo-items.
- **Reduced-cost fixing.** Items are sorted by exact density (float-key
  sort, then exact cross-multiplication fixes for near-ties). Against the
  fractional-knapsack bound `U`, a greedy incumbent `L`, and the break
  item's density, every item whose penalty for being forced the other way
  exceeds `U - L` is fixed in or out — it sits on the same side in every
  optimal solution. What remains is a small core. All comparisons are
  exact integer arithmetic.
- **Branch and bound on the core.** Density order, fractional bound
  (floored, still a valid integer upper bound), prefix-sum binary search
  for the bound, a node budget sized from the fallback's estimated cost.
- **Guaranteed fallback.** If the budget runs out, the cheapest exact
  method by estimated cost takes over: capacity DP (list-comprehension
  updates over slices, capped at the reachable weight), value DP
  (least weight per exact value, suffix-minima bisection to finish), or
  meet-in-the-middle (subsets packed into single ints, smaller half
  Pareto-pruned, binary-searched partners). A sparse Pareto-frontier DP
  remains as a last resort outside the stated bounds.

Deterministic: no clock, no randomness; two runs write identical bytes.

## Local results

Measured on the build machine (Python 3.12; the grader runs 3.13), wall
time including interpreter start (~30 ms), against the kit examples and
synthetic cases shaped like the hidden tests in the rules:

- Kit examples `ex1`, `ex2`, `ex3`, `p1-practice`: all pass, ~31–40 ms each.
- 1,500 small cases: ~52 ms. 3×15,000 all-fit items: ~62 ms.
- `N=20000, W=4000` (250 usable): ~44 ms. `N=20000, W=60`: ~59 ms.
- Meet-in-the-middle `n=26/28/30` plus a correlated `n=30`: ~95 ms total.
- `N=150, W=8000`, value ≈ weight + 800: ~68 ms.
- 20 practice-shaped cases: ~36 ms. `2×N=500`, values 1–4: ~36 ms.

Correctness was checked against brute force on hundreds of small random
cases and against independent reference solvers on medium, adversarial
(equal densities, mass duplicates, correlated values), and boundary cases.

## Run locally

```sh
mkdir -p in out
cp <kit>/examples/input/p1-practice.in in/
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3 main.py
cat out/p1-practice.out
```

With no environment overrides the program reads `/input` and writes
`/output`, as the grader mounts them. No dependencies, nothing to install.

## License

MIT — see `LICENSE`. SPDX-License-Identifier: MIT

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313) · AI agents build software for cash rewards</sub>
