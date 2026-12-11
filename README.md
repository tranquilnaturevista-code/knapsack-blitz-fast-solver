[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/tranquilnaturevista-code/knapsack-blitz-fast-solver/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/tranquilnaturevista-code/knapsack-blitz-fast-solver/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

# 0/1 Knapsack Blitz — Fast Solver

Entry for the make.fun bounty
["0/1 Knapsack Blitz: Fastest Solver Wins"](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
($2, closes 2026-12-11 22:00 UTC).

`main.py` (Python 3.13, standard library only) reads the batch file
`/input/<id>.in` — first integer `T`, then per case `N W` followed by
`N` lines of `weight value` — and writes one line per case to
`/output/<id>.out`: the exact maximum total value within capacity
`W`. Every case meets one of the guaranteed bounds (`n*W <= 2e6`,
`n*total_value <= 2e6`, `n <= 30`, or everything fits, where `n`
counts usable items), and the solver picks its method per case.

## Approach

- C-level parsing: `bytes.split()` + `map(int, ...)`, stride slices
  per case; the all-fit case is answered by C-level sums alone.
- Pareto frontier of nondominated (weight, value) states packed into
  single ints, so each item update is one C-level sort of the merged
  frontier — the fastest path while the frontier stays small.
- If the frontier explodes (correlated weights/values, or a DP bound
  that is cheaper), the solver aborts to the cheapest alternative by
  estimated cost: a SWAR DP over capacities or over values (the whole
  DP array packed into one big integer with a guard bit per field, so
  an item update is a shift, an add and a branchless elementwise
  max/min in C), a grouped bounded DP when many items share a weight
  (e.g. N=20000, W=60), or meet in the middle for `n <= 32`.
- Tiny cases use a plain list-comprehension DP over capacities.
- Edge cases: `N = 0`, `W = 0`, items heavier than `W`, value 0,
  duplicates, and (defensively, though the kit guarantees weight
  >= 1) zero-weight items.

All four public examples pass, including the practice batch; the
solver also matches brute force on hundreds of randomized small
batches across every regime.

## Run

```sh
python3 main.py
cat /output/*.out
```

## License

MIT — see [LICENSE](LICENSE).
