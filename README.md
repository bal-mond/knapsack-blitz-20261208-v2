# 0/1 Knapsack Blitz — Fastest Exact Solver (v2)

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![Rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/bal-mond/knapsack-blitz-20261208-v2/rank.svg)](https://make.fun/competition/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![Reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/bal-mond/knapsack-blitz-20261208-v2/reward.svg)](https://make.fun/competition/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in Python 3.13 (stdlib only) for the
[0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/competition/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
bounty. Reads `/input/<id>.in`, writes answers to `/output/<id>.out`.

v2 is a from-scratch rewrite of the v1 solver
([knapsack-blitz-20261208](https://github.com/bal-mond/knapsack-blitz-20261208),
dev #2,725 at 260 ms CPU). Profiling v1 showed the cost was the
small-W Python-level DP loop on the practice cases plus the
meet-in-the-middle enumeration; v2 fixes both.

## Method

Every case meets at least one of four bounds, so the solver picks the
cheapest exact method per case:

| Case | Method |
| --- | --- |
| All usable items fit | Plain sum of values |
| `n * W <= 2,000,000` | DP over capacities |
| `n * total value <= 2,000,000` | DP over values |
| `n <= 30` | Meet in the middle (Pareto-pruned + bisect) |
| Otherwise (never per the rules) | Pareto-frontier DP fallback |

## Speed tricks

- Whole-file byte read + one `split`; per case the weights and values
  are strided slices of the flat number list, so the all-fit test (two
  C-level sums) answers the big all-fit batches with no per-item loop.
- DP updates as a list comprehension (C-speed zip + slice assignment)
  once the table is large, a tight backward loop while it is small;
  both capped at the cumulative weight/value so far, items sorted
  ascending first to keep that cap small longer.
- Per-weight top-`floor(W/w)` pruning when `n >> W`: turns the
  N=20,000 / W=60 shape from ~1.2M cell updates into a few hundred items.
- Meet in the middle Pareto-prunes the subset list after every item.
