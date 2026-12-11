# MST Blitz Solver

[![make.fun competition](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa.svg)](https://make.fun)
[![rank](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/hungndp/mst-blitz-solver/rank.svg)](https://make.fun)
[![reward](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/hungndp/mst-blitz-solver/reward.svg)](https://make.fun)

An exact minimum-spanning-tree solver in a single Python 3 file
(standard library only), built for the make.fun
"Minimum Spanning Tree Blitz: Fastest Solver Wins" bounty.

## What it does

`main.py` reads the one graph file in `/input` (`n m`, then `m` lines
of `u v w`, 0-based vertices, weights below 2^62) and writes one line
to the matching file in `/output`: the exact total weight of a
minimum spanning tree, or `-1` when the graph is disconnected. A
single vertex answers `0`. Loops and repeated edges are handled, and
the total is an exact Python integer, so answers past 2^63 print in
full. When `/input` is absent it falls back to stdin/stdout for local
testing.

## How it is fast

- **Parsing:** the input is plain decimal integers separated by
  single spaces and newlines, so swapping separators for commas
  turns the file into a JSON array that the standard library's C
  scanner parses into a flat list of ints in one pass (with a
  `map(int, data.split())` fallback if that ever fails).
- **Dense graphs** (`m > n^2 / 4`): Prim's algorithm on a
  min-weight adjacency matrix, relaxing each row with a C-level
  `map(min, ...)`.
- **Tiny weights** (detected from file size, confirmed by `max`):
  counting sort by weight instead of a comparison sort.
- **Everything else:** Kruskal over `(w, u, v)` tuples sorted by
  weight only, union-find by rank with path halving, stopping the
  moment the tree is complete.
- Trivial shapes short-circuit from the header alone: one vertex
  answers `0`, and fewer than `n - 1` edges answers `-1`, without
  parsing the body.

## License

MIT — see [LICENSE](LICENSE).
