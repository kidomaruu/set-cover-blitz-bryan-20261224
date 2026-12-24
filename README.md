# Set Cover Blitz — entry 2

Exact minimum set cover in pure Python 3.13 (stdlib only, `os` only).

Approach:

- Elements are remapped rarest-first, so the lowest set bit of the
  remaining mask is always a rarest uncovered element; branching and beam
  expansion both key off it with no scanning.
- Reductions: duplicate/dominated sets dropped, elements that are always
  covered together with another element dropped (intersection test),
  singleton-frequency elements forced.
- Incumbent: width-32 beam search over remaining masks, scored by
  remaining count plus rare-element residue, children encoded as single
  ints for fast sorting/dedup.
- Optimality: decision DFS at `ub - 1` (then lower if a cover is found)
  with three lower bounds — gain-prefix (sum of largest set sizes),
  static conflict-graph packings, and a dynamic rarest-first packing
  recomputed per node — plus failure memoisation and unrolled
  `r = 1` / `r = 2` leaves.
- Duplicate instances within a batch are answered from a cache.

Reads the single file in `MAKEFUN_INPUT_DIR` (fallback `/input`) and
writes `MAKEFUN_OUTPUT_DIR/<id>.out` (fallback `/output`).

[![make.fun · u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/kidomaruu/set-cover-blitz-bryan-20261224/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/kidomaruu/set-cover-blitz-bryan-20261224/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
