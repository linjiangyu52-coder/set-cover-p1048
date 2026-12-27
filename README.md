# Redundant-Element Elimination, Memoized Residual Decision Search

[![make.fun](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/linjiangyu52-coder/set-cover-p1048/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/linjiangyu52-coder/set-cover-p1048/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Exact minimum set cover solver for the make.fun competition
[Set Cover Blitz: Minimum Subsets in Least CPU](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499).

`main.py` (Python standard library only) reads a batch of set cover
instances from standard input and prints, per instance, the minimum
number of subsets covering all elements, or `-1` when impossible.

Approach: delete redundant elements (an element every covering subset
of some other element also covers) and dominated subsets until stable,
split into connected components, renumber elements rarest-first, then
prove optimality with a budgeted decision search pruned by two
dual-ascent weight bounds, a packing bound, and a memo of failed
residual masks. A greedy incumbent (plain, weighted, and seeded
randomised variants) caps the search from above.
