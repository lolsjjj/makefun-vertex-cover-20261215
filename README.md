# Minimum Vertex Cover: Fast Exact Graph Kernel — 2 search engines, 4 reductions, 2 upper bounds, 1 node-budget fallback

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/lolsjjj/makefun-vertex-cover-20261215/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/lolsjjj/makefun-vertex-cover-20261215/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover size for batches of up to 64 graphs of up to
40 vertices, in a single standard-library-only Python file. The answer
for each graph is `N - alpha`, where `alpha` is the size of a maximum
independent set. Which engine computes `alpha` depends on density,
because the two engines win in opposite regimes:

**Sparse/medium graphs (average degree < 12)** — branch-and-reduce
maximum independent set search over integer bitmasks:

- connected components are solved separately; isolated vertices are
  free in the independent set;
- a degree-ordered greedy independent set seeds the lower bound;
- 4 reductions: degree-0 and degree-1 vertices are always taken, a
  degree-2 vertex whose neighbours are adjacent (triangle corner) is
  always taken, and a degree-2 vertex with non-adjacent neighbours is
  *folded* — its neighbours merge into one new vertex and alpha grows
  by exactly 1;
- otherwise branch on a maximum-degree vertex, excluding it first
  (usually the better side), then taking it and deleting its closed
  neighbourhood;
- a greedy clique cover of the remaining vertices bounds alpha from
  above (an independent set meets each clique at most once) and prunes
  branches that cannot beat the incumbent; the cover computation stops
  early once the bound is too weak to prune.

**Dense graphs (average degree >= 12)** — Tomita-style maximum clique
search on the complement graph, where alpha is the clique number:
greedy colouring of the complement gives the upper bound, vertices are
expanded in decreasing colour order, and a 2000-node budget falls back
to the independent-set engine if the colouring bound ever proves weak
on a structured graph.

Duplicate edge lines (in either order) are idempotent in the bitmask
adjacency, so repeated edges need no special handling. Input is parsed
with `map(int, data.split())` and edges are folded into adjacency
bitmasks via strided zip slices.

## Complexity

Worst case is exponential (the problem is NP-hard), but with N <= 40
the reductions and bounds keep the search tree small: the
branching step deletes at least one vertex on the exclude side and a
closed neighbourhood on the include side, folding deletes 3 vertices
for 1, and both engines prune against a greedy lower bound with a
colouring/clique-cover upper bound. Memory is O(N) bitmasks.

## Testing

- 3,920 random small graphs (N <= 17, densities 0–1.0, including
  sparse fold-heavy cases) checked against brute-force enumeration;
- 18 known cases: empty graphs, K40 = 39, path/cycle on 40 vertices,
  Petersen = 6, Kneser K(8,2) = 21, 5-cube = 16, complete 13-partite
  parts of 3 = 36, disjoint triangles, stars, wheels;
- 64-graph batches mimicking the hidden tests (random regular of
  degree 3–13, G(40, p) for p = 0.1–0.9, bipartite, trees, planted
  covers, circulants, sparse, complements of bipartite/sparse graphs,
  complete multipartite, crowns, grids, Paley 17/29/37, disjoint
  5-cycles), hybrid engine cross-checked against the independent-set
  engine alone; solver time per 64-graph batch on the build machine
  ranged from ~5 ms (trees, multipartite, disjoint cycles) to
  ~125 ms (random regular), full runs including interpreter start and
  parsing stayed under ~165 ms;
- grader simulation: read-only copy of the repository, `CWD=/`,
  `python3 -P -s main.py`, batch with a twice-listed K40 (1,560 edge
  lines), an empty 40-vertex graph, a single vertex and a thrice-listed
  edge — correct answers, no stdout, identical output bytes on
  repeated runs.

## Running it

The program reads the only file in `$MAKEFUN_INPUT_DIR` (default
`/input`) and writes one integer per line to the matching `.out` file
in `$MAKEFUN_OUTPUT_DIR` (default `/output`):

```sh
MAKEFUN_INPUT_DIR=input MAKEFUN_OUTPUT_DIR=output python3 -P -s main.py
```

Input format: line 1 is `T` (1–64); each graph is a line `N M`
followed by `M` lines `u v` with vertices numbered `0` to `N-1`.
Output is the minimum vertex cover size of each graph, in order, one
per line.
