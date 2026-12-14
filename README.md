# Minimum Vertex Cover — fast exact kernel


[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/berkahmuse/makefun-vertex-cover-syukuran/rank.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/berkahmuse/makefun-vertex-cover-syukuran/reward.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 graphs with
N <= 40, for the make.fun bounty
`u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd`.

`main.py` reads the single `.in` file in `$MAKEFUN_INPUT_DIR` (default
`/input`) and writes one integer per graph to the matching `.out` file in
`$MAKEFUN_OUTPUT_DIR` (default `/output`).

Approach: dense graphs go to a bitset branch-and-bound maximum-clique
search on the complement graph (cover = N - alpha). Sparse graphs first
pass exact kernel reductions (isolated vertices, leaf-parent forcing,
triangle degree-2 forcing, degree-2 folding), then split into connected
components; bipartite components are solved by Koenig's theorem via
maximum matching, the rest by the same clique search.
