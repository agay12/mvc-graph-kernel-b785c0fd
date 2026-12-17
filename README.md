# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun - u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/agay12/mvc-graph-kernel-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/agay12/mvc-graph-kernel-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Entry for the make.fun bounty
[u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

`main.py` (Python 3, standard library only) reads a batch of undirected graphs
from `/input/<id>.in` (falls back to `MAKEFUN_INPUT_DIR` / stdin) and writes the
exact minimum vertex cover size of every graph to `/output/<id>.out`
(falls back to `MAKEFUN_OUTPUT_DIR` / stdout), one integer per line.

## Algorithm

1. Parse the batch, deduplicate repeated edge lines, drop self-loops.
2. Split every graph into connected components.
3. Per component:
   - a single vertex contributes 0;
   - bipartite components are answered with Koenig's theorem (minimum vertex
     cover = maximum matching, Kuhn's augmenting-path algorithm);
   - otherwise the exact answer comes from the complement:
     MVC(G) = n - alpha(G) and alpha(G) = omega(complement G). The complement
     is decomposed into connected components and each is solved with a
     Tomita-style branch-and-bound maximum-clique search over bitmask
     adjacency, with a greedy-clique seed bound and a greedy colouring bound
     recomputed at every search node.

Everything is exact: no heuristics, no approximations.

## Local check

The kit's public examples are graded with the make.fun kit:

    node cli/makefun.mjs grade-local --kit . --bot <repo> --driver docker

`grade-local` reports 100/100 on the dev examples, two runs byte-identical.
