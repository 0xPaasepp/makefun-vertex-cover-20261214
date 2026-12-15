# makefun-vertex-cover-20261214

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/0xPaasepp/makefun-vertex-cover-20261214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/0xPaasepp/makefun-vertex-cover-20261214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python with no dependencies. Each graph is
split into connected components; a component is solved as a maximum
independent set by whichever exact method fits its shape: bitmask branch
and bound with degree-one and degree-two folding reductions for sparse
graphs, a maximum matching (Koenig's theorem) for bipartite graphs, and a
maximum-clique search on the complement graph with a greedy colouring
bound for denser graphs, relabelling vertices by increasing degree first
when the degree spread makes that bound tighter.

## Run it

The program reads the batch from the single `.in` file in
`$MAKEFUN_INPUT_DIR` (default `/input`) and writes one answer per line to
the matching `.out` file in `$MAKEFUN_OUTPUT_DIR` (default `/output`).
With no input file present it reads standard input and writes standard
output instead:

```sh
python3 main.py < sample.txt
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
