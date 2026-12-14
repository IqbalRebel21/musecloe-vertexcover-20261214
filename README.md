# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![make.fun rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/IqbalRebel21/musecloe-vertexcover-20261214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![make.fun reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/IqbalRebel21/musecloe-vertexcover-20261214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
with up to 40 vertices each, in pure Python (standard library only).

## Approach

A minimum vertex cover is the complement of a maximum independent set, and
a maximum independent set of a graph is a maximum clique of its complement.
Each connected component is solved with a bitmask branch and bound in the
style of Tomita's MCQ / BBMC maximum-clique search:

- candidate sets are Python `int` bitmasks, one bit per vertex;
- the pruning bound greedily partitions the candidates into cliques of the
  original graph (colour classes of the complement) — an independent set
  meets each clique at most once, so a vertex's colour bounds how much the
  current set can still grow through it;
- vertices are relabelled by increasing degree before searching (skipped
  for regular or very dense graphs, where it does not pay), which makes the
  greedy clique partition much tighter on sparse graphs;
- the initial lower bound is a greedy minimum-degree independent set;
- disconnected graphs are split into components and solved separately,
  with isolated vertices contributing nothing.

The search is exhaustive subject to the bound, so every answer is exact,
including graphs with repeated edges (bitmasks deduplicate them).

## Usage

The program reads the batch from `/input/<id>.in` and writes one integer
per graph to `/output/<id>.out`. For a local check it also accepts the
batch on standard input:

```sh
python3 main.py < sample.txt
```

## License

MIT — see [LICENSE](LICENSE).
