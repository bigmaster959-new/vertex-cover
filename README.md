# Minimum Vertex Cover: Fast Exact Graph Kernel

[![competition](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/bigmaster959-new/vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/bigmaster959-new/vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected
graphs of up to 40 vertices, in pure Python (standard library only).
Reads the batch from `/input/<id>.in` (or `$MAKEFUN_INPUT_DIR`) and
writes one integer per graph to `/output/<id>.out`.

## Algorithm

Minimum vertex cover = N − maximum independent set, computed per graph:

- Adjacency as Python integer bitmasks; duplicate edges collapse.
- Leaf peeling: a leaf belongs to some maximum independent set, so it
  is taken and removed together with its only neighbour, repeatedly.
- The remaining graph splits into connected components, solved apart.
- Bipartite components use Kőnig's theorem: the cover size equals a
  maximum matching (Kuhn augmenting paths).
- Other components use Tomita's branch and bound for maximum clique
  on the complement graph: candidates are greedily coloured (each
  colour class is a clique of the original graph, so an independent
  set takes at most one vertex per class) and the colour numbers
  bound every branch, seeded by a greedy independent set. Sparse
  components colour with bitset operations after relabelling by
  degree; dense components use list-based colouring.

Verified against brute force on 500 random small graphs and against
the kit's public examples (including the 38-graph practice batch of
random regular graphs).
