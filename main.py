"""Minimum vertex cover, exact, for batches of graphs with N <= 40.

A minimum vertex cover is the complement of a maximum independent set,
and a maximum independent set of G is a maximum clique of the complement
of G.  Each connected component is solved with a bitmask branch and
bound in the style of Tomita's MCQ / BBMC maximum-clique search:

* candidate sets are Python int bitmasks (one bit per vertex);
* the bound comes from greedily partitioning the candidates into cliques
  of G (colour classes of the complement): an independent set meets each
  clique at most once, so the number of cliques a vertex was coloured
  with bounds how much the current set can still grow through it;
* vertices are relabelled by increasing degree first (except for regular
  or very dense graphs, where relabelling does not pay), which makes the
  greedy clique partition noticeably tighter on sparse graphs;
* the initial lower bound is a greedy minimum-degree independent set.

The search is exhaustive subject to that bound, so the answer is exact.
Reads /input/<id>.in and writes /output/<id>.out, one integer per graph.
"""

import os
import sys

BIT = [1 << i for i in range(64)]
_popcount = int.bit_count


def _greedy_independent_size(n, adj):
    """Size of a greedy minimum-degree independent set (lower bound)."""
    alive = (1 << n) - 1
    count = 0
    while alive:
        rest = alive
        pick = -1
        pick_degree = 99
        while rest:
            low = rest & -rest
            v = low.bit_length() - 1
            rest ^= low
            degree = _popcount(adj[v] & alive)
            if degree < pick_degree:
                pick_degree = degree
                pick = v
                if degree == 0:
                    break
        count += 1
        alive &= ~(BIT[pick] | adj[pick])
    return count


def _alpha(n, adj, lower_bound):
    """Exact size of a maximum independent set of the graph (n, adj).

    adj[v] is the neighbour bitmask of v.  Vertices are assumed ordered
    so that low indices are the ones the colouring should try first.
    """
    full = (1 << n) - 1
    # Neighbours in the complement graph: branching on v keeps exactly
    # the candidates that can still join an independent set with v.
    complement = [full & ~adj[v] & ~BIT[v] for v in range(n)]
    best = [lower_bound]

    def expand(candidates, depth):
        # Greedy clique partition of the candidates: repeatedly extract
        # a maximal clique of G.  verts[i] received colour bounds[i],
        # and colours are non-decreasing along verts.
        verts = []
        bounds = []
        remaining = candidates
        colour = 0
        while remaining:
            colour += 1
            clique_candidates = remaining
            while clique_candidates:
                low = clique_candidates & -clique_candidates
                v = low.bit_length() - 1
                verts.append(v)
                bounds.append(colour)
                remaining &= ~low
                clique_candidates &= adj[v] & remaining
        # Branch on the highest-coloured vertices first; once the bound
        # cannot beat the incumbent, no earlier vertex can either.
        for i in range(len(verts) - 1, -1, -1):
            if depth + bounds[i] <= best[0]:
                return
            v = verts[i]
            narrowed = candidates & complement[v]
            if narrowed:
                expand(narrowed, depth + 1)
            elif depth + 1 > best[0]:
                best[0] = depth + 1
            candidates &= ~BIT[v]

    expand(full, 0)
    return best[0]


def _relabel_by_degree(n, adj, degrees):
    """Return adjacency with vertices ordered by increasing degree."""
    order = sorted(range(n), key=degrees.__getitem__)
    position = [0] * n
    for new_index, v in enumerate(order):
        position[v] = new_index
    relabelled = [0] * n
    for new_index, v in enumerate(order):
        neighbours = adj[v]
        mask = 0
        while neighbours:
            low = neighbours & -neighbours
            neighbours ^= low
            mask |= BIT[position[low.bit_length() - 1]]
        relabelled[new_index] = mask
    return relabelled


def _component_cover(vertices, adj, degrees):
    """Minimum vertex cover size of one connected component.

    vertices is the component's vertex list (size >= 2).  The component
    is rebuilt with vertices in increasing-degree order, which the
    colouring bound prefers, at no extra cost over rebuilding it anyway.
    """
    vertices.sort(key=degrees.__getitem__)
    position = {v: i for i, v in enumerate(vertices)}
    size = len(vertices)
    component_mask = 0
    for v in vertices:
        component_mask |= BIT[v]
    sub_adj = [0] * size
    for i, v in enumerate(vertices):
        neighbours = adj[v] & component_mask
        mask = 0
        while neighbours:
            low = neighbours & -neighbours
            neighbours ^= low
            mask |= BIT[position[low.bit_length() - 1]]
        sub_adj[i] = mask
    lower_bound = _greedy_independent_size(size, sub_adj)
    return size - _alpha(size, sub_adj, lower_bound)


def minimum_vertex_cover(n, adj):
    """Exact minimum vertex cover size of the graph (n, adj)."""
    if n == 0:
        return 0
    degrees = [_popcount(adj[v]) for v in range(n)]

    # Split into connected components; isolated vertices need no cover.
    components = []
    unseen = (1 << n) - 1
    while unseen:
        seed = (unseen & -unseen).bit_length() - 1
        component = BIT[seed]
        frontier = component
        while frontier:
            reached = 0
            rest = frontier
            while rest:
                low = rest & -rest
                rest ^= low
                reached |= adj[low.bit_length() - 1]
            frontier = reached & unseen & ~component
            component |= frontier
        components.append(component)
        unseen &= ~component

    if len(components) == 1:
        # One component: solve in place.  Relabelling by degree pays on
        # sparse, irregular graphs; on regular or very dense ones the
        # ordering barely changes the search, so skip the rebuild.
        lower_bound = _greedy_independent_size(n, adj)
        if max(degrees) - min(degrees) > 1 and sum(degrees) <= 16 * n:
            adj = _relabel_by_degree(n, adj, degrees)
        return n - _alpha(n, adj, lower_bound)

    total = 0
    for component in components:
        vertices = []
        rest = component
        while rest:
            low = rest & -rest
            rest ^= low
            vertices.append(low.bit_length() - 1)
        if len(vertices) > 1:
            total += _component_cover(vertices, adj, degrees)
    return total


def solve_batch(data):
    """Parse a whole batch (bytes) and return the answer lines."""
    numbers = list(map(int, data.split()))
    if not numbers:
        return []
    index = 0
    graph_count = numbers[index]
    index += 1
    answers = []
    for _ in range(graph_count):
        n = numbers[index]
        m = numbers[index + 1]
        index += 2
        adj = [0] * n
        for _ in range(m):
            u = numbers[index]
            v = numbers[index + 1]
            index += 2
            if u != v:
                adj[u] |= BIT[v]
                adj[v] |= BIT[u]
        answers.append(str(minimum_vertex_cover(n, adj)))
    return answers


def main():
    try:
        names = [name for name in os.listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as handle:
            answers = solve_batch(handle.read())
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as handle:
            handle.write("\n".join(answers) + "\n")
    else:
        # Local sample check only; grading always provides /input.
        answers = solve_batch(sys.stdin.buffer.read())
        sys.stdout.write("\n".join(answers) + ("\n" if answers else ""))


if __name__ == "__main__":
    main()
