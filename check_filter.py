"""Compare the common-neighbor filter to direct double deletions through order 7."""

from itertools import combinations

import networkx as nx

from verify16 import robust


def survives(graph, cut):
    remaining = graph.copy()
    remaining.remove_edges_from(cut)
    return nx.is_connected(remaining) and nx.diameter(remaining) == 2


if __name__ == "__main__":
    checked = 0
    for graph in nx.graph_atlas_g():
        m = graph.size()
        if m < 2 or m == len(graph) * (len(graph) - 1) // 2:
            continue
        checked += 1
        expected = all(survives(graph, cut) for cut in combinations(graph.edges(), 2))
        assert robust([set(graph[i]) for i in graph]) == expected
    assert checked == 1234
    print("Filter agrees with direct deletion on", checked, "graphs.")
