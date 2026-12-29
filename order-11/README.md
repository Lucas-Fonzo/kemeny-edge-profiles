# Kemeny's constant on graphs of diameter two, up to 11 vertices

[Versão em português](README.pt.md)

**Computational result.** For each order n ≤ 11, the pair (K,D₁) distinguishes all non-isomorphic simple graphs of diameter exactly two. Hence no two such graphs have equal (K,D₁) and different D₂. The exclusion also covers the subset of graphs that keep diameter two after any two edge deletions.

K is Kemeny's constant of the simple random walk, with hitting time zero when the starting vertex is already the target. Dᵣ is the multiset of values after deleting r edges, recomputing the stationary distribution and recording each disconnection separately.

## Order 11

| Stage | Count |
|---|---:|
| Order-11 representatives in the catalogue | 1,018,997,864 |
| Diameter two | 369,315,249 |
| Robust subset (diameter two survives every double deletion) | 2,561,499 |
| Graphs selected by the fingerprint of K within an edge count | 877,743 |
| Graphs with an exact repeat of (m,K) | 828,616 |
| Pairs also tied in D₁ | 0 |

Candidate counts are numbers of graphs, not pairs. No D₂ computation was needed in the filtered universe. All 45 nonempty edge counts, from 10 to 54, were covered. They were computed from scratch in about 5 minutes, excluding the download, the catalogue pass and the controls.

## Why trust the zero

- **Complete catalogue.** A 64-bit isomorphism invariant takes distinct values on all records within each edge count. The 1,018,997,864 representatives are therefore pairwise non-isomorphic. Since the number for each edge count equals the Burnside count, no class is missing from [McKay's catalogue](https://users.cecs.anu.edu.au/~bdm/data/graphs.html). OEIS sequence [A241706](https://oeis.org/A241706) also lists 369,315,249 graphs of diameter two at order 11. We did not check how that term was computed.
- **Second full search.** A different decoder, a different diameter filter and a different formula for K gave the same counts for all 45 edge counts, including 828,616 repeats of (m,K) and zero ties in D₁. The code is in [independente/](independente/).
- **Positive control.** The same `solve()` was applied to the connected graphs of order 11 with 14 to 18 edges, with no diameter restriction. It found the 35 separating pairs that the second search also found.

Both searches used the same machine, Python, NumPy and Numba. The result still depends on the correctness of the programs.

## Smaller orders and bounds

At orders 6 to 10, the second search found no tie in (K,D₁) between graphs of diameter two. Up to order 5, no two connected graphs with the same order and number of edges even tie in K. With [Henryk Soboń's examples at order 16](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/tree/main/diameter-two), the two minimum orders sought, with and without the robustness requirement, lie between 12 and 16 inclusive. The search does not say whether they coincide. Later results are in [orders 12 and 13](../orders-12-13/README.md).

## Diameter three

Without the diameter-two restriction, the smallest order with a separation is 10, where there are only two pairs, both of diameter four. At order 11 there are separating pairs in which both graphs have diameter three. The minimum order for diameter three is therefore 11. One example, with 14 edges and K = 4301/336, is `J??CAA_op{_` and `J??CAA_Ws{_` in graph6. It was confirmed with exact fractions. The [list of 35 pairs](independente/separadores11.txt) covers only 14 to 18 edges.

## Files

- [Coverage by number of edges](summary11.csv)
- [Method, tests and reproduction](REPRODUCTION.md)
- [Results by edge count](results/)
- Logs: [catalogue pass](full11.txt), [main edge counts](finish-log.txt) and [remaining edge counts](pilot-log.txt)
- [Controls](checks-log.txt)
- [Independent verification](independente/) (comments and logs in Portuguese)

Exploratory research report prepared with assistance from OpenAI Codex and Anthropic's Claude. The second search was written and run by Claude. There has been no peer review and no run by another researcher. We make no claim of priority.
