# A movable edge that preserves K

[Em português](README.pt.md) · [Discussion](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/issues/1)

Moving one edge inside a small gadget never changes Kemeny's constant of the whole graph. Two such gadgets on the same terminals can also keep the single-deletion multiset D₁ and change the double-deletion multiset D₂. This gives separating pairs at every order from 12 onward. This accounts for the 13 separating pairs of order 12 that do not come from Whitney operations.

K is Kemeny's constant and Dᵣ is the multiset of its values after r edge deletions, with disconnections recorded separately. A *separating pair* has equal K and D₁ and different D₂. Graphs are simple, connected and unweighted, with no diameter restriction on this page.

## The gadget

Take vertices x, y, z, p and distinct terminals a, b, c, d, with the edges

    px, py, xy,  ax, az, bx, bz,  cy, cz, dy, dz

and one movable edge, either **xz** or **yz**. Only the terminals may have further edges to the rest of the graph.

**Proposition 1.** In a connected graph containing the gadget, moving the edge from xz to yz does not change K.

*Proof.* Let L be the Laplacian, D the degree matrix, and det(L + tD) = c₁t + c₂t² + …. Then K = c₂/c₁. Eliminate x, y, z, p. The interior determinant is the same for both positions:

    128 + 664t + 1137t² + 800t³ + 200t⁴

The Schur complements on the terminals agree at orders 1 and t. At order t² they differ by 7/64 times the matrix with entries +1 on {a,b}×{a,b}, −1 on {c,d}×{c,d}, and 0 elsewhere. The sum of its entries is zero. The rest of the graph adds the same terms in both cases, so c₁ is unchanged. The change in c₂ is 128 times the sum of the entrywise products of that difference with the adjugate, at t = 0, of the Schur complement of the whole graph. This complement is the Laplacian of a connected weighted graph, so its adjugate is a multiple of the all-ones matrix, and the change is zero. ∎

`gadget.py` checks the determinant and the Schur complements symbolically.

**Proposition 2.** Let a graph consist of two gadgets with the same four terminals and disjoint interiors, plus a graph H containing the terminals and no interior vertex. Suppose H has an automorphism σ that exchanges the two sides **of each gadget**: {a,b} with {c,d} for the first, and the corresponding two sides for the second. Then moving the edge of one gadget leaves D₁ unchanged.

*Proof.* Write G(i,j) for the graph with movable edges in positions i and j. Extend σ by exchanging x and y and fixing z and p in each gadget. This gives an isomorphism from G(i,j) to G(1−i,1−j). Compare G(0,0) with G(0,1).

- Delete an edge of H or a non-movable edge of the first gadget. The second gadget is intact, and moving its edge gives the same deletion in G(0,1).
- Delete a movable edge. For the second gadget the two results are the same graph. For the first, the second gadget is intact, as above.
- Delete a non-movable edge e of the second gadget. The first gadget is intact, and moving its edge gives G(1,0) − e, which is isomorphic to G(0,1) − σ(e).

This matches the deletions one to one. An intact gadget is connected in both positions, so moving its edge preserves connectedness, and Proposition 1 gives equal K whenever the graphs are connected. The other starting positions are analogous. ∎

**The condition on σ matters.** If a symmetry only exchanges sides by swapping the two gadgets, D₁ can differ. `KyTXPW?CgJay` and `KyTXPW?CgJax` have K = 92633/7622, and their D₁ differ in 11 of 26 entries.

**Proposition 3.** Let both gadgets have the same sides {a,b} and {c,d}. Suppose H has an automorphism that exchanges the two sides, and another that exchanges a and b and fixes c and d. Then moving the edge of one gadget changes D₂, so the two graphs form a separating pair.

*Proof.* The conditions of Proposition 2 hold, so K and D₁ agree. Compare G(0,0) with G(0,1).

*Reduction.* Take any double deletion other than one non-movable edge from each gadget. Either a gadget stays intact, or a movable edge is deleted together with an edge of the other gadget. The argument of Proposition 2 matches all these deletions between the two graphs. Only the 121 deletions with one non-movable edge from each gadget remain. Let X and Y be the lists of their K values in G(0,0) and G(0,1). It suffices to show min X < min Y.

*Formula.* Let S₀ + tS₁ + t²S₂ + … be the Schur complement of (1+t)D − A on the terminals, G the pseudo-inverse of S₀, and b = S₁1. With m edges,

    K = const + C + tr(G S₁) + (1ᵀS₂1 − bᵀG b)/2m,

where C is the logarithmic derivative at t = 0 of the interior determinants of the gadgets, and the constant depends only on H.

*The role of H.* By symmetry, H contributes to S₀ the Laplacian with weight p ≥ 0 on ab and cd and weight q ≥ 0 on the other four pairs. Its contribution U to S₁ is positive semidefinite, with U1 a multiple of 1, so it drops out of bᵀG b. Hence H enters the varying part of K only through p, q, two eigenvalues λ₁, λ₂ ≥ 0 of U, and 2m = 44 + 2|E(H)|.

*Inequality.* Let K⋆ be the value in X after deleting py from both gadgets. For each value in Y, 2m(K − K⋆) equals 2m times an expression that is affine in λ₁ and λ₂, plus a term independent of λ₁, λ₂ and m. The two coefficients of λ₁ and λ₂ and the free term of the affine expression are quotients of polynomials in p and q with nonnegative coefficients. So is the total at m = 22 and λ₁ = λ₂ = 0, where the numerator also has a positive constant term. Therefore K > K⋆ for every value in Y, for all p, q, λ₁, λ₂ ≥ 0 and m ≥ 22. ∎

`double_deletions.py` checks the 121 inequalities in exact arithmetic, so this proof is computer-assisted. It also recomputes the whole of D₂ for six choices of H without the formula.

**An infinite family.** Let H be the four terminals plus s new vertices, each joined to all four. This gives a separating pair at every order 12 + s, s ≥ 0.

**Other surroundings.** For H satisfying only Proposition 2, I have not proved that D₂ differs, and the comparison of minima can fail. In the 13 pairs below D₂ differs in 121 = 11 × 11 entries, one non-movable edge from each gadget. In larger random examples the count was sometimes 112 or 120.

## Order 12

A search over all connected graphs of order 12 gave:

| | Count |
|---|---:|
| Connected graphs | 164,059,830,476 |
| Groups with equal K and D₁ | 214,670 |
| **Separating pairs** | **1,223** |

| Mechanism | Pairs | Edges |
|---|---:|---|
| Single Whitney twist | 1,183 | 13–29 |
| Same blocks, reglued at cut vertices | 27 | 13–15 |
| **Movable edge** | **13** | 24–30 |

The first two are Whitney operations and preserve the cycle matroid. In the 13 movable-edge pairs the chromatic polynomials differ, so the cycle matroids are not isomorphic. Building every order-12 graph from two gadgets on four shared terminals gives 51 pairs up to isomorphism, all with equal K. The symmetry condition selects 13 of them, exactly those found by the search. In the other 38, D₁ differs.

The smallest of the 13 has 24 edges and K = 7651/624: `K??F?zWMeJZA` and `K??F?zWMeJZO`.

All pairs are in [pairs.csv](pairs.csv), and the counts by number of edges are in [counts.csv](counts.csv).

## Checks and limits

- These are computer searches without peer review. The code, the checks, the derivation and this page were prepared with Anthropic's Claude. We make no claim of priority.
- The number of connected graphs matches [OEIS A001349](https://oeis.org/A001349). The same programs reproduce the two separating pairs of order 10 and the 52 of order 11 found earlier by a different program.
- K, D₁ and D₂ of the 1,223 pairs were recomputed in exact fractions. Other tied groups were compared modulo two 31-bit primes.
- The search ran once, on one GPU. I know of no published count of separating pairs.
- A short literature search did not turn up this gadget. It could not cover the 1940 paper by Brooks, Smith, Stone and Tutte, which may contain a similar idea. Pointers are welcome in the discussion.

## Reproduction

    python -m pip install -r ../orders-12-13/requirements.txt
    python gadget.py
    python double_deletions.py
    python classify.py

`gadget.py` checks the computations of Proposition 1, the 13 pairs and the example above. `double_deletions.py` checks those of Proposition 3. `classify.py` rechecks K, D₁ and the mechanism of the 1,223 pairs. With `--full` it also recomputes D₂, which takes much longer.

The search programs are in `search/`, with comments in Portuguese. They need an NVIDIA card and the NVRTC library, as described in [orders 12 and 13](../orders-12-13/README.md#reproduction), and ALL10, the order-10 starting graphs prepared there. The search took 70 minutes on an RTX 4070 Laptop. The raw lists of tied groups (19 MB) are not included.

    cd search
    python busca_gpu.py 12 ALL10 resultados12 "range(11,67)"
    python d2.py 12 resultados12 164059830476
    python confirma.py 12 resultados12
