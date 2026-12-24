# Independent check of Henryk Soboń’s diameter-two note

Computational check and proof review by Lucas Fonzo with substantial OpenAI Codex assistance. [Source note](https://github.com/user-attachments/files/36775513/Kemeny_Diameter_Two.pdf) and [discussion](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/issues/1#issuecomment-8004524585). This checks the examples and mathematical argument. No priority assessment or search at orders 10–15 is included.

## Reproduction and results

From the repository root, use Python 3.12 with assertions enabled.

    python -m pip install -r requirements.txt
    python verify16.py

The [verifier](../verify16.py) regenerates [R](R.csv), [S](S.csv), [Rc](Rc.csv) and [Sc](Sc.csv) here. R denotes the rook graph, S the Shrikhande graph and c the complement. For disjoint deletions, the pattern is the number of cross edges in the original graph. Two cross edges are labeled shared or opposite according to whether they meet. Incident deletions form a wedge or triangle.

The K function is unchanged from Lucas’s [stress.py](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/blob/7f1fe5b/stress.py). It scales the random-walk Laplacian by the LCM of degrees, computes the integer characteristic polynomial of its negative and recovers K from the scaled ratio of quadratic and linear coefficients. This calculation uses neither Henryk’s code nor his Laplacian update. Graphs are built from the definitions, each unordered deletion set occurs once, and all reported K values are rational. Vertex (i,j) has number 4i+j. A blank cut field means no edge in that slot.

|Graph|K|K after one|Double cuts|Diameter 2 / 3 after two|K4 count|Diagnostic value and multiplicity|
|---|---|---|---:|---|---:|---|
|R|63/4|2975/188|1128|912 / 216|8|11701/736 × 24|
|S|63/4|2975/188|1128|864 / 264|0|11701/736 × 0|
|Rc|117/8|8321/568|2556|2556 / 0|24|24653/1680 × 72|
|Sc|117/8|8321/568|2556|2556 / 0|16|24653/1680 × 48|

All 4 intact graphs, 240 single and 7368 double deletions are connected. The eight marked pattern rows on p. 2 agree exactly. F₂(R) − F₂(S) = 4283/407330. For the complements the corresponding gap is 417191/7388881500. Both gaps compare sums over double deletions, without normalization by the number of cuts.

The conditional equivalence was checked across every pair of possible first edges within each parameter family, including comparisons within one graph. Rc has 72 edges with two four-cliques apiece. Sc has 24 such edges and 48 in one clique. The conditional profiles agree across the complements for exactly 72 × 24 choices of the two first edges.

## Review of pp. 3–4

No gap found under the stated assumptions. Here are the intermediate checks that seemed most worth making explicit.

1. Connectivity. A cut of size at most two with at least three vertices on each side has untouched vertices on both sides, contradicting diameter two. A singleton side needs at least three crossing edges and a two-vertex side at least four. Thus the inverse update is nonsingular on the zero-sum space.
2. Resolvent. On base contrasts, multiply (rI−A)(aI+A) and use the SRG relation. The A coefficient vanishes. The identity k(k−1−λ)=(v−1−k)μ yields q=vμ+t(2k−λ+μ)+t². This is positive. On the new contrasts and between-class contrast the join Laplacian has eigenvalue v+t when those spaces exist. Hence H and HDH have the stated block forms. In the trace and quadratic form expansions the unmarked terms depend only on parameters. Subtracting diag(h) from D restricts all remaining degree corrections to the marked endpoints.
3. Sign. For two disjoint base edges with zero or four cross edges, the endpoint restriction of HB is (a−1)B/q. The update to the quadratic term uses BᵀHd=0 since the original degree vector is constant by class and h has equal endpoint entries. The update to the trace is identical by the block form of HDH and the endpoint restriction. The four extra undirected adjacencies add 8/q to hᵀHh, so κ₄−κ₀=−8/(qV) with post-cut V. This is −1/368 in R and −1/1680 in Rc.
4. Counts. For one required slot ux, choose x among k−1 neighbors, then y in k−1 ways excluding u, subtracting λ choices with y=v. Two shared slots give λ(k−2) whether the center is on the fixed edge or the second edge, by counting oriented edges in the neighborhood with v removed in the former case. Opposite slots give λ(λ−1)+(k−1−λ)(μ−1). Three slots give λ(λ−1). Only the four-slot requirement depends on c(uv). Inclusion–exclusion gives signs alternating with the mask size. The mask counts 1,4,4,2,4,1 and the factor two from orienting xy give the claimed signed vector after forgetting orientation.
5. Cancellation. Summing over first base edges counts each unordered pair twice and each clique at six edges, giving 3ΔN. New-vertex cuts have parameter-determined counts. For nonzero multiplier the zero- and four-cross patterns must both occur somewhere across the comparison, since their count differences are nonzero. Their K values differ. After dividing by the multiplier each has an odd coefficient, and adding any even coefficients cannot erase either. This also works conditionally with Δc. Strictly, no realized value need be assigned to an absent pattern when the multiplier is zero.
6. Extension. Universal vertices preserve the four-common-neighbor lower bound for the complement pair. A persistent base nonedge ensures diameter exactly two. The arbitrary-order conclusion is algebraic. The numerical run here covers only order 16.

## Page 5 and a filter for future work

The mixed-cut reflection and positive Laplace integral agree with the Whitney proof. Grouping equal conductances works for positive conductances since the smallest nonzero grouped coefficient dominates the tail. For a single twist, if each side has an interior vertex with at most one terminal neighbor, in one orientation the chosen vertices have no common terminal, so their distance exceeds two. Otherwise a piece admits the terminal swap fixing its interior. The two orientations are then isomorphic.

### Exact diameter filter

For a noncomplete simple undirected graph with at least two edges, survival of diameter two under every double deletion is equivalent to at least two common neighbors per adjacent pair and three per nonadjacent pair. The direct edge (if present) and the paths via distinct common neighbors are all the paths of length at most two, and are edge-disjoint for fixed endpoints. Two cuts can destroy all of them precisely when there are at most two paths. This filter applies only to the stronger question. Applying it to the ordinary diameter-two question would wrongly discard R and S.

Run `python check_filter.py` from the repository root to [compare the filter](../check_filter.py) with direct deletion on all 1,234 eligible NetworkX atlas graphs through order seven.
