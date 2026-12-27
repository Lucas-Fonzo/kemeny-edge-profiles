# How to reproduce the order-11 search

[Versão em português](REPRODUCAO.md)

Run in a new folder with Python 3.12 and assertions enabled. The test used Windows, NumPy, Numba and up to ten threads. Allow about 8 GB of free disk space. The package includes the results in results/ and code to generate a new set in finish11/. The large binary files are not in the ZIP.

    python -m pip install -r requirements.txt
    python download.py
    python scope11.py
    python burnside11.py
    python finish11.py
    python check_finish.py
    python pilot_again.py
    python test_guards.py
    python summarize11.py

The package uses only the 11-vertex catalogue. The support modules fast.py, audit10.py and bench11.py are imported. Do not run their main programs. The computation scripts resume edge counts already completed in finish11/, but accept a result only if the hashes of the input, the code and the record itself all match. Otherwise they stop with an error. Use a new folder to start from scratch. The routines are valid only for n ≤ 11 and refuse larger orders, because at n = 12 the 64-bit arithmetic overflows on dense graphs.

## Verification chain

1. The download checks the SHA-256 of the compressed file against that of the original run. The incremental reader goes through the catalogue in its published order. The Burnside count compares the number of graphs by number of edges in all 56 classes, without testing the representatives for isomorphism. That test is done in independente/catalogo11.py, described below.
2. In each noncomplete graph, every nonadjacent pair must have a common neighbour. For the robustness test, every pair must have at least three paths of length at most two. The 64-bit cache stores the mask of the 55 possible edges, the robustness flag and the number of edges. The summary adds the two columns of accepted graphs. The robust subset is not counted twice.
3. For each number of edges m, compute the reduced fraction K. The routine uses the inverse of the grounded Laplacian multiplied by the determinant. The numerator before reduction is 2m times the sum of the degrees multiplied by the diagonal entries of this adjugate, minus the quadratic form of the degree vector in the adjugate. The denominator is 2m times the determinant. A disconnection receives the marker (0,0).
4. The preselection combines 38 bits derived from the fraction with 26 bits for the position. The largest edge count has 52,101,282 records, fewer than 2^26. Equal values within an edge count have the same fingerprint, even with the intentional modular overflow in the bit mixing. Sorting detects repeated groups in any position. The full fractions resolve collisions before the deletion tests.
5. Only for repeated (m,K) keys, compute D₁ as the list of fractions after deleting each edge. Sort the integer pairs deterministically and compare the full sequence with multiplicities. A tie triggers the computation of D₂ and the export of the graph6 representatives. The summary script recomputes any such pairs with integer characteristic polynomials. Equality of D₁ requires the same m because each deletion yields one entry, even when it disconnects the graph.
6. check_finish.py checks 110 graphs from 11 edge counts with NetworkX, 330 independent spectral values, 16,500 artificially duplicated pairs and a Whitney control at 11 vertices with diameter greater than two. These checks are samples. Then control11.py runs the full solve() on the connected graphs with 14 to 18 edges, with no diameter filter, and requires the counts and the 35 separating pairs in control11.json, obtained by the second search.
7. test_guards.py confirms that the program refuses a forged or edited result, altered input, a mask inconsistent with m, and n = 12.

In the fraction-free elimination, the entries are signed minors of the Laplacian. Since the Laplacian is positive semidefinite, its nonprincipal minors are bounded by principal minors of the same order. For order r, comparison with the complete graph gives the bound (11−r)·11^(r−1). Up to order 9 this bound does not exceed 2·11^8. In the final step only the pivot is a minor of order 10, bounded by 11^9. The products and differences in the elimination therefore fit in int64. The quadratic form also fits, since the degree sum is at most 110 and each cofactor is bounded by 2·11^8.

## Independent verification

The folder independente/ imports no module from the main search. K is the ratio of the coefficients of t² and t in det(L+tD), computed modulo two primes between 11^9 and 2^31.5. Rational equality implies modular equality, so no true tie is lost. The method was compared with hitting times in exact fractions on 240 graphs. Comments and output in this folder are in Portuguese.

Run it after the main search, from inside independente/. TMP is a temporary folder with about 8 GB free.

    python t_nucleo.py
    python decodifica.py ../graph11.is6.gz TMP
    python ordem11.py TMP "range(10,55)"
    python catalogo11.py TMP
    python separadores11.py TMP
    python antecedentes.py

ordem11.py compares the counts with finish11/. catalogo11.py checks that the records are pairwise non-isomorphic and that the masks in finish11/ are identical to those of the second decoder. antecedentes.py checks the Whitney family at orders 10 to 13 and the order-16 examples. controles.py repeats orders 6 to 10 and needs graph8c.g6, graph9c.g6 and graph10c.g6.gz in the parent folder, available from the same catalogue. The logs included in independente/ come from the original run of this verification, on the same catalogue and the same cache.

## Timings

The timings by edge count include reading, sorting and computation, with initial compilation where applicable. Partitioning the cache is timed separately. The steps are sequential.
