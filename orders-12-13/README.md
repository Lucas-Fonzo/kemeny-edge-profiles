# Orders 12 and 13 at diameter two

[Versão em português](README.pt.md) · [Orders up to 11](../order-11/README.md) · [Discussion](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/issues/1)

**Computational result.** No two non-isomorphic graphs share (m, K, D₁) in either of these classes:

| Class | Distinct graphs | Ties in (m, K, D₁) | By edge count |
|---|---:|---:|---|
| Order 12, all graphs of diameter two except K₁₂ | 64,093,257,951 | 0 | [order12.csv](order12.csv) |
| Order 13, robust graphs, including K₁₃ | 133,997,825,501 | 0 | [order13_robust.csv](order13_robust.csv) |

m is the number of edges and K is Kemeny's constant. Dᵣ is the multiset of values after deleting r edges, with disconnections recorded separately. A *separating pair* has equal K and D₁ but different D₂. A *robust* graph keeps diameter at most two after any two edge deletions. Equivalently, for every pair of vertices, the number of common neighbours, plus one if the pair is adjacent, is at least three.

With [Henryk Soboń's examples at order 16](../diameter-two/README.md), the smallest order with a separating pair lies between **13 and 16** at diameter two, and between **14 and 16** for robust graphs. The full diameter-two class at order 13 remains open.

## Method

1. **Generation.** Each graph of order 12 is a graph of order 11 plus a vertex that maximizes an invariant. Removing a maximizing vertex shows that every graph is produced at least once. Robust graphs of order 13 are built from order 11 in two such steps, because removing a vertex lowers the count defined above by at most one for each pair. Ties in the invariant can repeat a graph but cannot omit one.
2. **K modulo a prime.** K is computed modulo 2⁴⁹ − 81, which is larger than every relevant minor of the Laplacian. Equal fractions therefore always give equal residues. A false match can only add a candidate.
3. **D₁ and isomorphism.** Graphs with equal m and K are compared by a 64-bit hash of D₁. Those that still agree are tested for isomorphism exactly, and copies are removed. Any remaining tie would be checked with exact fractions. None remained.

The main order-12 search uses the CPU and temporary disk files. The second order-12 search and the order-13 search run on a GPU, sweeping the values of K in slices. Each sweep must reproduce the graph count and checksum of the first one.

## Checks

**Order 12**
- A second full search, on a GPU, gave the same number of graphs for all 55 edge counts and no tie. It starts from the graphs of order 10 and adds two vertices, so it does not use the order-11 catalogue.
- The total equals [OEIS A241706](https://oeis.org/A241706). Individual edge counts were compared with Burnside counts only for 56–65 edges.
- The CPU program also regenerated order 11: 369,315,249 graphs, equal to the catalogue for every edge count.
- Positive control: without the diameter filter, it recovered all 9,762 known groups with equal (K, D₁) at order 11 with 10–24 edges.
- Henryk Soboń [independently counted](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/issues/1#issuecomment-8144699845) three subclasses by number of edges. `ordem13/confere_henryk.py` reproduces his robust counts for minimum degree 3 and 4. It also checks that his bridge counts equal the numbers of graphs on 10 vertices with m − 11 edges.

**Order 13, robust**
- All 59 possible edge counts, 20–78, were covered. I know of no published total.
- A separate CPU search gave the same counts for 18 of them: 42, 61 and 63–78 edges. For 69–78 edges, where every graph is robust, these equal the Burnside counts.
- At order 12, the CPU and GPU programs count the same 405,722,060 robust graphs, equal for each of the 47 possible edge counts, 20–66.
- The GPU program also regenerated the robust class of order 11 (2,561,499 graphs, equal for every edge count) and detected a planted Whitney pair of order 12.

## Limits

- These are computer searches without peer review, all run on one machine. The CPU and GPU programs share the same generation method, prime and definition of D₁.
- At order 13, the other 41 edge counts rest on the GPU program alone.
- The order-12 CPU search and the order-13 search start from [McKay's catalogue](https://users.cecs.anu.edu.au/~bdm/data/graphs.html), whose completeness at order 11 is [checked separately](../order-11/README.md).
- During the order-13 run, the GPU driver stopped once (CUDA error 700, visible in the log) around the time the laptop left standby. The interrupted slice was restarted from its beginning.
- With Numba 0.66 and llvmlite 0.48, a mixing step in the CPU invariant compiles incorrectly and becomes weaker. It showed no dependence on vertex labels in 3,000 relabelled graphs, so it affects only the number of repeated copies. K and D₁ are unaffected. `investiga_mix.py` reproduces the problem. The GPU uses the correct value.

## Reproduction

Folder names, comments and program output are in Portuguese. The programs are unchanged from the runs, and each result file stores a hash of the code that produced it.

To check the included results, without the catalogue:

    python -m pip install -r requirements.txt
    cd ordem12
    python testes12.py
    python confere12.py resultados
    cd ../ordem13
    python confere13.py resultados13
    cd ../ordem13-gpu
    python confere_busca.py
    python confere.py 12 resultados12
    cd ../diametro2-gpu
    python confere.py 12 resultados12

`confere_busca.py` loads the NVIDIA driver library. `confere13.py` lists the edge counts that the CPU did not search.

To repeat the searches, first download the order-11 catalogue with `order-11/download.py`. Then place `graph9c.g6` and `graph10c.g6.gz`, from the same source, in `orders-12-13/`. CAT11, A9, A10, ALL10, OUT and TMP are folders outside the repository, given as absolute paths.

    # in order-11/independente: decoded catalogue, 8 GB
    python decodifica.py ../graph11.is6.gz CAT11

    # in ordem12: 8.7 h with 14 threads, up to about 32 GB of temporary disk
    python roda12.py CAT11 OUT TMP

    # in ordem13: starting graphs of orders 9 and 10, then the comparison with Henryk's counts
    python avos.py 9 A9
    python avos.py 10 A10
    python confere_henryk.py A10

    # in ordem13-gpu: tests, then the search (5.07 h on an RTX 4070 Laptop, 8 GB)
    bash valida.sh CAT11 A9 A10 TMP
    bash roda13.sh CAT11

    # in diametro2-gpu: second order-12 search, 29 minutes on the same card
    python entradas.py 10 ALL10
    python busca_gpu.py 12 ALL10 OUT "range(11,67)"

`roda13.sh` skips slices already in `resultados/`, so move that folder away to search again. The GPU program needs an NVIDIA card and the NVRTC library, which it takes from a PyTorch installation or from the `NVRTC` environment variable. It was tested only on Windows, with PyTorch 2.5.1.

`controle11.txt` is the log of the positive control. Running `controle11.py` again also needs the list of known groups, which is not included. Local paths were shortened in the GPU log.

## Files

- `ordem12/`: order-12 search, tests, logs and results
- `ordem13/`: CPU search for robust graphs, reference counts and the comparison with Henryk's classes
- `ordem13-gpu/`: GPU search for robust graphs, tests, log and results
- `diametro2-gpu/`: second order-12 search, on a GPU, with tests, log and results
- `SHA256SUMS.txt`: hashes of the files in this folder

The code, checks and reports were prepared with Anthropic's Claude. We make no claim of priority.
