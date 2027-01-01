# Kemeny’s constant under Whitney twists

**Can two networks agree after every single-edge deletion and still differ after two deletions?** Yes. This repository gives a ten-vertex example and a construction for every order from ten onward.

[Read the five-page technical note](Kemeny.pdf) · [Inspect all 212 outcomes](witness.csv) · [Reproduce the results](#reproduction)

| A · Aligned | B · Twisted |
|:---:|:---:|
| ![Aligned graph with shared terminals 8 and 9](A.svg) | ![Twisted graph with shared terminals 8 and 9](B.svg) |
| Initial K = 713/63 | Initial K = 713/63 |
| Largest finite K after two deletions = 374/23 | Largest finite K after two deletions = 244/15 |

Match edges by reflecting the right-hand piece at terminals 8 and 9. Each of the 14 single deletions gives the same K under this matching. Of the 91 unordered double deletions, 85 keep each graph connected. Their maxima differ by **2/345**, so even the unlabeled multisets differ.

## Follow-up at diameter two

[Independent check of Henryk Soboń’s examples](diameter-two/README.md) · [Exact verifier](verify16.py) · [Discussion](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/issues/1)

All 7,612 outcomes for the rook and Shrikhande graphs and their complements are available as exact fractions. Both complements keep diameter two under every double deletion. The report includes a common-neighbor test for that stronger condition.

## The smallest order at diameter two is 14

[Orders 12 and 13](orders-12-13/README.md) ([em português](orders-12-13/README.pt.md)) · [Orders up to 11](order-11/README.md) ([em português](order-11/README.pt.md)) · [Method and reproduction up to 11](order-11/REPRODUCTION.md)

For each order n ≤ 13, the initial K and the single-deletion multiset distinguish all non-isomorphic simple graphs of diameter two. The searches covered 64,093,257,951 graphs at order 12 and 21,139,641,715,226 at order 13. [Henryk Soboń found a separating pair at order 14](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/issues/1#issuecomment-8187452270), so the minimum order at diameter two is 14. It is also 14 for robust graphs, which keep diameter two after any two edge deletions, by [his second pair](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/issues/1#issuecomment-8256393832). At diameter three the minimum order is 11. These are computational results, developed with OpenAI Codex (orders up to 11) and Anthropic’s Claude, without external peer review.

## A movable edge at order 12

[Statement, proof and data](movable-edge/README.md) ([em português](movable-edge/README.pt.md))

Without a diameter restriction, a search over all 164,059,830,476 connected graphs of order 12 found 1,223 separating pairs. All but 13 come from Whitney operations. The other 13 come from a gadget in which one edge can move without changing K.

## Em português

Os dois grafos começam com a mesma constante de Kemeny. Ao remover uma aresta em cada grafo, seguindo a correspondência da figura, os valores continuam iguais em todos os 14 testes. Quando removemos duas arestas, os resultados se distinguem. A prova vale para uma família infinita. O limite mínimo de dez vértices depende de uma busca computacional nos catálogos de grafos conexos.

## Scope and status

Preliminary research note, developed with OpenAI Codex. No external peer review or claim of priority. The proof covers simple connected unweighted graphs with the stationary distribution recomputed after deletion. Disconnections are recorded separately. The minimum order relies on catalogue completeness and computation. The examples have diameter four at order ten. Feedback and independent checks are welcome via Issues.

## Files
Start with Kemeny.pdf. The file note.typ and the two SVG figures are the editable source. Compile with Typst 0.15.2 using Arial and Libertinus Serif. The PDF already includes the figures.

## Reproduction
Run in this folder with Python 3.12, without -O.

    python -m pip install -r requirements.txt
    python witness.py
    python stress.py
    python certificate.py

witness.py regenerates A.svg, B.svg and witness.csv. Read edge columns as strings to preserve leading zeros. An empty edge field means no further deletion. The 212 rows cover both original graphs, 28 single deletions and 182 double deletions. An explicit disconnected marker is distinct from any numerical K. The script uses the exact characteristic-polynomial routine in stress.py. Its diagrams and calculations share an edge list.

stress.py labels the terminals 0 and 1 internally. Labels 2,3,4,5 in its first piece correspond to 0,2,4,6 in Figure 1. The script also checks additional copies beyond the two in the theorem. certificate.py checks the sign of the scaled sum gap symbolically.

## Optional catalogue check

    python fetch_small.py
    python minimal.py

The first command downloads the two McKay catalogues (orders 8 and 9) and checks their hashes. Orders 2 through 7 use NetworkX. The expected console summaries are in the corresponding text files. No catalogue is needed for the explicit witnesses or the infinite-family proof.

