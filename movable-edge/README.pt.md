# Uma aresta móvel que preserva K

[English version](README.md) · [Discussão](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/issues/1)

Mover uma aresta dentro de uma peça pequena nunca muda a constante de Kemeny do grafo inteiro. Duas dessas peças nos mesmos terminais também podem manter o multiconjunto D₁, das remoções simples, e mudar D₂, das remoções duplas. Isso explica os 13 pares separadores de ordem 12 que não vêm de operações de Whitney.

K é a constante de Kemeny e Dᵣ é o multiconjunto de seus valores após remover r arestas, com as desconexões registradas à parte. Um *par separador* tem K e D₁ iguais e D₂ diferente. Os grafos são simples, conexos e sem pesos, sem restrição de diâmetro nesta página.

## A peça

Tome vértices x, y, z, p e terminais distintos a, b, c, d, com as arestas

    px, py, xy,  ax, az, bx, bz,  cy, cz, dy, dz

e uma aresta móvel, **xz** ou **yz**. Só os terminais podem ter outras arestas, para o resto do grafo.

**Proposição 1.** Em um grafo conexo que contém a peça, mover a aresta de xz para yz não muda K.

*Prova.* Sejam L a laplaciana, D a matriz de graus e det(L + tD) = c₁t + c₂t² + …. Então K = c₂/c₁. Elimine x, y, z, p. O determinante interno é o mesmo nas duas posições:

    128 + 664t + 1137t² + 800t³ + 200t⁴

Os complementos de Schur nos terminais coincidem nas ordens 1 e t. Na ordem t² eles diferem por 7/64 vezes a matriz com entradas +1 em {a,b}×{a,b}, −1 em {c,d}×{c,d} e 0 nas demais. A soma das entradas é zero. O resto do grafo soma os mesmos termos nos dois casos, logo c₁ não muda. A mudança em c₂ é 128 vezes a soma dos produtos, entrada a entrada, dessa diferença com a adjunta, em t = 0, do complemento de Schur do grafo inteiro. Esse complemento é a laplaciana de um grafo conexo com pesos, então sua adjunta é um múltiplo da matriz de uns, e a mudança é zero. ∎

`gadget.py` confere o determinante e os complementos de Schur de forma simbólica.

**Proposição 2.** Considere um grafo formado por duas peças com os mesmos quatro terminais e interiores disjuntos, mais um grafo H que contém os terminais e nenhum vértice interior. Suponha que H tenha um automorfismo σ que troca os dois lados **de cada peça**: {a,b} com {c,d} na primeira, e os dois lados correspondentes na segunda. Então mover a aresta de uma das peças não muda D₁.

*Prova.* Escreva G(i,j) para o grafo com as arestas móveis nas posições i e j. Estenda σ trocando x e y e fixando z e p em cada peça. Isso dá um isomorfismo de G(i,j) para G(1−i,1−j). Compare G(0,0) com G(0,1).

- Remova uma aresta de H ou uma aresta fixa da primeira peça. A segunda peça está intacta, e mover sua aresta dá a mesma remoção em G(0,1).
- Remova uma aresta móvel. Na segunda peça, os dois resultados são o mesmo grafo. Na primeira, a segunda peça está intacta, como acima.
- Remova uma aresta fixa e da segunda peça. A primeira está intacta, e mover sua aresta dá G(1,0) − e, isomorfo a G(0,1) − σ(e).

Isso casa as remoções uma a uma. Uma peça intacta é conexa nas duas posições, então mover sua aresta preserva a conexidade, e a Proposição 1 dá K igual quando os grafos são conexos. As outras posições iniciais são análogas. ∎

**A condição sobre σ importa.** Se uma simetria só troca os lados ao trocar uma peça pela outra, D₁ pode diferir. `KyTXPW?CgJay` e `KyTXPW?CgJax` têm K = 92633/7622, e D₁ difere em 11 de 26 valores.

**D₂ pode diferir**, porque uma remoção em cada peça não deixa nenhuma intacta. Não provei que sempre difere. Nos 13 pares abaixo, difere em 121 = 11 × 11 valores, uma aresta fixa de cada peça. Em exemplos aleatórios maiores, a conta às vezes foi 112 ou 120.

## Ordem 12

Uma busca em todos os grafos conexos de ordem 12 deu:

| | Quantidade |
|---|---:|
| Grafos conexos | 164.059.830.476 |
| Grupos com K e D₁ iguais | 214.670 |
| **Pares separadores** | **1.223** |

| Mecanismo | Pares | Arestas |
|---|---:|---|
| Uma torção de Whitney | 1.183 | 13–29 |
| Mesmos blocos, recolados em vértices de corte | 27 | 13–15 |
| **Aresta móvel** | **13** | 24–30 |

Os dois primeiros são operações de Whitney e preservam o matroide dos ciclos. Nos 13 pares da aresta móvel os polinômios cromáticos diferem, então os matroides não são isomorfos. Montar todos os grafos de ordem 12 com duas peças em quatro terminais comuns dá 51 pares a menos de isomorfismo, todos com K igual. A condição de simetria seleciona 13 deles, exatamente os encontrados pela busca. Nos outros 38, D₁ difere.

O menor dos 13 tem 24 arestas e K = 7651/624: `K??F?zWMeJZA` e `K??F?zWMeJZO`.

Todos os pares estão em [pairs.csv](pairs.csv), e as contagens por número de arestas em [counts.csv](counts.csv).

## Conferências e limites

- São buscas por computador, sem revisão por pares. O código, as conferências, a dedução e esta página foram preparados com o Claude, da Anthropic. Não reivindicamos prioridade.
- O número de grafos conexos é igual ao da sequência [A001349 do OEIS](https://oeis.org/A001349). Os mesmos programas reproduzem os dois pares separadores da ordem 10 e os 52 da ordem 11, achados antes por outro programa.
- K, D₁ e D₂ dos 1.223 pares foram refeitos em frações exatas. Os outros grupos empatados foram comparados módulo dois primos de 31 bits.
- A busca rodou uma vez, em uma GPU. Não conheço contagem publicada de pares separadores.
- Uma busca curta na literatura não encontrou esta peça. Ela não cobriu o artigo de 1940 de Brooks, Smith, Stone e Tutte, que pode ter uma ideia parecida. Indicações são bem-vindas na discussão.

## Reprodução

    python -m pip install -r ../orders-12-13/requirements.txt
    python gadget.py
    python classify.py

`gadget.py` confere as contas das proposições, os 13 pares e o exemplo acima. `classify.py` reconfere K, D₁ e o mecanismo dos 1.223 pares. Com `--full`, refaz também D₂, o que demora bem mais.

Os programas da busca estão em `search/`. Eles precisam de uma placa NVIDIA e da biblioteca NVRTC, como descrito em [ordens 12 e 13](../orders-12-13/README.pt.md#reprodução), e de ALL10, os grafos iniciais de ordem 10 preparados lá. A busca levou 70 minutos em uma RTX 4070 de notebook. As listas brutas de grupos empatados (19 MB) não estão incluídas.

    cd search
    python busca_gpu.py 12 ALL10 resultados12 "range(11,67)"
    python d2.py 12 resultados12 164059830476
    python confirma.py 12 resultados12
