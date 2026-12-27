# Como reproduzir a busca de ordem 11

[English version](REPRODUCTION.md)

Execute em uma pasta nova com Python 3.12 e asserções habilitadas. O teste usou Windows, NumPy, Numba e até dez threads. Reserve cerca de 8 GB de disco livre. O pacote inclui os resultados em results/ e código para gerar um conjunto novo em finish11/. Os arquivos binários grandes ficam fora do ZIP.

    python -m pip install -r requirements.txt
    python download.py
    python scope11.py
    python burnside11.py
    python finish11.py
    python check_finish.py
    python pilot_again.py
    python test_guards.py
    python summarize11.py

O pacote usa apenas o catálogo de 11 vértices. Os módulos de apoio fast.py, audit10.py e bench11.py são importados. Não execute seus programas principais. Os scripts de cálculo retomam as faixas já concluídas na pasta finish11/, mas só aceitam um resultado se os hashes da entrada, do código e do próprio registro conferirem. Caso contrário, param com erro. Use uma pasta nova para recomeçar do zero. As rotinas valem somente para n ≤ 11 e recusam ordens maiores, porque em n = 12 a aritmética de 64 bits transborda em grafos densos.

## Cadeia de verificação

1. O download verifica o SHA-256 do arquivo comprimido contra o da execução original. O leitor incremental percorre o catálogo na ordem publicada. A contagem de Burnside compara o número de grafos por quantidade de arestas nas 56 classes, sem testar o isomorfismo dos representantes. Esse teste é feito em independente/catalogo11.py, descrito abaixo.
2. Em cada grafo não completo, cada par não adjacente deve ter um vizinho em comum. Para o teste de resistência, cada par deve ter no mínimo três caminhos de comprimento até dois. O cache de 64 bits armazena a máscara das 55 arestas possíveis, o marcador de resistência e o número de arestas. O resumo soma as duas colunas de aprovados. O subconjunto resistente não é contado duas vezes.
3. Para cada número de arestas m, calcule a fração reduzida de K. A rotina usa a inversa da laplaciana aterrada multiplicada pelo determinante. O numerador antes da redução é 2m vezes a soma dos graus multiplicados pelas entradas diagonais dessa adjunta, menos a forma quadrática do vetor de graus na adjunta. O denominador é 2m vezes o determinante. Uma desconexão recebe o marcador (0,0).
4. A pré-seleção combina 38 bits derivados da fração com 26 bits da posição. A maior faixa possui 52.101.282 registros, menos que 2^26. Valores iguais na mesma faixa têm a mesma impressão digital, mesmo com o transbordamento modular intencional da mistura de bits. A ordenação detecta grupos repetidos em qualquer posição. As frações completas resolvem colisões antes dos testes de remoção.
5. Só para chaves (m,K) repetidas, calcule D₁ pela lista de frações após remover cada aresta. Ordene as duplas de inteiros de forma determinística e compare a sequência completa com multiplicidades. Um empate aciona o cálculo de D₂ e a exportação dos representantes graph6. O script de resumo recalcula eventuais pares por polinômios característicos de inteiros. Igualdade de D₁ exige o mesmo m porque cada remoção gera uma entrada, mesmo em caso de desconexão.
6. check_finish.py verifica 110 grafos de 11 faixas com NetworkX, 330 valores espectrais independentes, 16.500 pares duplicados artificialmente e um controle de Whitney em 11 vértices com diâmetro superior a dois. Essas verificações são amostrais. Em seguida, control11.py executa o solve() completo nos grafos conexos com 14 a 18 arestas, sem filtro de diâmetro, e exige as contagens e os 35 pares separadores de control11.json, obtidos pela segunda busca.
7. test_guards.py confirma que o programa recusa resultado falso ou editado, entrada alterada, máscara incoerente com m e n = 12.

Na eliminação sem frações, as entradas são menores com sinal da laplaciana. Como ela é semidefinida positiva, os menores não principais são limitados pelos principais da mesma ordem. Para ordem r, a comparação com o grafo completo dá o limite (11−r)·11^(r−1). Até ordem 9 esse limite não ultrapassa 2·11^8. Na etapa final somente o pivô é um menor de ordem 10, limitado por 11^9. Assim os produtos e diferenças da eliminação cabem em int64. A forma quadrática também cabe, pois a soma dos graus não excede 110 e cada cofator é limitado por 2·11^8.

## Verificação independente

A pasta independente/ não importa nenhum módulo da busca principal. K é a razão entre os coeficientes de t² e t em det(L+tD), calculada módulo dois primos entre 11^9 e 2^31,5. Igualdade racional implica igualdade modular, portanto nenhum empate verdadeiro se perde. O método foi comparado com tempos de chegada em frações exatas em 240 grafos.

Execute depois da busca principal, dentro de independente/. TMP é uma pasta temporária com cerca de 8 GB livres.

    python t_nucleo.py
    python decodifica.py ../graph11.is6.gz TMP
    python ordem11.py TMP "range(10,55)"
    python catalogo11.py TMP
    python separadores11.py TMP
    python antecedentes.py

ordem11.py compara as contagens com finish11/. catalogo11.py prova que os registros são não isomorfos e que as máscaras de finish11/ são idênticas às do segundo decodificador. antecedentes.py confere a família de Whitney nas ordens 10 a 13 e os exemplos de ordem 16. controles.py refaz as ordens 6 a 10 e precisa, na pasta acima, de graph8c.g6, graph9c.g6 e graph10c.g6.gz, disponíveis no mesmo catálogo. Os registros incluídos em independente/ vêm da execução original dessa verificação, feita sobre o mesmo catálogo e o mesmo cache.

## Tempos

Os tempos por faixa incluem leitura, ordenação e cálculo, com compilação inicial quando aplicável. A partição do cache é medida separadamente. As etapas são sequenciais.
