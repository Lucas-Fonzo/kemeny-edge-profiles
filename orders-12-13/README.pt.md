# Ordens 12 e 13 em diâmetro dois

[English version](README.md) · [Ordens até 11](../order-11/README.pt.md) · [Discussão](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/issues/1)

**Resultado computacional.** Não há dois grafos não isomorfos com (m, K, D₁) iguais em nenhuma destas classes:

| Classe | Grafos distintos | Empates em (m, K, D₁) | Por número de arestas |
|---|---:|---:|---|
| Ordem 12, todos os grafos de diâmetro dois, sem K₁₂ | 64.093.257.951 | 0 | [order12.csv](order12.csv) |
| Ordem 13, todos os grafos de diâmetro dois, sem K₁₃ | 21.139.641.715.226 | 0 | [order13.csv](order13.csv) |
| Ordem 13, grafos resistentes, com K₁₃ | 133.997.825.501 | 0 | [order13_robust.csv](order13_robust.csv) |

m é o número de arestas e K é a constante de Kemeny. Dᵣ é o multiconjunto de valores após remover r arestas, com as desconexões registradas à parte. Um *par separador* tem K e D₁ iguais e D₂ diferente. Um grafo *resistente* mantém diâmetro no máximo dois após quaisquer duas remoções. Equivale a exigir, para todo par de vértices, que os vizinhos comuns, mais um se o par for adjacente, somem pelo menos três.

[Henryk Soboń encontrou](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/issues/1#issuecomment-8187452270) um par separador de diâmetro dois na ordem 14 e, [depois, um resistente](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/issues/1#issuecomment-8256393832), também na ordem 14. `ordem14/verify_order14.py` reproduz os dois com a rotina exata deste repositório, além do par resistente anterior dele, na ordem 15. Junto com as buscas daqui e das [ordens até 11](../order-11/README.pt.md), **a menor ordem com par separador de diâmetro dois é 14, e o mesmo vale para os grafos resistentes**. A [nota dele de 1º de janeiro de 2027](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/issues/1#issuecomment-8268749910) estende o par resistente a todas as ordens maiores.

## Método

1. **Geração.** Cada grafo de ordem 12 é um grafo de ordem 11 mais um vértice que maximiza um invariante. Retirar um vértice que atinge o máximo mostra que todo grafo é gerado ao menos uma vez. Os resistentes de ordem 13 nascem da ordem 11 em dois passos desses, porque retirar um vértice reduz em no máximo um a soma acima, em cada par. Empates no invariante podem repetir um grafo, mas não omitir.
2. **K módulo um primo.** K é calculado módulo 2⁴⁹ − 81, maior que qualquer menor relevante da laplaciana. Frações iguais sempre dão restos iguais. Uma coincidência falsa só acrescenta um candidato.
3. **D₁ e isomorfismo.** Grafos com m e K iguais são comparados por um resumo de 64 bits de D₁. Os que ainda empatam passam por um teste exato de isomorfismo, e as cópias são retiradas. Um empate restante seria conferido em frações exatas. Não sobrou nenhum.

A busca principal da ordem 12 usa a CPU e arquivos temporários em disco. A segunda busca da ordem 12 e a da ordem 13 rodam na GPU e percorrem os valores de K em fatias. Cada varredura precisa repetir a contagem e a soma de verificação da primeira.

## Conferências

**Ordem 12**
- Uma segunda busca completa, em GPU, deu o mesmo número de grafos nos 55 números de arestas e nenhum empate. Ela parte dos grafos de ordem 10 e acrescenta dois vértices, portanto não usa o catálogo de ordem 11.
- O total é igual ao da sequência [A241706 do OEIS](https://oeis.org/A241706). Por número de arestas, a comparação com Burnside cobre só 56 a 65 arestas.
- O programa da CPU também refez a ordem 11: 369.315.249 grafos, iguais ao catálogo em cada número de arestas.
- Controle positivo: sem o filtro de diâmetro, recuperou os 9.762 grupos conhecidos com (K, D₁) iguais na ordem 11, de 10 a 24 arestas.
- Henryk Soboń [contou de forma independente](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/issues/1#issuecomment-8144699845) três subclasses por número de arestas. `ordem13/confere_henryk.py` reproduz as contagens dele para resistentes de grau mínimo 3 e 4. Também verifica que as contagens dele para grafos com ponte são iguais às de grafos de 10 vértices com m − 11 arestas.

**Ordem 13, resistentes**
- Foram cobertos os 59 números de arestas possíveis, de 20 a 78. Não conheço total publicado.
- Uma busca separada em CPU deu as mesmas contagens em 18 deles: 42, 61 e 63 a 78 arestas. De 69 a 78, onde todo grafo é resistente, elas são iguais às de Burnside.
- Na ordem 12, os programas de CPU e GPU contam os mesmos 405.722.060 grafos resistentes, iguais em cada um dos 47 números de arestas possíveis, de 20 a 66.
- O programa da GPU também refez a classe resistente da ordem 11 (2.561.499 grafos, iguais em cada número de arestas) e detectou um par de Whitney de ordem 12 colocado de propósito.

**Ordem 13, todos os grafos de diâmetro dois**
- Foram cobertos os 67 números de arestas possíveis, de 12 a 78. Não conheço total publicado.
- 55 deles (12 a 35 e 48 a 78) rodaram em duas GPUs, uma RTX PRO 5000 alugada e uma RTX 4070 de notebook, com contagens e somas de verificação idênticas. Os outros 12 (36 a 47) têm cerca de 91% dos grafos e só rodaram por completo na placa alugada.
- De 67 a 78 arestas, onde todo grafo tem diâmetro no máximo dois, as contagens são iguais às de Burnside.
- O programa final também refez a ordem 11 (369.315.249 grafos, iguais em cada número de arestas, com as duas regras de escolha) e detectou um par de Whitney de ordem 12 colocado de propósito.

## Limites

- São buscas por computador, sem revisão por pares. Todas rodaram em uma máquina, menos a maior parte da busca completa da ordem 13, feita em uma GPU alugada. Os programas de CPU e GPU usam o mesmo método de geração, o mesmo primo e a mesma definição de D₁.
- Nos resistentes da ordem 13, os outros 41 números de arestas dependem só do programa da GPU para K e D₁. Henryk Soboń [relatou](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/issues/1#issuecomment-8187452270) contagens em CPU iguais em 48 das 59 linhas, incluindo 30 dessas 41. Depois ele [relatou](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/issues/1#issuecomment-8268749910) a comparação completa de (K, D₁), com programas próprios e sem empates, em todos os números de arestas fora de 45 a 57. Comparei as contagens dele com esta tabela, mas não refiz as buscas dele. De 45 a 57 arestas, a comparação depende das buscas daqui.
- Na busca completa da ordem 13, as duas placas usaram o mesmo programa e o mesmo catálogo, então a comparação não revelaria um erro de lógica comum.
- Uma versão inicial desse programa usava uma folga de arredondamento pequena demais nas bordas das fatias de K. As varreduras divergiram em um grafo, e isso parou a busca. A folga foi aumentada, e as 27 fatias já prontas foram recontadas: 26 não mudaram, e a que tinha perdido um grafo foi refeita (`investigacao/`, cujos programas mantêm os caminhos originais e estão incluídos como registro).
- Depois, uma fatia com 42 arestas falhou uma vez na mesma conferência e passou ao ser repetida. A causa não foi encontrada. A recontagem na outra placa deu o mesmo número e a mesma soma.
- A busca da ordem 12 em CPU e a da ordem 13 partem do [catálogo de McKay](https://users.cecs.anu.edu.au/~bdm/data/graphs.html), cuja completude na ordem 11 foi [verificada à parte](../order-11/README.pt.md).
- Durante a ordem 13, o driver da GPU parou uma vez (erro 700 do CUDA, visível no registro), perto do momento em que o notebook saiu do modo de espera. A fatia interrompida foi refeita desde o início.
- Com Numba 0.66 e llvmlite 0.48, uma etapa de mistura do invariante na CPU é compilada errado e fica mais fraca. Em 3.000 grafos renomeados, ela não dependeu dos rótulos, portanto só muda o número de cópias repetidas. K e D₁ não são afetados. `investiga_mix.py` reproduz o problema. A GPU usa o valor correto.

## Reprodução

Os programas de busca são os mesmos das execuções, sem alteração, e cada resultado guarda uma assinatura do código que o produziu. A única exceção é o resultado da nuvem para 33 arestas na ordem 13: aquela versão inicial não foi guardada, e a versão final o repetiu no notebook com a mesma contagem e a mesma soma.

Para conferir os resultados incluídos, sem o catálogo:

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
    cd ../ordem13-diametro2
    python confere_busca.py
    python confere_densas.py
    cd ../ordem14
    python verify_order14.py

`confere_busca.py` carrega a biblioteca do driver da NVIDIA. `confere13.py` lista os números de arestas que a CPU não percorreu.

Para repetir as buscas, baixe antes o catálogo de ordem 11 com `order-11/download.py`. Depois coloque `graph9c.g6` e `graph10c.g6.gz`, da mesma fonte, em `orders-12-13/`. CAT11, A9, A10, ALL10, OUT e TMP são pastas fora do repositório, com caminho absoluto.

    # em order-11/independente: catálogo decodificado, 8 GB
    python decodifica.py ../graph11.is6.gz CAT11

    # em ordem12: 8,7 h com 14 threads, até cerca de 32 GB temporários
    python roda12.py CAT11 OUT TMP

    # em ordem13: grafos de partida das ordens 9 e 10 e comparação com o Henryk
    python avos.py 9 A9
    python avos.py 10 A10
    python confere_henryk.py A10

    # em ordem13-gpu: testes e depois a busca (5,07 h em uma RTX 4070 Laptop, 8 GB)
    bash valida.sh CAT11 A9 A10 TMP
    bash roda13.sh CAT11

    # em diametro2-gpu: segunda busca da ordem 12, 29 minutos na mesma placa
    python entradas.py 10 ALL10
    python busca_gpu.py 12 ALL10 OUT "range(11,67)"

    # em ordem13-diametro2: ordem 13 completa, 13,7 h em uma RTX PRO 5000 de 48 GB
    python ../diametro2-gpu/entradas.py 9 ALL9
    python ../diametro2-gpu/entradas.py 10 ALL10
    python testa_empate4.py ALL10
    python testa_divide.py ALL9
    python motor4.py 11 ALL9 OUT11 "range(10,56)"
    python confere.py 11 OUT11
    python motor4.py 13 CAT11 OUT13 "range(12,79)"
    python confere.py 13 OUT13

`roda13.sh` pula as fatias que já estão em `resultados/`. Para buscar de novo, tire essa pasta do lugar. O programa da GPU precisa de uma placa NVIDIA e da biblioteca NVRTC, que ele encontra em uma instalação do PyTorch ou na variável de ambiente `NVRTC`. Só foi testado no Windows, com PyTorch 2.5.1.

`controle11.txt` é o registro do controle positivo. Repetir `controle11.py` exige também a lista de grupos conhecidos, que não está incluída. Os caminhos locais foram encurtados no registro da GPU.

## Arquivos

- `ordem12/`: busca da ordem 12, testes, registros e resultados
- `ordem13/`: busca em CPU dos resistentes, contagens de referência e comparação com as classes do Henryk
- `ordem13-gpu/`: busca em GPU dos resistentes, testes, registro e resultados
- `diametro2-gpu/`: segunda busca da ordem 12, em GPU, com testes, registro e resultados
- `ordem13-diametro2/`: busca completa da ordem 13, em GPU, com testes, registro, resultados das duas placas, versões anteriores do programa e a investigação das duas conferências que falharam
- `ordem14/`: conferência exata de três pares de Henryk Soboń, dois de ordem 14 e um de ordem 15
- `SHA256SUMS.txt`: assinaturas dos arquivos desta pasta

O código, as conferências e os relatórios foram preparados com o Claude, da Anthropic. Não reivindicamos prioridade.
