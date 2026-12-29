# Kemeny em grafos de diâmetro dois até 11 vértices

[English version](README.md)

**Resultado computacional.** Para cada ordem n ≤ 11, o par (K,D₁) distingue todos os grafos simples não isomorfos de diâmetro exatamente dois. Portanto não há dois grafos desse universo com (K,D₁) iguais e D₂ diferentes. A exclusão vale também para o subconjunto que preserva diâmetro dois após quaisquer duas remoções.

K é a constante de Kemeny da caminhada aleatória simples, com tempo de chegada zero na origem quando ela já é o alvo. Dᵣ é o multiconjunto dos valores após remover r arestas, recalculando a distribuição estacionária e registrando separadamente cada desconexão.

## Ordem 11

| Etapa | Quantidade |
|---|---:|
| Representantes de ordem 11 no catálogo | 1.018.997.864 |
| Diâmetro dois | 369.315.249 |
| Subconjunto resistente | 2.561.499 |
| Grafos selecionados pela impressão digital de K na faixa de arestas | 877.743 |
| Grafos com repetição exata de (m,K) | 828.616 |
| Pares com empate também em D₁ | 0 |

As contagens de candidatos são de grafos, não de pares. Nenhum cálculo de D₂ foi necessário no universo filtrado. Foram cobertas as 45 faixas não vazias, de 10 a 54 arestas. As faixas foram calculadas do zero em cerca de 5 minutos, sem contar o download, a leitura do catálogo e os controles.

## Por que confiar no zero

- **Catálogo completo.** Um invariante de isomorfismo de 64 bits é distinto para todos os registros dentro de cada número de arestas. Logo os 1.018.997.864 representantes são dois a dois não isomorfos. Como a quantidade em cada faixa é igual à contagem de Burnside, nenhuma classe falta no [catálogo de McKay](https://users.cecs.anu.edu.au/~bdm/data/graphs.html). A sequência [A241706](https://oeis.org/A241706) do OEIS também lista 369.315.249 grafos de diâmetro dois na ordem 11. Não verificamos como esse termo foi calculado.
- **Segunda busca completa.** Outro decodificador, outro filtro de diâmetro e outra fórmula para K deram as mesmas contagens nas 45 faixas, inclusive 828.616 repetições de (m,K) e zero empates em D₁. O código está em [independente/](independente/).
- **Controle positivo.** O mesmo `solve()` foi aplicado aos grafos conexos de ordem 11 com 14 a 18 arestas, sem restrição de diâmetro. Ele encontrou os 35 pares separadores que a segunda busca também encontrou.

As duas buscas usaram a mesma máquina, Python, NumPy e Numba. O resultado continua dependendo da correção dos programas.

## Ordens menores e limites

Nas ordens 6 a 10, a segunda busca não encontrou empate em (K,D₁) entre grafos de diâmetro dois. Até a ordem 5, nenhum par de grafos conexos de mesma ordem e mesmo número de arestas empata sequer em K. Com os [exemplos de Henryk Soboń na ordem 16](https://github.com/Lucas-Fonzo/kemeny-edge-profiles/tree/main/diameter-two), as duas ordens mínimas procuradas, com e sem a exigência de resistência, estão entre 12 e 16, inclusive. A busca não diz se coincidem. Resultados posteriores estão em [ordens 12 e 13](../orders-12-13/README.pt.md).

## Diâmetro três

Sem a restrição de diâmetro dois, a menor ordem com separação é 10, onde há só dois pares, ambos de diâmetro quatro. Na ordem 11 existem pares separadores em que os dois grafos têm diâmetro três. Portanto a ordem mínima para diâmetro três é 11. Um exemplo com 14 arestas e K = 4301/336 é, em graph6, `J??CAA_op{_` e `J??CAA_Ws{_`. Ele foi confirmado com frações exatas. A [lista dos 35 pares](independente/separadores11.txt) cobre apenas 14 a 18 arestas.

## Arquivos

- [Cobertura por número de arestas](summary11.csv)
- [Método, testes e reprodução](REPRODUCAO.md)
- [Resultados por faixa](results/)
- Registros: [leitura do catálogo](full11.txt), [faixas principais](finish-log.txt) e [demais faixas](pilot-log.txt)
- [Controles](checks-log.txt)
- [Verificação independente](independente/)

Relatório de pesquisa exploratória com assistência do OpenAI Codex e do Claude, da Anthropic. A segunda busca foi escrita e executada pelo Claude. Não houve arbitragem por pares nem execução por outro pesquisador. Não reivindicamos prioridade.
