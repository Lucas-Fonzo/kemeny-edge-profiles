#!/bin/bash
# Busca completa da ordem 13 resistente (m = 20 a 78). Pode ser interrompida e repetida: retoma por passada. Uso: bash roda13.sh CAT11
cd "$(dirname "$0")"; C=$1; LOG=busca13-log.txt; [ -f "$C/m27.bin" ] || { echo "catalogo ausente: $C"; exit 1; }
r() { python -u busca_gpu.py 13 "$C" resultados "$@" >> $LOG 2>&1; }
tudo() { r "[*range(56,79),*range(20,47)]" && r "[55]" 1 && r "[54,47]" 2 && r "[48,53]" 3 && r "[52,49]" 4 && r "[50]" 5 && r "[51]" 6; }
for i in 1 2 3 4 5; do echo "== tentativa $i $(date)" >> $LOG; tudo && { echo "== FIM $(date)" >> $LOG; echo TERMINOU; exit 0; }; echo "== falhou $(date)" >> $LOG; sleep 30; done
echo "FALHOU 5 vezes"; tail -5 $LOG; exit 1
