#!/bin/bash
# Validacao inteira, em paralelo. Uso: bash valida.sh CAT11 A9 A10 TMP     (A9/A10: saida de avos.py; TMP: pasta de rascunho, v_* sao apagadas)
cd "$(dirname "$0")"; C=$1; A9=$2; A10=$3; T=$4; F12="[*range(20,38),*range(45,67)]"; mkdir -p "$T"; rm -rf "$T"/v_*; export VRAM=1.3e9; ruim=0
b() { python busca_gpu.py "$@" >/dev/null; }
espera() { for p in "$@"; do wait $p || ruim=1; done; }
( set -e; python -W ignore testa_empate.py | tail -1; COMPAT=1 b 11 $A9 $T/v_11c "range(10,55)"; python confere.py 11 $T/v_11c; b 11 $A9 $T/v_11n "range(10,55)"; python confere.py 11 $T/v_11n ) & p1=$!
( set -e; b 12 $A10 $T/v_12n "$F12"; python confere.py 12 $T/v_12n ) & p2=$!
( set -e; COMPAT=1 b 13 $C $T/v_13c "[42,61,*range(63,79)]"; python confere.py 13 $T/v_13c ) & p3=$!
espera $p1 $p2 $p3
( set -e; COMPAT=1 b 12 $A10 $T/v_12c "$F12"; python confere.py 12 $T/v_12c ) & p1=$!
( set -e; export COMPAT=1 VRAM=4e7; b 12 $A10 $T/v_12p "[*range(20,38),*range(45,50)]" 1; b 12 $A10 $T/v_12p "range(50,67)" 4; echo "(pouca memoria) $(python confere.py 12 $T/v_12p)" ) & p2=$!
( set -e; python -W ignore compara.py 13 $C "[45,48,51,54,58,63,70,78]" 1500 | tail -1 | grep PASS ) & p3=$!
espera $p1 $p2 $p3; [ $ruim = 0 ] && echo "VALIDACAO COMPLETA: PASS" || { echo "VALIDACAO: FALHOU"; exit 1; }
