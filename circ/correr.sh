#!/bin/bash
# Corre una búsqueda de la lista. Uso: correr.sh "idx tipo param N récord minutos tabla"
# Necesita START, LIM (segundos), BASE y MI en el entorno.
read -r idx tipo param n rec min tabla <<< "$1"
el=$(( $(date +%s) - START ))
if [ $(( el + min * 60 )) -gt "$LIM" ]; then echo "$tabla $n" >> saltados.txt; exit 0; fi
seed=$(( BASE + MI * 10000 + idx ))
../circ/circ "$tipo" "$param" "$n" $(( min * 60 )) "$seed" - "$rec" > "${tabla}_n${n}.log" 2>&1
f=$(ls best_${tipo}*_n${n}_seed${seed}.txt 2>/dev/null | head -1)
[ -n "$f" ] && python3 ../circ/verify_circ.py "$f" "$rec" > "${tabla}_n${n}.ver" 2>&1
exit 0
