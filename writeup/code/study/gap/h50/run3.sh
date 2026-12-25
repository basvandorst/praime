#!/bin/bash
ulimit -v 1500000
for T in 20 40 80; do for mu in 0.2 0.5 1 2; do
  N=$(( T==20 ? 40 : (T==40 ? 6 : 1) ))
  timeout 600 nice ./facets shell $mu $T $(python3 -c "print($T*1.1)") 3 $N | grep RES
done; done
