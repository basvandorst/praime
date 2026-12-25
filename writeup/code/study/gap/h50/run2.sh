#!/bin/bash
ulimit -v 1500000
echo "phi-model r=70 (m0 exact, phi uniform), 6 seeds"
for s in 1 2 3 4 5 6; do timeout 300 nice ./facets phi 70.0 2500 $s | grep RES; done
echo "exact f2 at 120 random real r in [60,80]"
python3 -c "
import random; random.seed(7)
for i in range(120): print(60+20*random.random())" > radii.txt
while read r; do timeout 120 nice ./facets exact $r 2500 | grep RES; done < radii.txt
