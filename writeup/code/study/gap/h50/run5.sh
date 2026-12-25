#!/bin/bash
ulimit -v 1500000
python3 -c "
import random; random.seed(11)
for i in range(120): print(1000+200*random.random())" > radii1000.txt
while read r; do timeout 600 nice ./facets exact $r 25000 | grep RES; done < radii1000.txt
