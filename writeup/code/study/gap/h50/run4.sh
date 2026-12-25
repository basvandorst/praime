#!/bin/bash
ulimit -v 1500000
echo "model (uniform torsion phase m0, uniform phi, exact L_v) at several r"
timeout 600 nice ./facets model 70 2500 2 40 | grep RES
timeout 600 nice ./facets model 120 4000 2 20 | grep RES
timeout 600 nice ./facets model 240 8000 2 8 | grep RES
timeout 600 nice ./facets model 1000 30000 2 2 | grep RES
timeout 600 nice ./facets model 3000 90000 2 1 | grep RES
echo "shell T=160"
for mu in 0.2 0.5 1 2; do timeout 600 nice ./facets shell $mu 160 176 3 1 | grep RES; done
