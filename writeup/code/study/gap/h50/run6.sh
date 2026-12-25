#!/bin/bash
ulimit -v 1500000
while read r; do timeout 600 nice ./facets exact $r 60000 | grep RES; done < radii_sub.txt
