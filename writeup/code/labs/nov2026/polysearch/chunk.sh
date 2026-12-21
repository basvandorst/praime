#!/bin/bash
# one block: 200,000 jittered shapes (seed $1, sigma $2), searched on both cores; results appended to all6.txt / all6.err
cd /home/bas/scratch/polysearch
(ulimit -v 1200000; timeout 200 nice /home/bas/praime/.venv/bin/python shapegen.py base_all.json 72 200000 $2 -6.9 $1 gs_$1.txt > /dev/null)
split -n l/2 -d gs_$1.txt gs_$1_
( (ulimit -v 900000; SHAPEFILE=gs_$1_00 R1=40000 timeout 560 nice ./sx 72 0 1 0 18 61 90 42 28 > o_$1a.txt 2> o_$1a.err) &
  (ulimit -v 900000; SHAPEFILE=gs_$1_01 R1=40000 timeout 560 nice ./sx 72 0 2 0 18 61 90 42 28 > o_$1b.txt 2> o_$1b.err) & wait )
cat o_$1a.txt o_$1b.txt >> all6.txt; cat o_$1a.err o_$1b.err >> all6.err
rm -f gs_$1.txt gs_$1_00 gs_$1_01 o_$1a.txt o_$1b.txt o_$1a.err o_$1b.err
