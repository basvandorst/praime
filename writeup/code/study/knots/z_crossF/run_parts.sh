#!/bin/bash
cd /tmp/claude-1000/s/687288074341/scratchpad/z_crossF
ulimit -v 1400000
for part in "1 2500001 p1" "2500001 5000001 p2"; do
  set -- $part
  timeout 1500 nice /home/bas/praime/.venv/bin/python3 lattice_part.py 400000 4 5e6 1 16 fresh_$3.npz $1 $2 > fresh_$3.log 2>&1
done
echo ALLDONE >> fresh_p2.log
