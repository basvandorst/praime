#!/bin/bash
# A1400: K = 4*7.84e6 = 31.36e6 ; segments of 1.6e7
cd /tmp/claude-1000/s/687288074341/scratchpad/z_fourth2
ulimit -v 1400000
P=/home/bas/praime/.venv/bin/python3
for s in 1 16000001; do timeout 1500 nice $P zf4.py 1400 7840000 A1400 100 $s $((s+15999999)); done
$P combine.py A1400
for s in 1 16000001; do timeout 1500 nice $P zf4.py 700 4900000 B700 100 $s $((s+15999999)); done
$P combine.py B700
# B1400 control: M = 19.6e6, K = 78.4e6 ; segments 1.6e7
for s in 1 16000001 32000001 48000001 64000001; do timeout 1500 nice $P zf4.py 1400 19600000 B1400 100 $s $((s+15999999)); done
$P combine.py B1400
# A2800: M = 31.36e6, K = 125.44e6 ; segments 1.2e7
for s in $(seq 1 12000000 125440000); do timeout 1500 nice $P zf4.py 2800 31360000 A2800 100 $s $((s+11999999)); done
$P combine.py A2800
