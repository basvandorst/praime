#!/usr/bin/env python3
"""Delta_D(z) at fixed x: the pinned-sieve deficit in % of D as z crosses each prime. usage: rough17.py j nrep zlist..."""
import numpy as np, sys, math, subprocess
j = int(sys.argv[1]); nrep = int(sys.argv[2]); zs = [int(v) for v in sys.argv[3:]]
for z in zs:
    out = subprocess.run(['/home/bas/praime/.venv/bin/python3', 'rough12.py', str(j), str(z), str(nrep)], capture_output=True, text=True).stdout.strip().splitlines()[-1]
    print(out, flush=True)
