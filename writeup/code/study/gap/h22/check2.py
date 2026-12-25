#!/usr/bin/env python3
"""Second check: sympy primerange + plain-integer prime powers on a subsample of the measured windows (h <= 63096)."""
import json, subprocess
from sympy import primerange, isprime, integer_nthroot
res = json.load(open('results.json'))
bad = 0; n = 0
for x, d in res.items():
    for th, cells in d.items():
        if not th.startswith('0.'): continue
        for c in cells[:2]:
            p, h = c['p'], c['h']
            if h > 70000: continue
            cnt = sum(1 for _ in primerange(p + 1, p + h + 1))
            # prime powers q^e, e >= 2, in (p, p+h]
            for e in range(2, 60):
                lo = integer_nthroot(p, e)[0]
                hi = integer_nthroot(p + h, e)[0]
                for q in range(lo, hi + 1):
                    if q >= 2 and p < q**e <= p + h and isprime(q): cnt += 1
            out = subprocess.run(['./winpar', 'win', str(p), str(h)], capture_output=True, text=True).stdout
            par = int(out.split('mod 2 =')[1].split()[0])
            n += 1
            if par != cnt % 2: bad += 1; print("MISMATCH", p, h, par, cnt)
print(f"check2: {n} windows, {bad} mismatches")
