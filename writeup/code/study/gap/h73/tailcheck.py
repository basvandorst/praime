"""Check the derived tail p_k ~ (4.8/I) (k+1)^(-7/3) against the kdist masses (reads kdist.json after the rerun)."""
import json, numpy as np
d = json.load(open('kdist.json')); I = 2.712520
p = d['p_first8']
for k, v in enumerate(p, 1):
    print(k, round(v, 6), 'tail law', round(4.8/I*(k+1)**(-7/3), 6), 'ratio', round(v/(4.8/I*(k+1)**(-7/3)), 3))
