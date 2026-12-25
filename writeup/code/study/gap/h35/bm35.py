import json, sys
from lib29 import berlekamp_massey, bm_profile, extend
import numpy as np
for fn in sys.argv[1:]:
    rows = json.load(open(fn))
    for key in ['N', 'PP']:
        seq = [r[key] for r in rows]
        prof = bm_profile(seq); C, L = berlekamp_massey(seq)
        roots = np.roots([float(c) for c in C]) if L > 0 else []
        print(fn, key, 'terms', len(seq), 'order', L, 'profile', prof, '|roots|', sorted(round(abs(z), 3) for z in roots))
