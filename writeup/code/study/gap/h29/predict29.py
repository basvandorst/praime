import json, sys
from lib29 import berlekamp_massey, extend, bm_profile
from fractions import Fraction
import numpy as np
names = ['1000011', '1101101', '1011011']
pred = {}
for Gn in names:
    d = json.load(open(f'seq_{Gn}_13.json'))
    rows = d['rows']
    for key in ['N', 'PP']:
        seq = [r[key] for r in rows]
        prof = bm_profile(seq)
        C, L = berlekamp_massey(seq)
        # eigenvalues of the recurrence (roots of the characteristic polynomial)
        poly = [float(c) for c in C]  # C[0] + C[1] T + ... ; char poly x^L + C[1] x^{L-1} + ...
        roots = np.roots(poly) if L > 0 else []
        ext = extend(seq, C, 20)
        assert all(v.denominator == 1 for v in ext)
        ext = [int(v) for v in ext]
        pred[(Gn, key)] = dict(profile=prof, order=L, C=[str(c) for c in C], roots=[complex(z) for z in roots], ext=ext)
        print(Gn, key, 'order', L, 'profile', prof, 'stable since', prof.index(L) + 1)
        print('   |roots|', sorted(round(abs(z), 4) for z in roots))
        print('   ext 14..20', ext[13:20])
with open('PREDICTION.txt', 'w') as f:
    f.write('gapH29: base-changed windows over F_{2^r}, G of degree 6 over F_2, k = 1 (window = {G + c : c in F_{2^r}}).\n')
    f.write('N(r) = #Y(F_{2^r}) - #Z(F_{2^r}) (ordered tuples of the mod-2 tower), PP(r) = prime powers in the window.\n')
    f.write('Recurrences fitted by Berlekamp-Massey over Q on r = 1..13 (enumeration and factoring). Predictions for r = 14..20, registered before any run above r = 13.\n')
    f.write('Clauses: P1 every predicted N(r) exact for r = 14, 16, 18 (all three G); P2 every predicted PP(r) exact for r = 14, 16, 18 (all three G);\n')
    f.write('P3 PP(r) == (N(r)/2) mod 2 for every measured r (identity); P4 r = 20 (if run): N and PP exact; P5 the BM order is stable from a prefix length <= 2*order + 1 (no new eigenvalue appears when r = 14..18 are appended).\n')
    for (Gn, key), v in pred.items():
        f.write(f'{Gn} {key}: order {v["order"]}, profile {v["profile"]}, |roots| {sorted(round(abs(z),4) for z in v["roots"])}\n')
        f.write(f'   predicted r=14..20: {v["ext"][13:20]}\n')
json.dump({f'{k[0]}_{k[1]}': {kk: (vv if kk != 'roots' else [str(z) for z in vv]) for kk, vv in v.items()} for k, v in pred.items()}, open('pred.json', 'w'))
