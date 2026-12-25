import json
from lib29 import berlekamp_massey
meas = {'1000011': {'N': [131068,196606,524284,786430,2097148], 'PP': [0,10923,0,43691,0]},
        '1101101': {'N': [180508,295750,719572,1179358,2886604], 'PP': [0,10923,0,43691,0]},
        '1011011': {'N': [164108,327686,654860,1310726,2622476,None,10483724], 'PP': [5504,10923,21760,43691,87552,None,349184]}}
for Gn in meas:
    d = json.load(open(f'seq_{Gn}_13.json'))
    for key in ['N','PP']:
        seq = [r[key] for r in d['rows']] + [v for v in meas[Gn][key][:5]]
        C, L = berlekamp_massey(seq); C0, L0 = berlekamp_massey(seq[:13])
        print(Gn, key, 'order on 13 terms', L0, 'order on 18 terms', L, 'same' if L == L0 else 'CHANGED')
