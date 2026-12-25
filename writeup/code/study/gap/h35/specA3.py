import json
from lib35 import window_stats_d, SPECS
from lib29 import bm_profile
SPECS['A'] = {6: 0, 1: 1, 0: 0}
rows = []
for j in range(1, 6):
    N, PP, IRR, bad = window_stats_d(j, 3, 'A'); rows.append(dict(j=j, r=3*j, N=N, PP=PP, IRR=IRR, bad=bad)); print(rows[-1], flush=True)
json.dump(rows, open('seq_d3_A.json', 'w'))
print('BM N', bm_profile([r['N'] for r in rows]), 'BM PP', bm_profile([r['PP'] for r in rows]))
