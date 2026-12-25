import sys, json, time
from lib35 import window_stats_d, SPECS
SPECS['A'] = {6: 0, 1: 1, 0: 0}   # x^6 + zeta x + 1 over F_4
mode = sys.argv[1]
if mode == 'base':
    rows = []
    for j in range(1, 7):
        N, PP, IRR, bad = window_stats_d(j, 2, 'A'); rows.append(dict(j=j, r=2*j, N=N, PP=PP, IRR=IRR, bad=bad)); print(rows[-1], flush=True)
    json.dump(rows, open('seq_d2_A.json', 'w'))
else:
    for j in [int(v) for v in sys.argv[2:]]:
        t0 = time.time(); N, PP, IRR, bad = window_stats_d(j, 2, 'A')
        print(dict(j=j, r=2*j, N=N, N_pred=2*4**j-4, PP=PP, PP_pred=0, bad=bad, sec=round(time.time()-t0,1)), flush=True)
