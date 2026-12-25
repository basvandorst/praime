import sys, json, time
from lib29 import *
Gname = sys.argv[1]; J = int(sys.argv[2])
Gbits = [int(ch) for ch in Gname[::-1]]  # string high->low, e.g. '1000011' = x^6+x+1
out = {'G': Gname, 'rows': []}
for j in range(1, J + 1):
    t0 = time.time()
    N, PP, IRR, bad = window_stats(j, Gbits)
    out['rows'].append({'j': j, 'N': N, 'PP': PP, 'IRR': IRR, 'bad': bad, 'sec': round(time.time() - t0, 2)})
    print(j, N, PP, IRR, bad, round(time.time() - t0, 2), flush=True)
json.dump(out, open(f'seq_{Gname}_{J}.json', 'w'))
