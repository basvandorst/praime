import sys, json, time
from lib35 import window_stats_d
d = int(sys.argv[1]); spec = sys.argv[2]; J = int(sys.argv[3]); j0 = int(sys.argv[4]) if len(sys.argv) > 4 else 1
fn = f'seq_d{d}_{spec}.json'
try: rows = json.load(open(fn))
except Exception: rows = []
for j in range(j0, J + 1):
    t0 = time.time()
    N, PP, IRR, bad = window_stats_d(j, d, spec)
    rows = [r for r in rows if r['j'] != j] + [dict(j=j, r=d*j, N=N, PP=PP, IRR=IRR, bad=bad, sec=round(time.time()-t0, 2))]
    rows.sort(key=lambda r: r['j'])
    print(d, spec, j, d*j, N, PP, IRR, bad, round(time.time()-t0, 2), flush=True)
    json.dump(rows, open(fn, 'w'))
